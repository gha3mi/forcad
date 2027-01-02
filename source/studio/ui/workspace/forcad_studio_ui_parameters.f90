! The project table shares the Inspector column and the document's design.
! No retained copies of geometry and no evaluation on search or selection.
submodule(forcad_studio_ui) forcad_studio_ui_parameters
    use qt, only: Qt_NoFocus,QHeaderView,QHeaderView_Stretch,QHeaderView_ResizeToContents,QCompleter,Qt_CaseInsensitive, &
        QFontMetrics,Qt_ElideMiddle,Qt_Key_Tab,Qt_Key_Return,Qt_Key_Enter
    use forcad_core, only: expression_t => expression
    use forcad_studio_command_registry, only: lowercase
    use forcad_studio_document, only: regeneration_listener
    use forcad_studio_background, only: run_design_study,study_unit,study_page_size
    use forcad_studio_status_bar, only: studio_status_t,progress_regenerate,progress_interval_ms
    use forcad_studio_inspector, only: inspector_action
    use forcad_studio_icons, only: icon_design_parameters,icon_duplicate,icon_check
    use forcad_studio_parametric, only: describe_dimension,manage_parameter,dimension_ids
    implicit none(type,external)

    type,extends(regeneration_listener) :: parameter_progress
        type(studio_status_t),pointer :: status=>null()
        integer :: job=0
        integer(int64) :: last=0
    contains
        procedure :: report => report_parameters
    end type

    type(expression_t) :: expressions
    character(:),allocatable :: functions(:)
    character(6),parameter :: quantities(*)=[character(6)::'length','angle','number']
contains

    module procedure build_parameter_panel
        type(QVBoxLayout) :: box
        type(QHBoxLayout) :: row
        type(QHeaderView) :: header
        type(QtfEventFilter) :: events

        if(.not.allocated(functions))functions=expressions%functions()
        associate(v=>s%parameters)
            row=QHBoxLayout()
            call row%setSpacing(0)
            v%inspect=inspector_action('Selection',18,'Inspect the current selection.')
            v%parameters=inspector_action('Parameters',icon_design_parameters,'View and edit project parameters.')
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
            call box%setContentsMargins(6,6,6,6)
            call box%setSpacing(5)
            call layout%addWidget(v%page,1)
            call v%page%hide()

            v%show_all=inspector_action('',icon_close,'Clear the feature filter.')
            call v%show_all%setProperty('panelScope',.true.)
            call box%addWidget(v%show_all)
            call v%show_all%hide()
            row=QHBoxLayout()
            call row%setSpacing(4)
            v%search=QLineEdit()
            call v%search%setPlaceholderText('Find parameters')
            call v%search%setAccessibleName('Find parameter names or expressions')
            call set_status_hint(v%search,'Find parameter names or expressions.')
            call row%addWidget(v%search,1)
            v%scope=QComboBox()
            call v%scope%addItems([character(7)::'All','Driving','Derived'])
            call v%scope%setAccessibleName('Filter by parameter role')
            call set_status_hint(v%scope,'Show all parameters, independent inputs or calculated results.')
            call row%addWidget(v%scope)
            v%fx=QComboBox()
            call v%fx%addItem('ƒx')
            call v%fx%addItems(functions)
            call v%fx%setFixedWidth(v%fx%textWidth('sqrt')+44)
            call v%fx%setAccessibleName('Insert function')
            call set_status_hint(v%fx,'Insert a function at the cursor. Press Enter in the expression to save.')
            call v%fx%setFocusPolicy(Qt_NoFocus)
            call row%addWidget(v%fx)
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
            call header%setMinimumSectionSize(64)
            call header%setSectionResizeMode(0,QHeaderView_Stretch)
            call header%setSectionResizeMode(1,QHeaderView_Stretch)
            call header%setSectionResizeMode(2,QHeaderView_ResizeToContents)
            call box%addWidget(v%table,1)
            row=QHBoxLayout()
            call row%setSpacing(4)
            v%add=inspector_action('New',81,'Add a parameter to the project.')
            v%copy=inspector_action('Duplicate',icon_duplicate,'Copy the selected parameter and its expression.')
            v%remove=inspector_action('Delete',icon_delete,'Delete the selected parameter.')
            call row%addWidget(v%add,1)
            call row%addWidget(v%copy,1)
            call row%addWidget(v%remove,1)
            v%quantity=QComboBox()
            call v%quantity%setAccessibleName('Parameter type')
            call v%quantity%addItems([character(6)::'Length','Angle','Number'])
            call row%addWidget(v%quantity,1)
            v%save=inspector_action('Create',icon_check,'Create a parameter from the new row.')
            call row%addWidget(v%save,1)
            call box%addLayout(row)

            v%caption=QLabel('')
            call v%caption%setObjectName('contextIdentity')
            call v%caption%setTextFormat(Qt_PlainText)
            call v%caption%setWordWrap(.true.)
            call box%addWidget(v%caption)
            v%completion=QCompleter(functions,v%page)
            call v%completion%setCaseSensitivity(Qt_CaseInsensitive)
            call v%completion%setMaxVisibleItems(7)
            v%detail=QLabel('')
            call v%detail%setObjectName('contextDimensions')
            call v%detail%setTextFormat(Qt_PlainText)
            call v%detail%setWordWrap(.true.)
            call box%addWidget(v%detail)
            v%highlight=inspector_action('Select dependent geometry',18,'Select all geometry driven by this parameter.')
            call box%addWidget(v%highlight)
            row=QHBoxLayout()
            call row%setSpacing(4)
            v%drivers=QLineEdit()
            v%responses=QLineEdit()
            call v%drivers%setAccessibleName('Study drivers')
            call v%responses%setAccessibleName('Study responses')
            call v%drivers%setPlaceholderText('Drivers')
            call v%responses%setPlaceholderText('Responses')
            call set_status_hint(v%drivers,'Driving parameters in column order, separated by commas.')
            call set_status_hint(v%responses,'Parameter or feature names in response order, separated by commas.')
            call row%addWidget(v%drivers,1)
            call row%addWidget(v%responses,1)
            call box%addLayout(row)
            row=QHBoxLayout()
            call row%setSpacing(4)
            v%samples=QLineEdit()
            call v%samples%setAccessibleName('Study samples or sensitivity steps')
            call set_status_hint(v%samples,'Space-separated values in driver order. Use model units or radians. '// &
                'Leave blank for automatic sensitivity steps.')
            v%sweep=inspector_action('Sweep',icon_design_parameters,'One value per driver in each trial.')
            v%sensitivity=inspector_action('d/dx',icon_design_parameters,'One optional positive step per driver.')
            call v%sensitivity%setAccessibleName('Sensitivity')
            call row%addWidget(v%samples,1)
            call row%addWidget(v%sweep)
            call row%addWidget(v%sensitivity)
            call box%addLayout(row)
            v%results=QTableWidget(0,2,v%page)
            call v%results%setObjectName('studioStudyResults')
            call v%results%setEditTriggers(QAbstractItemView_NoEditTriggers)
            call v%results%setAlternatingRowColors(.true.)
            header=v%results%verticalHeader()
            call header%hide()
            header=v%results%horizontalHeader()
            call header%setSectionResizeMode(QHeaderView_ResizeToContents)
            call box%addWidget(v%results)
            call v%results%hide()
            call v%sweep%clicked%connect(sweep_parameter,s)
            call v%sensitivity%clicked%connect(parameter_derivative,s)
            call v%drivers%textChanged%connect(discard_study,s)
            call v%responses%textChanged%connect(discard_study,s)
            call v%samples%textChanged%connect(discard_study,s)
            call v%inspect%clicked%connect(select_inspector,s)
            call v%parameters%clicked%connect(select_parameters,s)
            call v%show_all%clicked%connect(clear_feature_filter,s)
            events=QtfEventFilter(v%table)
            call events%focusOutEvent%connect(begin_expression,s)
            call v%search%textChanged%connect(search_parameters,s)
            call v%scope%currentIndexChanged%connect(filter_parameters,s)
            call v%table%currentCellChanged%connect(select_parameter,s)
            call v%table%cellChanged%connect(edit_cell,s)
            call v%add%clicked%connect(new_parameter,s)
            call v%remove%clicked%connect(remove_parameter,s)
            call v%copy%clicked%connect(copy_parameter,s)
            call v%fx%currentIndexChanged%connect(insert_function,s)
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

    subroutine clear_feature_filter(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            s%parameters%feature=0
            call filter_feature(s)
            call s%parameters%search%setFocus()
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
            ! Changing tabs preserves the search, role, feature and active row.
            ! Only an explicit project or feature command requests a fresh scope.
            call refresh_parameters(s,feature)
            if(v%creating)then
                call v%table%setFocus()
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
            if(present(feature).or.v%document/=s%document%document_revision)call reset_filter(s)
            if(present(feature))v%feature=feature
            if(v%document/=s%document%document_revision)then
                v%document=s%document%document_revision
                v%selected=0
            else if(v%revision==revision.and.v%state==state.and.v%unit==unit)then
                if(present(feature))call filter_feature(s)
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
            v%feature=0
            call v%search%clear()
            call v%scope%setCurrentIndex(0)
            v%binding=.false.
        end associate
    end subroutine

    ! Resolve transitive inputs once per feature or design change, never while typing.
    subroutine filter_feature(s)
        type(studio_t),intent(inout) :: s
        integer,allocatable :: ids(:)
        integer :: kind,variant
        type(QFontMetrics) :: metrics
        character(:),allocatable :: name
        associate(v=>s%parameters,c=>s%document%patches)
            if(.not.allocated(v%ids))return
            if(allocated(v%inputs))deallocate(v%inputs)
            if(.not.allocated(c%design))v%feature=0
            if(v%feature>0)then
                if(v%feature>c%design%model%feature_count())v%feature=0
            end if
            if(v%feature>0)then
                kind=c%design%links(v%feature)%kind
                variant=c%design%links(v%feature)%variant
                if(c%linked_feature(kind,variant)/=v%feature)v%feature=0
            end if
            if(v%feature>0)then
                call dimension_ids(c,kind,variant,ids)
                allocate(v%inputs(c%design%model%feature_count()),source=.false.)
                v%inputs(ids)=.true.
                name=c%patch_name(kind,variant)
                metrics=QFontMetrics(v%show_all%font())
                call v%show_all%setText('Feature · '//metrics%elidedText(name,Qt_ElideMiddle,200))
                call metrics%delete()
                call v%show_all%setAccessibleName('Clear feature filter for '//name)
                call set_status_hint(v%show_all,'Clear the filter for '//name//' and keep the search and role filters.')
            end if
            call v%show_all%setVisible(v%feature>0)
            call filter_rows(s,v%search%text())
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
            do row=0,size(v%ids)-1
                hide=.false.
                if(v%feature>0)hide=.not.v%inputs(v%ids(row+1))
                if(.not.hide.and.scope>0)then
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
            if(v%creating.and.allocated(v%ids))call draft_editors(s,.false.)
            n=0
            if(allocated(c%design))n=c%design%model%feature_count()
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
            call filter_feature(s)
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
            if(row>=size(s%parameters%ids))return
            if(row/=previous_row.or.previous_column<0)call edit_row(s,row)
        end select
    end subroutine

    subroutine edit_row(s,row)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: row
        logical :: driving,used
        character(:),allocatable :: name,formula,value,detail
        associate(v=>s%parameters,c=>s%document%patches)
            v%creating=row==-2.or.size(v%ids)==0
            call v%add%setVisible(.not.v%creating)
            call v%copy%setVisible(.not.v%creating)
            call v%remove%setVisible(.not.v%creating)
            call v%copy%setEnabled(row>=0)
            call v%remove%setEnabled(row>=0)
            call v%quantity%setVisible(v%creating)
            call v%save%setVisible(v%creating)
            call v%fx%setEnabled(row>=0.or.v%creating)
            call v%detail%hide()
            call v%highlight%hide()
            call v%drivers%hide()
            call v%responses%hide()
            call v%samples%hide()
            call v%sweep%hide()
            call v%sensitivity%hide()
            call v%results%hide()
            call v%samples%clear()
            v%binding=.true.
            if(v%creating)then
                call v%table%setRowCount(size(v%ids)+1)
                call update_cell(v%table,size(v%ids),0,'')
                call update_cell(v%table,size(v%ids),1,'')
                call update_cell(v%table,size(v%ids),2,'—')
                call v%table%setCurrentCell(size(v%ids),0)
                call draft_editors(s,.true.)
                call v%caption%setText('Enter a name and expression.')
            else
                if(v%table%rowCount()>size(v%ids))then
                    call draft_editors(s,.false.)
                    call v%table%setRowCount(size(v%ids))
                end if
            end if
            v%binding=.false.
            if(row<0)then
                v%selected=0
                call set_status_hint(v%caption,'')
                if(.not.v%creating)then
                    call v%table%setCurrentCell(-1,-1)
                    call v%caption%setText('No matching parameters')
                end if
            else
                v%selected=v%ids(row+1)
                call describe_dimension(c,v%selected,v%unit,name,formula,value,driving,detail,used)
                call v%caption%setText(merge('Driving','Derived',driving)//' parameter')
                call set_status_hint(v%caption,name//' · '//value)
                call v%detail%setText(detail)
                call v%detail%setVisible(len(detail)>0)
                call v%highlight%setVisible(used)
                if(driving)then
                    call v%drivers%setText(name)
                    call v%responses%clear()
                    if(v%feature>0)call v%responses%setText(c%design%model%name(v%feature))
                    call v%drivers%show()
                    call v%responses%show()
                    call v%samples%setPlaceholderText('Values or steps')
                    call v%samples%show()
                    call v%sweep%show()
                    call v%sensitivity%show()
                end if
                call v%remove%setEnabled(.not.used)
                if(used)then
                    call set_status_hint(v%remove,'Unlink dependent expressions before deleting this parameter.')
                else
                    call set_status_hint(v%remove,'Delete the selected parameter.')
                end if
            end if
        end associate
    end subroutine

    subroutine discard_study(text,data)
        character(*),intent(in) :: text
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            call s%parameters%results%hide()
            if(len_trim(text)==0)call s%parameters%results%setRowCount(0)
        end select
    end subroutine discard_study

    subroutine sweep_parameter(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call study_parameter(s,.true.)
    end subroutine sweep_parameter

    subroutine parameter_derivative(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call study_parameter(s,.false.)
    end subroutine parameter_derivative

    subroutine study_parameter(s,sweep)
        use fordebug, only: debug
        use forcad_studio_parameter_editor, only: parse_parameter_row
        use forcad_studio_diagnostics, only: show_studio_diagnostic
        type(studio_t),intent(inout),target :: s
        logical,intent(in) :: sweep
        character(:),allocatable :: text,error
        type(debug) :: issue
        real(dp),allocatable :: x(:),samples(:,:),y(:,:)
        integer,allocatable :: drivers(:),responses(:)
        integer :: i,j,n,k,cols,width

        if(s%project_busy().or..not.allocated(s%document%patches%design))return
        associate(v=>s%parameters,d=>s%document%patches%design)
            if(v%selected<1.or.v%binding)return
            call v%results%hide()
            if(.not.study_nodes(v%drivers%text(),drivers))then
                call s%status%showMessage('Enter driving parameter names separated by commas.',4500,warning=.true.)
                return
            end if
            if(.not.study_nodes(v%responses%text(),responses))then
                call s%status%showMessage('Enter parameter or linked feature names separated by commas.',4500,warning=.true.)
                return
            end if
            k=size(drivers)
            text=trim(v%samples%text())
            allocate(x(len(text)/2+1))
            n=parse_parameter_row(s%widgets%interval_validator,text,x)
            if(n<0)then
                call s%status%showMessage('Enter space-separated numbers in model units or radians.',4500,warning=.true.)
                return
            end if
            if(sweep)then
                if(n==0.or.mod(n,k)/=0.or.n/k>study_page_size)then
                    call s%status%showMessage('Enter one value per driver for up to '//integer_text(study_page_size)// &
                        ' trials.',4500,warning=.true.)
                    return
                end if
                samples=reshape(x(:n),[n/k,k],order=[2,1])
                call run_design_study(s,drivers,responses,y,error,issue,samples=samples)
                cols=k+size(responses)
            else
                if(n==0)then
                    call run_design_study(s,drivers,responses,y,error,issue)
                else if(n/=k.or.any(x(:n)<=0))then
                    call s%status%showMessage('Enter one positive step per driver or clear for automatic spacing.',4500,warning=.true.)
                    return
                else
                    call run_design_study(s,drivers,responses,y,error,issue,steps=x(:n))
                end if
                cols=k+1
            end if
            if(.not.issue%ok)then
                call show_studio_diagnostic(s,issue,5500,'study')
                return
            else if(len(error)>0)then
                call s%status%showMessage(error,5500,warning=.true.)
                return
            end if
            n=size(y,1)
            call v%results%setColumnCount(cols)
            call v%results%setRowCount(n)
            width=8
            do i=1,k
                width=max(width,len(d%model%name(drivers(i))))
            end do
            do i=1,size(responses)
                width=max(width,len(d%model%name(responses(i))))
            end do
            block
                character(width+16) :: headers(cols)
                if(sweep)then
                    do j=1,k
                        headers(j)=label(drivers(j))
                    end do
                    do j=1,size(responses)
                        headers(k+j)=label(responses(j))
                    end do
                else
                    headers(1)='Response'
                    do j=1,k
                        headers(1+j)='d/d '//label(drivers(j))
                    end do
                end if
                call v%results%setHorizontalHeaderLabels(headers)
            end block
            do i=1,n
                if(sweep)then
                    do j=1,k
                        call update_cell(v%results,i-1,j-1,number_text(samples(i,j)))
                    end do
                else
                    call update_cell(v%results,i-1,0,label(responses(i)))
                end if
                do j=1,size(y,2)
                    call update_cell(v%results,i-1,cols-size(y,2)+j-1,number_text(y(i,j)))
                end do
            end do
            call v%results%setFixedHeight(34+32*min(n,4))
            call v%results%show()
        end associate
    contains
        logical function study_nodes(list,ids) result(ok)
            character(*),intent(in) :: list
            integer,allocatable,intent(out) :: ids(:)
            integer :: pos,endpos,idx,count

            ok=.false.
            count=1
            do pos=1,len(list)
                if(list(pos:pos)==',')count=count+1
            end do
            if(count>study_page_size)return
            allocate(ids(count))
            pos=1
            do idx=1,count
                endpos=index(list(pos:),',')+pos-1
                if(endpos<pos)endpos=len(list)+1
                if(endpos==pos)return
                ids(idx)=s%document%patches%design%model%id(trim(adjustl(list(pos:endpos-1))))
                if(ids(idx)<=0)return
                pos=endpos+1
            end do
            ok=.true.
        end function study_nodes

        function label(id) result(value)
            integer,intent(in) :: id
            character(:),allocatable :: value
            associate(design=>s%document%patches%design)
                value=design%model%name(id)//' · '//study_unit(design,id)
            end associate
        end function label
    end subroutine study_parameter

    subroutine table_editor(table,row,column,field)
        type(QTableWidget),intent(in) :: table
        integer,intent(in) :: row,column
        type(QLineEdit),intent(out) :: field
        type(QWidget) :: editor

        editor=table%cellWidget(row,column)
        if(editor%isNull())return
        if(editor%inherits('QLineEdit'))call field%attach(editor%ptr)
    end subroutine table_editor

    ! Keep both draft cells editable without relying on the platform's
    ! focus-out order. Existing rows still create editors only on demand.
    subroutine draft_editors(s,opened)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: opened
        type(QTableWidgetItem) :: item
        type(QWidget) :: editor
        type(QLineEdit) :: field
        type(QtfEventFilter) :: keys
        integer :: row,column

        associate(v=>s%parameters)
            row=size(v%ids)
            do column=0,1
                item=v%table%item(row,column)
                if(item%isNull())cycle
                if(opened)then
                    call v%table%openPersistentEditor(item)
                else
                    ! Clear names before Qt schedules table-owned editor deletion.
                    editor=v%table%cellWidget(row,column)
                    if(.not.editor%isNull())call editor%setObjectName('')
                    call v%table%closePersistentEditor(item)
                end if
            end do
            if(.not.opened.or..not.associated(s%callback%workspace))return
            call table_editor(v%table,row,0,field)
            if(field%isNull())return
            if(field%objectName()/='studioParameterName')then
                call field%setObjectName('studioParameterName')
                keys=QtfEventFilter(field)
                call keys%keyPressEvent%connect(draft_key,s%callback%workspace)
            end if
            call expression_editor(s%callback%workspace,row,field)
        end associate
    end subroutine

    subroutine begin_expression(reason,data)
        integer,intent(in) :: reason
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QLineEdit) :: field

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(v=>s%parameters)
            if(reason<0.or.v%binding.or.v%creating)return
            if(v%table%currentColumn()==1)call expression_editor(s,v%table%currentRow(),field)
        end associate
    end subroutine

    subroutine draft_key(event,data)
        type(QKeyEvent),intent(in) :: event
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QLineEdit) :: field

        if(event%modifiers()/=Qt_NoModifier)return
        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(v=>s%parameters)
            if(.not.v%creating.or.v%binding)return
            select case(event%key())
            case(Qt_Key_Tab)
                if(v%table%currentColumn()/=0)return
                call event%accept()
                call open_expression(s,size(v%ids),field)
            case(Qt_Key_Return,Qt_Key_Enter)
                if(v%table%currentColumn()/=1)return
                ! Consume Enter before the delegate queues another commit on the retired draft row.
                call event%accept()
                call save_parameter(s)
            case default
                return
            end select
        end associate
    end subroutine

    subroutine open_expression(s,row,field)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: row
        type(QLineEdit),intent(out) :: field

        call s%parameters%table%setCurrentCell(row,1)
        call expression_editor(s,row,field)
        if(field%isNull())then
            call s%parameters%table%edit(row,1)
            call expression_editor(s,row,field)
        end if
        if(.not.field%isNull())call field%setFocus()
    end subroutine

    subroutine expression_editor(s,row,field)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: row
        type(QLineEdit),intent(out) :: field
        type(QtfEventFilter) :: keys
        associate(v=>s%parameters)
            call table_editor(v%table,row,1,field)
            if(field%isNull())return
            if(field%objectName()=='studioExpression')return
            call field%setObjectName('studioExpression')
            if(v%creating)then
                keys=QtfEventFilter(field)
                call keys%keyPressEvent%connect(draft_key,s)
            end if
            call field%setCompleter(v%completion)
            call update_completions(s,'')
            call field%textEdited%connect(complete_expression,s)
        end associate
    end subroutine

    subroutine insert_function(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QLineEdit) :: field
        character(:),allocatable :: text,token
        integer :: pos,row
        if(index<1.or.index>size(functions))return

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(v=>s%parameters)
            call v%fx%setCurrentIndex(0)
            row=v%table%currentRow()
            if(row<0)return
            call open_expression(s,row,field)
            if(field%isNull())return
            text=field%text()
            pos=field%intProperty('cursorPosition')
            if(pos<0.or.pos>len(text))return
            token=trim(functions(lbound(functions,1)+index-1))//'('
            call field%setText(text(:pos)//token//')'//text(pos+1:))
            call field%setProperty('cursorPosition',pos+len(token))
        end associate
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
        type(QLineEdit) :: field
        select type(s=>data)
        type is(studio_t)
            call edit_row(s,-2)
            call table_editor(s%parameters%table,size(s%parameters%ids),0,field)
            if(.not.field%isNull())call field%setFocus()
        end select
    end subroutine

    subroutine remove_parameter(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call commit_parameter(s,'delete',s%parameters%selected,'','')
    end subroutine

    subroutine copy_parameter(data)
        class(*),intent(inout),optional :: data
        integer :: i
        character(:),allocatable :: base,name
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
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
    end subroutine

    subroutine save_parameter(data)
        class(*),intent(inout),optional :: data
        type(QTableWidgetItem) :: name,expression
        type(QLineEdit) :: field
        character(:),allocatable :: formula
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(v=>s%parameters)
            if(.not.v%creating.or.v%binding)return
            name=v%table%item(size(v%ids),0)
            expression=v%table%item(size(v%ids),1)
            formula=expression%text()
            ! Return is delivered before Qt transfers the text to the table.
            call table_editor(v%table,size(v%ids),1,field)
            if(.not.field%isNull())then
                if(field%isVisible())formula=field%text()
            end if
            call commit_parameter(s,'create',0,name%text(),formula)
        end associate
    end subroutine

    subroutine edit_cell(row,column,data)
        integer,intent(in) :: row,column
        class(*),intent(inout),optional :: data
        type(QTableWidgetItem) :: cell
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(v=>s%parameters)
            if(v%binding.or.row<0.or.column<0.or.column>1)return
            if(row>=size(v%ids))return
            cell=v%table%item(row,column)
            call commit_parameter(s,merge('rename','set   ',column==0),v%ids(row+1),cell%text(),cell%text(),.true.)
        end associate
    end subroutine

    subroutine commit_parameter(s,action,selected,name,formula,cell)
        use fordebug, only: debug
        use forcad_studio_diagnostics, only: show_studio_diagnostic
        type(studio_t),intent(inout),target :: s
        type(debug) :: issue
        character(*),intent(in) :: action,name,formula
        integer,intent(in),value :: selected
        logical,optional,intent(in) :: cell
        character(:),allocatable :: error
        logical :: changed
        integer :: id
        associate(v=>s%parameters)
            if(v%binding)return
            id=selected
            call apply_parameter_edit(s,action,id,name,formula,quantities(v%quantity%currentIndex()+1),v%unit,changed,error,diagnostic=issue)
            if(len(error)>0)then
                if(present(cell))call populate_table(s)
                call show_studio_diagnostic(s,issue,5500,'parameter',error)
                return
            end if
            if(.not.changed)then
                call populate_table(s)
                return
            end if
        end associate
    end subroutine

    ! Repaint only the status row. Processing arbitrary input here could expose
    ! a partially validated parameter edit or enter Undo during publication.
    subroutine report_parameters(self,completed,total)
        class(parameter_progress),intent(inout) :: self
        integer,intent(in) :: completed,total
        integer(int64) :: now,rate

        if(self%job==0)return
        call system_clock(now,rate)
        if(now-self%last<rate*progress_interval_ms/1000)return
        self%last=now
        if(total>0)then
            call self%status%updateProgress(self%job,int(100.0_dp*completed/total))
        else
            call self%status%updateProgress(self%job)
        end if
        call self%status%refreshProgress()
        if(self%status%activeProgress()==progress_regenerate)call self%status%widget%repaint()
    end subroutine

    ! The Assistant and native table use the same transaction and refresh path.
    module procedure apply_parameter_edit
        use fordebug, only: debug_error
        type(parameter_progress) :: progress

        progress%status=>s%status
        call s%status%beginProgress(progress_regenerate,'Regenerating',progress%job)
        call manage_parameter(s%document,action,id,name,expression,quantity,unit,changed,error,outputs,diagnostic,progress)
        call s%status%endProgress(progress%job)
        if(len(error)==0)then
            call clear_studio_diagnostic(s,'parameter')
        else if(present(diagnostic))then
            if(diagnostic%ok)call diagnostic%set(code=2046,category='workspace',location='apply_parameter_edit', &
                message='The parameter edit could not be applied.',suggestion='Refresh the parameter list and check the project units.', &
                severity=debug_error)
        end if
        if(.not.changed)return
        if(s%parameters%active)then
            s%parameters%selected=id
            if(action=='create'.or.action=='duplicate')call reset_filter(s)
        end if
        if(action=='set')s%live_scene%valid=.false.
        if(action=='rename')call rebuild_project_tree(s)
        call refresh_inspector(s)
        call sync_controls(s)
        if(action=='set')then
            call refresh_knot_table(s)
            call repaint_all(s)
        end if
    end procedure

    ! Follow the reverse graph once on demand, even if several paths converge.
    subroutine highlight_users(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(selection_target_t),allocatable :: targets(:)
        integer,allocatable :: queue(:),users(:)
        logical,allocatable :: seen(:)
        integer :: i,j,id,n,last,total

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(c=>s%document%patches,d=>s%document%patches%design)
            if(s%parameters%selected<1)return
            n=d%model%feature_count()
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
    end subroutine
end submodule forcad_studio_ui_parameters
