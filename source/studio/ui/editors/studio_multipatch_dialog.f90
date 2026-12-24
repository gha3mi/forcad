! Edit assembly membership and native interface declarations in Qt.
module studio_multipatch_dialog
    use forcad_utils, only: boundary_axes
    use studio_presentation_text, only: integer_text, number_text
    use studio_signals, only: connect_notification
    use studio_status_hints, only: set_status_hint, publish_window_status
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QAbstractItemView_NoEditTriggers, QAbstractItemView_SelectRows, &
        QAbstractItemView_SingleSelection, QCheckBox, QColor, QComboBox, QDialog, QDialog_Accepted, &
        QDialogButtonBox, QDialogButtonBox_AcceptRole, QDialogButtonBox_Cancel, QFrame, QGridLayout, &
        QHeaderView, QHeaderView_ResizeToContents, QHeaderView_Stretch, &
        QHBoxLayout, QLabel, QLineEdit, QPushButton, QScrollArea, QSizePolicy_Fixed, QSizePolicy_Ignored, &
        QSpinBox, QStackedWidget, QTabBar, QtfEventFilter, QResizeEvent, Qt_ItemIsEnabled, Qt_ItemIsSelectable, Qt_PlainText, Qt_ScrollBarAlwaysOff, &
        QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget
    use studio_icons, only: line_icon,icon_interface_check
    use studio_commands, only: new_multipatch_command, edit_multipatch_command, interface_guides_command
    use studio_multipatch, only: multipatch_draft, multipatch_join, multipatch_result, inspect_multipatch
    use studio_single_patch, only: single_patch_count, single_patch_name, studio_patch_catalog
    use studio_theme, only: studio_divider, studio_secondary_text, studio_style_primary, dialog_layout,size_dialog
    implicit none(type, external)
    private
    public :: edit_studio_multipatch,continuity_text,side_text,member_text,read_jet,jet_text
    public :: continuity_choices,show_orientation,read_orientation,orientation_text

    character(7), parameter :: ranks(3)=[character(7)::'Curve','Surface','Volume']
    integer,parameter :: compact_width=760
    character(9), parameter :: interface_types(3)=[character(9)::'endpoints','edges','faces']
    character(*), parameter :: dialog_style=&
        'QLabel#assemblyHeading { font-size:15px; font-weight:650; color:#edf5fb; }'// &
        'QLabel#assemblyHint { color:'//studio_secondary_text//'; }'// &
        'QFrame#assemblyCard { background:#151f29; border:1px solid '//studio_divider//'; }'// &
        'QFrame#assemblyCard QScrollArea, QFrame#assemblyCard QWidget#assemblyMemberList { background:transparent; }'// &
        'QFrame#assemblyCard QTableView { background:#131d26; alternate-background-color:#182630; }'// &
        'QFrame#assemblyCard QHeaderView::section { padding:7px 8px; }'// &
        'QFrame#assemblyCard QTableView::item { padding-left:6px; }'// &
        'QFrame#assemblyCard QCheckBox { padding:3px 6px; }'// &
        'QFrame#assemblyCard QCheckBox:hover { background:#213746; }'

    type :: membership_page
        type(QCheckBox), allocatable :: checks(:)
        type(QScrollArea) :: scroller
        type(QLabel) :: empty_label
    end type membership_page

    type :: multipatch_editor
        type(studio_patch_catalog), pointer :: catalog=>null()
        type(QDialog) :: dialog
        type(QLineEdit) :: name, filter
        type(QComboBox) :: kind_box
        type(QStackedWidget) :: member_stack
        type(QTableWidget) :: table
        type(QLabel) :: count_label, interface_detail, member_title, interface_title
        type(QFrame) :: member_card, interface_card
        type(QTabBar) :: pages_bar
        type(QPushButton) :: add_button, edit_button, remove_button, check_button, save_button
        type(membership_page) :: pages(3)
        type(multipatch_draft) :: drafts(3)
        type(multipatch_result) :: report
        character(96), allocatable :: reserved_names(:)
        integer :: kind=2, first_variant=1
        logical :: checked=.false.,compact=.false.
    end type multipatch_editor

    ! Lazy member pages register callbacks that outlive the rank-change event.
    type :: member_page_context
        type(multipatch_editor), pointer :: editor=>null()
    end type

    type :: interface_editor
        type(studio_patch_catalog), pointer :: catalog=>null()
        type(QDialog) :: dialog
        type(QComboBox) :: patches(2), sides(2), continuity
        type(QSpinBox) :: order
        type(QLabel) :: jet_label
        type(QPushButton) :: preview
        type(QLineEdit) :: jet
        type(QCheckBox) :: reverse, swap, flip(2)
        type(multipatch_join) :: result
        integer, allocatable :: members(:)
        integer :: kind=2
    end type interface_editor

contains

    logical function edit_studio_multipatch(parent,initial_rank,initial_member,draft,reserved_names,first_variant,catalog,initial_members) &
        result(accepted)
        class(QWidget), intent(in) :: parent
        integer, intent(in) :: initial_rank,initial_member
        type(multipatch_draft), intent(inout) :: draft
        character(*), intent(in), optional :: reserved_names(:)
        integer,intent(in),optional::first_variant,initial_members(:)
        type(studio_patch_catalog), pointer, intent(in) :: catalog
        type(multipatch_editor), target :: editor
        type(member_page_context), target :: context
        type(QVBoxLayout) :: layout, member_layout, interface_layout
        type(QHBoxLayout) :: row, details, footer
        type(QLabel) :: label
        type(QtfEventFilter) :: events
        type(QHeaderView) :: header
        type(QDialogButtonBox) :: buttons
        logical :: editing
        integer :: rank
        character(:), allocatable :: title

        accepted=.false.
        editor%catalog=>catalog
        editing=draft%kind>=1.and.draft%kind<=3
        if(present(reserved_names))editor%reserved_names=reserved_names
        if(present(first_variant))editor%first_variant=first_variant
        editor%kind=max(1,min(3,initial_rank))
        if(editing)editor%kind=draft%kind
        do rank=1,3
            editor%drafts(rank)%kind=rank
            editor%drafts(rank)%name=trim(ranks(rank))//' assembly'
            allocate(editor%drafts(rank)%members(0), editor%drafts(rank)%joins(0))
        end do
        if(editing)then
            editor%drafts(editor%kind)=draft
            if(.not.allocated(editor%drafts(editor%kind)%name))editor%drafts(editor%kind)%name='Assembly'
            if(.not.allocated(editor%drafts(editor%kind)%members))allocate(editor%drafts(editor%kind)%members(0))
            if(.not.allocated(editor%drafts(editor%kind)%joins))allocate(editor%drafts(editor%kind)%joins(0))
        else if(present(initial_members))then
            editor%drafts(editor%kind)%members=pack(initial_members,initial_members>=editor%first_variant.and. &
                initial_members<=single_patch_count(editor%kind,catalog=editor%catalog))
        else if(initial_rank==editor%kind.and.initial_member>=editor%first_variant.and. &
                initial_member<=single_patch_count(editor%kind,catalog=editor%catalog))then
            editor%drafts(editor%kind)%members=[initial_member]
        end if

        title='New multipatch'
        if(editing)title='Edit multipatch'
        editor%dialog=QDialog(parent)
        call editor%dialog%setObjectName('studioMultipatchDialog')
        call editor%dialog%setWindowTitle(title)
        call editor%dialog%setMinimumSize(470,380)
        call editor%dialog%setStyleSheet(dialog_style)
        layout=QVBoxLayout(editor%dialog)
        call dialog_layout(layout)
        label=QLabel(title,editor%dialog)
        call label%setObjectName('studioDialogTitle')
        call layout%addWidget(label)
        call set_status_hint(editor%dialog,'Choose members, then connect their shared boundaries.')

        row=QHBoxLayout()
        call row%setSpacing(8)
        label=QLabel('Name',editor%dialog)
        call row%addWidget(label)
        editor%name=QLineEdit(editor%drafts(editor%kind)%name,editor%dialog)
        call name_control(editor%name,'studioMultipatchName','Multipatch name')
        call editor%name%setMaxLength(96)
        call editor%name%setPlaceholderText('Enter a name for the assembly')
        call row%addWidget(editor%name,1)
        label=QLabel('Patch type',editor%dialog)
        call row%addWidget(label)
        editor%kind_box=QComboBox(editor%dialog)
        call name_control(editor%kind_box,'studioMultipatchKind','Patch type')
        call editor%kind_box%setMinimumWidth(128)
        do rank=1,size(ranks)
            call editor%kind_box%addItem(trim(ranks(rank)))
        end do
        call editor%kind_box%setCurrentIndex(editor%kind-1)
        call editor%kind_box%setEnabled(.not.editing)
        call row%addWidget(editor%kind_box)
        call layout%addLayout(row)

        editor%pages_bar=QTabBar(editor%dialog)
        call editor%pages_bar%setObjectName('studioMultipatchPages')
        call editor%pages_bar%setAccessibleName('Multipatch editor sections')
        call editor%pages_bar%addTab('Members')
        call editor%pages_bar%addTab('Interfaces')
        call editor%pages_bar%setCurrentIndex(merge(1,0,editing.and.size(editor%drafts(editor%kind)%joins)>0))
        call editor%pages_bar%setDrawBase(.false.)
        call layout%addWidget(editor%pages_bar)

        details=QHBoxLayout()
        call details%setSpacing(8)
        associate(member_card=>editor%member_card,interface_card=>editor%interface_card)
        call build_card(editor%dialog,member_card,member_layout)
        row=QHBoxLayout()
        editor%member_title=heading('Members',member_card)
        call row%addWidget(editor%member_title,1)
        editor%count_label=hint('',member_card)
        call editor%count_label%setObjectName('studioMultipatchMemberCount')
        call row%addWidget(editor%count_label)
        call member_layout%addLayout(row)
        editor%filter=QLineEdit(parent=member_card)
        call name_control(editor%filter,'studioMultipatchMemberFilter','Filter members by name')
        call editor%filter%setPlaceholderText('Filter by name')
        call editor%filter%setProperty('clearButtonEnabled',.true.)
        call member_layout%addWidget(editor%filter)
        editor%member_stack=QStackedWidget(member_card)
        call editor%member_stack%setObjectName('studioMultipatchMembers')
        call editor%member_stack%setAccessibleName('Patches in this assembly')
        call show_member_page(editor)
        call member_layout%addWidget(editor%member_stack,1)
        call details%addWidget(member_card,1)

        call build_card(editor%dialog,interface_card,interface_layout)
        row=QHBoxLayout()
        call row%setSpacing(7)
        editor%interface_title=heading('Interfaces',interface_card)
        call row%addWidget(editor%interface_title,1)
        editor%add_button=QPushButton('Add',interface_card)
        call editor%add_button%setIcon(line_icon(30))
        call name_control(editor%add_button,'studioMultipatchAddJoin','Add interface')
        call set_status_hint(editor%add_button,'Define a connection between two members')
        call row%addWidget(editor%add_button)
        editor%edit_button=QPushButton('Edit',interface_card)
        call editor%edit_button%setIcon(line_icon(88))
        call name_control(editor%edit_button,'studioMultipatchEditJoin','Edit selected interface')
        call row%addWidget(editor%edit_button)
        editor%remove_button=QPushButton('Remove',interface_card)
        call editor%remove_button%setIcon(line_icon(36))
        call name_control(editor%remove_button,'studioMultipatchRemoveJoin','Remove selected interface')
        call row%addWidget(editor%remove_button)
        call interface_layout%addLayout(row)
        editor%table=QTableWidget(0,4,interface_card)
        call editor%table%setObjectName('studioMultipatchInterfaces')
        call editor%table%setAccessibleName('Interfaces and their validation status')
        call editor%table%setHorizontalHeaderLabels([character(10)::'Boundary A','Boundary B','Continuity','Status'])
        header=editor%table%horizontalHeader()
        call header%setSectionResizeMode(0,QHeaderView_Stretch)
        call header%setSectionResizeMode(1,QHeaderView_Stretch)
        call header%setSectionResizeMode(2,QHeaderView_ResizeToContents)
        call header%setSectionResizeMode(3,QHeaderView_ResizeToContents)
        call editor%table%setVerticalHeaderVisible(.false.)
        call editor%table%setSelectionMode(QAbstractItemView_SingleSelection)
        call editor%table%setSelectionBehavior(QAbstractItemView_SelectRows)
        call editor%table%setEditTriggers(QAbstractItemView_NoEditTriggers)
        call editor%table%setAlternatingRowColors(.true.)
        call editor%table%setWordWrap(.false.)
        call editor%table%setShowGrid(.false.)
        call interface_layout%addWidget(editor%table,1)
        editor%interface_detail=hint('',interface_card)
        call editor%interface_detail%setObjectName('studioMultipatchInterfaceDetail')
        call editor%interface_detail%setMinimumHeight(40)
        call interface_layout%addWidget(editor%interface_detail)
        call details%addWidget(interface_card,2)
        end associate
        call layout%addLayout(details,1)

        footer=QHBoxLayout()
        editor%check_button=QPushButton('Check interfaces',editor%dialog)
        call editor%check_button%setIcon(line_icon(icon_interface_check))
        call name_control(editor%check_button,'studioMultipatchCheck','Check assembly interfaces')
        call footer%addWidget(editor%check_button)
        call footer%addStretch(1)
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,editor%dialog)
        editor%save_button=buttons%addButton('Create',QDialogButtonBox_AcceptRole)
        if(editing)call editor%save_button%setText('Save')
        call name_control(editor%save_button,'studioMultipatchSave','Save multipatch')
        call studio_style_primary(editor%save_button,merge(edit_multipatch_command,new_multipatch_command,editing))
        call editor%save_button%setDefault(.true.)
        call footer%addWidget(buttons)
        call layout%addLayout(footer)

        call editor%name%textChanged%connect(name_changed,editor)
        call editor%filter%textChanged%connect(filter_members,editor)
        context%editor=>editor
        call editor%kind_box%currentIndexChanged%connect(change_kind,context)
        call connect_notification(editor%pages_bar%currentChanged,change_page,editor)
        call connect_notification(editor%table%cellDoubleClicked,edit_join,editor)
        call connect_notification(editor%table%currentCellChanged,change_join_row,editor)
        call editor%add_button%clicked%connect(add_join,editor)
        call editor%edit_button%clicked%connect(edit_join,editor)
        call editor%remove_button%clicked%connect(remove_join,editor)
        call editor%check_button%clicked%connect(check_draft,editor)
        call buttons%accepted%connect(save_draft,editor)
        call buttons%rejected%connect(cancel_draft,editor)
        call size_dialog(editor%dialog,parent,852,520)
        editor%compact=editor%dialog%width()<compact_width
        call change_page(editor)
        events=QtfEventFilter(editor%dialog)
        call events%resizeEvent%connect(resize_editor,editor)
        call filter_members('',editor)
        if(editing)then
            call check_draft(editor)
        else
            call refresh_editor(editor)
            call editor%name%setFocus()
        end if

        if(editor%dialog%exec()==QDialog_Accepted)then
            accepted=.true.
            draft=editor%drafts(editor%kind)
        end if
        call editor%dialog%delete()
    end function edit_studio_multipatch

    subroutine resize_editor(event,data)
        type(QResizeEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            if(editor%compact.eqv.(event%width()<compact_width))return
            editor%compact=event%width()<compact_width
            call change_page(editor)
        end select
    end subroutine

    subroutine change_page(data)
        class(*),optional,intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            call editor%pages_bar%setVisible(editor%compact)
            call editor%member_title%setVisible(.not.editor%compact)
            call editor%interface_title%setVisible(.not.editor%compact)
            call editor%count_label%setVisible(.not.editor%compact)
            call editor%member_card%setVisible(.not.editor%compact.or.editor%pages_bar%currentIndex()==0)
            call editor%interface_card%setVisible(.not.editor%compact.or.editor%pages_bar%currentIndex()==1)
        end select
    end subroutine

    subroutine build_card(parent,card,layout)
        class(QWidget), intent(in) :: parent
        type(QFrame), intent(out) :: card
        type(QVBoxLayout), intent(out) :: layout
        card=QFrame(parent)
        call card%setObjectName('assemblyCard')
        layout=QVBoxLayout(card)
        call layout%setContentsMargins(9,8,9,8)
        call layout%setSpacing(7)
    end subroutine build_card

    function heading(text,parent) result(label)
        character(*), intent(in) :: text
        class(QWidget), intent(in) :: parent
        type(QLabel) :: label
        label=QLabel(text,parent)
        call label%setObjectName('assemblyHeading')
    end function heading

    function hint(text,parent) result(label)
        character(*), intent(in) :: text
        class(QWidget), intent(in) :: parent
        type(QLabel) :: label
        label=QLabel(text,parent)
        call label%setObjectName('assemblyHint')
        call label%setTextFormat(Qt_PlainText)
        call label%setWordWrap(.true.)
    end function hint

    subroutine name_control(widget,id,label)
        class(QWidget), intent(in) :: widget
        character(*), intent(in) :: id,label
        call widget%setObjectName(id)
        call widget%setAccessibleName(label)
        call widget%setMinimumHeight(30)
    end subroutine name_control

    subroutine show_member_page(editor)
        type(multipatch_editor), intent(inout), target :: editor
        type(QScrollArea) :: scroller
        type(QWidget) :: body
        type(QVBoxLayout) :: layout
        character(:), allocatable :: patch_name
        integer :: i,kind,n,id
        logical,allocatable :: selected(:)

        kind=editor%kind
        if(allocated(editor%pages(kind)%checks))then
            call editor%member_stack%setCurrentWidget(editor%pages(kind)%scroller)
            return
        end if
        ! Build only the requested rank, especially when editing an existing assembly.
        scroller=QScrollArea(editor%member_stack)
        editor%pages(kind)%scroller=scroller
        call scroller%setProperty('frameShape',0)
        call scroller%setWidgetResizable(.true.)
        call scroller%setHorizontalScrollBarPolicy(Qt_ScrollBarAlwaysOff)
        body=QWidget(scroller)
        call body%setObjectName('assemblyMemberList')
        layout=QVBoxLayout(body)
        call layout%setContentsMargins(1,0,2,0)
        call layout%setSpacing(4)
        n=single_patch_count(kind,catalog=editor%catalog)
        allocate(editor%pages(kind)%checks(n),selected(n))
        selected=.false.
        do i=1,size(editor%drafts(kind)%members)
            id=editor%drafts(kind)%members(i)
            if(id>=1.and.id<=n)selected(id)=.true.
        end do
        do i=1,n
            patch_name=single_patch_name(kind,i,catalog=editor%catalog)
            if(i<editor%first_variant)patch_name=''
            associate(check=>editor%pages(kind)%checks(i))
                check=QCheckBox(member_label(i,patch_name),body)
                call name_control(check,'studioMultipatchMember'//integer_text(kind)//'_'//integer_text(i),patch_name)
                call check%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
                call set_status_hint(check,patch_name)
                call check%setChecked(selected(i))
                call connect_notification(check%toggled,member_changed,editor)
                if(len(patch_name)>0)then
                    call layout%addWidget(check)
                else
                    ! Preserve the native variant number in the checkbox array.
                    call check%hide()
                end if
            end associate
        end do
        editor%pages(kind)%empty_label=hint('',body)
        call layout%addWidget(editor%pages(kind)%empty_label)
        call layout%addStretch(1)
        call scroller%setWidget(body)
        call editor%member_stack%addWidget(scroller)
        call editor%member_stack%setCurrentWidget(scroller)
    end subroutine show_member_page

    subroutine filter_members(query,data)
        character(*), intent(in) :: query
        class(*), optional, intent(inout) :: data
        character(:), allocatable :: name,pattern
        integer :: i,shown
        logical :: matches
        select type(editor=>data)
        type is(multipatch_editor)
            pattern=fold_name(trim(adjustl(query)))
            shown=0
            associate(page=>editor%pages(editor%kind))
                do i=1,size(page%checks)
                    name=single_patch_name(editor%kind,i,catalog=editor%catalog)
                    matches=i>=editor%first_variant.and.len(name)>0.and.index(fold_name(member_label(i,name)),pattern)>0
                    call page%checks(i)%setVisible(matches)
                    if(matches)shown=shown+1
                end do
                call page%empty_label%setText('No patches of this type in the project.')
                if(len(pattern)>0)call page%empty_label%setText('No patches match this search.')
                call page%empty_label%setVisible(shown==0)
            end associate
        end select
    end subroutine filter_members

    pure function fold_name(name) result(folded)
        character(*), intent(in) :: name
        character(len(name)) :: folded
        integer :: i,code
        folded=name
        do i=1,len(name)
            code=iachar(name(i:i))
            if(code>=iachar('A').and.code<=iachar('Z'))folded(i:i)=achar(code+iachar('a')-iachar('A'))
        end do
    end function fold_name

    subroutine member_changed(data)
        class(*), optional, intent(inout) :: data
        integer :: i
        logical, allocatable :: members(:)
        select type(editor=>data)
        type is(multipatch_editor)
            members=[(editor%pages(editor%kind)%checks(i)%isChecked(),i=1,size(editor%pages(editor%kind)%checks))]
            editor%drafts(editor%kind)%members=pack([(i,i=1,size(members))],members)
            call dirty(editor)
        end select
    end subroutine member_changed

    subroutine name_changed(name,data)
        character(*), intent(in) :: name
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            editor%drafts(editor%kind)%name=trim(adjustl(name))
            call update_buttons(editor)
        end select
    end subroutine name_changed

    subroutine change_kind(index,data)
        integer, intent(in) :: index
        class(*), optional, intent(inout) :: data
        type(multipatch_editor), pointer :: editor
        select type(data)
        type is(member_page_context)
            editor=>data%editor
            if(index<0.or.index>=size(ranks))return
            editor%kind=index+1
            call show_member_page(editor)
            call editor%name%setText(editor%drafts(editor%kind)%name)
            call filter_members(editor%filter%text(),editor)
            call dirty(editor)
        end select
    end subroutine change_kind

    subroutine change_join_row(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            call update_buttons(editor)
            call show_interface_detail(editor)
        end select
    end subroutine change_join_row

    subroutine add_join(data)
        class(*), optional, intent(inout) :: data
        type(multipatch_join) :: draft
        select type(editor=>data)
        type is(multipatch_editor)
            associate(assembly=>editor%drafts(editor%kind))
                if(size(assembly%members)<2)return
                draft%patch_a=assembly%members(1)
                draft%patch_b=assembly%members(2)
                draft%side_a=2
                draft%side_b=1
                if(.not.edit_interface(editor%dialog,editor%kind,assembly%members,draft,.false.,editor%catalog))return
                assembly%joins=[assembly%joins,draft]
                call dirty(editor)
                call editor%table%setCurrentCell(size(assembly%joins)-1,0)
            end associate
        end select
    end subroutine add_join

    subroutine edit_join(data)
        class(*), optional, intent(inout) :: data
        type(multipatch_join) :: draft
        integer :: row
        select type(editor=>data)
        type is(multipatch_editor)
            row=editor%table%currentRow()+1
            associate(assembly=>editor%drafts(editor%kind))
                if(row<1.or.row>size(assembly%joins).or.size(assembly%members)<2)return
                draft=assembly%joins(row)
                if(.not.edit_interface(editor%dialog,editor%kind,assembly%members,draft,.true.,editor%catalog))return
                assembly%joins(row)=draft
                call dirty(editor)
                call editor%table%setCurrentCell(row-1,0)
            end associate
        end select
    end subroutine edit_join

    subroutine remove_join(data)
        class(*), optional, intent(inout) :: data
        integer :: row
        select type(editor=>data)
        type is(multipatch_editor)
            row=editor%table%currentRow()+1
            associate(assembly=>editor%drafts(editor%kind))
                if(row<1.or.row>size(assembly%joins))return
                assembly%joins=[assembly%joins(:row-1),assembly%joins(row+1:)]
                call dirty(editor)
                if(size(assembly%joins)>0)call editor%table%setCurrentCell(min(row,size(assembly%joins))-1,0)
            end associate
        end select
    end subroutine remove_join

    subroutine dirty(editor)
        type(multipatch_editor), intent(inout) :: editor
        editor%checked=.false.
        call refresh_editor(editor)
    end subroutine dirty

    subroutine refresh_editor(editor)
        type(multipatch_editor), intent(inout) :: editor
        integer :: row,current
        character(:), allocatable :: feedback,label,detail

        current=editor%table%currentRow()
        associate(assembly=>editor%drafts(editor%kind))
            call editor%count_label%setText(integer_text(size(assembly%members))//' selected')
            call editor%pages_bar%setTabText(0,'Members · '//integer_text(size(assembly%members)))
            call editor%pages_bar%setTabText(1,'Interfaces · '//integer_text(size(assembly%joins)))
            call editor%table%setRowCount(size(assembly%joins))
            do row=1,size(assembly%joins)
                associate(join=>assembly%joins(row))
                    call table_cell(editor%table,row,1,member_label(join%patch_a,side_text(join%side_a)), &
                        boundary_text(editor%kind,join%patch_a,join%side_a,editor%catalog))
                    call table_cell(editor%table,row,2,member_label(join%patch_b,side_text(join%side_b)), &
                        boundary_text(editor%kind,join%patch_b,join%side_b,editor%catalog))
                    call table_cell(editor%table,row,3,continuity_text(join),orientation_text(editor%kind,join))
                    call interface_status(editor,row,label,detail)
                    call table_cell(editor%table,row,4,label,detail)
                end associate
            end do
            if(size(assembly%joins)>0)call editor%table%setCurrentCell(max(0,min(current,size(assembly%joins)-1)),0)
            feedback='Run Check interfaces to validate the current draft.'
            if(size(assembly%members)<2)then
                feedback='Select at least two patches to form an assembly.'
            else if(size(assembly%joins)==0)then
                feedback='You can save the assembly now or add an interface between its patches.'
            end if
        end associate
        call update_buttons(editor)
        call show_interface_detail(editor)
        if(editor%checked)then
            if(allocated(editor%report%message))feedback=editor%report%message
            call publish_window_status(editor%dialog,feedback,warning=.not.editor%report%valid)
        else
            call publish_window_status(editor%dialog,'',blocking=.true.)
            call set_status_hint(editor%dialog,feedback)
        end if
    end subroutine refresh_editor

    subroutine interface_status(editor,row,label,detail)
        type(multipatch_editor), intent(in) :: editor
        integer, intent(in) :: row
        character(:), allocatable, intent(out) :: label,detail
        associate(assembly=>editor%drafts(editor%kind))
            associate(join=>assembly%joins(row))
                if(.not.any(assembly%members==join%patch_a).or..not.any(assembly%members==join%patch_b))then
                    label='Missing'
                    detail='Select both members or remove this interface.'
                    return
                end if
            end associate
        end associate
        label='Pending'
        detail='Use Check interfaces to validate this connection.'
        if(.not.editor%checked.or..not.allocated(editor%report%joins))return
        if(row>size(editor%report%joins))return
        associate(report=>editor%report%joins(row))
            if(.not.report%recorded)then
                label='Rejected'
            else if(report%valid)then
                label='Passed'
            else
                label='Failed'
            end if
            if(allocated(report%message))detail=report%message
            if(allocated(report%diagnostic))detail=detail//' '//trim(report%diagnostic%get_suggestion())
        end associate
    end subroutine interface_status

    subroutine show_interface_detail(editor)
        type(multipatch_editor), intent(inout) :: editor
        integer :: row,n
        character(:), allocatable :: label,detail
        row=editor%table%currentRow()+1
        n=size(editor%drafts(editor%kind)%joins)
        detail='Select an interface to see its orientation and check result.'
        if(n==0)detail='An interface pairs two '//trim(interface_types(editor%kind))//'.'
        if(row>0.and.row<=n)then
            call interface_status(editor,row,label,detail)
            associate(join=>editor%drafts(editor%kind)%joins(row))
                detail=boundary_text(editor%kind,join%patch_a,join%side_a,editor%catalog)//' ↔ '// &
                    boundary_text(editor%kind,join%patch_b,join%side_b,editor%catalog)//new_line('a')// &
                    orientation_text(editor%kind,join)//new_line('a')//detail
            end associate
        end if
        call editor%interface_detail%setText(detail)
    end subroutine show_interface_detail

    subroutine update_buttons(editor)
        type(multipatch_editor), intent(inout) :: editor
        logical :: can_join,selected
        associate(assembly=>editor%drafts(editor%kind))
            selected=editor%table%currentRow()>=0.and.editor%table%currentRow()<size(assembly%joins)
            can_join=size(assembly%members)>=2
            call editor%add_button%setEnabled(can_join)
            call editor%edit_button%setEnabled(can_join.and.selected)
            call editor%remove_button%setEnabled(selected)
            call editor%check_button%setEnabled(can_join.and.len_trim(assembly%name)>0)
            call editor%save_button%setEnabled(can_join.and.len_trim(assembly%name)>0)
        end associate
    end subroutine update_buttons

    subroutine check_draft(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            call inspect_multipatch(editor%drafts(editor%kind),editor%report,catalog=editor%catalog)
            editor%checked=.true.
            call refresh_editor(editor)
        end select
    end subroutine check_draft

    subroutine save_draft(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            if(allocated(editor%reserved_names))then
                if(any(editor%reserved_names==editor%drafts(editor%kind)%name))then
                    call publish_window_status(editor%dialog,'A multipatch already uses this name. Enter a different name.', &
                        warning=.true.,blocking=.true.)
                    call editor%name%setFocus()
                    return
                end if
            end if
            call check_draft(editor)
            if(editor%report%valid)then
                call editor%dialog%accept()
            else if(allocated(editor%report%message))then
                call publish_window_status(editor%dialog,editor%report%message,warning=.true.,blocking=.true.)
            end if
        end select
    end subroutine save_draft

    subroutine cancel_draft(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(multipatch_editor)
            call editor%dialog%reject()
        end select
    end subroutine cancel_draft

    subroutine table_cell(table,row,column,text,tooltip)
        type(QTableWidget), intent(in) :: table
        integer, intent(in) :: row,column
        character(*), intent(in) :: text
        character(*), optional, intent(in) :: tooltip
        type(QTableWidgetItem) :: cell
        cell=QTableWidgetItem(text)
        call cell%setFlags(ior(Qt_ItemIsEnabled,Qt_ItemIsSelectable))
        call set_status_hint(cell,text)
        if(present(tooltip))call set_status_hint(cell,tooltip)
        if(column==4)then
            select case(text)
            case('Passed')
                call cell%setForeground(QColor(146,223,194))
            case('Failed','Rejected','Missing')
                call cell%setForeground(QColor(255,173,162))
            case default
                continue
            end select
        end if
        call table%setItem(row-1,column-1,cell)
    end subroutine table_cell

    function side_text(side) result(label)
        integer, intent(in) :: side
        character(:), allocatable :: label
        character(3), parameter :: axes='UVW'
        integer :: axis
        label='—'
        if(side<1.or.side>6)return
        axis=(side+1)/2
        if(mod(side,2)==1)then
            label=axes(axis:axis)//' min'
        else
            label=axes(axis:axis)//' max'
        end if
    end function side_text

    function member_text(kind,patch,catalog) result(label)
        integer, intent(in) :: kind,patch
        type(studio_patch_catalog), intent(in) :: catalog
        character(:), allocatable :: label
        label=single_patch_name(kind,patch,catalog=catalog)
        if(len(label)==0)label='Unavailable patch'
    end function member_text

    function member_label(id,text) result(label)
        integer,intent(in) :: id
        character(*),intent(in) :: text
        character(:),allocatable :: label
        label='#'//integer_text(id)//' · '//text
    end function member_label

    function boundary_text(kind,patch,side,catalog) result(label)
        integer, intent(in) :: kind,patch,side
        type(studio_patch_catalog), intent(in) :: catalog
        character(:), allocatable :: label
        label=side_text(side)//' · '//member_text(kind,patch,catalog)
    end function boundary_text

    function orientation_text(kind,join) result(label)
        integer,intent(in) :: kind
        type(multipatch_join), intent(in) :: join
        character(:), allocatable :: label
        integer :: i
        label=''
        if(kind==2.and.join%reverse)label='Reversed'
        if(kind==3)then
            do i=1,2
                if(join%flip(i).eqv.join%reverse)cycle
                if(len(label)>0)label=label//' · '
                label=label//'Flip '//face_axis(join%side_b,i)
            end do
            if(join%swap)then
                if(len(label)>0)label=label//' · '
                label=label//'Swap axes'
            end if
        end if
        if(len(label)==0)label='Aligned'
    end function orientation_text

    function continuity_text(join) result(label)
        type(multipatch_join), intent(in) :: join
        character(:), allocatable :: label
        label='Free'
        if(join%continuity>=0)label=merge('G','C',join%geometric)//integer_text(join%continuity)
    end function continuity_text

    function face_axis(side,i) result(axis)
        integer,intent(in) :: side,i
        integer :: axes(3)
        character(*),parameter :: uvw='UVW'
        character(:),allocatable :: axis
        axes=boundary_axes(side)
        axis=integer_text(i)
        if(axes(i)>0)axis=uvw(axes(i):axes(i))
    end function

    subroutine continuity_choices(mode)
        type(QComboBox),intent(in) :: mode
        call mode%addItem('Free')
        call mode%addItem('C · Parametric')
        call mode%addItem('G · Geometric')
        call set_status_hint(mode,'Free leaves the join unconstrained · C parametric · G geometric')
    end subroutine

    subroutine label_flips(flip,side)
        type(QCheckBox),intent(in) :: flip(2)
        integer,intent(in) :: side
        integer :: i
        character(:),allocatable :: axis
        do i=1,2
            axis=face_axis(side,i)
            call flip(i)%setText('Flip '//axis)
            call flip(i)%setAccessibleName('Flip '//axis//' on the second face')
            call set_status_hint(flip(i),'Reverse '//axis//' on the second face before swapping axes')
        end do
    end subroutine

    subroutine show_orientation(kind,join,reverse,swap,flip)
        integer,intent(in) :: kind
        type(multipatch_join),intent(in) :: join
        type(QCheckBox),intent(in) :: reverse,swap,flip(2)
        integer :: i
        if(kind==2)call reverse%setChecked(join%reverse)
        if(kind/=3)return
        call swap%setChecked(join%swap)
        call label_flips(flip,join%side_b)
        do i=1,2
            ! Reversal inverts both tangents, even after swapping axes.
            call flip(i)%setChecked(join%flip(i).neqv.join%reverse)
        end do
    end subroutine

    subroutine read_orientation(kind,join,reverse,swap,flip)
        integer,intent(in) :: kind
        type(multipatch_join),intent(inout) :: join
        type(QCheckBox),intent(in) :: reverse,swap,flip(2)
        if(kind==2)join%reverse=reverse%isChecked()
        if(kind/=3)return
        join%swap=swap%isChecked()
        ! Keep the saved representation when reopening an existing join.
        join%flip=[flip(1)%isChecked(),flip(2)%isChecked()].neqv.join%reverse
    end subroutine

    logical function edit_interface(parent,kind,members,draft,editing,catalog) result(accepted)
        class(QWidget), intent(in) :: parent
        integer, intent(in) :: kind,members(:)
        type(multipatch_join), intent(inout) :: draft
        logical, intent(in) :: editing
        type(studio_patch_catalog), pointer, intent(in) :: catalog
        type(interface_editor), target :: editor
        type(QVBoxLayout) :: layout
        type(QGridLayout) :: form
        type(QHBoxLayout) :: orientation,footer
        type(QLabel) :: label
        type(QDialogButtonBox) :: buttons
        type(QPushButton) :: save
        character(:), allocatable :: title
        character(1) :: endpoint
        integer :: a,i,initial(2),sides(2),index

        accepted=.false.
        editor%catalog=>catalog
        editor%members=members
        editor%kind=kind
        editor%result=draft
        initial=[draft%patch_a,draft%patch_b]
        sides=[draft%side_a,draft%side_b]
        title='Add interface'
        if(editing)title='Edit interface'
        editor%dialog=QDialog(parent)
        call editor%dialog%setObjectName('studioInterfaceDialog')
        call editor%dialog%setWindowTitle(title)
        call editor%dialog%setStyleSheet(dialog_style)
        layout=QVBoxLayout(editor%dialog)
        call dialog_layout(layout)
        label=QLabel(title,editor%dialog)
        call label%setObjectName('studioDialogTitle')
        call layout%addWidget(label)
        call set_status_hint(editor%dialog,'Pair the '//trim(interface_types(kind))//' and choose the continuity to check.')

        form=QGridLayout()
        call form%setSpacing(8)
        call form%setColumnStretch(1,1)
        call form%setColumnStretch(2,1)
        do a=1,2
            endpoint=achar(iachar('A')+a-1)
            label=heading('Patch '//endpoint,editor%dialog)
            call form%addWidget(label,0,a)
            editor%patches(a)=QComboBox(editor%dialog)
            call name_control(editor%patches(a),'studioInterfacePatch'//endpoint,'Patch '//endpoint)
            call editor%patches(a)%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            index=-1
            do i=1,size(members)
                call editor%patches(a)%addItem(member_label(members(i),member_text(kind,members(i),editor%catalog)))
                if(initial(a)==members(i))index=i-1
            end do
            call editor%patches(a)%setCurrentIndex(index)
            call form%addWidget(editor%patches(a),1,a)
            editor%sides(a)=QComboBox(editor%dialog)
            call name_control(editor%sides(a),'studioInterfaceSide'//endpoint,'Boundary of patch '//endpoint)
            do i=1,2*kind
                call editor%sides(a)%addItem(side_text(i))
            end do
            call editor%sides(a)%setCurrentIndex(sides(a)-1)
            call form%addWidget(editor%sides(a),2,a)
        end do
        label=QLabel('Member',editor%dialog)
        call form%addWidget(label,1,0)
        label=QLabel('Boundary',editor%dialog)
        call form%addWidget(label,2,0)
        label=QLabel('Continuity',editor%dialog)
        call form%addWidget(label,3,0)
        editor%continuity=QComboBox(editor%dialog)
        call name_control(editor%continuity,'studioInterfaceContinuity','Continuity type')
        call continuity_choices(editor%continuity)
        index=merge(0,merge(2,1,draft%geometric),draft%continuity<0)
        call editor%continuity%setCurrentIndex(index)
        call form%addWidget(editor%continuity,3,1)
        editor%order=QSpinBox(editor%dialog)
        call name_control(editor%order,'studioInterfaceOrder','Continuity order')
        call editor%order%setPrefix('Order  ')
        call editor%order%setRange(0,huge(1))
        call editor%order%setValue(max(0,draft%continuity))
        call form%addWidget(editor%order,3,2)

        editor%jet_label=QLabel('Derivatives',editor%dialog)
        call form%addWidget(editor%jet_label,4,0)
        editor%jet=QLineEdit(parent=editor%dialog)
        call name_control(editor%jet,'studioInterfaceTransition','Normalized transition derivatives')
        call editor%jet%setPlaceholderText('Enter derivatives separated by spaces')
        call editor%jet%setMaxLength(huge(1))
        if(allocated(draft%reparameterization))call editor%jet%setText(jet_text(draft%reparameterization))
        call form%addWidget(editor%jet,4,1,1,2)
        call layout%addLayout(form)

        if(kind>=2)then
            orientation=QHBoxLayout()
            call orientation%setSpacing(12)
            if(kind==2)then
                editor%reverse=QCheckBox('Reverse tangent',editor%dialog)
                call name_control(editor%reverse,'studioInterfaceReverse','Reverse patch B tangential direction')
                call set_status_hint(editor%reverse,'Reverse the direction of the second edge')
                call orientation%addWidget(editor%reverse)
            else
                editor%swap=QCheckBox('Swap axes',editor%dialog)
                call name_control(editor%swap,'studioInterfaceSwap','Swap patch B tangential axes')
                call set_status_hint(editor%swap,'Exchange the tangential axes of the second face')
                call orientation%addWidget(editor%swap)
                do i=1,2
                    editor%flip(i)=QCheckBox('',editor%dialog)
                    call editor%flip(i)%setObjectName('studioInterfaceFlip'//integer_text(i))
                    call orientation%addWidget(editor%flip(i))
                end do
            end if
            call show_orientation(kind,draft,editor%reverse,editor%swap,editor%flip)
            call orientation%addStretch(1)
            call layout%addLayout(orientation)
        end if

        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,editor%dialog)
        save=buttons%addButton('Add interface',QDialogButtonBox_AcceptRole)
        if(editing)call save%setText('Save interface')
        call name_control(save,'studioInterfaceSave','Confirm interface in draft')
        call studio_style_primary(save,interface_guides_command)
        call save%setMinimumWidth(108)
        call save%setDefault(.true.)
        footer=QHBoxLayout()
        editor%preview=QPushButton('Check interface',editor%dialog)
        call editor%preview%setIcon(line_icon(icon_interface_check))
        call name_control(editor%preview,'studioInterfacePreview','Check this interface')
        call set_status_hint(editor%preview,'Check the selected boundaries with their current orientation and continuity')
        call footer%addWidget(editor%preview)
        call footer%addStretch(1)
        call footer%addWidget(buttons)
        call layout%addLayout(footer)
        call editor%preview%clicked%connect(preview_interface,editor)
        call buttons%accepted%connect(accept_interface,editor)
        call buttons%rejected%connect(cancel_interface,editor)
        call connect_notification(editor%continuity%currentIndexChanged,interface_option_changed,editor)
        call connect_notification(editor%order%valueChanged,interface_option_changed,editor)
        call connect_notification(editor%jet%textChanged,interface_input_changed,editor)
        if(kind==2)call connect_notification(editor%reverse%toggled,interface_input_changed,editor)
        if(kind==3)call connect_notification(editor%swap%toggled,interface_input_changed,editor)
        do a=1,2
            call connect_notification(editor%patches(a)%currentIndexChanged,interface_option_changed,editor)
            call connect_notification(editor%sides(a)%currentIndexChanged,interface_option_changed,editor)
            if(kind==3)call connect_notification(editor%flip(a)%toggled,interface_input_changed,editor)
        end do
        call update_interface(editor)
        call size_dialog(editor%dialog,parent,560)
        call editor%patches(1)%setFocus()

        if(editor%dialog%exec()==QDialog_Accepted)then
            accepted=.true.
            draft=editor%result
        end if
        call editor%dialog%delete()
    end function edit_interface

    subroutine interface_option_changed(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(interface_editor)
            call publish_window_status(editor%dialog,'',blocking=.true.)
            call update_interface(editor)
        end select
    end subroutine interface_option_changed

    subroutine interface_input_changed(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(interface_editor)
            call publish_window_status(editor%dialog,'',blocking=.true.)
        end select
    end subroutine interface_input_changed

    subroutine update_interface(editor)
        type(interface_editor), intent(inout) :: editor
        integer :: mode,order
        logical :: show_jet
        mode=editor%continuity%currentIndex()
        order=editor%order%value()
        show_jet=mode==2.and.order>0
        call editor%order%setVisible(mode/=0)
        if(editor%kind==3)call label_flips(editor%flip,editor%sides(2)%currentIndex()+1)
        call editor%jet_label%setVisible(show_jet)
        call editor%jet%setVisible(show_jet)
        if(show_jet)call set_status_hint(editor%jet,'Enter '//integer_text(order)//' normalized derivatives in order.')
    end subroutine update_interface

    subroutine accept_interface(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(interface_editor)
            if(read_interface(editor))call editor%dialog%accept()
        end select
    end subroutine accept_interface

    subroutine preview_interface(data)
        class(*), optional, intent(inout) :: data
        type(multipatch_draft) :: draft
        type(multipatch_result) :: report
        character(:), allocatable :: message
        select type(editor=>data)
        type is(interface_editor)
            if(.not.read_interface(editor))return
            draft%kind=editor%kind
            draft%members=[editor%result%patch_a,editor%result%patch_b]
            draft%joins=[editor%result]
            call inspect_multipatch(draft,report,catalog=editor%catalog)
            message=report%message
            if(report%patches==2.and.allocated(report%joins))message=report%joins(1)%message
            call publish_window_status(editor%dialog,message,warning=.not.report%valid)
        end select
    end subroutine preview_interface

    logical function read_interface(editor) result(valid)
        type(interface_editor), intent(inout) :: editor
        integer :: a,b,mode,order,side_a,side_b
        real(c_double), allocatable :: derivatives(:)
        valid=.false.
        a=editor%patches(1)%currentIndex()+1
        b=editor%patches(2)%currentIndex()+1
        side_a=editor%sides(1)%currentIndex()+1
        side_b=editor%sides(2)%currentIndex()+1
        if(min(a,b,side_a,side_b)<1)then
            call interface_error(editor,'Choose a member and boundary for each side.')
            if(a<1)then
                call editor%patches(1)%setFocus()
            else if(b<1)then
                call editor%patches(2)%setFocus()
            else if(side_a<1)then
                call editor%sides(1)%setFocus()
            else
                call editor%sides(2)%setFocus()
            end if
            return
        end if
        if(a==b)then
            call interface_error(editor,'Choose two different patches.')
            call editor%patches(2)%setFocus()
            return
        end if
        mode=editor%continuity%currentIndex()
        order=editor%order%value()
        if(mode==2.and.order>0)then
            if(order>len_trim(editor%jet%text()))then
                call interface_error(editor,'Enter '//integer_text(order)//' transition derivatives.')
                call editor%jet%setFocus()
                return
            end if
            allocate(derivatives(order))
            if(.not.read_jet(editor%jet%text(),derivatives))then
                call interface_error(editor,'Enter exactly '//integer_text(order)// &
                    ' finite derivatives separated by spaces, such as 1.0.')
                call editor%jet%setFocus()
                return
            end if
        end if
        associate(join=>editor%result)
            join%patch_a=editor%members(a)
            join%patch_b=editor%members(b)
            join%side_a=side_a
            join%side_b=side_b
            join%continuity=merge(-1,order,mode==0)
            join%geometric=mode==2
            call read_orientation(editor%kind,join,editor%reverse,editor%swap,editor%flip)
            call move_alloc(derivatives,join%reparameterization)
        end associate
        valid=.true.
    end function read_interface

    subroutine cancel_interface(data)
        class(*), optional, intent(inout) :: data
        select type(editor=>data)
        type is(interface_editor)
            call editor%dialog%reject()
        end select
    end subroutine cancel_interface

    subroutine interface_error(editor,text)
        type(interface_editor), intent(in) :: editor
        character(*), intent(in) :: text
        call publish_window_status(editor%dialog,text,warning=.true.,blocking=.true.)
    end subroutine interface_error

    function jet_text(values) result(text)
        real(c_double), intent(in) :: values(:)
        character(:), allocatable :: text
        integer :: i
        text=''
        do i=1,size(values)
            if(i>1)text=text//' '
            text=text//number_text(values(i))
        end do
    end function jet_text

    logical function read_jet(text,values) result(valid)
        character(*), intent(in) :: text
        real(c_double), intent(out) :: values(:)
        character(:), allocatable :: token
        integer :: first,last,i,status
        character(*), parameter :: whitespace=' '//achar(9)

        valid=.false.
        first=1
        do i=1,size(values)
            last=verify(text(first:),whitespace)
            if(last==0)return
            first=first+last-1
            last=scan(text(first:),whitespace)
            if(last==0)last=len(text)-first+2
            last=first+last-2
            token=text(first:last)
            if(verify(token,'0123456789.eEdD+-')/=0)return
            read(token,*,iostat=status,decimal='point')values(i)
            if(status/=0)return
            if(.not.ieee_is_finite(values(i)))return
            first=last+1
        end do
        valid=verify(text(first:),whitespace)==0
    end function read_jet

end module studio_multipatch_dialog
