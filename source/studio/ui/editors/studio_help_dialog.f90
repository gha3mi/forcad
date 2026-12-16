module studio_help_dialog
    use qt, only: QWidget, QDialog, QVBoxLayout, QFormLayout, QLabel, QFontMetrics, QTabWidget, QDialogButtonBox, QDialogButtonBox_Close
    use qt, only: QHBoxLayout, QIcon, QTextBrowser, QFrame_NoFrame
    use studio_icons, only: line_icon
    use studio_presentation_text, only: studio_product_name, studio_version
    implicit none(type, external)
    private
    public :: show_interaction_guide, show_about_dialog

contains

    subroutine show_about_dialog(parent)
        class(QWidget), intent(in) :: parent
        type(QDialog), target :: dialog
        type(QVBoxLayout) :: layout
        type(QHBoxLayout) :: header
        type(QLabel) :: mark, name, version
        type(QIcon) :: icon
        type(QTextBrowser) :: info
        type(QDialogButtonBox) :: buttons
        integer :: result

        dialog=QDialog(parent)
        call dialog%setObjectName('studioAboutDialog')
        call dialog%setWindowTitle('About '//studio_product_name)
        call dialog%resize(474,285)
        layout=QVBoxLayout(dialog)
        call layout%setContentsMargins(18,16,18,14)
        call layout%setSpacing(10)
        header=QHBoxLayout()
        call header%setSpacing(10)
        mark=QLabel('',dialog)
        call mark%setFixedSize(32,32)
        call mark%setScaledContents(.true.)
        icon=line_icon(17,mark)
        call icon%delete()
        call header%addWidget(mark)
        name=QLabel(studio_product_name,dialog)
        call name%setObjectName('studioAboutName')
        call header%addWidget(name)
        call header%addStretch()
        version=QLabel('Version '//studio_version,dialog)
        call version%setObjectName('studioAboutVersion')
        call header%addWidget(version)
        call layout%addLayout(header)

        info=QTextBrowser(dialog)
        call info%setObjectName('studioAboutInfo')
        call info%setAccessibleName('Application details and project links')
        call info%setFrameShape(QFrame_NoFrame)
        call info%setOpenExternalLinks(.true.)
        call info%setHtml('<style>a { color:#8eddec; } td { padding:2px 12px 2px 0; }</style>'// &
            '<p>Model NURBS curves, surfaces and volumes, connect patches, and generate structured meshes.</p>'// &
            '<table cellspacing="0"><tr><td>Author</td><td>Seyed Ali Ghasemi</td></tr>'// &
            '<tr><td>License</td><td>BSD 3-Clause</td></tr>'// &
            '<tr><td>Built with</td><td>ForCAD, Qt 6 and qt-fortran</td></tr></table>'// &
            '<p><a href="https://github.com/gha3mi/forcad">GitHub repository</a> &nbsp;&nbsp; '// &
            '<a href="https://gha3mi.github.io/forcad/">User handbook</a></p>')
        call layout%addWidget(info,1)
        buttons=QDialogButtonBox(QDialogButtonBox_Close,dialog)
        call buttons%rejected%connect(close_dialog,dialog)
        call layout%addWidget(buttons)
        result=dialog%exec()
        call dialog%delete()
    end subroutine show_about_dialog

    subroutine show_interaction_guide(parent)
        class(QWidget), intent(in) :: parent
        type(QDialog), target :: dialog
        type(QVBoxLayout) :: layout
        type(QLabel) :: heading
        type(QTabWidget) :: tabs
        type(QDialogButtonBox) :: buttons
        integer :: result

        dialog=QDialog(parent)
        call dialog%setObjectName('studioInteractionGuide')
        call dialog%setWindowTitle('Interaction guide')
        call dialog%setMinimumWidth(494)
        call dialog%resize(556,372)
        layout=QVBoxLayout(dialog)
        call layout%setContentsMargins(16,14,16,14)
        call layout%setSpacing(8)
        heading=QLabel('Interaction guide',dialog)
        call heading%setObjectName('studioDialogTitle')
        call layout%addWidget(heading)
        tabs=QTabWidget(dialog)
        call tabs%setObjectName('studioInteractionGuideTabs')
        call tabs%setAccessibleName('Interaction guide topics')
        call add_guide_topic(tabs,'Camera', &
            [character(16)::'Orbit','Pan','Zoom','Fit all','Fit selection','Isometric'], &
            [character(90)::'Shift+middle-drag or right-drag in the 3D viewer.','Middle-drag in the 3D viewer.', &
                'Scroll to zoom the viewer under the pointer.','Press F to frame all visible objects.', &
                'Press Shift+F to frame your selection.','Press R to restore the isometric view.'])
        call add_guide_topic(tabs,'Selection', &
            [character(16)::'Click','Box or Lasso','Combine','Delete','Visibility','Recall'], &
            [character(100)::'Click in the viewer or Scene. Double-click an object to inspect it.','Use Model → Box or Lasso, then drag in the viewer.', &
                'Shift adds, Ctrl toggles, and Esc cancels an area selection.', &
                'Press Del with the viewer or Scene focused to delete the selected objects.', &
                'Use the eye to hide an item. Isolate in the Scene header toggles the selection alone.', &
                'Use Ctrl+1, Ctrl+2, or Ctrl+3 to recall the last curve, surface, or volume.'])
        call add_guide_topic(tabs,'Model', &
            [character(16)::'Dimensions','Precision','Transform','Measure','Undo / Redo'], &
            [character(100)::'Drag a dimension label or type in its field. Hold Shift while dragging for finer steps.', &
                'Press Enter to accept a value or Esc to cancel the current edit.', &
                'Drag a handle, or click an axis and enter the exact value.', &
                'Select geometry or two vertices. In Measure, choose Show on model to keep the result visible.', &
                'Ctrl+Z undoes. Ctrl+Shift+Z or Ctrl+Y redoes.'])
        call add_guide_topic(tabs,'Patch', &
            [character(17)::'Points + weights','Parameter Space','Move knot','Insert / remove','Set domain','Interfaces'], &
            [character(104)::'Choose Pick points to edit a position or weight. Click again to leave. Cyan points are shared.', &
                'Scroll to zoom. Middle-drag to pan. Right-drag to orbit a volume.', &
                'In Knots mode, drag a knot or double-click an interior knot to enter its value.', &
                'Double-click an empty position to insert a knot. Press Delete to remove a selected knot.', &
                'Choose an axis in Parameter Space and edit the two range values.', &
                'Use Multipatch → Show interfaces to see joins. Invalid joins stay orange when guides are off.'])
        call add_guide_topic(tabs,'Mesh', &
            [character(16)::'Generate','Sizing','Mixed counts','Finer','Coarser','Remesh','Inspect'], &
            [character(100)::'Select a patch or multipatch. Choose Mesh → Generate mesh.', &
                'Use the + and − handles or switch to Size. The mesh updates automatically.', &
                'Mixed keeps individual counts. Choose a member in All patches to edit it.', &
                'Double the count on each patch in each direction, or halve the target cell size.', &
                'Halve counts, rounding up to a whole cell, or double the target cell size.', &
                'Adjusting a live mesh replaces it after a short pause. Ctrl+Z restores the previous mesh.', &
                'Choose Selection → Mesh cells in the viewport toolbar, then click a cell to inspect it.'])
        call add_guide_topic(tabs,'Workspace', &
            [character(16)::'Find','Fullscreen','Panels','Assistant','Project tabs','Save As','Screenshot'], &
            [character(108)::'Ctrl+K opens Find command. Ctrl+F searches Scene.', &
                'Press F11 to enter or exit fullscreen. Ctrl+Shift+F toggles Canvas Only.', &
                'Press Shift+F11 to toggle Domain plots. Drag a panel divider to resize it.', &
                'Press Ctrl+Shift+A to show or hide the Assistant.', &
                'Ctrl+Tab switches to the next project. Ctrl+Shift+Tab switches to the previous one.', &
                'Ctrl+Shift+S saves the current project under a new name.', &
                'Ctrl+Alt+S or Project → Screenshot saves a workspace image.'])
        call layout%addWidget(tabs,1)
        buttons=QDialogButtonBox(QDialogButtonBox_Close,dialog)
        call buttons%rejected%connect(close_dialog,dialog)
        call layout%addWidget(buttons)
        result=dialog%exec()
        call dialog%delete()
    end subroutine show_interaction_guide

    subroutine add_guide_topic(tabs,title,actions,instructions)
        type(QTabWidget), intent(inout) :: tabs
        character(*), intent(in) :: title,actions(:),instructions(:)
        type(QWidget) :: page
        type(QFormLayout) :: form
        type(QLabel) :: detail
        type(QFontMetrics) :: metrics
        integer :: i,row_height

        page=QWidget(tabs)
        form=QFormLayout(page)
        call form%setContentsMargins(12,10,12,10)
        call form%setSpacing(5)
        metrics=QFontMetrics(page%font())
        row_height=2*metrics%lineSpacing()+2
        call metrics%delete()
        do i=1,size(actions)
            detail=QLabel(trim(instructions(i)),page)
            call detail%setProperty('dialogRole','detail')
            call detail%setWordWrap(.true.)
            call detail%setMinimumHeight(row_height)
            call form%addRow(trim(actions(i)),detail)
        end do
        call tabs%addTab(page,title)
    end subroutine add_guide_topic

    subroutine close_dialog(data)
        class(*), intent(inout), optional :: data
        select type(dialog=>data)
        type is(QDialog)
            call dialog%reject()
        end select
    end subroutine close_dialog

end module studio_help_dialog
