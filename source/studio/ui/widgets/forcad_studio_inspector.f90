module forcad_studio_inspector
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_mesh, only: mesh_quality_page
    use forcad_studio_command_registry, only: command_visual
    use forcad_studio_commands, only: diagnose_with_ai_command,edit_controls_command,edit_dimension_command
    use, intrinsic :: iso_c_binding, only: dp=>c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QComboBox, QDoubleSpinBox, QGridLayout, QHBoxLayout, QIcon, QLabel, QPushButton, QScrollArea, QVBoxLayout, QWidget, &
        QFrame_NoFrame, Qt_AlignHCenter, Qt_AlignLeft, Qt_AlignTop, Qt_PlainText, Qt_ScrollBarAlwaysOff, Qt_StrongFocus
    use forcad_studio_icons, only: line_icon, icon_chevron, icon_chevron_right, icon_refresh,icon_detach,icon_design_parameters,icon_mesh_pick,icon_mesh
    implicit none(type, external)
    private

    public :: studio_inspector_t, build_inspector_widgets, update_inspector_section, inspector_action

    character(len=24), parameter :: section_titles(2)=[character(len=24)::'Probe','Diagnostics']

    type :: studio_inspector_t
        type(QPushButton) :: headers(2), reset_probe, edit_control, repair_diagnostic, derivative_toggle
        type(QWidget) :: sections(2), bodies(2), selected_control_row
        type(QLabel) :: context_icon, context_identity, context_dimensions, field_summary
        type(QComboBox) :: fixed_axis
        type(QLabel) :: probe_v_label, probe_w_label, probe_frame, derivative_label
        type(QLabel) :: selected_control_label, selected_control_detail
        type(QWidget) :: mesh_card
        type(QDoubleSpinBox) :: quality_threshold
        type(QPushButton) :: quality_check,quality_locate
        type(QLabel) :: quality_report,quality_cell
        type(mesh_quality_page) :: quality
        integer :: quality_mesh=0,quality_index=0,inverted=0,near=0
        type(QWidget) :: dimension_card
        type(QPushButton) :: edit_parameters,detach_feature
        integer(int64) :: dimension_stamp=0,design_revision=0
        integer :: context_kind=-1
    end type studio_inspector_t

contains

    function inspector_action(title,glyph,hint) result(button)
        character(*),intent(in) :: title,hint
        integer,intent(in) :: glyph
        type(QPushButton) :: button
        type(QIcon) :: icon
        button=QPushButton(title)
        icon=line_icon(glyph)
        call button%setIcon(icon)
        call icon%delete()
        call button%setIconSize(16,16)
        call set_status_hint(button,hint)
    end function

    subroutine build_context_card(parent,view)
        type(QVBoxLayout),intent(inout)::parent
        type(studio_inspector_t),intent(inout)::view
        type(QWidget)::card
        type(QHBoxLayout)::row
        type(QVBoxLayout)::identity
        card=QWidget(); call card%setObjectName('entityContext')
        row=QHBoxLayout(card); call row%setContentsMargins(8,5,8,5); call row%setSpacing(6)
        view%context_icon=QLabel(''); call view%context_icon%setFixedSize(24,24)
        call view%context_icon%setScaledContents(.true.)
        call view%context_icon%setAccessibleName('Selected geometry icon')
        call row%addWidget(view%context_icon)
        identity=QVBoxLayout(); call identity%setContentsMargins(0,0,0,0); call identity%setSpacing(1)
        view%context_identity=QLabel(''); call view%context_identity%setObjectName('contextIdentity')
        call view%context_identity%setWordWrap(.true.)
        call view%context_identity%setTextFormat(Qt_PlainText)
        call view%context_identity%setAccessibleName('Selected geometry')
        call set_status_hint(view%context_identity,'Select an object in the 3D view or Scene tree')
        call identity%addWidget(view%context_identity)
        view%context_dimensions=QLabel(''); call view%context_dimensions%setObjectName('contextDimensions')
        call view%context_dimensions%setWordWrap(.true.)
        call view%context_dimensions%setTextFormat(Qt_PlainText)
        call view%context_dimensions%setAccessibleName('Selected object details')
        call identity%addWidget(view%context_dimensions)
        view%field_summary=QLabel('')
        call view%field_summary%setWordWrap(.true.)
        call view%field_summary%setTextFormat(Qt_PlainText)
        call view%field_summary%setAccessibleName('Named sets and result fields')
        call view%field_summary%hide()
        call identity%addWidget(view%field_summary)
        call row%addLayout(identity,1)
        call parent%addWidget(card)
    end subroutine build_context_card

    subroutine build_dimension_card(parent,view)
        type(QVBoxLayout),intent(inout) :: parent
        type(studio_inspector_t),intent(inout) :: view
        type(QHBoxLayout) :: row
        view%dimension_card=QWidget()
        row=QHBoxLayout(view%dimension_card)
        call row%setContentsMargins(0,0,0,0)
        call row%setSpacing(4)
        associate(visual=>command_visual(edit_dimension_command,'Edit parameters',icon_design_parameters))
            view%edit_parameters=inspector_action(visual%caption,visual%glyph,'Show this feature and its inputs in Parameters.')
        end associate
        call row%addWidget(view%edit_parameters,1)
        view%detach_feature=inspector_action('Detach',icon_detach,'Keep this shape and stop following its inputs. Undo restores the links.')
        call view%detach_feature%setAccessibleName('Detach feature')
        call row%addWidget(view%detach_feature)
        call view%dimension_card%setVisible(.false.)
        call parent%addWidget(view%dimension_card)
    end subroutine

    subroutine build_mesh_card(parent,view)
        type(QVBoxLayout),intent(inout) :: parent
        type(studio_inspector_t),intent(inout) :: view
        type(QVBoxLayout) :: content
        type(QHBoxLayout) :: row
        type(QLabel) :: title

        view%mesh_card=QWidget()
        content=QVBoxLayout(view%mesh_card)
        call content%setContentsMargins(6,4,6,4)
        call content%setSpacing(4)
        row=QHBoxLayout()
        title=QLabel('Quality threshold')
        call row%addWidget(title)
        view%quality_threshold=QDoubleSpinBox()
        call view%quality_threshold%setObjectName('studioMeshQualityThreshold')
        call view%quality_threshold%setAccessibleName('Mesh quality threshold')
        call view%quality_threshold%setRange(0.0_dp,1.0_dp)
        call view%quality_threshold%setDecimals(5)
        call view%quality_threshold%setSingleStep(0.01_dp)
        call view%quality_threshold%setValue(0.02_dp)
        call set_status_hint(view%quality_threshold,'Flag scaled Jacobian or edge ratio at or below this value. Negative Jacobians are inverted.')
        call row%addWidget(view%quality_threshold)
        call content%addLayout(row)
        row=QHBoxLayout()
        view%quality_check=inspector_action('Check',icon_mesh,'Scan a page of cells. Continue with Next or stop at any page.')
        call view%quality_check%setObjectName('studioMeshQualityCheck')
        view%quality_locate=inspector_action('Locate',icon_mesh_pick,'Select the next finding on this page in the visible mesh.')
        call view%quality_locate%setObjectName('studioMeshQualityLocate')
        call row%addWidget(view%quality_check)
        call row%addWidget(view%quality_locate)
        call content%addLayout(row)
        view%quality_report=QLabel('')
        call view%quality_report%setWordWrap(.true.)
        call content%addWidget(view%quality_report)
        view%quality_cell=QLabel('')
        call view%quality_cell%setWordWrap(.true.)
        call content%addWidget(view%quality_cell)
        call view%mesh_card%setVisible(.false.)
        call parent%addWidget(view%mesh_card)
    end subroutine build_mesh_card

    subroutine build_inspector_widgets(layout,position,view,probe_u,probe_v,probe_w,probe_label,diagnostic_label)
        type(QVBoxLayout),intent(inout)::layout
        real(dp),intent(in)::position(3)
        type(studio_inspector_t),intent(out),target::view
        type(QDoubleSpinBox),intent(out)::probe_u,probe_v,probe_w
        type(QLabel),intent(out)::probe_label,diagnostic_label
        type(QScrollArea)::scroll
        type(QWidget)::page
        type(QVBoxLayout)::content,section
        type(QGridLayout)::probe
        type(QLabel)::u_axis
        page=QWidget(); content=QVBoxLayout(page)
        call content%setContentsMargins(6,5,6,4); call content%setSpacing(4)
        call build_context_card(content,view)
        call build_mesh_card(content,view)
        call build_dimension_card(content,view)
        call build_selected_control(content,view)
        call add_section(content,section,view,1,.true.)
        probe=QGridLayout()
        call probe%setContentsMargins(8,4,8,0)
        call probe%setSpacing(4)
        call build_probe_axis(probe,'U',0,position(1),u_axis,probe_u)
        call build_probe_axis(probe,'V',2,position(2),view%probe_v_label,probe_v)
        call build_probe_axis(probe,'W',4,position(3),view%probe_w_label,probe_w)
        call probe%setColumnStretch(6,1)
        call section%addLayout(probe)
        view%fixed_axis=QComboBox()
        call view%fixed_axis%addItem('Section · Fixed U')
        call view%fixed_axis%addItem('Section · Fixed V')
        call view%fixed_axis%addItem('Section · Fixed W')
        call view%fixed_axis%setCurrentIndex(2)
        call view%fixed_axis%setVisible(.false.)
        call section%addWidget(view%fixed_axis)
        view%probe_frame=QLabel('')
        call view%probe_frame%setTextFormat(Qt_PlainText)
        call view%probe_frame%setWordWrap(.true.)
        call view%probe_frame%setContentsMargins(8,2,8,0)
        call view%probe_frame%setVisible(.false.)
        call section%addWidget(view%probe_frame)
        probe_label=QLabel(''); call probe_label%setAlignment(ior(Qt_AlignLeft,Qt_AlignTop))
        call probe_label%setObjectName('studioProbeValues')
        call probe_label%setAccessibleName('Probe point')
        call probe_label%setWordWrap(.true.)
        call probe_label%setContentsMargins(6,0,6,2)
        call section%addWidget(probe_label)
        call build_toggle(view%derivative_toggle,'First derivatives',.false.)
        call view%derivative_toggle%clicked%connect(toggle_derivatives,view)
        call section%addWidget(view%derivative_toggle)
        view%derivative_label=QLabel('')
        call view%derivative_label%setAccessibleName('Probe derivatives')
        call view%derivative_label%setWordWrap(.true.)
        call view%derivative_label%setContentsMargins(6,2,6,2)
        call view%derivative_label%hide()
        call section%addWidget(view%derivative_label)
        call add_section(content,section,view,2,.false.)
        diagnostic_label=QLabel(''); call diagnostic_label%setWordWrap(.true.)
        call diagnostic_label%setObjectName('studioPatchDiagnostics')
        call diagnostic_label%setTextFormat(Qt_PlainText)
        call diagnostic_label%setContentsMargins(10,4,10,7)
        call section%addWidget(diagnostic_label)
        associate(visual=>command_visual(diagnose_with_ai_command,'Ask Assistant…',29))
            view%repair_diagnostic=inspector_action(visual%caption,visual%glyph,'Add this diagnostic to an Assistant draft for review.')
        end associate
        call view%repair_diagnostic%setObjectName('studioRepairDiagnostic')
        call view%repair_diagnostic%hide()
        call section%addWidget(view%repair_diagnostic,alignment=Qt_AlignHCenter)

        call content%addStretch()
        scroll=QScrollArea(); call scroll%setWidgetResizable(.true.)
        call scroll%setObjectName('studioInspectorScroll')
        call scroll%setAccessibleName('Inspector details')
        call scroll%setFrameShape(QFrame_NoFrame)
        call scroll%setHorizontalScrollBarPolicy(Qt_ScrollBarAlwaysOff)
        call scroll%setWidget(page)
        call layout%addWidget(scroll,1)
    end subroutine build_inspector_widgets

    subroutine build_probe_axis(layout,axis,column,coordinate,label,field)
        type(QGridLayout),intent(inout)::layout
        character(1),intent(in)::axis
        integer,intent(in)::column
        real(dp),intent(in)::coordinate
        type(QLabel),intent(out)::label
        type(QDoubleSpinBox),intent(out)::field

        label=QLabel(axis)
        call label%setProperty('probeAxis',axis)
        call layout%addWidget(label,0,column)
        field=QDoubleSpinBox()
        call field%setRange(0.0_dp,1.0_dp)
        call field%setDecimals(4)
        call field%setSingleStep(0.01_dp)
        call field%setValue(coordinate)
        call set_status_hint(field,'Set '//axis//' relative to the patch interval.')
        call field%setAccessibleName('Normalized probe '//axis//' coordinate')
        call field%setObjectName('probe'//axis)
        call field%setFixedSize(74,28)
        call layout%addWidget(field,0,column+1)
    end subroutine build_probe_axis

    subroutine build_selected_control(layout,view)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_inspector_t),intent(inout)::view
        type(QVBoxLayout)::body
        type(QHBoxLayout)::row

        view%selected_control_row=QWidget()
        call view%selected_control_row%setObjectName('studioSelectedControl')
        body=QVBoxLayout(view%selected_control_row)
        call body%setContentsMargins(4,0,0,0)
        call body%setSpacing(2)
        row=QHBoxLayout()
        call body%addLayout(row)
        view%selected_control_label=QLabel('')
        call view%selected_control_label%setObjectName('studioSelectedControlReadout')
        call view%selected_control_label%setTextFormat(Qt_PlainText)
        call view%selected_control_label%setWordWrap(.true.)
        call row%addWidget(view%selected_control_label,1)
        associate(visual=>command_visual(edit_controls_command,'Points + weights',22))
            view%edit_control=inspector_action(visual%caption,visual%glyph,'Open the control point and weight table · Ctrl+E')
        end associate
        call view%edit_control%setObjectName('studioEditSelectedControl')
        call view%edit_control%setAccessibleName('Open the control point and weight table')
        call row%addWidget(view%edit_control)
        view%selected_control_detail=QLabel('')
        call view%selected_control_detail%setObjectName('contextDimensions')
        call view%selected_control_detail%setTextFormat(Qt_PlainText)
        call view%selected_control_detail%setWordWrap(.true.)
        call body%addWidget(view%selected_control_detail)
        call layout%addWidget(view%selected_control_row)
        call view%selected_control_row%hide()
    end subroutine build_selected_control

    subroutine add_section(parent,layout,view,index,expanded)
        type(QVBoxLayout),intent(inout)::parent
        type(QVBoxLayout),intent(out)::layout
        type(studio_inspector_t),intent(inout)::view
        integer,intent(in)::index
        logical,intent(in)::expanded
        type(QWidget)::container,body
        type(QVBoxLayout)::container_layout
        type(QHBoxLayout)::heading
        type(QLabel)::normalized
        container=QWidget(); call container%setObjectName('inspectorSection')
        view%sections(index)=container
        container_layout=QVBoxLayout(container)
        call container_layout%setContentsMargins(0,0,0,0); call container_layout%setSpacing(0)
        call build_toggle(view%headers(index),trim(section_titles(index)),expanded)
        if(index==1)then
            heading=QHBoxLayout()
            call heading%setSpacing(6)
            call heading%addWidget(view%headers(index),1)
            normalized=QLabel('Normalized 0–1')
            call normalized%setObjectName('studioNormalizedProbe')
            call heading%addWidget(normalized)
            view%reset_probe=inspector_action('',icon_refresh,'Reset normalized probe coordinates without moving the view.')
            call view%reset_probe%setObjectName('probeReset')
            call view%reset_probe%setFixedSize(30,28)
            call view%reset_probe%setAccessibleName('Reset probe')
            call heading%addWidget(view%reset_probe)
            call container_layout%addLayout(heading)
        else
            call container_layout%addWidget(view%headers(index))
        end if
        body=QWidget(); view%bodies(index)=body
        layout=QVBoxLayout(body)
        call layout%setContentsMargins(0,0,0,0); call layout%setSpacing(0)
        call container_layout%addWidget(body); call parent%addWidget(container)
        call body%setVisible(expanded)
    end subroutine add_section

    subroutine build_toggle(button,title,expanded)
        type(QPushButton),intent(out) :: button
        character(*),intent(in) :: title
        logical,intent(in) :: expanded
        button=QPushButton(title)
        call button%setIconSize(14,14)
        call button%setObjectName('sectionToggle')
        call button%setCheckable(.true.)
        call button%setChecked(expanded)
        call button%setFocusPolicy(Qt_StrongFocus)
        call button%setAccessibleName(title)
        call sync_toggle(button)
    end subroutine

    subroutine toggle_derivatives(data)
        class(*),intent(inout),optional :: data
        select type(view=>data)
        type is(studio_inspector_t)
            call sync_toggle(view%derivative_toggle)
            call view%derivative_label%setVisible(view%derivative_toggle%isChecked())
        end select
    end subroutine

    subroutine update_inspector_section(view,index)
        type(studio_inspector_t),intent(inout)::view
        integer,intent(in)::index
        call sync_toggle(view%headers(index))
        call view%bodies(index)%setVisible(view%headers(index)%isChecked())
    end subroutine update_inspector_section

    subroutine sync_toggle(button)
        type(QPushButton),intent(inout) :: button
        type(QIcon) :: icon
        icon=line_icon(merge(icon_chevron,icon_chevron_right,button%isChecked()))
        call button%setIcon(icon)
        call icon%delete()
        if(button%isChecked())then
            call set_status_hint(button,'Collapse '//button%text()//' · Space')
            call button%setAccessibleDescription('Expanded section. Activate to collapse.')
        else
            call set_status_hint(button,'Expand '//button%text()//' · Space')
            call button%setAccessibleDescription('Collapsed section. Activate to expand.')
        end if
    end subroutine
end module forcad_studio_inspector
