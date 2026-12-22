module studio_camera_controls
    use studio_progressive, only: start_output,stop_output,output_active
    use forcad_progressive, only: render_settings
    use qt, only: QWidget,QCheckBox,QVBoxLayout,QHBoxLayout,QComboBox,QLabel,QLineEdit,QPushButton
    use studio_commands, only: view_ribbon_tab
    use studio_state, only: studio_t,callback_workspace,dp,sync_tool_row
    use studio_parameter_editor, only: parse_parameter_number
    use studio_viewport_camera, only: get_viewport_lens,set_viewport_lens
    use studio_tool_style, only: tool_row,tool_field,tool_shortcuts,exit_lens
    use studio_status_hints, only: set_status_hint
    use studio_presentation_text, only: compact_scalar,integer_text
    use studio_units, only: length_caption
    implicit none(type,external)
    private
    public :: build_camera_bar,toggle_camera_bar,sync_camera_bar

    character(6),parameter :: pages(0:6)=[character(6)::'Lens','Eye','Target','Up','Output','Limits','Focus']
    character(12),parameter :: output_labels(3,4:6)=reshape([character(12)::'Samples','Bounces','Scale (×)', &
        'Time (s)','Error (%)','Seed','Aperture','Focus','AO radius'],[3,3])
    character(80),parameter :: output_hints(3,4:6)=reshape([character(80):: &
        'Maximum samples per pixel · 1 to 1000000','Diffuse bounces · 0 to 8','Output width and height multiplier · 1 to 8', &
        'Sampling time limit in seconds · 0 for no limit','RMS error in linear RGB as a percent · 0 to disable', &
        'Nonnegative integer random seed','Perspective aperture diameter in model units · 0 for pinhole', &
        'Focus distance in model units · 0 for the camera target', &
        'Ambient occlusion radius in model units · Requires zero bounces'],[3,3])
    character(12),parameter :: labels(3)=[character(12)::'Sensor (mm)','Focal (mm)','FOV (°)']
    character(70),parameter :: hints(3)=[character(70)::'Sensor width in millimetres', &
        'Focal length in millimetres','Horizontal field of view in degrees · Adjusts focal length']
    character(1),parameter :: axes(3)=['X','Y','Z']

contains

    subroutine build_camera_bar(s,stack,page)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: page
        type(QHBoxLayout) :: row
        type(QPushButton) :: close_button
        integer :: i

        associate(c=>s%widgets%ribbon)
            c%lens_bar=QWidget(page)
            call c%lens_bar%setObjectName('studioCameraBar')
            call c%lens_bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(c%lens_bar)
            call tool_row(row)
            c%projection=QComboBox(c%lens_bar)
            call c%projection%setObjectName('studioCameraProjection')
            call c%projection%setAccessibleName('Camera projection')
            call c%projection%addItem('Orthographic')
            call c%projection%addItem('Perspective')
            call set_status_hint(c%projection,'Choose Perspective to adjust the lens and camera position.')
            call row%addWidget(c%projection)
            c%lens_page=QComboBox(c%lens_bar)
            call c%lens_page%setObjectName('studioLensPage')
            call c%lens_page%setAccessibleName('Camera settings')
            do i=0,ubound(pages,1)
                call c%lens_page%addItem(trim(pages(i)))
            end do
            call set_status_hint(c%lens_page,'Edit the lens, camera pose or still image settings.')
            call row%addWidget(c%lens_page)
            do i=1,3
                c%lens_label(i)=QLabel('',c%lens_bar)
                call row%addWidget(c%lens_label(i))
                c%lens_field(i)=QLineEdit(parent=c%lens_bar)
                call c%lens_field(i)%setObjectName('studioCameraField'//integer_text(i))
                call tool_field(c%lens_field(i))
                call row%addWidget(c%lens_field(i),1)
                call c%lens_field(i)%editingFinished%connect(finish_camera_field,s)
            end do
            c%lens_unit=QLabel('',c%lens_bar)
            call row%addWidget(c%lens_unit)
            call row%addStretch()
            c%trace_hdr=QCheckBox('HDR file',c%lens_bar)
            call set_status_hint(c%trace_hdr,'Save the still as linear Radiance HDR with Screenshot')
            call row%addWidget(c%trace_hdr)
            c%trace_button=QPushButton('Trace',c%lens_bar)
            call c%trace_button%setObjectName('studioTraceOutput')
            call set_status_hint(c%trace_button,'Trace a still image with Render on · Save with Screenshot')
            call row%addWidget(c%trace_button)
            call c%trace_button%clicked%connect(toggle_output,s)
            close_button=QPushButton('',c%lens_bar)
            call close_button%setObjectName('studioCameraClose')
            call close_button%setAccessibleName('Close camera controls')
            call set_status_hint(close_button,'Close camera controls · Esc')
            call s%strip%add_exit(close_button,exit_lens)
            call stack%addWidget(c%lens_bar)
            call close_button%clicked%connect(close_camera_bar,s)
            call tool_shortcuts(c%lens_bar,s,close_camera_bar)
            call c%projection%currentIndexChanged%connect(change_projection,s)
            call c%lens_page%currentIndexChanged%connect(change_page,s)
        end associate
    end subroutine

    subroutine toggle_output(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error
        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(output_active(s))then
            call stop_output(s)
        else
            call start_output(s,s%output_settings,error)
            if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
        end if
    end subroutine

    subroutine toggle_camera_bar(s)
        type(studio_t),intent(inout) :: s

        call s%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
        associate(c=>s%widgets%ribbon)
            call c%quality_button%setChecked(.false.)
            c%lens_open=.not.c%lens_open
            call sync_tool_row(s)
            if(c%lens_open)then
                call sync_camera_bar(s,.true.)
                call c%projection%setFocus()
            end if
        end associate
    end subroutine

    subroutine close_camera_bar(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call stop_output(s)
        s%widgets%ribbon%lens_open=.false.
        call sync_tool_row(s)
        call s%surface%setFocus()
    end subroutine

    subroutine sync_camera_bar(s,refresh)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: refresh
        logical :: perspective,reset
        real(dp) :: sensor,focal,fov,values(3,0:6)
        integer :: i,page
        character(:),allocatable :: text

        associate(c=>s%widgets%ribbon)
            if(.not.c%lens_open.or.c%syncing_lens)return
            c%syncing_lens=.true.
            call get_viewport_lens(s,perspective,sensor,focal,fov,values(:,1),values(:,2),values(:,3))
            values(:,0)=[sensor,focal,fov]
            associate(o=>s%output_settings)
                values(:,4)=real([o%samples,o%bounces,o%scale],dp)
                values(:,5)=[o%seconds,100*o%tolerance,real(o%seed,dp)]
                values(:,6)=[o%aperture,o%focus,o%occlusion]
            end associate
            reset=c%projection%currentIndex()/=merge(1,0,perspective)
            if(present(refresh))reset=reset.or.refresh
            if(reset)then
                call c%projection%setCurrentIndex(merge(1,0,perspective))
                if(.not.perspective.and.c%lens_page%currentIndex()<4)call c%lens_page%setCurrentIndex(0)
                page=c%lens_page%currentIndex()
                do i=1,3
                    if(page>=4)then
                        call c%lens_label(i)%setText(trim(output_labels(i,page)))
                        text=trim(output_hints(i,page))
                    else if(page==0)then
                        call c%lens_label(i)%setText(trim(labels(i)))
                        text=trim(hints(i))
                    else
                        call c%lens_label(i)%setText(axes(i))
                        text=trim(pages(page))//' · World '//axes(i)
                    end if
                    call c%lens_field(i)%setAccessibleName(text)
                    call set_status_hint(c%lens_field(i),text)
                    call c%lens_field(i)%setEnabled(perspective.or.page==4.or.page==5.or.(page==6.and.i==3))
                end do
                call c%trace_hdr%setVisible(page==4)
                call c%lens_unit%setVisible(page>0.and.page<4)
                if(page==3)then
                    call c%lens_unit%setText('World')
                else
                    call c%lens_unit%setText(length_caption('World',s%document%model_unit))
                end if
            end if
            page=c%lens_page%currentIndex()
            do i=1,3
                text=compact_scalar(values(i,page))
                if(.not.reset)then
                    if(text==c%lens_text(i).or.c%lens_field(i)%hasFocus())cycle
                end if
                call c%lens_field(i)%setText(text)
                c%lens_text(i)=text
            end do
            c%syncing_lens=.false.
        end associate
    end subroutine

    subroutine change_projection(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or.s%widgets%ribbon%syncing_lens)return
        call set_viewport_lens(s,error,perspective=index==1)
        if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
        call sync_camera_bar(s,.true.)
    end subroutine

    subroutine change_page(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index>=0)call sync_camera_bar(s,.true.)
    end subroutine

    subroutine finish_camera_field(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(render_settings) :: settings
        real(dp) :: value,pose(3,3),sensor,focal,fov
        integer :: i,page
        logical :: perspective
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(c=>s%widgets%ribbon)
            if(.not.c%lens_open.or.c%syncing_lens)return
            do i=1,3
                if(c%lens_field(i)%text()/=c%lens_text(i))exit
            end do
            if(i>3)return
            page=c%lens_page%currentIndex()
            if(.not.parse_parameter_number(c%quality_validator,c%lens_field(i)%text(),value))then
                error='Enter a finite number.'
            else if(page>=4)then
                settings=s%output_settings
                call set_output_field(settings,page,i,value,error)
                if(len(error)==0)then
                    call stop_output(s)
                    s%output_settings=settings
                end if
            else if(page==0)then
                select case(i)
                case(1)
                    call set_viewport_lens(s,error,sensor=value)
                case(2)
                    call set_viewport_lens(s,error,focal=value)
                case default
                    call set_viewport_lens(s,error,fov=value)
                end select
            else
                ! Preserve full precision in the eight unchanged coordinates.
                call get_viewport_lens(s,perspective,sensor,focal,fov,pose(:,1),pose(:,2),pose(:,3))
                pose(i,page)=value
                call set_viewport_lens(s,error,eye=pose(:,1),target=pose(:,2),up=pose(:,3))
            end if
            if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
            call sync_camera_bar(s,.true.)
        end associate
    end subroutine

    subroutine set_output_field(settings,page,i,value,error)
        type(render_settings),intent(inout) :: settings
        integer,intent(in) :: page,i
        real(dp),intent(in) :: value
        character(:),allocatable,intent(out) :: error

        error=trim(output_hints(i,page))
        if(value<0)return
        if(page==4.or.(page==5.and.i==3))then
            if(value>huge(0).or.value/=aint(value))return
        end if
        select case(3*(page-4)+i)
        case(1)
            settings%samples=nint(value)
        case(2)
            settings%bounces=nint(value)
        case(3)
            settings%scale=nint(value)
        case(4)
            settings%seconds=value
        case(5)
            settings%tolerance=value/100
        case(6)
            settings%seed=nint(value)
        case(7)
            settings%aperture=value
        case(8)
            settings%focus=value
        case default
            settings%occlusion=value
        end select
        if(settings%valid())error=''
    end subroutine
end module studio_camera_controls
