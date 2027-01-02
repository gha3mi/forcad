module forcad_studio_camera_controls
    use forcad_studio_progressive, only: set_output_settings,start_output,stop_output,output_active,pause_output, &
        check_output_plan,output_motion
    use forcad_render, only: render_settings, frame_plan
    use qt, only: QTimer, QFileDialog_getExistingDirectory, QDir_currentPath, QWidget, QCheckBox, QVBoxLayout, QHBoxLayout, &
        QComboBox, QLabel, QLineEdit, QPushButton
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_commands, only: view_ribbon_tab
    use forcad_studio_state, only: studio_t,callback_workspace,dp,sync_tool_row
    use forcad_studio_parameter_editor, only: parse_parameter_number
    use forcad_studio_viewport_camera, only: get_viewport_lens,set_viewport_lens
    use forcad_studio_tool_style, only: tool_row,tool_field,tool_shortcuts,exit_lens
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_labels, only: compact_scalar,integer_text
    use forcad_studio_units, only: length_caption, radians_per_degree
    implicit none(type,external)
    private
    public :: build_camera_bar,toggle_camera_bar,sync_camera_bar

    character(6),parameter :: pages(0:12)=[character(6)::'Lens','Eye','Target','Up','Output','Limits','Focus','Sample', &
        'Orbit','Timing','Axis','Pivot','Shift']
    character(12),parameter :: output_labels(3,4:9)=reshape([character(12)::'Samples','Bounces','Scale (×)', &
        'Time (s)','Error (%)','Seed','Aperture','Focus','AO radius', &
        'Light rays','Pilot spp','Stratify','Frames','FPS num','Orbit (°)', &
        'FPS den','Endpoint','Camera axis'],[3,6])
    character(80),parameter :: output_hints(3,4:9)=reshape([character(80):: &
        'Maximum samples per pixel · 1 to 1000000','Diffuse bounces · 0 to 8','Output width and height multiplier · 1 to 8', &
        'Sampling time limit in seconds · 0 for no limit','RMS error in linear RGB as a percent · 0 to disable', &
        'Nonnegative integer random seed','Perspective aperture diameter in model units · 0 for pinhole', &
        'Focus distance in model units · 0 for the camera target', &
        'Ambient occlusion radius in model units · Requires zero bounces', &
        'Maximum draws per area light · 0 uses all light samples', &
        'Independent samples to estimate tile work · Set Error first · 0 disables', &
        'Stratified sampling · 1 enables · 0 keeps the reference sequence', &
        'Number of frames','Frame rate numerator · Choose a denominator in Timing','Signed rotation in degrees', &
        'Frame rate denominator · Use 1001 with numerator 30000 for 29.97 FPS', &
        'Include the endpoint · 1 includes it · 0 omits it for a loop', &
        '1 uses camera up and target · 0 uses the World axis and pivot'],[3,6])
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
            c%trace_filter=QComboBox(c%lens_bar)
            call c%trace_filter%addItem('Raw')
            call c%trace_filter%addItem('Spatial')
            call c%trace_filter%addItem('Temporal')
            call c%trace_filter%setAccessibleName('Reconstruction')
            call set_status_hint(c%trace_filter,'Optional filtering · Temporal uses previous raw orbit frame')
            call row%addWidget(c%trace_filter)
            c%orbit_play=QPushButton('Play',c%lens_bar)
            call set_status_hint(c%orbit_play,'Play the camera motion in the viewport without saving frames')
            call c%orbit_play%clicked%connect(play_orbit,s)
            call row%addWidget(c%orbit_play)
            c%trace_pause=QPushButton('Pause',c%lens_bar)
            call c%trace_pause%setVisible(.false.)
            call c%trace_pause%clicked%connect(pause_output,s)
            call row%addWidget(c%trace_pause)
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
            call c%trace_filter%currentIndexChanged%connect(change_filter,s)
        end associate
    end subroutine

    subroutine stop_playback(s)
        type(studio_t),intent(inout) :: s
        if(s%playhead<0)return
        call s%orbit_timer%stop()
        s%playhead=-1
        call s%widgets%ribbon%orbit_play%setText('Play')
        call s%surface%update()
    end subroutine

    subroutine play_orbit(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%playhead>=0)then
            call stop_playback(s)
            return
        end if
        if(output_active(s))return
        if(s%orbit_timer%isNull())then
            s%orbit_timer=QTimer(s%surface)
            call s%orbit_timer%setSingleShot(.true.)
            call s%orbit_timer%timeout%connect(advance_orbit,s)
        end if
        call system_clock(s%orbit_started)
        s%playhead=0
        call s%widgets%ribbon%orbit_play%setText('Stop')
        call advance_orbit(data)
    end subroutine

    ! Playback uses the ordinary raster camera and may skip late frames.
    ! Offline export uses the same absolute pose and never skips work.
    subroutine advance_orbit(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer(int64) :: now,rate
        integer :: frame
        real(dp) :: elapsed
        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%playhead<0)return
        call system_clock(now,rate)
        elapsed=real(now-s%orbit_started,dp)/rate
        associate(m=>s%orbit)
            if(elapsed<0.or.elapsed*m%numerator>=real(m%frames,dp)*m%denominator.or. &
                .not.s%widgets%ribbon%lens_open.or.output_active(s))then
                call stop_playback(s)
                return
            end if
            frame=int(elapsed*m%numerator/m%denominator)
            if(frame/=s%playhead)then
                s%playhead=frame
                call s%surface%update()
            end if
            call s%orbit_timer%start(max(1,ceiling(min(real(huge(0),dp), &
                1000*((frame+1.0_dp)*m%denominator/m%numerator-elapsed)))))
        end associate
    end subroutine

    subroutine toggle_output(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error,folder
        character(96) :: title
        integer :: mode
        type(frame_plan) :: motion
        logical :: relative
        integer(int64) :: disk
        s=>callback_workspace(data)
        if(.not.associated(s))return
        call stop_playback(s)
        mode=s%widgets%ribbon%trace_filter%currentIndex()
        if(output_active(s))then
            call stop_output(s)
        else
            if(s%widgets%ribbon%lens_page%currentIndex()>=8)then
                motion=output_motion(s,relative)
                call check_output_plan(s,s%output_settings,error,motion,mode,disk)
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                    return
                end if
                write(title,'(a,i0,a,f0.1,a)')'Save ',s%orbit%frames,' frames · ', &
                    real(disk,dp)/1048576,' MiB'
                folder=QFileDialog_getExistingDirectory(trim(title),QDir_currentPath(),parent=s%widgets%ribbon%lens_bar)
                if(len(folder)==0)return
                call start_output(s,s%output_settings,error,motion,folder,mode,relative=relative)
            else
                call start_output(s,s%output_settings,error,filter=mode)
            end if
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
        call stop_playback(s)
        s%widgets%ribbon%lens_open=.false.
        call sync_tool_row(s)
        call s%surface%setFocus()
    end subroutine

    subroutine sync_camera_bar(s,refresh)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: refresh
        logical :: perspective,reset
        real(dp) :: sensor,focal,fov,values(3,0:12)
        integer :: i,page
        character(:),allocatable :: text

        associate(c=>s%widgets%ribbon)
            if(.not.c%lens_open.or.c%syncing_lens)return
            c%syncing_lens=.true.
            call get_viewport_lens(s,perspective,sensor,focal,fov,values(:,1),values(:,2),values(:,3))
            values(:,0)=[sensor,focal,fov/radians_per_degree]
            associate(o=>s%output_settings)
                values(:,4)=real([o%samples,o%bounces,o%scale],dp)
                values(:,5)=[o%seconds,100*o%tolerance,real(o%seed,dp)]
                values(:,6)=[o%aperture,o%focus,o%occlusion]
                values(:,7)=real([o%area_budget,o%pilot,merge(1,0,o%stratified)],dp)
                values(:,8)=[real(s%orbit%frames,dp),real(s%orbit%numerator,dp),s%orbit%rotation/radians_per_degree]
                values(:,9)=real([s%orbit%denominator,merge(1,0,s%orbit%include_endpoint),merge(1,0,s%orbit_relative)],dp)
                values(:,10)=merge(values(:,3),s%orbit%axis,s%orbit_relative)
                values(:,11)=merge(values(:,2),s%orbit%pivot,s%orbit_relative)
                values(:,12)=s%orbit%translation
            end associate
            call c%trace_filter%setCurrentIndex(merge(2,merge(1,0,s%output_settings%guides),s%output_temporal))
            reset=c%projection%currentIndex()/=merge(1,0,perspective)
            if(present(refresh))reset=reset.or.refresh
            if(reset)then
                call c%projection%setCurrentIndex(merge(1,0,perspective))
                if(.not.perspective.and.c%lens_page%currentIndex()<4)call c%lens_page%setCurrentIndex(0)
                page=c%lens_page%currentIndex()
                do i=1,3
                    if(page>=4.and.page<=9)then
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
                    call c%lens_field(i)%setEnabled(perspective.or.page==4.or.page==5.or.page>=7.or.(page==6.and.i==3))
                end do
                call c%trace_hdr%setVisible(page==4)
                call c%projection%setVisible(page<4)
                call c%trace_filter%setVisible(page==7)
                call c%orbit_play%setVisible(page>=8.and..not.output_active(s))
                if(.not.output_active(s))call c%trace_button%setText(trim(merge('Export','Trace ',page>=8)))
                call c%lens_unit%setVisible((page>0.and.page<4).or.page>=10)
                if(page==3.or.page==10)then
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
        if(index<8)call stop_playback(s)
        if(index>=0)call sync_camera_bar(s,.true.)
    end subroutine

    subroutine change_filter(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or.s%widgets%ribbon%syncing_lens)return
        call configure_output(s,s%output_settings,index,error)
        if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
        call sync_camera_bar(s,.true.)
    end subroutine change_filter

    subroutine configure_output(s,settings,mode,error)
        type(studio_t),intent(inout) :: s
        type(render_settings),value :: settings
        integer,intent(in) :: mode
        character(:),allocatable,intent(out) :: error
        type(frame_plan) :: motion
        logical :: relative

        if(mode==2)then
            motion=output_motion(s,relative)
            call set_output_settings(s,settings,error,motion,relative=relative,filter=mode)
        else
            call set_output_settings(s,settings,error,filter=mode)
        end if
    end subroutine configure_output

    subroutine change_motion(s,page,i,value,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: page,i
        real(dp),intent(in) :: value
        character(:),allocatable,intent(out) :: error
        type(frame_plan) :: motion
        logical :: relative

        motion=output_motion(s,relative)
        select case(page)
        case(8)
            error='Frames and the frame rate numerator must be positive integers.'
            if(i/=3.and.(value<1.or.value>huge(0).or.value/=aint(value)))return
            if(i==1)motion%frames=nint(value)
            if(i==2)motion%numerator=nint(value)
            if(i==3)motion%rotation=value*radians_per_degree
        case(9)
            error=trim(output_hints(i,page))
            if(value/=aint(value).or.value<0.or.value>huge(0))return
            if(i/=1.and.value>1)return
            if(i==1)motion%denominator=nint(value)
            if(i==2)motion%include_endpoint=value==1
            if(i==3)relative=value==1
        case(10)
            motion%axis(i)=value
            relative=.false.
        case(11)
            motion%pivot(i)=value
            relative=.false.
        case(12)
            motion%translation(i)=value
        case default
            error='Choose a camera motion field.'
            return
        end select
        call set_output_settings(s,s%output_settings,error,motion,relative=relative, &
            filter=s%widgets%ribbon%trace_filter%currentIndex())
    end subroutine change_motion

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
            else if(page>=8)then
                call change_motion(s,page,i,value,error)
            else if(page>=4)then
                settings=s%output_settings
                call set_output_field(settings,page,i,value,error)
                if(len(error)==0)call configure_output(s,settings,c%trace_filter%currentIndex(),error)
            else if(page==0)then
                select case(i)
                case(1)
                    call set_viewport_lens(s,error,sensor=value)
                case(2)
                    call set_viewport_lens(s,error,focal=value)
                case default
                    call set_viewport_lens(s,error,fov=value*radians_per_degree)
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
        if(page==4.or.page==7.or.(page==5.and.i==3))then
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
        case(9)
            settings%occlusion=value
        case(10)
            settings%area_budget=nint(value)
        case(11)
            settings%pilot=nint(value)
        case(12)
            if(value>1)return
            settings%stratified=value==1
        case default
            return
        end select
        error=''
    end subroutine
end module forcad_studio_camera_controls
