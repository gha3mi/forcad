submodule(forcad_studio_ui) forcad_studio_ui_lighting
    use qt, only: QCheckBox
    use forcad_render, only: light_directional, light_point, light_spot, light_rectangle, light_disk, max_area_samples, &
        render_settings
    use forcad_studio_scene, only: commit_studio_light
    use forcad_studio_lights, only: light_definition, light_slots, light_id, light_values, set_light_values, light_fields, &
        environment_definition, environment_fields, environment_values, set_environment_values
    use forcad_studio_document, only: edit_light_source,edit_environment
    use forcad_studio_tool_style, only: tool_field
    use forcad_studio_icons, only: icon_delete
    implicit none(type,external)

    real(dp),parameter :: light_radians=acos(-1.0_dp)/180.0_dp

contains

    module procedure set_workspace_lighting
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(render_settings) :: light
        real(dp) :: scale

        changed=.false.
        error='Open a project to adjust lighting.'
        if(s%home_active)return
        light=s%document%scene%light
        if(present(reset))then
            if(reset)then
                error='Reset lighting separately from setting light properties.'
                if(present(exposure).or.present(intensity).or.present(direction).or.present(point).or. &
                    present(position).or.present(range).or.present(hdr).or.present(white_balance).or. &
                    present(compression).or.present(transfer))return
                light=render_settings()
            end if
        end if
        if(present(hdr))light%hdr=hdr
        if(present(white_balance).or.present(compression).or.present(transfer))then
            error='Enable HDR to adjust white balance, highlight compression or output transfer.'
            if(.not.light%hdr)return
            if(present(white_balance))light%white_balance=white_balance
            if(present(compression))light%compression=compression
            if(present(transfer))light%transfer=transfer
        end if
        if(present(point))light%point=point
        error='Use a direction for camera lighting or a position and range for a point light.'
        if(present(position).or.present(range))then
            if(present(direction))return
            if(present(point).and..not.light%point)return
            light%point=.true.
            if(present(position))light%position=position
            if(present(range))light%range=range
        end if
        if(present(exposure))light%exposure=exposure
        if(present(intensity))light%intensity=intensity
        if(present(direction))then
            if(present(point).and.light%point)return
            light%point=.false.
            error='Give a finite, nonzero direction toward the light.'
            if(.not.all(ieee_is_finite(direction)))return
            scale=maxval(abs(direction))
            if(scale<=0)return
            light%direction=direction/scale
            light%direction=light%direction/norm2(light%direction)
        end if
        changed=commit_studio_light(s%document%scene,s%document%patches,light,error)
        if(.not.changed)return
        call refresh_edit_actions(s)
        call sync_project_title(s)
        call s%surface%update_display()
        call s%status%showMessage('Updated project lighting',3500)
    end procedure set_workspace_lighting

    module procedure build_light_controls
        character(*),parameter :: labels(*)=[character(12)::'EV','Key ×','Azimuth °','Elevation °','X','Y','Z','Range', &
            'R ×','G ×','B ×','Compress']
        character(*),parameter :: hints(*)=[character(96):: &
            'Project exposure · −8 to 8 stops. Each added stop doubles the light before display.', &
            'Key intensity · 0 to 8. This does not change the fill light.', &
            'Key azimuth · −180° to 180°. Zero faces the viewer, positive angles move right.', &
            'Key elevation · −90° to 90°. Positive angles move up.']
        type(QHBoxLayout) :: row,output
        integer :: i,page

        associate(m=>s%material)
            call build_sources(s)
            call build_environment(s)
            row=material_row(m%pages(8))
            call row%setSpacing(3)
            m%light_type=QComboBox()
            call m%light_type%addItems([character(6)::'Camera','Point'])
            call m%light_type%setFixedWidth(90)
            call m%light_type%setAccessibleName('Key light type')
            call set_status_hint(m%light_type,'Camera follows the view. Point keeps a fixed position in the model.')
            call m%light_type%currentIndexChanged%connect(light_type_changed,s)
            call row%addWidget(m%light_type)
            output=material_row(m%pages(9))
            m%display_output=QComboBox()
            call m%display_output%addItems([character(10)::'CAD','HDR sRGB','HDR linear'])
            call m%display_output%setFixedWidth(112)
            call m%display_output%setAccessibleName('Project display output')
            call set_status_hint(m%display_output,'CAD keeps standard shading. HDR retains bright detail for exposure adjustments.')
            call m%display_output%currentIndexChanged%connect(display_output_changed,s)
            call output%addWidget(m%display_output)
            do i=1,size(m%light)
                page=merge(8,9,i<=8)
                m%light_label(i)=QLabel(trim(labels(i)))
                m%light(i)=QLineEdit(parent=m%pages(page))
                call m%light(i)%setAccessibleName('Project lighting · '//trim(labels(i)))
                call tool_field(m%light(i))
                call m%light(i)%setMinimumWidth(42)
                call m%light(i)%setMaximumWidth(merge(54,80,i<=2.or.i>=9))
                call m%light(i)%editingFinished%connect(finish_light_field,s)
                if(i<=8)then
                    call row%addWidget(m%light_label(i))
                    call row%addWidget(m%light(i))
                else
                    call output%addWidget(m%light_label(i))
                    call output%addWidget(m%light(i))
                end if
            end do
            do i=9,11
                call set_status_hint(m%light(i),'White balance · '//trim(labels(i))//' gain from 0 to 8. Use 1 for neutral.')
            end do
            call set_status_hint(m%light(12),'Highlight compression · 0 to 1. Increase to retain more bright detail.')
            do i=1,size(hints)
                call set_status_hint(m%light(i),trim(hints(i)))
            end do
            m%reset_light=QPushButton('')
            call m%reset_light%setIcon(line_icon(icon_refresh))
            call m%reset_light%setFixedWidth(28)
            call m%reset_light%setAccessibleName('Reset key light and output')
            call set_status_hint(m%reset_light,'Reset the key light and display output. Keep the other light sources and materials.')
            call m%reset_light%clicked%connect(reset_light,s)
            call row%addWidget(m%reset_light)
        end associate
    end procedure build_light_controls

    pure function light_angles(light) result(angles)
        type(render_settings),intent(in) :: light
        real(dp) :: angles(2),horizontal

        associate(d=>light%direction)
            horizontal=hypot(d(1),d(3))
            angles(1)=0
            if(horizontal>0)angles(1)=atan2(d(1),d(3))/light_radians
            angles(2)=atan2(-d(2),horizontal)/light_radians
        end associate
    end function

    subroutine sync_light_controls(s)
        type(studio_t),intent(inout) :: s
        real(dp) :: values(12)
        character(:),allocatable :: text
        integer :: i
        logical :: visible

        associate(m=>s%material,light=>s%document%scene%light,frames=>s%document%frames,unit=>s%document%model_unit)
            call m%light_type%setCurrentIndex(merge(1,0,light%point))
            call m%display_output%setCurrentIndex(merge(light%transfer,0,light%hdr))
            values(1:2)=[light%exposure,light%intensity]
            values(9:11)=light%white_balance
            values(12)=light%compression
            if(light%point)then
                associate(frame=>frames%current())
                    values(5:7)=frame%point_to_local(light%position)
                end associate
                values(8)=light%range
                text=length_caption(frames%name_at(frames%active),unit)
                do i=5,7
                    call set_status_hint(m%light(i),'Point light · '//m%light_label(i)%text()//' in '//text//' · '//number_text(values(i)))
                end do
                call set_status_hint(m%light(8),length_caption('Distance to half intensity',unit))
            else
                values(3:4)=anint(100*light_angles(light))/100
            end if
            do i=1,size(values)
                visible=i<=2.or.i>=9.or.((i>=5).eqv.light%point)
                if(i>=9)call m%light(i)%setEnabled(light%hdr)
                call m%light_label(i)%setVisible(visible)
                call m%light(i)%setVisible(visible)
                if(.not.visible)cycle
                ! Transforming back from a tilted frame can expose round-off.
                ! Only the display is shortened. Edits use the original coordinates.
                if(i>=5.and.i<=7)then
                    text=compact_scalar(values(i))
                else
                    text=number_text(values(i))
                end if
                if(text/=m%light_text(i))call show_material_value(m%light(i),text)
                m%light_text(i)=text
            end do
        end associate
    end subroutine

    subroutine light_type_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        character(:),allocatable :: error
        logical :: changed
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or.s%material%syncing.or..not.lighting_current(s))return
        call set_workspace_lighting(s,changed,error,point=index==1)
        if(len(error)>0)then
            call sync_material_strip(s)
            call s%status%showMessage(error,4000,warning=.true.)
        end if
    end subroutine

    subroutine display_output_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        character(:),allocatable :: error
        logical :: changed
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or.s%material%syncing.or..not.lighting_current(s))return
        if(index==0)then
            call set_workspace_lighting(s,changed,error,hdr=.false.)
        else
            call set_workspace_lighting(s,changed,error,hdr=.true.,transfer=index)
        end if
        if(len(error)>0)then
            call sync_material_strip(s)
            call s%status%showMessage(error,4000,warning=.true.)
        end if
    end subroutine

    subroutine finish_light_field(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: text,error
        real(dp) :: value,angles(2),direction(3),local(3)
        integer :: i
        logical :: changed

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s).or.s%material%syncing)return
        associate(m=>s%material)
            do i=1,size(m%light)
                if(.not.m%light(i)%isVisible())cycle
                text=trim(adjustl(m%light(i)%text()))
                if(text/=m%light_text(i))exit
            end do
            if(i>size(m%light))return
            error='Enter a finite number.'
            if(parse_parameter_number(s%widgets%interval_validator,text,value))then
                select case(i)
                case(1)
                    call set_workspace_lighting(s,changed,error,exposure=value)
                case(2)
                    call set_workspace_lighting(s,changed,error,intensity=value)
                case(3:4)
                    angles=light_angles(s%document%scene%light)
                    angles(i-2)=value
                    error='Use azimuth from −180° to 180° and elevation from −90° to 90°.'
                    if(abs(angles(1))<=180.and.abs(angles(2))<=90)then
                        angles=angles*light_radians
                        direction=[sin(angles(1))*cos(angles(2)),-sin(angles(2)),cos(angles(1))*cos(angles(2))]
                        call set_workspace_lighting(s,changed,error,direction=direction)
                    end if
                case(5:7)
                    associate(frame=>s%document%frames%current())
                        local=frame%point_to_local(s%document%scene%light%position)
                        local(i-4)=value
                        call set_workspace_lighting(s,changed,error,position=frame%point_to_world(local))
                    end associate
                case(8)
                    call set_workspace_lighting(s,changed,error,range=value)
                case(9:11)
                    local=s%document%scene%light%white_balance
                    local(i-8)=value
                    call set_workspace_lighting(s,changed,error,white_balance=local)
                case default
                    call set_workspace_lighting(s,changed,error,compression=value)
                end select
            end if
            call show_material_value(m%light(i),trim(m%light_text(i)))
            if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
        end associate
    end subroutine

    subroutine reset_light(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error
        logical :: changed

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        call set_workspace_lighting(s,changed,error,reset=.true.)
        if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
    end subroutine

    module procedure set_workspace_source
        logical :: changed

        error='Open a project to edit lights.'
        if(s%home_active)return
        changed=edit_light_source(s%document,id,item,remove,error,validate_only)
        if(present(validate_only))then
            if(validate_only)return
        end if
        if(.not.changed)return
        if(id==0)s%material%source_id=light_slots(s%document%scene%lights)
        call refresh_edit_actions(s)
        call sync_project_title(s)
        call s%surface%update()
        call s%status%showMessage('Updated project lights',3500)
    end procedure set_workspace_source

    logical function lighting_current(s) result(current)
        type(studio_t),intent(in) :: s
        associate(m=>s%material)
            current=m%active.and.m%lighting.and..not.s%home_active.and..not.m%syncing.and.m%document==s%document%document_revision
        end associate
    end function

    module procedure sync_lighting_page
        integer :: i,page

        associate(m=>s%material)
            page=7+m%mode%currentIndex()
            if(page==7)then
                call sync_sources(s)
            else if(page==10)then
                call sync_environment(s)
            else
                call sync_light_controls(s)
            end if
            do i=1,size(m%pages)
                call m%pages(i)%setVisible(i==page)
            end do
        end associate
    end procedure sync_lighting_page

    module procedure set_workspace_environment
        logical :: changed

        error='Open a project to edit its environment.'
        if(s%home_active)return
        changed=edit_environment(s%document,item,error,validate_only,path,remove_image)
        if(present(validate_only))then
            if(validate_only)return
        end if
        if(.not.changed)return
        call refresh_edit_actions(s)
        call sync_project_title(s)
        call s%surface%update()
        call s%status%showMessage('Updated project environment',3500)
    end procedure set_workspace_environment

    subroutine build_environment(s)
        type(studio_t),intent(inout),target :: s
        character(*),parameter :: names(*)=[character(12)::'Enabled','Background','Diffuse','Specular','Sun','External sun']
        character(*),parameter :: hints(*)=[character(110):: &
            'Enable the project environment. Select at least one contribution and supply sky colors or a map.', &
            'Show the environment behind geometry.', &
            'Illuminate surfaces with diffuse sky light.', &
            'Reflect the environment according to material roughness.', &
            'Add a sun disc to the procedural sky. Set its direction, diameter and radiance.', &
            'Keep the sun visible but omit its lighting when a separate source represents the sun.']
        type(QHBoxLayout) :: row
        integer :: i

        associate(m=>s%material)
            row=material_row(m%pages(10))
            call row%setSpacing(4)
            m%sky_group=QComboBox()
            call m%sky_group%setAccessibleName('Environment properties')
            call m%sky_group%setFixedWidth(134)
            call m%sky_group%currentIndexChanged%connect(source_group_changed,s)
            call row%addWidget(m%sky_group)
            do i=1,size(names)
                m%sky_flags(i)=QCheckBox(trim(names(i)),m%pages(10))
                call set_status_hint(m%sky_flags(i),trim(hints(i)))
                call m%sky_flags(i)%clicked%connect(environment_changed,s)
                call row%addWidget(m%sky_flags(i))
            end do
            m%sky_map=QComboBox()
            call m%sky_map%setFixedWidth(136)
            call m%sky_map%setAccessibleName('Sky source')
            call m%sky_map%addItem('Procedural')
            call m%sky_map%currentIndexChanged%connect(environment_map_changed,s)
            call row%addWidget(m%sky_map)
            m%sky_import=QPushButton('Import HDR…')
            call set_status_hint(m%sky_import,'Replace the project panorama with a local latitude–longitude Radiance HDR file.')
            call m%sky_import%clicked%connect(import_environment,s)
            call row%addWidget(m%sky_import)
            m%sky_remove=QPushButton('')
            call m%sky_remove%setAccessibleName('Remove HDR map')
            call m%sky_remove%setIcon(line_icon(icon_delete))
            call set_status_hint(m%sky_remove,'Remove the project panorama and return to the procedural sky.')
            call m%sky_remove%clicked%connect(remove_environment_map,s)
            call row%addWidget(m%sky_remove)
            do i=1,size(m%sky_field)
                m%sky_label(i)=QLabel('')
                call row%addWidget(m%sky_label(i))
                m%sky_field(i)=QLineEdit(parent=m%pages(10))
                call tool_field(m%sky_field(i))
                call m%sky_field(i)%setFixedWidth(82)
                call m%sky_field(i)%editingFinished%connect(environment_changed,s)
                call row%addWidget(m%sky_field(i))
            end do
        end associate
    end subroutine

    subroutine sync_environment(s)
        type(studio_t),intent(inout) :: s
        character(*),parameter :: groups(*)=[character(13)::'Contributions','Map','Gain & angle','Horizon','Zenith','Ground', &
            'Sun','Sun direction','Sun disc']
        character(*),parameter :: labels(*)=[character(12)::'R','G','B','R','G','B','R','G','B','X','Y','Z', &
            'Diameter °','Radiance','Gain','Rotation °']
        character(:),allocatable :: text,hint
        integer :: i,slot,n,group,first
        real(dp) :: values(size(environment_fields))
        logical :: flags(6),stored

        associate(m=>s%material,item=>s%document%scene%lights%environment)
            stored=s%document%scene%lights%asset>0
            if(stored.and.m%sky_map%count()==1)call m%sky_map%addItem('HDR image')
            if(.not.stored.and.m%sky_map%count()>1)call m%sky_map%removeItem(1)
            call m%sky_map%setCurrentIndex(merge(1,0,item%image>0))
            n=merge(3,size(groups),item%image>0)
            if(m%sky_group%count()/=n)then
                group=max(0,min(m%sky_group%currentIndex(),n-1))
                call m%sky_group%clear()
                call m%sky_group%addItems(groups(:n))
                call m%sky_group%setCurrentIndex(group)
            end if
            group=m%sky_group%currentIndex()+1
            associate(sky=>item%value)
                flags=[sky%enabled,sky%background,sky%diffuse,sky%specular,sky%sun,sky%external_sun]
            end associate
            do i=1,size(flags)
                call m%sky_flags(i)%setChecked(flags(i))
                call m%sky_flags(i)%setVisible(i==1.or.(group==1.and.i<=4).or.(group==7.and.i>=5))
            end do
            call m%sky_map%setVisible(group==2)
            call m%sky_import%setVisible(group==2)
            call m%sky_remove%setVisible(group==2.and.stored)
            m%sky_slots=0
            select case(group)
            case(3)
                m%sky_slots=[15,16,0]
                hint='Nonnegative radiance multiplier and counterclockwise rotation about world Z in degrees.'
            case(4:6)
                first=1+3*(group-4)
                m%sky_slots=[first,first+1,first+2]
                hint='Linear RGB radiance, zero or greater.'
            case(8)
                m%sky_slots=[10,11,12]
                hint='Nonzero world direction toward the sun before rotation.'
            case(9)
                m%sky_slots=[13,14,0]
                hint='Angular diameter from 0 to 180 degrees and nonnegative sun radiance.'
            case default
                hint='Choose a map or set procedural sky colors.'
            end select
            call set_status_hint(m%sky_group,hint)
            values=environment_values(item)
            do i=1,size(m%sky_slots)
                slot=m%sky_slots(i)
                call m%sky_label(i)%setVisible(slot>0)
                call m%sky_field(i)%setVisible(slot>0)
                if(slot==0)cycle
                text=number_text(values(slot))
                call set_status_hint(m%sky_field(i),hint//' '//trim(labels(slot))//' = '//text//' · Enter a value or expression.')
                if(item%expression(slot)/='')text='='//trim(item%expression(slot))
                call m%sky_label(i)%setText(trim(labels(slot)))
                call m%sky_field(i)%setAccessibleName(trim(groups(group))//' · '//trim(labels(slot)))
                if(m%sky_text(i)/=text)call show_material_value(m%sky_field(i),text)
                m%sky_text(i)=text
            end do
        end associate
    end subroutine

    subroutine environment_changed(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(environment_definition) :: item
        character(:),allocatable :: text,error
        real(dp) :: values(size(environment_fields))
        integer :: i,slot

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        item=s%document%scene%lights%environment
        associate(m=>s%material,sky=>item%value)
            sky%enabled=m%sky_flags(1)%isChecked()
            sky%background=m%sky_flags(2)%isChecked()
            sky%diffuse=m%sky_flags(3)%isChecked()
            sky%specular=m%sky_flags(4)%isChecked()
            sky%sun=m%sky_flags(5)%isChecked()
            sky%external_sun=m%sky_flags(6)%isChecked()
            values=environment_values(item)
            do i=1,size(m%sky_field)
                slot=m%sky_slots(i)
                if(slot==0)cycle
                text=trim(adjustl(m%sky_field(i)%text()))
                if(text==m%sky_text(i))cycle
                if(.not.lighting_number(s,text,values(slot),item%expression(slot)))then
                    call show_material_value(m%sky_field(i),trim(m%sky_text(i)))
                    return
                end if
            end do
            call set_environment_values(item,values)
            call set_workspace_environment(s,item,error)
            if(len(error)>0)then
                call sync_material_strip(s)
                call s%status%showMessage(error,4500,warning=.true.)
            end if
            do i=1,size(m%sky_field)
                if(m%sky_slots(i)>0)call show_material_value(m%sky_field(i),trim(m%sky_text(i)))
            end do
        end associate
    end subroutine

    subroutine environment_map_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(environment_definition) :: item
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or..not.lighting_current(s))return
        item=s%document%scene%lights%environment
        item%image=merge(s%document%scene%lights%asset,0,index==1)
        call set_workspace_environment(s,item,error)
        if(len(error)>0)then
            call sync_material_strip(s)
            call s%status%showMessage(error,4500,warning=.true.)
        end if
    end subroutine

    subroutine import_environment(data)
        use forcad_studio_edit_history,only: document_undo_stamp
        use, intrinsic :: iso_fortran_env,only: int64
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(environment_definition) :: item
        character(:),allocatable :: path,error
        integer(int64) :: document,stamp

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        document=s%document%document_revision
        stamp=document_undo_stamp(s%document)
        path=QFileDialog_getOpenFileName('Import environment',filter='Radiance RGBE (*.hdr *.HDR)',parent=s%window)
        if(len_trim(path)==0.or..not.lighting_current(s))return
        if(document/=s%document%document_revision.or.stamp/=document_undo_stamp(s%document))return
        item=s%document%scene%lights%environment
        call set_workspace_environment(s,item,error,path=path)
        if(len(error)>0)call s%status%showMessage(error,4500,warning=.true.)
    end subroutine

    subroutine remove_environment_map(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(environment_definition) :: item
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        item=s%document%scene%lights%environment
        item%image=0
        call set_workspace_environment(s,item,error,remove_image=.true.)
        if(len(error)>0)call s%status%showMessage(error,4500,warning=.true.)
    end subroutine

    logical function lighting_number(s,text,value,expression) result(valid)
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(inout) :: text
        real(dp),intent(inout) :: value
        character(256),intent(out) :: expression
        real(dp) :: parsed

        valid=.true.
        if(parse_parameter_number(s%widgets%interval_validator,text,parsed))then
            value=parsed
            expression=''
        else
            if(index(text,'=')==1)text=trim(adjustl(text(2:)))
            valid=len(text)>0.and.len(text)<=len(expression)
            if(.not.valid)then
                call s%status%showMessage('Enter a number or an expression of up to 256 characters.',4500,warning=.true.)
                return
            end if
            expression=text
        end if
    end function

    subroutine build_sources(s)
        type(studio_t),intent(inout),target :: s
        type(QHBoxLayout) :: row
        integer :: i

        associate(m=>s%material)
            row=material_row(m%pages(7))
            call row%setSpacing(4)
            m%source=QComboBox()
            call m%source%setAccessibleName('Project light')
            call m%source%setFixedWidth(126)
            call m%source%currentIndexChanged%connect(select_source,s)
            call row%addWidget(m%source)
            m%source_add=QPushButton('+')
            call m%source_add%setAccessibleName('Add light')
            call set_status_hint(m%source_add,'Create a new light of the selected type.')
            call m%source_add%setFixedWidth(26)
            call m%source_add%clicked%connect(add_source,s)
            call row%addWidget(m%source_add)
            m%source_visible=QPushButton('')
            call m%source_visible%setAccessibleName('Show or hide light')
            call set_status_hint(m%source_visible,'Show or hide this light without changing its intensity.')
            call m%source_visible%setFixedWidth(26)
            call m%source_visible%clicked%connect(toggle_source,s)
            call row%addWidget(m%source_visible)
            m%source_remove=QPushButton('')
            call m%source_remove%setAccessibleName('Remove light')
            call set_status_hint(m%source_remove,'Remove the selected light from this project.')
            call m%source_remove%setIcon(line_icon(icon_delete))
            call m%source_remove%setFixedWidth(26)
            call m%source_remove%clicked%connect(remove_source,s)
            call row%addWidget(m%source_remove)
            m%source_group=QComboBox()
            call m%source_group%setAccessibleName('Light properties')
            call m%source_group%setFixedWidth(112)
            call m%source_group%currentIndexChanged%connect(source_group_changed,s)
            call row%addWidget(m%source_group)
            m%source_kind=QComboBox()
            call m%source_kind%setAccessibleName('Light type')
            call m%source_kind%addItems([character(11)::'Directional','Point','Spot','Rectangle','Disk'])
            call m%source_kind%setFixedWidth(118)
            call m%source_kind%currentIndexChanged%connect(source_option_changed,s)
            call row%addWidget(m%source_kind)
            m%source_name=QLineEdit(parent=m%pages(7))
            call m%source_name%setAccessibleName('Light name')
            call m%source_name%setPlaceholderText('Light name')
            call set_status_hint(m%source_name,'Rename the selected light. Each project light needs a unique name.')
            call tool_field(m%source_name)
            call m%source_name%setFixedWidth(120)
            call m%source_name%editingFinished%connect(source_name_changed,s)
            call row%addWidget(m%source_name)
            m%source_frame=QComboBox()
            call m%source_frame%setAccessibleName('Light coordinate frame')
            call set_status_hint(m%source_frame,'Coordinates follow this frame. Camera uses right, down and toward the eye from the target.')
            call m%source_frame%setFixedWidth(205)
            call m%source_frame%currentIndexChanged%connect(source_option_changed,s)
            call row%addWidget(m%source_frame)
            m%source_shadows=QCheckBox('Enabled',m%pages(7))
            call m%source_shadows%setAccessibleName('Cast shadows')
            call set_status_hint(m%source_shadows,'Trace direct shadows from this light. Translucent faces block light as solids.')
            call m%source_shadows%clicked%connect(shadow_changed,s)
            call row%addWidget(m%source_shadows)
            m%source_samples_label=QLabel('Samples')
            call row%addWidget(m%source_samples_label)
            m%source_samples=QLineEdit(parent=m%pages(7))
            call tool_field(m%source_samples)
            call m%source_samples%setFixedWidth(56)
            call m%source_samples%setAccessibleName('Shadow samples')
            call set_status_hint(m%source_samples,'Use 1 to 256 samples per area light. More samples smooth soft shadow edges.')
            call m%source_samples%editingFinished%connect(shadow_changed,s)
            call row%addWidget(m%source_samples)
            m%source_mask=QComboBox()
            call m%source_mask%setFixedWidth(205)
            call m%source_mask%addItems([character(18)::'None','Surfaces','Volumes','Surfaces + volumes', &
                'Meshes','Surfaces + meshes','Volumes + meshes','All'])
            call m%source_mask%currentIndexChanged%connect(source_option_changed,s)
            call row%addWidget(m%source_mask)
            do i=1,size(m%source_field)
                m%source_label(i)=QLabel('')
                call row%addWidget(m%source_label(i))
                m%source_field(i)=QLineEdit(parent=m%pages(7))
                call tool_field(m%source_field(i))
                call m%source_field(i)%editingFinished%connect(source_field_changed,s)
                call row%addWidget(m%source_field(i))
            end do
        end associate
    end subroutine

    ! Rebuild only the applicable property groups. Keep the current group across
    ! source changes whenever possible, including immediately after Undo.
    subroutine source_groups(combo,kind)
        type(QComboBox),intent(inout) :: combo
        integer,intent(in) :: kind
        character(:),allocatable :: group

        group=combo%currentText()
        call combo%clear()
        call combo%addItems([character(11)::'Source','Intensity','Linear RGB','Kelvin','Frame'])
        if(kind/=light_directional)call combo%addItem('Position')
        if(kind/=light_point)call combo%addItem('Direction')
        if(kind==light_rectangle)call combo%addItem('Up axis')
        if(kind==light_spot)call combo%addItem('Cone')
        if(kind==light_rectangle.or.kind==light_disk)call combo%addItem('Size')
        if(kind/=light_directional)call combo%addItem('Cutoff')
        call combo%addItems([character(10)::'Shadows','Cast by','Receive on','Tolerance'])
        if(group/='')call combo%setCurrentText(group)
    end subroutine

    subroutine sync_sources(s)
        type(studio_t),intent(inout) :: s
        integer :: i,first,id,kind
        logical :: active,shown,area
        character(:),allocatable :: group

        associate(m=>s%material,lights=>s%document%scene%lights,frames=>s%document%frames)
            first=0
            id=0
            call m%source%clear()
            do i=1,light_slots(lights)
                if(lights%items(i)%name=='')cycle
                if(first==0)first=i
                if(i==m%source_id)id=i
                call m%source%addItem(trim(lights%items(i)%name))
            end do
            if(id==0)id=first
            m%source_id=id
            active=id>0
            shown=.false.
            area=.false.
            if(active)then
                associate(item=>lights%items(id))
                    call m%source%setCurrentText(trim(item%name))
                    call set_status_hint(m%source,trim(item%name))
                    if(m%source_title/=item%name)call show_material_value(m%source_name,trim(item%name))
                    m%source_title=item%name
                    shown=item%value%visible
                    kind=item%value%kind
                    call m%source_kind%setCurrentIndex(kind-1)
                    call source_groups(m%source_group,kind)
                    area=kind==light_rectangle.or.kind==light_disk
                end associate
            else
                call m%source%addItem('No lights')
                call set_status_hint(m%source,'Choose a type and click + to create the first light.')
                m%source_title=''
                call m%source_group%clear()
                call m%source_group%addItem('Source')
            end if
            call m%source%setEnabled(active)
            call m%source_visible%setIcon(line_icon(merge(31,32,shown)))
            call m%source_visible%setVisible(active)
            call m%source_remove%setVisible(active)
            call m%source_group%setVisible(active)
            group=m%source_group%currentText()
            call m%source_kind%setVisible(group=='Source')
            call m%source_name%setVisible(group=='Source'.and.active)
            call m%source_frame%setVisible(group=='Frame')
            if(group=='Frame'.and.active)then
                call m%source_frame%clear()
                call m%source_frame%addItems([character(6)::'Camera','World'])
                do i=1,frames%count()
                    call m%source_frame%addItem('Frame · '//frames%name_at(i))
                end do
                call m%source_frame%setCurrentIndex(lights%items(id)%frame+1)
            end if
            call m%source_shadows%setVisible(group=='Shadows')
            call m%source_samples_label%setVisible(group=='Shadows'.and.area)
            call m%source_samples%setVisible(group=='Shadows'.and.area)
            call m%source_mask%setVisible(group=='Cast by'.or.group=='Receive on')
            if(active)then
                associate(v=>lights%items(id)%value)
                    select case(group)
                    case('Shadows')
                        call m%source_shadows%setChecked(v%shadows)
                        if(area)call show_material_value(m%source_samples,integer_text(v%samples))
                    case('Cast by','Receive on')
                        call m%source_mask%setAccessibleName('Shadows · '//group)
                        call m%source_mask%setCurrentIndex(merge(v%casters,v%receivers,group=='Cast by'))
                    case default
                        ! Other property groups display no shadow controls.
                    end select
                end associate
            end if
            call source_fields(s,group)
        end associate
    end subroutine

    subroutine source_fields(s,group)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: group
        character(16) :: labels(3)
        character(:),allocatable :: hint,text
        integer :: i,slot,kind,width
        real(dp) :: values(size(light_fields))
        integer :: fields(3)

        associate(m=>s%material,unit=>s%document%model_unit)
            fields=0
            kind=0
            values=0
            if(m%source_id>0)then
                associate(item=>s%document%scene%lights%items(m%source_id))
                    kind=item%value%kind
                    values=light_values(item)
                end associate
            end if
            labels=[character(16)::'X','Y','Z']
            select case(group)
            case('Intensity')
                fields(1)=14
                labels(1)='lx'
                if(kind==light_point.or.kind==light_spot)labels(1)='cd'
                if(kind==light_rectangle.or.kind==light_disk)labels(1)='cd/m²'
                hint='Nonnegative intensity. Set zero for no contribution.'
            case('Linear RGB')
                labels=[character(16)::'R','G','B']
                fields=[10,11,12]
                hint='Editing a color component switches from Kelvin to linear RGB.'
            case('Kelvin')
                labels(1)='K (0 = RGB)'
                fields(1)=13
                hint='Use 1000 to 40000 K in place of RGB. Set zero to restore RGB.'
            case('Position')
                fields=[1,2,3]
                hint=length_caption('Source position in the chosen frame',unit)
            case('Direction')
                fields=[4,5,6]
                hint='Direction of the emitted light in the chosen frame.'
            case('Up axis')
                fields=[7,8,9]
                hint='Vertical axis of the rectangle. Choose a vector independent of the light direction.'
            case('Cone')
                labels=[character(16)::'Inner °','Outer °','']
                fields(:2)=[15,16]
                hint='Spot half angles from the beam axis. Keep the inner angle at or below the outer angle and both below 90°.'
            case('Size')
                fields(1)=17
                labels(1)=length_caption('Diameter',unit)
                if(kind==light_rectangle)then
                    fields(2)=18
                    labels(1)=length_caption('W',unit)
                    labels(2)=length_caption('H',unit)
                end if
                hint='Full dimensions of the emitting surface.'
            case('Cutoff')
                fields(1)=19
                labels(1)=length_caption('Distance',unit)
                hint='Optional limit on inverse-square lighting. Zero leaves the light unbounded.'
            case('Shadows')
                hint='Enable cast shadows for this light. Use Size to change the softness of area lights.'
            case('Cast by','Receive on')
                hint='Choose which objects cast shadows for this light.'
                if(group=='Receive on')hint='Choose which objects receive shadows from this light.'
                call set_status_hint(m%source_mask,hint)
            case('Tolerance')
                fields(1)=20
                labels(1)=length_caption('Offset',unit)
                hint='Enter a nonnegative shadow tolerance. Zero uses automatic scale and precision.'
            case('Frame')
                hint='Choose the frame for the position and direction.'
            case default
                hint='Change the light type or name.'
            end select
            call set_status_hint(m%source_group,hint)
            select case(count(fields>0))
            case(1)
                width=140
            case(2)
                width=78
            case default
                width=65
            end select
            do i=1,size(fields)
                slot=fields(i)
                call m%source_label(i)%setVisible(slot>0)
                call m%source_field(i)%setVisible(slot>0)
                if(slot==0)cycle
                associate(item=>s%document%scene%lights%items(m%source_id))
                    text=number_text(values(slot))
                    call set_status_hint(m%source_field(i),hint//' '//trim(labels(i))//' = '//text//' · Enter a value or expression.')
                    if(item%expression(slot)/='')text='='//trim(item%expression(slot))
                end associate
                call m%source_label(i)%setText(trim(labels(i)))
                call m%source_field(i)%setAccessibleName(group//' · '//trim(labels(i)))
                call m%source_field(i)%setFixedWidth(width)
                if(m%source_slots(i)/=slot.or.m%source_text(i)/=text)call show_material_value(m%source_field(i),text)
                m%source_text(i)=text
            end do
            m%source_slots=fields
        end associate
    end subroutine

    subroutine select_source(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or..not.lighting_current(s))return
        s%material%source_id=light_id(s%document%scene%lights,s%material%source%currentText())
        call sync_material_strip(s)
    end subroutine

    subroutine source_group_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or..not.lighting_current(s))return
        call sync_material_strip(s)
    end subroutine

    subroutine apply_source(s,id,item,remove)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id
        type(light_definition),intent(in) :: item
        logical,intent(in) :: remove
        character(:),allocatable :: error

        call set_workspace_source(s,id,item,remove,error)
        if(len(error)>0)then
            call sync_material_strip(s)
            call s%status%showMessage(error,4500,warning=.true.)
        end if
    end subroutine

    subroutine add_source(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item
        integer :: i

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        associate(lights=>s%document%scene%lights)
            i=light_slots(lights)+1
            do
                item%name='Light '//integer_text(i)
                if(light_id(lights,item%name)==0)exit
                i=i+1
            end do
        end associate
        item%value%kind=s%material%source_kind%currentIndex()+1
        call s%material%source_group%setCurrentIndex(0)
        call apply_source(s,0,item,.false.)
    end subroutine

    subroutine remove_source(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s).or.s%material%source_id<=0)return
        call apply_source(s,s%material%source_id,item,.true.)
    end subroutine

    subroutine toggle_source(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item
        integer :: id

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        id=s%material%source_id
        if(id<=0)return
        item=s%document%scene%lights%items(id)
        item%value%visible=.not.item%value%visible
        call apply_source(s,id,item,.false.)
    end subroutine

    subroutine shadow_changed(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item
        integer :: id
        real(dp) :: samples
        logical :: valid

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        associate(m=>s%material)
            id=m%source_id
            if(id<=0.or.m%source_group%currentText()/='Shadows')return
            item=s%document%scene%lights%items(id)
            item%value%shadows=m%source_shadows%isChecked()
            if(m%source_samples%isVisible())then
                valid=parse_parameter_number(s%widgets%interval_validator,m%source_samples%text(),samples)
                if(valid)valid=samples>=1.and.samples<=max_area_samples.and.abs(anint(samples)-samples)<=0
                if(.not.valid)then
                    call s%status%showMessage('Enter a whole number from 1 to 256.',4500,warning=.true.)
                    call show_material_value(m%source_samples,integer_text(item%value%samples))
                    return
                end if
                item%value%samples=nint(samples)
            end if
            call apply_source(s,id,item,.false.)
        end associate
    end subroutine

    subroutine source_option_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item
        integer :: id

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or..not.lighting_current(s))return
        id=s%material%source_id
        if(id<=0)return
        item=s%document%scene%lights%items(id)
        select case(s%material%source_group%currentText())
        case('Frame')
            item%frame=index-1
        case('Cast by')
            item%value%casters=index
        case('Receive on')
            item%value%receivers=index
        case('Source')
            item%value%kind=index+1
        case default
            return
        end select
        call apply_source(s,id,item,.false.)
    end subroutine

    subroutine source_name_changed(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item
        character(:),allocatable :: name
        integer :: id

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        associate(m=>s%material)
            id=m%source_id
            if(id<=0.or..not.m%source_name%isVisible())return
            name=trim(adjustl(m%source_name%text()))
            if(name==m%source_title)return
            item=s%document%scene%lights%items(id)
            if(len(name)>len(item%name))then
                call s%status%showMessage('Use a name of at most 64 characters.',4500,warning=.true.)
            else
                item%name=name
                call apply_source(s,id,item,.false.)
            end if
            call show_material_value(m%source_name,trim(m%source_title))
        end associate
    end subroutine

    subroutine source_field_changed(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(light_definition) :: item
        character(:),allocatable :: text
        integer :: i,id,slot
        real(dp) :: values(size(light_fields))

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.lighting_current(s))return
        associate(m=>s%material)
            id=m%source_id
            if(id<=0)return
            do i=1,size(m%source_field)
                if(.not.m%source_field(i)%isVisible())cycle
                text=trim(adjustl(m%source_field(i)%text()))
                if(text/=m%source_text(i))exit
            end do
            if(i>size(m%source_field))return
            slot=m%source_slots(i)
            if(slot==0)return
            item=s%document%scene%lights%items(id)
            values=light_values(item)
            if(.not.lighting_number(s,text,values(slot),item%expression(slot)))then
                call show_material_value(m%source_field(i),trim(m%source_text(i)))
                return
            end if
            call set_light_values(item,values)
            if(slot>=10.and.slot<=12)then
                item%value%temperature=0
                item%expression(13)=''
            end if
            call apply_source(s,id,item,.false.)
            call show_material_value(m%source_field(i),trim(m%source_text(i)))
        end associate
    end subroutine

end submodule forcad_studio_ui_lighting
