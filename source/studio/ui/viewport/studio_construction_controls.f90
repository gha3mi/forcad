module studio_construction_controls
    use qt,only: QWidget,QHBoxLayout,QLabel,QLineEdit,QComboBox,QSpinBox,QPushButton,QCheckBox
    use qt_core,only: qt_slot
    use forcad,only: coordinate_frame
    use studio_state,only: studio_t,dp
    use studio_signals,only: connect_notification
    use studio_commands,only: extrude_command,revolve_command,sweep_command,loft_command,mirror_command, &
        linear_pattern_command,circular_pattern_command,fillet_command,chamfer_command
    use studio_selection,only: pick_face
    use studio_construction_dialog,only: construction_target_label,construction_choices,axis_maps,map_labels
    use studio_construction,only: profile_dimension
    use studio_multipatch_collection,only: count_multipatches,multipatch_contains
    use studio_units,only: model_length,length_caption
    use studio_presentation_text,only: integer_text,number_text
    use studio_status_hints,only: set_status_hint
    use studio_icons,only: line_icon,icon_clear_selection
    use,intrinsic :: ieee_arithmetic,only: ieee_is_finite
    implicit none(type,external)
    private
    public :: build_parameters,setup_parameters,read_axis,profile_added,read_profile_settings,input_value,profile_settings

    type :: profile_settings
        type(coordinate_frame),allocatable :: placement
        real(dp),allocatable :: tolerance,reference(:),attachment(:),parameters(:)
        integer,allocatable :: degree,orientations(:,:)
        integer :: group=0
    end type

contains
    subroutine build_parameters(s,header,changed,finish)
        type(studio_t),target,intent(inout) :: s
        type(QHBoxLayout),intent(inout) :: header
        procedure(qt_slot) :: changed,finish
        type(QHBoxLayout) :: row

        associate(t=>s%tool)
            t%parameters=QWidget(t%bar)
            row=QHBoxLayout(t%parameters)
            call row%setContentsMargins(0,0,0,0)
            call row%setSpacing(6)
            t%remove_source=QPushButton('',t%parameters)
            call t%remove_source%setIcon(line_icon(icon_clear_selection))
            call t%remove_source%setFixedWidth(30)
            call t%remove_source%setAccessibleName('Clear picks')
            call set_status_hint(t%remove_source,'Clear picked profiles')
            call row%addWidget(t%remove_source)
            call t%remove_source%clicked%connect(clear_sources,s)
            call t%remove_source%clicked%connect(changed,s)
            t%all_corners=QPushButton('All corners',t%parameters)
            call row%addWidget(t%all_corners)
            call t%all_corners%clicked%connect(select_corners,s)
            call t%all_corners%clicked%connect(changed,s)
            t%asymmetric=QCheckBox('Outgoing setback',t%parameters)
            call row%addWidget(t%asymmetric)
            call connect_notification(t%asymmetric%toggled,changed,s)
            call add_number(row,t%parameters,t%outgoing,'Outgoing setback')
            t%parameter_frame=QLabel('',t%parameters)
            call t%parameter_frame%setMaximumWidth(110)
            call row%addWidget(t%parameter_frame)
            call add_choice(t%sweep_mode,'Sweep orientation')
            call t%sweep_mode%setMinimumWidth(146)
            call t%sweep_mode%addItem('Keep orientation')
            call t%sweep_mode%addItem('Minimum twist')
            call t%sweep_mode%addItem('Fixed reference')
            t%tolerance_label=QLabel('',t%parameters)
            call row%addWidget(t%tolerance_label)
            call add_number(row,t%parameters,t%tolerance,'Follow tolerance')
            call t%tolerance%setFixedWidth(76)
            call add_choice(t%axis,'Direction in working frame')
            call add_xyz(t%vector_row,t%axis_vector,'Direction')
            t%attach=QCheckBox('Attach at',t%parameters)
            call row%addWidget(t%attach)
            call connect_notification(t%attach%toggled,changed,s)
            t%point_label=QLabel('',t%parameters)
            call row%addWidget(t%point_label)
            call add_xyz(t%origin_row,t%axis_origin,'Point')
            call add_choice(t%spacing,'Pattern spacing')
            call t%spacing%setMinimumWidth(116)
            t%reverse=QCheckBox('Reverse',t%parameters)
            call row%addWidget(t%reverse)
            call connect_notification(t%reverse%toggled,changed,s)
            call add_choice(t%assembly,'Extrusion result')
            call t%assembly%setMaximumWidth(240)
            t%degree_label=QLabel('Degree',t%parameters)
            call row%addWidget(t%degree_label)
            t%degree=QSpinBox(t%parameters)
            call t%degree%setRange(0,huge(1))
            call set_status_hint(t%degree,'Set the loft degree to zero for automatic selection.')
            call t%degree%setFixedWidth(58)
            call t%degree%setAccessibleName('Loft degree')
            call row%addWidget(t%degree)
            call connect_notification(t%degree%valueChanged,changed,s)
            t%match_sections=QCheckBox('Match',t%parameters)
            call set_status_hint(t%match_sections,'Match knots and degrees')
            call row%addWidget(t%match_sections)
            call connect_notification(t%match_sections%toggled,changed,s)
            t%section=QComboBox(t%parameters)
            call t%section%setFixedWidth(136)
            call t%section%setAccessibleName('Loft section in pick order')
            call row%addWidget(t%section)
            call t%section%currentIndexChanged%connect(select_section,s)
            call connect_notification(t%section%currentIndexChanged,changed,s)
            call add_choice(t%orientation,'Section axes')
            t%custom_spacing=QCheckBox('Parameter',t%parameters)
            call row%addWidget(t%custom_spacing)
            call connect_notification(t%custom_spacing%toggled,changed,s)
            call add_number(row,t%parameters,t%section_value,'Section parameter')
            t%place_xy=QCheckBox('Place in frame',t%bar)
            call set_status_hint(t%place_xy,'Interpret the profile in the XY plane of the working frame.')
            call header%addWidget(t%place_xy)
            call connect_notification(t%place_xy%toggled,changed,s)
            call header%addWidget(t%parameters)
            call t%parameters%hide()
        end associate
    contains
        subroutine add_choice(choice,caption)
            type(QComboBox),intent(out) :: choice
            character(*),intent(in) :: caption
            choice=QComboBox(s%tool%parameters)
            call choice%setAccessibleName(caption)
            call row%addWidget(choice)
            call connect_notification(choice%currentIndexChanged,changed,s)
        end subroutine

        subroutine add_number(layout,parent,field,caption)
            type(QHBoxLayout),intent(inout) :: layout
            type(QWidget),intent(in) :: parent
            type(QLineEdit),intent(out) :: field
            character(*),intent(in) :: caption
            field=QLineEdit(parent=parent)
            call field%setAccessibleName(caption)
            call field%setMinimumWidth(42)
            call field%setMaximumWidth(80)
            call layout%addWidget(field,1)
            call connect_notification(field%textChanged,changed,s)
            call field%returnPressed%connect(finish,s%callback)
        end subroutine

        subroutine add_xyz(group,fields,caption)
            type(QWidget),intent(out) :: group
            type(QLineEdit),intent(out) :: fields(3)
            character(*),intent(in) :: caption
            type(QHBoxLayout) :: xyz
            character(*),parameter :: axes='XYZ'
            integer :: j
            group=QWidget(s%tool%parameters)
            xyz=QHBoxLayout(group)
            call xyz%setContentsMargins(0,0,0,0)
            call xyz%setSpacing(4)
            do j=1,3
                call xyz%addWidget(QLabel(axes(j:j),group))
                call add_number(xyz,group,fields(j),caption//' '//axes(j:j))
            end do
            call row%addWidget(group)
        end subroutine
    end subroutine

    subroutine setup_parameters(s)
        type(studio_t),intent(inout) :: s
        integer :: i,cmd
        logical :: loft,sweep,profile
        associate(t=>s%tool)
            t%sync=.true.
            cmd=t%command
            loft=cmd==loft_command
            sweep=cmd==sweep_command
            profile=cmd<=loft_command
            if(profile)call list_profiles(s)
            call t%remove_source%setVisible(profile)
            call t%remove_source%setEnabled(.false.)
            call t%all_corners%setVisible(cmd>=fillet_command)
            call t%all_corners%setEnabled(.false.)
            call t%asymmetric%setVisible(cmd==chamfer_command)
            call t%asymmetric%setChecked(.false.)
            call t%outgoing%setText('1')
            call t%parameter_frame%setText(s%document%frames%name_at(s%document%frames%active))
            call t%parameter_frame%setVisible(.not.loft.and.cmd<fillet_command)
            call t%axis%clear()
            if(cmd==extrude_command)call t%axis%addItem('Auto normal')
            if(cmd==mirror_command)then
                call t%axis%addItem('YZ plane')
                call t%axis%addItem('XZ plane')
                call t%axis%addItem('XY plane')
            else
                call t%axis%addItem('X axis')
                call t%axis%addItem('Y axis')
                call t%axis%addItem('Z axis')
            end if
            call t%axis%addItem('Custom')
            if(cmd/=extrude_command)call t%axis%setCurrentIndex(merge(0,2,cmd==linear_pattern_command))
            call t%axis%setMinimumWidth(merge(106,122,sweep))
            t%default_axis=t%frame%axes(:,merge(1,3,cmd==linear_pattern_command))
            t%reference_origin=t%frame%origin
            do i=1,3
                call t%axis_origin(i)%setText('0')
                call t%axis_vector(i)%setText(merge('1','0',i==merge(1,3,cmd==linear_pattern_command)))
            end do
            call t%point_label%setText(length_caption('Through',t%unit))
            call t%spacing%clear()
            call t%spacing%addItem('Step')
            call t%spacing%addItem('Total extent')
            if(cmd==circular_pattern_command)call t%spacing%addItem('Full circle')
            call t%spacing%setVisible(cmd==linear_pattern_command.or.cmd==circular_pattern_command)
            call t%reverse%setChecked(.false.)
            call t%sweep_mode%setVisible(sweep)
            call t%sweep_mode%setCurrentIndex(0)
            call t%attach%setVisible(sweep)
            call t%attach%setChecked(.false.)
            call t%tolerance_label%setText(length_caption('Tolerance',t%unit))
            call t%tolerance%setText('0.01')
            call t%degree_label%setVisible(loft)
            call t%degree%setVisible(loft)
            call t%degree%setValue(0)
            call t%match_sections%setVisible(loft)
            call t%match_sections%setChecked(.true.)
            call t%custom_spacing%setVisible(loft)
            call t%custom_spacing%setChecked(.false.)
            call t%section%clear()
            call t%orientation%clear()
            call t%section_value%hide()
            call t%place_xy%setVisible(profile.and.s%document%frames%active>0)
            call t%place_xy%setChecked(.false.)
            call t%place_xy%setEnabled(.true.)
            call t%assembly%clear()
            call t%assembly%addItem('New patch')
            call t%assembly%hide()
            t%assembly_ids=[0]
            t%section_maps=[integer::]
            t%section_values=[real(dp)::]
            call display_parameters(s)
            t%sync=.false.
        end associate
    end subroutine

    subroutine list_profiles(s)
        use studio_selection,only: selection_target_t
        type(studio_t),intent(inout) :: s
        type(selection_target_t),allocatable :: curves(:),surfaces(:)
        integer :: first,i

        first=merge(1,3,s%document%show_templates)
        associate(t=>s%tool,patches=>s%document%patches)
            curves=construction_choices(patches,s%selection,first,1)
            surfaces=construction_choices(patches,s%selection,first,2)
            t%profile_choices=[curves,surfaces]
            call t%profile_pick%clear()
            call t%profile_pick%addItem('Choose by name')
            do i=1,size(t%profile_choices)
                call t%profile_pick%addItem(construction_target_label(patches,t%profile_choices(i)))
            end do
        end associate
    end subroutine

    subroutine display_parameters(s)
        type(studio_t),intent(inout) :: s
        logical :: axis,point,sweep,full
        associate(t=>s%tool)
            sweep=t%command==sweep_command
            call t%profile_pick%setVisible(t%profile_pick%count()>1.and.t%command<=loft_command.and. &
                (size(t%sources)==0.or.t%command==loft_command.or.(sweep.and.size(t%sources)==1)))
            call t%section%setVisible(t%command==loft_command.and.size(t%sources)>0)
            call t%orientation%setVisible(t%command==loft_command.and.size(t%sources)>0)
            axis=any(t%command==[extrude_command,revolve_command,mirror_command,linear_pattern_command,circular_pattern_command])
            if(sweep)axis=t%sweep_mode%currentIndex()==2
            point=any(t%command==[revolve_command,mirror_command,circular_pattern_command])
            call t%outgoing%setVisible(t%asymmetric%isChecked())
            call t%axis%setVisible(axis)
            call t%reference%setVisible(axis.and.size(t%sources)>0)
            call t%pick_points%setVisible(axis.and.size(t%sources)>0)
            call t%vector_row%setVisible(axis.and.t%axis%currentIndex()==t%axis%count()-1)
            call t%point_label%setVisible(point)
            call t%origin_row%setVisible(point.or.(sweep.and.t%attach%isChecked()))
            call t%tolerance%setVisible(sweep.and.t%sweep_mode%currentIndex()>0)
            call t%tolerance_label%setVisible(sweep.and.t%sweep_mode%currentIndex()>0)
            full=t%command==circular_pattern_command.and.t%spacing%currentIndex()==2
            call t%reverse%setVisible(full)
            call t%value%setEnabled(.not.full)
            if(t%command==circular_pattern_command)call t%value%setVisible(.not.full.and.size(t%sources)>0)
            if(t%command==loft_command)then
                call t%orientation%setEnabled(t%match_sections%isChecked())
                call t%section_value%setVisible(t%custom_spacing%isChecked().and.size(t%sources)>0)
            end if
            if(t%command==extrude_command)call t%place_xy%setEnabled(t%assembly%currentIndex()<=0)
            if(t%command==loft_command)call t%custom_spacing%setEnabled(size(t%sources)>0)
        end associate
    end subroutine

    subroutine read_axis(s)
        type(studio_t),intent(inout) :: s
        real(dp) :: vector(3),point(3)
        integer :: i,axis
        associate(t=>s%tool)
            call display_parameters(s)
            t%axis_valid=.false.
            if(any(t%command==[revolve_command,mirror_command,circular_pattern_command]).or.t%attach%isChecked())then
                do i=1,3
                    if(.not.input_value(t%axis_origin(i),point(i)))return
                end do
                t%reference_origin=t%frame%point_to_world(model_length(point,s%document%model_unit,t%unit))
            end if
            if(t%command/=loft_command.and.t%command<fillet_command)then
                axis=t%axis%currentIndex()+1
                if(t%command==extrude_command)axis=axis-1
                select case(axis)
                case(0)
                    t%direction=t%default_axis
                case(1:3)
                    t%direction=t%frame%axes(:,axis)
                case default
                    do i=1,3
                        if(.not.input_value(t%axis_vector(i),vector(i)))return
                    end do
                    if(maxval(abs(vector))==0)return
                    vector=vector/maxval(abs(vector))
                    t%direction=t%frame%vector_to_world(vector/norm2(vector))
                end select
            end if
            t%axis_valid=.true.
        end associate
    end subroutine

    subroutine clear_sources(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                t%sync=.true.
                t%picking_reference=.false.
                t%sources=t%sources(:0)
                t%section_maps=[integer::]
                t%section_values=[real(dp)::]
                call t%section%clear()
                call t%orientation%clear()
                call t%assembly%setCurrentIndex(0)
                call t%assembly%hide()
                call t%value%hide()
                call t%prompt%setText(t%name//' · Pick profile')
                call t%remove_source%setEnabled(.false.)
                t%sync=.false.
                call s%surface%setFocus()
            end associate
        end select
    end subroutine

    subroutine select_corners(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(.not.allocated(t%corner_ids))return
                if(size(t%chosen)==size(t%corner_ids))then
                    t%chosen=[integer::]
                else
                    t%chosen=t%corner_ids
                    t%reference_origin=t%corner_points(:,size(t%corner_ids))
                end if
            end associate
        end select
    end subroutine

    subroutine profile_added(s)
        type(studio_t),intent(inout) :: s
        integer :: i,n
        associate(t=>s%tool,d=>s%document)
            t%sync=.true.
            n=size(t%sources)
            call t%remove_source%setEnabled(.true.)
            select case(t%command)
            case(extrude_command)
                t%default_axis=t%direction
                call t%assembly%clear()
                call t%assembly%addItem('New patch')
                t%assembly_ids=[0]
                associate(p=>t%sources(1))
                    if(p%rank==3.and.p%feature==pick_face)then
                        do i=1,count_multipatches(d%multipatches)
                            if(.not.multipatch_contains(d%multipatches,i,3,p%id))cycle
                            call t%assembly%addItem('Extend '//d%multipatches%groups(i)%definition%name)
                            t%assembly_ids=[t%assembly_ids,i]
                        end do
                    end if
                end associate
                call t%assembly%setVisible(size(t%assembly_ids)>1)
            case(loft_command)
                if(n==1)then
                    if(profile_dimension(t%sources(1))==1)then
                        call t%orientation%addItem('U')
                        call t%orientation%addItem('−U')
                    else
                        do i=1,size(map_labels)
                            call t%orientation%addItem(trim(map_labels(i)))
                        end do
                    end if
                end if
                t%section_maps=[t%section_maps,1]
                t%section_values=[t%section_values,real(n-1,dp)]
                call t%section%addItem(integer_text(n)//' · '//construction_target_label(d%patches,t%sources(n)))
                call t%section%setCurrentIndex(n-1)
                call t%orientation%setCurrentIndex(0)
                call t%section_value%setText(number_text(t%section_values(n)))
            case default
                continue
            end select
            t%sync=.false.
        end associate
    end subroutine

    subroutine select_section(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.index<0)return
                t%sync=.true.
                call t%orientation%setCurrentIndex(t%section_maps(index+1)-1)
                call t%section_value%setText(number_text(t%section_values(index+1)))
                t%sync=.false.
            end associate
        end select
    end subroutine

    logical function read_profile_settings(s,settings) result(valid)
        type(studio_t),intent(inout) :: s
        type(profile_settings),intent(out) :: settings
        integer :: i,n,rank
        real(dp) :: tolerance,parameter
        valid=.false.
        call read_axis(s)
        associate(t=>s%tool)
            if(.not.t%axis_valid.or.t%value%boolProperty('invalidInput'))return
            if(t%place_xy%isChecked().and.t%place_xy%isEnabled())settings%placement=t%frame
            n=size(t%sources)
            if(n==0)return
            select case(t%command)
            case(extrude_command)
                settings%group=t%assembly_ids(t%assembly%currentIndex()+1)
            case(sweep_command)
                if(t%attach%isChecked())settings%attachment=t%reference_origin
                if(t%sweep_mode%currentIndex()>0)then
                    if(.not.input_value(t%tolerance,tolerance))return
                    if(tolerance<=0)return
                    settings%tolerance=model_length(tolerance,s%document%model_unit,t%unit)
                    if(t%sweep_mode%currentIndex()==2)settings%reference=t%direction
                end if
            case(loft_command)
                if(t%degree%value()>0)settings%degree=t%degree%value()
                i=t%section%currentIndex()+1
                t%section_maps(i)=t%orientation%currentIndex()+1
                if(t%match_sections%isChecked().and.any(t%section_maps/=1))then
                    rank=profile_dimension(t%sources(1))
                    settings%orientations=axis_maps(:rank,t%section_maps)
                end if
                if(t%custom_spacing%isChecked())then
                    if(.not.input_value(t%section_value,parameter))return
                    t%section_values(i)=parameter
                    settings%parameters=t%section_values
                end if
            case default
                continue
            end select
            valid=.true.
        end associate
    end function

    logical function input_value(field,value) result(valid)
        type(QLineEdit),intent(in) :: field
        real(dp),intent(out) :: value
        character(:),allocatable :: text
        integer :: status,comma,i

        valid=.false.
        text=trim(adjustl(field%text()))
        if(len(text)==0.or.verify(text,'0123456789-+.,eEdD')/=0)return
        ! A list-directed read accepts 1+2 as 1E+2. Leave arithmetic to Core.
        do i=2,len(text)
            if(index('+-',text(i:i))>0.and.index('eEdD',text(i-1:i-1))==0)return
        end do
        comma=index(text,',')
        if(comma>0)then
            text(comma:comma)='.'
            if(index(text,',')>0)return
        end if
        read(text,*,iostat=status,decimal='point')value
        if(status==0)valid=ieee_is_finite(value)
    end function

end module studio_construction_controls
