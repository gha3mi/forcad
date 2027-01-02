module forcad_studio_canvas_features
    use forcad_render, only: camera_t => camera
    use qt,only: QPainter,QColor,QPen,QIcon
    use forcad_studio_state,only: studio_t,dp
    use fordebug,only: debug
    use forcad_studio_diagnostics,only: show_studio_diagnostic,clear_studio_diagnostic
    use forcad_core, only: pattern_full, pattern_extent, rk, pattern_t => pattern
    use forcad_studio_create_controls,only: read_axis,input_value
    use forcad_studio_commands,only: mirror_command,linear_pattern_command,circular_pattern_command,fillet_command,chamfer_command
    use forcad_studio_selection,only: selection_target_t,selection_set_t,selection_patch,selection_control,pick_edge,pick_face,pick_vertex
    use forcad_studio_patterns,only: pattern_names,prepare_pattern_draft
    use forcad_studio_boundary_ops,only: boundary_corners,publish_boundary_feature,annotate_boundary_draft
    use forcad_studio_create_draft,only: prepare_single_draft
    use forcad_studio_construction,only: resolve_pattern_reference,selected_pattern_sources,next_primitive_name
    use forcad_studio_patch,only: single_patch_controls
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_assembly, only: multipatch_join
    use forcad_studio_viewport_scene,only: pick_scene_patch,viewport_patch_target
    use forcad_studio_viewport_camera,only: prepare_camera
    use forcad_studio_viewport_shapes,only: draw_dot
    use forcad_studio_units,only: display_length,model_length,length_caption
    use forcad_studio_labels,only: number_text,integer_text
    use forcad_studio_status_hints,only: set_status_hint
    use forcad_studio_icons,only: line_icon,icon_box_selection,icon_clear_selection
    implicit none(type,external)
    private
    public :: canvas_feature,start_feature,update_feature,press_feature,move_feature,paint_feature_handles,pick_reference
contains
    pure logical function canvas_feature(command)
        integer,intent(in) :: command
        canvas_feature=any(command==[mirror_command,linear_pattern_command,circular_pattern_command,fillet_command,chamfer_command])
    end function

    subroutine start_feature(s)
        type(studio_t),intent(inout) :: s
        type(selection_set_t) :: sources
        integer :: i
        associate(t=>s%tool)
            t%picking_reference=.false.
            t%reference_origin=t%frame%origin
            t%direction=t%frame%axes(:,1)
            t%amount=1
            if(t%command<=circular_pattern_command)then
                t%name=trim(pattern_names(t%command-mirror_command+1))
                if(t%command==circular_pattern_command)t%amount=45
                if(t%command/=linear_pattern_command)t%direction=t%frame%axes(:,3)
                if(t%command==mirror_command)t%amount=0
                if(s%selection%count()>0)then
                    call selected_pattern_sources(s%selection%items(),[selection_target_t::],sources)
                    if(sources%count()>0)call sources%move_to(t%sources)
                end if
                if(t%command/=mirror_command)then
                    call t%copies_label%show()
                    call t%copies%show()
                end if
                t%sync=.true.
                call t%copies%setValue(1)
                t%sync=.false.
            else
                if(t%command==fillet_command)then
                    t%name='Fillet'
                else
                    t%name='Chamfer'
                end if
                t%sync=.true.
                call t%object_name%setText(next_primitive_name(t%name,s%document%patches))
                call t%object_name%setProperty('cursorPosition',0)
                t%sync=.false.
                do i=1,s%selection%count()
                    associate(p=>s%selection%at(i))
                        if(p%rank/=1.or.(p%category/=selection_patch.and.p%category/=selection_control))cycle
                        if(size(t%sources)==0)call set_corner_source(s,p%id)
                        if(p%category==selection_control.and.size(t%sources)>0)then
                            if(t%sources(1)%id==p%id.and.any(t%corner_ids==p%item))call toggle_corner(s,p%item)
                        end if
                    end associate
                end do
            end if
            t%sync=.true.
            call t%value%setText(number_text(t%amount))
            t%sync=.false.
            call update_feature(s)
        end associate
    end subroutine

    subroutine show_feature_input(s)
        type(studio_t),intent(inout) :: s
        character(:),allocatable :: label,caption
        character(:),allocatable :: action
        logical :: total,all_selected
        type(QIcon) :: icon
        associate(t=>s%tool)
            if(t%command>=fillet_command)then
                all_selected=.false.
                if(allocated(t%chosen))all_selected=size(t%chosen)==size(t%corner_ids)
                action=trim(merge('Clear corners     ','Select all corners',all_selected))
                if(t%all_corners%accessibleName()/=action)then
                    icon=line_icon(merge(icon_clear_selection,icon_box_selection,all_selected))
                    call t%all_corners%setIcon(icon)
                    call icon%delete()
                    call t%all_corners%setAccessibleName(action)
                    call set_status_hint(t%all_corners,action)
                end if
            end if
            if(size(t%sources)==0)then
                call t%prompt%setText('Pick source')
                return
            end if
            total=t%spacing%currentIndex()==1
            select case(t%command)
            case(mirror_command)
                label=length_caption('Plane offset',t%unit)
                caption='Mirror · '//length_caption('Offset',t%unit)
            case(linear_pattern_command)
                label=length_caption(merge('Total distance','Step distance ',total),t%unit)
                caption='Linear'
            case(circular_pattern_command)
                label=trim(merge('Total angle','Step angle ',total))//' °'
                caption='Circular'
            case default
                label=length_caption('Radius',t%unit)
                if(t%command==chamfer_command)then
                    label=length_caption('Setback',t%unit)
                    if(t%asymmetric%isChecked())label=length_caption('Incoming',t%unit)
                end if
                caption='Pick corners · '//label
                if(size(t%chosen)>0)caption=integer_text(size(t%chosen))//' selected · '//label
            end select
            call t%value%setAccessibleName(label)
            if(any(t%command==[linear_pattern_command,circular_pattern_command]))then
                call set_status_hint(t%value,label//' · Enter a value or =Parameter for linked features.')
            else
                call set_status_hint(t%value,label//' · Enter to finish · Esc to exit')
            end if
            call t%value%setVisible(t%value%isEnabled())
            call t%prompt%setText(caption)
        end associate
    end subroutine

    subroutine set_corner_source(s,id)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id
        type(single_patch_controls) :: c
        type(selection_target_t) :: p
        p=selection_target_t(selection_patch,id,1)
        associate(t=>s%tool)
            t%corner_ids=boundary_corners(s%document%patches,p)
            if(size(t%corner_ids)==0)then
                call s%status%showMessage('Pick a profile with a corner between two straight segments.',4000)
                return
            end if
            call s%document%patches%read_controls(1,c,id)
            if(.not.c%valid)return
            t%corner_points=c%points(:,t%corner_ids)
            t%sources=[p]
            t%chosen=[integer::]
            call t%all_corners%setEnabled(.true.)
        end associate
    end subroutine

    subroutine toggle_corner(s,id)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id
        integer :: j
        associate(t=>s%tool)
            if(any(t%chosen==id))then
                t%chosen=pack(t%chosen,t%chosen/=id)
            else
                t%chosen=[t%chosen,id]
            end if
            if(size(t%chosen)>0)then
                j=findloc(t%corner_ids,t%chosen(size(t%chosen)),dim=1)
                t%reference_origin=t%corner_points(:,j)
            end if
        end associate
    end subroutine

    subroutine update_feature(s)
        type(studio_t),intent(inout) :: s
        type(pattern_t) :: pattern
        type(studio_native_patch) :: candidate
        type(debug) :: issue
        integer :: kind,id,mode
        real(rk),allocatable :: trims(:,:,:)
        real(rk) :: outgoing,literal
        character(:),allocatable :: error,name,parameter
        associate(t=>s%tool)
            if(allocated(t%feature_draft))deallocate(t%feature_draft)
            t%ready=.false.
            call s%surface%QtfWidget%update()
            call read_axis(s)
            call show_feature_input(s)
            if(.not.t%axis_valid)return
            if(t%value%isEnabled().and.t%value%boolProperty('invalidInput'))return
            if(size(t%sources)==0)return
            if(t%command<=circular_pattern_command)then
                pattern%mode=t%command-mirror_command+1
                pattern%copies=t%copies%value()
                select case(t%spacing%currentIndex())
                case(1)
                    pattern%spacing=pattern_extent
                case(2)
                    pattern%spacing=pattern_full
                case default
                    continue
                end select
                pattern%direction=t%direction
                pattern%origin=t%reference_origin
                select case(t%command)
                case(mirror_command)
                    pattern%copies=1
                    pattern%origin=pattern%origin+t%direction*model_length(t%amount,s%document%model_unit,t%unit)
                case(linear_pattern_command)
                    pattern%direction=pattern%displacement(t%direction,model_length(t%amount,s%document%model_unit,t%unit))
                case default
                    if(pattern%spacing==pattern_full)then
                        pattern%rotation=merge(-2*acos(-1.0_rk),2*acos(-1.0_rk),t%reverse%isChecked())
                    else
                        pattern%rotation=t%amount*(acos(-1.0_rk)/180.0_rk)
                    end if
                end select
                parameter=''
                if(t%command/=mirror_command.and.pattern%spacing/=pattern_full)then
                    if(.not.input_value(t%value,literal))parameter=t%value%text()
                end if
                call prepare_pattern_draft(s%document,t%sources,pattern,t%feature_draft,error,issue,parameter=parameter)
                if(issue%has_error())then
                    call show_studio_diagnostic(s,issue,3000,'construct',error)
                    return
                end if
                call clear_studio_diagnostic(s,'construct')
            else
                if(size(t%chosen)==0)then
                    call clear_studio_diagnostic(s,'construct')
                    return
                end if
                name=trim(adjustl(t%object_name%text()))
                if(len(name)==0)return
                outgoing=t%amount
                if(t%asymmetric%isChecked())then
                    if(.not.input_value(t%outgoing,outgoing))return
                end if
                mode=t%command-fillet_command+3
                call publish_boundary_feature(s%document%patches,mode,t%sources,t%chosen(1), &
                    model_length(t%amount,s%document%model_unit,t%unit),name,kind,id,error, &
                    corners=t%chosen,candidate=candidate,trim_points=trims, &
                    second_distance=model_length(outgoing,s%document%model_unit,t%unit),diagnostic=issue)
                if(issue%has_error())then
                    call show_studio_diagnostic(s,issue,3000,'construct')
                    return
                end if
                call clear_studio_diagnostic(s,'construct')
                if(len(error)==0)call prepare_single_draft(t%feature_draft,candidate,name,0,multipatch_join(),error)
                if(len(error)==0)call annotate_boundary_draft(t%feature_draft,mode,[integer::],reshape([integer::],[0,0]),trims,corner_ids=t%chosen)
            end if
            if(len(error)>0)then
                if(allocated(t%feature_draft))deallocate(t%feature_draft)
                call s%status%showMessage(error,3000)
                return
            end if
            if(allocated(t%feature_draft))t%ready=t%feature_draft%ready
        end associate
    end subroutine

    subroutine handle_positions(s,c,base,handle,direction)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: c
        real(dp),intent(out) :: base(2),handle(2),direction(2)
        real(dp) :: q(3),length,offset
        associate(t=>s%tool)
            q=c%project(t%reference_origin)
            base=q(:2)
            direction=matmul(c%basis(:2,:),t%direction)
            length=norm2(direction)
            if(length<0.18_dp)then
                direction=[0.0_dp,-1.0_dp]
            else
                direction=direction/length
            end if
            if(t%command==circular_pattern_command)then
                handle=base+42*[cosd(t%amount),-sind(t%amount)]
            else
                offset=model_length(t%amount,s%document%model_unit,t%unit)*c%scale*max(0.18_dp,length)
                handle=base+(offset+sign(17.0_dp,offset))*direction
            end if
        end associate
    end subroutine

    subroutine press_feature(s,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(camera_t) :: c
        real(dp) :: q(3),base(2),handle(2),direction(2),dist,best
        integer :: kind,id,j,near
        if(.not.prepare_camera(s,c))return
        associate(t=>s%tool)
            if(size(t%sources)==0)then
                call pick_scene_patch(s,x,y,kind,id)
                if(id==0)return
                if(t%command>=fillet_command)then
                    if(kind/=1)return
                    call set_corner_source(s,id)
                else
                    t%sources=[viewport_patch_target(s,kind,id)]
                end if
            else
                call handle_positions(s,c,base,handle,direction)
                if(norm2(handle-[x,y])<=12.and.t%ready.and.t%value%isEnabled())then
                    t%drag=.true.
                    t%press=[x,y]
                    t%start_amount=t%amount
                    return
                end if
                if(t%command<fillet_command)then
                    call pick_reference(s,x,y)
                    call update_feature(s)
                    return
                end if
                best=12
                near=0
                do j=1,size(t%corner_ids)
                    q=c%project(t%corner_points(:,j))
                    dist=norm2(q(:2)-[x,y])
                    if(dist>=best)cycle
                    best=dist
                    near=j
                end do
                if(near==0)return
                call toggle_corner(s,t%corner_ids(near))
            end if
            call update_feature(s)
        end associate
    end subroutine

    subroutine pick_reference(s,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(selection_target_t) :: p
        real(dp) :: origin(3),axis(3)
        integer :: kind,id,element,number,filter
        character(:),allocatable :: error
        associate(t=>s%tool)
            filter=merge(pick_face,pick_edge,t%command==mirror_command)
            if(t%points_needed>0)filter=pick_vertex
            call pick_scene_patch(s,x,y,kind,id,element,number,filter)
            if(id==0)then
                call pick_scene_patch(s,x,y,kind,id)
                if(id==0)return
                element=0
                number=0
            end if
            p=selection_target_t(selection_patch,id,kind)
            if(filter==pick_vertex.or.kind/=merge(2,1,t%command==mirror_command))then
                p%feature=element
                p%item=number
            end if
            if(filter==pick_vertex)then
                if(element/=pick_vertex.and.kind/=1)return
                t%point_count=t%point_count+1
                t%references(t%point_count)=p
                if(t%point_count<t%points_needed)then
                    call s%status%showMessage('Pick the next vertex.',4000)
                    return
                end if
                call resolve_pattern_reference(s%document%patches,t%command==mirror_command,t%references(:t%points_needed),origin,axis,error)
                t%point_count=0
            else
                call resolve_pattern_reference(s%document%patches,t%command==mirror_command,[p],origin,axis,error)
            end if
            if(len(error)>0)then
                call s%status%showMessage(error,4000)
                return
            end if
            t%sync=.true.
            call t%axis%setCurrentIndex(t%axis%count()-1)
            t%reference_origin=origin
            t%direction=axis
            origin=display_length(t%frame%point_to_local(origin),s%document%model_unit,t%unit)
            axis=t%frame%vector_to_local(axis)
            do number=1,3
                call t%axis_origin(number)%setText(number_text(origin(number)))
                call t%axis_origin(number)%setProperty('cursorPosition',0)
                call t%axis_vector(number)%setText(number_text(axis(number)))
                call t%axis_vector(number)%setProperty('cursorPosition',0)
            end do
            t%sync=.false.
            t%picking_reference=.false.
            t%points_needed=0
        end associate
    end subroutine

    subroutine move_feature(s,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(camera_t) :: c
        real(dp) :: base(2),handle(2),direction(2),d(2),a(2),amount,scale
        if(.not.s%tool%drag.or..not.prepare_camera(s,c))return
        associate(t=>s%tool)
            call handle_positions(s,c,base,handle,direction)
            d=[x,y]-t%press
            if(t%command==circular_pattern_command)then
                a=t%press-base
                d=[x,y]-base
                if(norm2(d)<3.or.norm2(a)<3)return
                amount=t%start_amount+atan2d(a(2)*d(1)-a(1)*d(2),dot_product(a,d))
            else
                scale=c%scale*max(0.18_dp,norm2(matmul(c%basis(:2,:),t%direction)))
                amount=t%start_amount+display_length(dot_product(d,direction)/scale,s%document%model_unit,t%unit)
            end if
            t%amount=amount
            t%sync=.true.
            call t%value%setText(number_text(amount))
            call t%value%setProperty('cursorPosition',0)
            t%sync=.false.
            call update_feature(s)
        end associate
    end subroutine

    subroutine paint_feature_handles(p,s,c)
        type(QPainter),intent(inout) :: p
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: c
        real(dp) :: q(3),base(2),handle(2),direction(2)
        integer :: i
        associate(t=>s%tool)
            if(.not.canvas_feature(t%command))return
            if(size(t%sources)==0)return
            call p%save()
            call p%setPen(QPen(QColor('#62e2d9'),2.0_dp))
            if(allocated(t%corner_ids))then
                do i=1,size(t%corner_ids)
                    q=c%project(t%corner_points(:,i))
                    call p%setBrush(QColor('#243b48'))
                    if(any(t%chosen==t%corner_ids(i)))call p%setBrush(QColor('#ffbc65'))
                    call draw_dot(p,q(:2),5.0_dp)
                end do
            end if
            if(allocated(t%feature_draft).and.t%value%isEnabled())then
                call handle_positions(s,c,base,handle,direction)
                if(t%command==circular_pattern_command)then
                    call p%setBrush(QColor(0,0,0,0))
                    call draw_dot(p,base,42.0_dp)
                end if
                call p%drawLine(base(1),base(2),handle(1),handle(2))
                call p%setBrush(QColor('#ffbc65'))
                call draw_dot(p,handle,6.0_dp)
            end if
            call p%restore()
        end associate
    end subroutine
end module forcad_studio_canvas_features
