! Guided construction keeps the working shape and exact boundary picks on the canvas.
module studio_canvas_build
    use qt, only: QColor,QPainter,QPen,Qt_DashLine
    use studio_commands, only: canvas_loft_command,canvas_sweep_command,canvas_join_command,canvas_revolve_command, &
        canvas_extrude_command,fill_surface_command,fill_volume_command,fillet_command,chamfer_command
    use studio_state, only: studio_t,canvas_build_intent_t,dp,scene_patch_drawn,sync_canvas_actions,canvas_build_ready, &
        callback_workspace
    use studio_selection, only: selection_target_t,selection_patch,selection_control,selection_add,pick_face,pick_edge,pick_vertex
    use studio_construction, only: profile_dimension,construction_axis,construction_profile_anchor,construction_is_point
    use studio_construction_draft, only: construction_draft
    use studio_construction_transaction, only: prepare_canvas_profiles,prepare_canvas_join, &
        canvas_join_max_members,canvas_loft_max_sections,prepare_canvas_revolve,canvas_join_side,prepare_canvas_boundary_join, &
        prepare_canvas_extrude,prepare_canvas_boundary_feature
    use studio_canvas_parametric, only: sample_canvas_section
    use studio_edit_history, only: document_undo_stamp
    use studio_viewport_scene, only: pick_scene_patch,pick_scene_boundary
    use studio_viewport_camera, only: viewport_camera,project_vertex,prepare_camera
    use studio_viewport_primitives, only: draw_dot
    use studio_presentation_text, only: integer_text,number_text
    use studio_units, only: display_length
    implicit none(type,external)
    private
    public :: begin_canvas_operation_drag,move_canvas_operation_drag,finish_canvas_operation_drag
    public :: arm_canvas_build,cancel_canvas_build,pick_canvas_build,drop_canvas_build_pick
    public :: review_canvas_build,paint_canvas_build,canvas_build_target_valid,update_canvas_build,refresh_canvas_build_geometry

contains

    pure logical function canvas_build_target_valid(command,picks,target) result(valid)
        integer,intent(in) :: command
        type(selection_target_t),intent(in) :: picks(:),target
        integer :: n,rank

        valid=.false.
        n=size(picks)
        if(any(command==[fillet_command,chamfer_command]))then
            valid=n==0.and.target%category==selection_control.and.target%rank==1.and.target%id>0.and.target%item>1
            return
        end if
        if(target%category/=selection_patch.or.target%id<1)return
        rank=profile_dimension(target)
        select case(command)
        case(canvas_extrude_command)
            valid=n==0.and.rank>=1.and.rank<=2
        case(fill_surface_command)
            valid=n<4.and.rank==1
        case(fill_volume_command)
            valid=n<6.and.rank==2
        case(canvas_join_command)
            if(n>=canvas_join_max_members.or.target%rank<1.or.target%rank>3)return
            if(n==1)then
                if((canvas_join_side(picks(1))>0).neqv.(canvas_join_side(target)>0))return
            end if
            if(canvas_join_side(target)>0)then
                if(n>1)return
            else if(target%feature/=0.or.target%item/=0)then
                return
            end if
            valid=all(picks%rank==target%rank).and..not.any(picks%id==target%id)
        case(canvas_sweep_command)
            if(n>1)return
            if(n==0)then
                valid=rank>=1.and.rank<=2
            else
                valid=rank==1
            end if
        case(canvas_revolve_command)
            select case(n)
            case(0)
                valid=rank>=1.and.rank<=2
            case(1)
                valid=rank==1.or.target%feature==pick_vertex
            case(2)
                valid=picks(2)%feature==pick_vertex.and.target%feature==pick_vertex
            case default
                return
            end select
        case(canvas_loft_command)
            if(n>=canvas_loft_max_sections.or.rank<1.or.rank>2)return
            valid=.true.
            if(n>0)valid=profile_dimension(picks(1))==rank
        case default
            return
        end select
        if(any(picks%id==target%id.and.picks%rank==target%rank.and.picks%feature==target%feature.and.picks%item==target%item))then
            valid=.false.
        end if
    end function canvas_build_target_valid

    subroutine arm_canvas_build(s,command,first,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: command
        type(selection_target_t),intent(in) :: first
        character(:),allocatable,intent(out) :: error

        error='Finish the active tool or preview before choosing construction inputs.'
        if(s%presenting.or.s%dragging.or.s%control_dragging.or.s%transform_mode>0.or.s%mesh_only.or.s%mesh_pick)return
        if(s%curve_sketch%active.or.s%box_draw%phase>0.or.s%face_pull%group>0.or.s%canvas_build%command/=0)return
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.allocated(s%bow).or.allocated(s%mesh_plan))return
        error='Choose a visible first patch or profile.'
        if(.not.canvas_build_target_valid(command,[selection_target_t::],first))return
        if(.not.scene_patch_drawn(s,first%rank,first%id))return
        s%canvas_build=canvas_build_intent_t()
        s%canvas_build%command=command
        s%canvas_build%document=s%document%document_revision
        s%canvas_build%stamp=document_undo_stamp(s%document)
        call append_build_pick(s,first)
        if(.not.s%canvas_extrude_fields%isNull())then
            s%canvas_build%sync_operation_fields=.true.
            call s%canvas_extrude_xyz(1)%setText('')
            call s%canvas_extrude_xyz(2)%setText('')
            call s%canvas_extrude_xyz(3)%setText('')
            call s%canvas_corner_size%setText('')
            s%canvas_build%sync_operation_fields=.false.
        end if
        call s%surface%setFocus()
        call update_canvas_build(s)
        error=''
    end subroutine arm_canvas_build

    logical function canvas_build_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=s%canvas_build%command/=0.and.s%canvas_build%document==s%document%document_revision.and. &
            s%canvas_build%stamp==document_undo_stamp(s%document)
    end function canvas_build_current

    subroutine cancel_canvas_build(s)
        type(studio_t),intent(inout) :: s
        s%canvas_build=canvas_build_intent_t()
        if(allocated(s%canvas_build_live))deallocate(s%canvas_build_live)
        if(.not.s%canvas_build_timer%isNull())call s%canvas_build_timer%stop()
        call s%status%setActivity('')
        call sync_canvas_actions(s)
        call s%surface%update()
    end subroutine cancel_canvas_build

    subroutine update_canvas_build(s)
        type(studio_t),intent(inout) :: s

        if(allocated(s%canvas_build_live))deallocate(s%canvas_build_live)
        if(s%canvas_only.and..not.s%canvas_build_timer%isNull())then
            call s%canvas_build_timer%stop()
            if(canvas_build_ready(s%canvas_build))call s%canvas_build_timer%start(110)
        end if
        call sync_canvas_actions(s)
        call s%surface%QWidget%update()
    end subroutine update_canvas_build

    subroutine refresh_canvas_build_geometry(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%canvas_only.or..not.canvas_build_current(s))return
        if(.not.canvas_build_ready(s%canvas_build))return
        if(s%dragging.or.s%updating)then
            if(.not.s%canvas_build_timer%isNull())call s%canvas_build_timer%start(110)
            return
        end if
        block
            type(construction_draft),allocatable :: live
            call compute_canvas_build(s,live,error)
            if(allocated(live))call move_alloc(live,s%canvas_build_live)
        end block
        if(len(error)>0)then
            call s%status%setActivity(error)
        else if(allocated(s%canvas_build_live))then
            if(s%canvas_build_live%ready)then
                call s%status%setActivity('')
            else
                call s%status%setActivity(s%canvas_build_live%summary)
            end if
        end if
        call sync_canvas_actions(s)
        call s%surface%QWidget%update()
    end subroutine refresh_canvas_build_geometry

    subroutine pick_canvas_build(s,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(selection_target_t) :: target
        integer :: kind,id,feature,item,command,n
        logical :: valid

        if(.not.canvas_build_current(s))then
            call cancel_canvas_build(s)
            return
        end if
        command=s%canvas_build%command
        n=s%canvas_build%picks%count()
        if(any(command==[canvas_extrude_command,fillet_command,chamfer_command]))return
        if(command==fill_surface_command.and.n>=4)return
        if(command==fill_volume_command.and.n>=6)return
        if(command==canvas_sweep_command.and.n>=2)return
        if(command==canvas_join_command.and.n>0)then
            associate(first=>s%canvas_build%picks%items(1))
                if(canvas_join_side(first)>0)then
                    if(n>=2)return
                    call pick_scene_boundary(s,x,y,first%rank,first%id,canvas_join_side(first),id,item)
                    if(id<=0)return
                    kind=first%rank
                    feature=pick_face
                    if(kind==1)feature=pick_vertex
                    if(kind==2)feature=pick_edge
                    target=selection_target_t(selection_patch,id,kind,item=item,feature=feature)
                    call append_build_pick(s,target)
                    call update_canvas_build(s)
                    return
                end if
            end associate
        end if
        call pick_scene_patch(s,x,y,kind,id,feature,item)
        if(id<=0)return
        target=selection_target_t(selection_patch,id,kind)
        if(command==canvas_loft_command.and.feature==pick_vertex)then
            if(construction_is_point(s%canvas_build%picks%items(1),s%document%patches))then
                target%feature=feature
                target%item=item
            end if
        else if(command==canvas_revolve_command.and.n>=1)then
            if(any(feature==[pick_edge,pick_vertex]))then
                target%feature=feature
                target%item=item
            end if
        else if(command==fill_surface_command.and.kind>1.and.feature==pick_edge)then
            target%feature=feature
            target%item=item
        else if(command/=canvas_join_command)then
            if((command/=canvas_sweep_command.or.n==0).and.kind==3.and.feature==pick_face)then
                target%feature=feature
                target%item=item
            else if(command==canvas_sweep_command.and.n==1.and.kind>1.and.feature==pick_edge)then
                target%feature=feature
                target%item=item
            end if
        end if
        if(.not.canvas_build_target_valid(command,s%canvas_build%picks%items,target))then
            select case(command)
            case(canvas_join_command)
                call s%status%showMessage('Choose another whole patch of the same type.',4000)
            case(canvas_sweep_command)
                call s%status%showMessage('Pick a distinct curve or edge for the path.',4000)
            case(fill_surface_command)
                call s%status%showMessage('Pick a distinct curve or edge for this side.',4500)
            case(fill_volume_command)
                call s%status%showMessage('Pick a distinct surface or volume face for this side.',4500)
            case(canvas_revolve_command)
                call s%status%showMessage('Pick a straight curve or edge, or two distinct vertices for the axis.',4700)
            case default
                call s%status%showMessage('Pick a distinct section of the same type.',4000)
            end select
            return
        end if
        if(command==canvas_revolve_command.and.n>=1)then
            if(target%feature/=pick_vertex.or.n==2)then
                call validate_axis_pick(s,target,valid)
                if(.not.valid)return
            end if
        end if
        call append_build_pick(s,target)
        s%canvas_build%flip_last=.false.
        call update_canvas_build(s)
    end subroutine pick_canvas_build

    subroutine append_build_pick(s,target)
        type(studio_t),intent(inout) :: s
        type(selection_target_t),intent(in) :: target
        real(dp),allocatable :: anchors(:,:)
        integer :: n,side
        real(dp) :: profile_at(3)
        character(:),allocatable :: error

        n=s%canvas_build%picks%count()
        allocate(anchors(3,n+1),source=0.0_dp)
        if(n>0)anchors(:,:n)=s%canvas_build%anchors
        associate(patch=>s%document%scene%catalog(target%rank)%entries(target%id)%patch)
            if(allocated(patch%controls))then
                if(target%category==selection_control.and.target%item>=1.and.target%item<=size(patch%controls,2))then
                    anchors(:,n+1)=patch%controls(:,target%item)
                else if(size(patch%controls,2)>0)then
                    anchors(:,n+1)=0.5_dp*(minval(patch%controls,dim=2)+maxval(patch%controls,dim=2))
                end if
            end if
        end associate
        if(s%canvas_build%command==canvas_extrude_command)then
            call construction_profile_anchor(target,profile_at,error,s%document%patches)
            if(len(error)==0)anchors(:,n+1)=profile_at
        end if
        if(s%canvas_build%command==canvas_join_command.and.n<2)then
            side=canvas_join_side(target)
            if(side>0)then
                associate(guide=>s%canvas_build%join_guide(n+1))
                    call sample_canvas_section(s%document,target,(side+1)/2,real(mod(side+1,2),dp),guide%wire)
                    if(allocated(guide%wire))anchors(:,n+1)=guide%wire(:,(size(guide%wire,2)+1)/2,(size(guide%wire,3)+1)/2)
                end associate
            end if
        end if
        call move_alloc(anchors,s%canvas_build%anchors)
        call s%canvas_build%picks%change(target,selection_add)
    end subroutine append_build_pick

    subroutine validate_axis_pick(s,target,valid)
        type(studio_t),intent(inout) :: s
        type(selection_target_t),intent(in) :: target
        logical,intent(out) :: valid
        character(:),allocatable :: error

        call construction_axis([s%canvas_build%picks%items(2:),target],s%canvas_build%axis_origin, &
            s%canvas_build%axis_direction,error,s%document%patches)
        valid=len(error)==0
        s%canvas_build%axis_valid=valid
        if(.not.valid)call s%status%showMessage(error,5000)
    end subroutine validate_axis_pick

    subroutine drop_canvas_build_pick(s)
        type(studio_t),intent(inout) :: s
        integer :: n
        if(.not.canvas_build_current(s))then
            call cancel_canvas_build(s)
            return
        end if
        n=s%canvas_build%picks%count()
        if(n<=1)then
            call cancel_canvas_build(s)
            return
        end if
        s%canvas_build%picks%items=s%canvas_build%picks%items(:n-1)
        s%canvas_build%anchors=s%canvas_build%anchors(:,:n-1)
        s%canvas_build%axis_valid=.false.
        s%canvas_build%flip_last=.false.
        call update_canvas_build(s)
    end subroutine drop_canvas_build_pick

    subroutine review_canvas_build(s,draft,error)
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error

        error='The project changed. Start the construction picks again.'
        if(.not.canvas_build_current(s))then
            call cancel_canvas_build(s)
            return
        end if
        error='Pick the required inputs before finishing.'
        if(.not.canvas_build_ready(s%canvas_build))return
        if(allocated(s%canvas_build_live))then
            call move_alloc(s%canvas_build_live,draft)
            error=''
        else
            call compute_canvas_build(s,draft,error)
        end if
        if(len(error)>0.or..not.allocated(draft))return
        if(s%canvas_only.and..not.draft%ready)then
            error=draft%summary
            deallocate(draft)
            return
        end if
        call cancel_canvas_build(s)
    end subroutine review_canvas_build

    subroutine compute_canvas_build(s,draft,error)
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        integer :: command,corner
        type(selection_target_t) :: whole

        command=s%canvas_build%command

        if(command==canvas_extrude_command)then
            call prepare_canvas_extrude(s%document,s%canvas_build%picks%items(1), &
                s%canvas_build%operation_vector,draft,error)
        else if(any(command==[fill_surface_command,fill_volume_command]))then
            call prepare_canvas_boundary_feature(s%document,s%canvas_build%picks%items, &
                command-fill_surface_command+1,0,0.0_dp,draft,error)
        else if(any(command==[fillet_command,chamfer_command]))then
            whole=s%canvas_build%picks%items(1)
            corner=whole%item
            whole=selection_target_t(selection_patch,whole%id,1)
            call prepare_canvas_boundary_feature(s%document,[whole],command-fill_surface_command+1, &
                corner,s%canvas_build%operation_size,draft,error)
        else if(command==canvas_join_command)then
            if(canvas_join_side(s%canvas_build%picks%items(1))>0)then
                call prepare_canvas_boundary_join(s%document,s%canvas_build%picks%items,s%canvas_build%smooth_join,draft,error)
            else
                call prepare_canvas_join(s%document,s%canvas_build%picks%items,draft,error)
            end if
        else if(command==canvas_revolve_command)then
            call prepare_canvas_revolve(s%document,s%canvas_build%picks%items,real(s%canvas_build%sweep_angle,dp),draft,error)
        else
            call prepare_canvas_profiles(s%document,s%canvas_build%picks%items,command==canvas_sweep_command, &
                s%canvas_build%flip_last,draft,error)
        end if
    end subroutine compute_canvas_build

    logical function begin_canvas_operation_drag(s,screen) result(hit)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: handle(3)

        hit=.false.
        if(.not.any(s%canvas_build%command==[canvas_extrude_command,fillet_command,chamfer_command]))return
        if(.not.canvas_build_current(s))return
        if(.not.allocated(s%canvas_build%anchors))return
        if(.not.prepare_camera(s,camera))return
        associate(build=>s%canvas_build)
            handle=project_vertex(camera,build%anchors(:,1)+build%operation_vector)
            if(build%command/=canvas_extrude_command)handle(1)=handle(1)+camera%scale*build%operation_size
            if(norm2(handle(:2)-screen)>13.0_dp)return
            build%operation_start=screen
            build%operation_base=build%operation_vector
            if(build%command/=canvas_extrude_command)build%operation_base(1)=build%operation_size
            build%operation_basis(:,1)=[camera%yaw_cos,-camera%yaw_sin,0.0_dp]/camera%scale
            build%operation_basis(:,2)=[-camera%pitch_sin*camera%yaw_sin, &
                -camera%pitch_sin*camera%yaw_cos,-camera%pitch_cos]/camera%scale
            build%operation_drag=.true.
        end associate
        hit=.true.
    end function begin_canvas_operation_drag

    subroutine move_canvas_operation_drag(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        real(dp) :: delta(2),vector(3),length

        if(.not.s%canvas_build%operation_drag.or..not.canvas_build_current(s))return
        associate(build=>s%canvas_build)
            delta=screen-build%operation_start
            if(norm2(delta)<3.0_dp)delta=0.0_dp
            if(build%command==canvas_extrude_command)then
                vector=build%operation_base+matmul(build%operation_basis,delta)
                if(all(vector==build%operation_vector))return
                build%operation_vector=vector
            else
                length=max(0.0_dp,build%operation_base(1)+delta(1)*norm2(build%operation_basis(:,1)))
                if(length==build%operation_size)return
                build%operation_size=length
            end if
        end associate
        if(allocated(s%canvas_build_live))deallocate(s%canvas_build_live)
        if(.not.s%canvas_build_timer%isNull())then
            if(.not.s%canvas_build_timer%isActive())call s%canvas_build_timer%start(40)
        end if
        call s%surface%QWidget%update()
    end subroutine move_canvas_operation_drag

    subroutine finish_canvas_operation_drag(s)
        type(studio_t),intent(inout) :: s
        integer :: i

        if(.not.s%canvas_build%operation_drag)return
        s%canvas_build%operation_drag=.false.
        if(.not.canvas_build_current(s))then
            call cancel_canvas_build(s)
            return
        end if
        s%canvas_build%sync_operation_fields=.true.
        if(s%canvas_build%command==canvas_extrude_command)then
            do i=1,3
                call s%canvas_extrude_xyz(i)%setText(number_text( &
                    display_length(s%canvas_build%operation_vector(i),s%document%model_unit,s%document%display_unit)))
            end do
        else
            call s%canvas_corner_size%setText(number_text( &
                display_length(s%canvas_build%operation_size,s%document%model_unit,s%document%display_unit)))
        end if
        s%canvas_build%sync_operation_fields=.false.
        call update_canvas_build(s)
    end subroutine finish_canvas_operation_drag

    subroutine paint_canvas_build(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: point(3),tip(3),direction(2),length
        integer :: i
        character(:),allocatable :: role
        character(2),parameter :: boundary_roles(6)=['U-','U+','V-','V+','W-','W+']

        if(.not.canvas_build_current(s))return
        if(.not.allocated(s%canvas_build%anchors))return
        call painter%save()
        if(s%canvas_build%axis_valid)then
            point=project_vertex(camera,s%canvas_build%axis_origin)
            tip=project_vertex(camera,s%canvas_build%axis_origin+s%canvas_build%axis_direction/max(camera%scale,tiny(1.0_dp)))
            direction=tip(:2)-point(:2)
            length=norm2(direction)
            if(length>0.01_dp)then
                direction=75.0_dp*direction/length
                call painter%setPen(QPen(QColor('#f5c984'),2.0_dp,Qt_DashLine))
                call painter%drawPolyline([point(1)-direction(1),point(1)+direction(1)], &
                    [point(2)-direction(2),point(2)+direction(2)])
            end if
        end if
        if(s%canvas_build%command==canvas_extrude_command)then
            point=project_vertex(camera,s%canvas_build%anchors(:,1))
            tip=project_vertex(camera,s%canvas_build%anchors(:,1)+s%canvas_build%operation_vector)
            call painter%setPen(QPen(QColor('#f5c984'),1.8_dp,Qt_DashLine))
            call painter%drawLine(point(1),point(2),tip(1),tip(2))
            call painter%setBrush(QColor('#344a56'))
            call draw_dot(painter,tip(:2),11.0_dp)
            call painter%drawText(tip(1)+15.0_dp,tip(2)+4.0_dp,'Drag extrusion')
            call painter%restore()
            return
        end if
        if(any(s%canvas_build%command==[fillet_command,chamfer_command]))then
            point=project_vertex(camera,s%canvas_build%anchors(:,1))
            length=camera%scale*s%canvas_build%operation_size
            call painter%setPen(QPen(QColor('#f5c984'),1.8_dp,Qt_DashLine))
            call painter%drawLine(point(1),point(2),point(1)+length,point(2))
            call painter%setBrush(QColor('#344a56'))
            call draw_dot(painter,[point(1)+length,point(2)],11.0_dp)
            role='Radius'
            if(s%canvas_build%command==chamfer_command)role='Setback'
            call painter%drawText(point(1)+length+15.0_dp,point(2)+4.0_dp,role)
            call painter%restore()
            return
        end if
        call painter%setPen(QPen(QColor('#d2fff9'),1.4_dp))
        call painter%setBrush(QColor('#22505b'))
        do i=1,s%canvas_build%picks%count()
            associate(t=>s%canvas_build%picks%items(i))
                if(.not.scene_patch_drawn(s,t%rank,t%id))cycle
                point=project_vertex(camera,s%canvas_build%anchors(:,i))
            end associate
            role=integer_text(i)
            if(any(s%canvas_build%command==[fill_surface_command,fill_volume_command]).and.i<=6)role=boundary_roles(i)
            if(s%canvas_build%command==canvas_join_command.and.i<=2)then
                call paint_join_pick(painter,s,camera,i,role)
            end if
            if(s%canvas_build%command==canvas_sweep_command)role=trim(merge('Profile','Path   ',i==1))
            if(s%canvas_build%command==canvas_revolve_command)role=trim(merge('Profile','Axis   ',i==1))
            call draw_dot(painter,point(:2),5.0_dp)
            if(role=='B'.and.s%canvas_build%command==canvas_join_command)then
                call painter%drawText(point(1)+8.0_dp,point(2)+14.0_dp,role)
            else
                call painter%drawText(point(1)+8.0_dp,point(2)-6.0_dp,role)
            end if
        end do
        call painter%restore()
    end subroutine paint_canvas_build
    subroutine paint_join_pick(painter,s,camera,index,role)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        integer,intent(in) :: index
        character(:),allocatable,intent(inout) :: role
        real(dp) :: points(3,17)
        integer :: line,i,n

        associate(guide=>s%canvas_build%join_guide(index))
            if(.not.allocated(guide%wire))return
            role=merge('A','B',index==1)
            call painter%setPen(QPen(QColor(merge('#9cdfff','#ffd494',index==1)),2.0_dp))
            if(allocated(s%canvas_build_live))return
            n=size(guide%wire,2)
            if(n<=1)return
            do line=1,size(guide%wire,3)
                if(size(guide%wire,3)==6.and.any(line==[2,5]))cycle
                do i=1,n
                    points(:,i)=project_vertex(camera,guide%wire(:,i,line))
                end do
                call painter%drawPolyline(points(1,:n),points(2,:n))
            end do
        end associate
    end subroutine paint_join_pick
end module studio_canvas_build
