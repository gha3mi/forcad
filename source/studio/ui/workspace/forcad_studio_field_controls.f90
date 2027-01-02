! Keep transient results on the existing field strip and the viewport overlay.
module forcad_studio_field_controls
    use qt, only: QPainter, QPen, QColor, QFont, Qt_AlignCenter, Qt_AlignRight, Qt_AlignVCenter
    use forcad_core, only: rk, diagnostic
    use forcad_studio_commands, only: field_view_command, field_probe_command
    use forcad_studio_labels, only: integer_text, number_text, compact_scalar
    use forcad_studio_state, only: studio_t, repaint_interaction
    use forcad_studio_theme, only: studio_panel_fill, studio_frame_edge, studio_secondary_text, studio_active_edge
    implicit none(type,external)
    private
    public :: sync_time_controls, update_field_history, paint_field_history

contains

    ! Called by the playback clock as well as native and Assistant edits.
    ! Do not rebuild controls or fetch entire histories on each frame.
    subroutine sync_time_controls(s)
        type(studio_t),intent(inout) :: s
        integer :: k,n,id
        logical :: active,show_time,probe

        if(.not.allocated(s%field_tool))return
        associate(f=>s%field_tool,t=>s%document%timeline)
            probe=f%command==field_probe_command
            if(.not.probe.and.f%command/=field_view_command)return
            if(f%syncing.or.f%bar%isNull())return
            k=s%document%field_index(f%target)
            if(k==0)return
            associate(a=>s%document%fields%entries(k)%data)
                n=a%step_count()
                id=a%field_id(f%names%currentText())
                if(.not.probe.and.f%names%currentIndex()==0)id=0
                active=t%ready.and.t%index==k.and.s%document%field_visible().and.(n>0.or.t%live)
                if(active.and..not.probe)active=id>0.and.f%names%currentText()==s%document%field_view%name
                f%syncing=.true.
                if(.not.active)call f%timeline%setChecked(.false.)
                show_time=active.and.f%timeline%isChecked()
                call f%timeline%setVisible(active)
                call f%timeline%setText(trim(merge('Live    ','Playback',t%live)))
                call f%source%setVisible(.not.show_time)
                call f%playback%setVisible(show_time)
                call f%display%setVisible(.not.show_time.and..not.probe.and.id>0)
                call f%probe%setVisible(.not.show_time.and.probe)
                if(active.and..not.probe)then
                    if(t%live.and.f%range%count()>2)then
                        if(f%range%currentIndex()==2)call f%range%setCurrentIndex(0)
                        call f%range%removeItem(2)
                    else if(.not.t%live.and.a%is_transient(id).and.f%range%count()==2)then
                        call f%range%addItem('Global range')
                    end if
                    if(s%document%field_view%automatic.and.f%range%currentIndex()/=1)then
                        call f%range%setCurrentIndex(merge(2,0,t%global_range))
                    end if
                end if
                if(show_time)then
                    call f%follow%setVisible(t%live)
                    call f%play%setVisible(.not.t%live)
                    call f%loop%setVisible(.not.t%live)
                    call f%interpolate%setVisible(.not.t%live)
                    call f%multiplier%setVisible(.not.t%live)
                    call f%speed%setVisible(.not.t%live)
                    call f%play%setEnabled(n>1)
                    call f%play%setText(trim(merge('Pause','Play ',t%playing)))
                    call f%step%setRange(1,max(1,n))
                    call f%step%setSuffix(' / '//integer_text(n))
                    call f%step%setVisible(.not.t%live)
                    call f%step%setValue(t%step)
                    call f%scrub%setVisible(.not.t%live.and.n>1)
                    call f%scrub%setRange(1,max(1,n))
                    call f%scrub%setValue(t%step)
                    call f%time%setEnabled(.not.t%live)
                    if(.not.f%time%hasFocus())call f%time%setText(number_text(t%time))
                    if(.not.f%speed%hasFocus())call f%speed%setText(number_text(t%speed))
                    call f%loop%setChecked(t%loop)
                    call f%interpolate%setChecked(t%interpolate)
                    call f%follow%setChecked(t%follow)
                end if
                if(active.and.probe.and.id>0)then
                    call f%history%setVisible(a%is_transient(id).and..not.t%live)
                    if(t%live.and.f%history%isChecked())then
                        call f%history%setChecked(.false.)
                        call update_field_history(s)
                    end if
                    if(.not.show_time)call refresh_probe(s,id)
                    if(f%history%isChecked().and.n>0)then
                        if(f%chart_count/=n.or.a%step_time(n)/=f%chart_limits(2))call update_field_history(s)
                    end if
                end if
                f%syncing=.false.
            end associate
        end associate
    end subroutine sync_time_controls

    subroutine refresh_probe(s,id)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id
        integer :: i,row
        character(:),allocatable :: text

        associate(f=>s%field_tool,a=>s%document%timeline%frame)
            row=f%row%value()
            text=''
            do i=1,min(f%probe_components,a%components(id))
                if(i>1)text=text//', '
                text=text//compact_scalar(a%value(id,row,i))
            end do
            if(a%components(id)>f%probe_components)text=text//' …'
            text=trim(text//' '//a%field_unit(id))
            if(allocated(f%memberships))text=text//f%memberships
            call f%values%setText(text)
        end associate
    end subroutine refresh_probe

    ! A history is requested explicitly for one entity and component. Keep
    ! extrema in each screen interval, even for long, nonuniform time series.
    subroutine update_field_history(s)
        type(studio_t),intent(inout) :: s
        type(diagnostic) :: issue
        real(rk),allocatable :: times(:),values(:)
        character(:),allocatable :: label,unit
        integer :: k,id,component,row,n
        logical :: had_chart

        associate(f=>s%field_tool)
            if(f%command/=field_probe_command)return
            had_chart=allocated(f%chart_x)
            if(had_chart)deallocate(f%chart_x,f%chart_y)
            f%chart_count=0
            call f%channel%setVisible(f%history%isChecked())
            if(had_chart)call repaint_interaction(s)
            if(.not.f%history%isChecked())return
            k=s%document%field_index(f%target)
            if(k==0)return
            associate(a=>s%document%fields%entries(k)%data)
                label=f%names%currentText()
                id=a%field_id(label)
                if(.not.a%is_transient(id))return
                component=f%channel%currentIndex()
                row=f%row%value()
                call a%history(label,row,times,values,component,err=issue)
                if(.not.issue%ok)then
                    call f%history%setChecked(.false.)
                    call f%channel%hide()
                    call s%status%showMessage(trim(issue%get_message()),4500,warning=.true.)
                    return
                end if
                n=size(times)
                if(n==0)return
                if(a%components(id)>1.or.component==0)label=label//' · '//f%channel%currentText()
                unit=a%field_unit(id)
                if(len(unit)>0)label=label//' ['//unit//']'
                f%chart_title=label//' · '//trim(a%field_location(id))//' '//integer_text(row)
                f%chart_count=n
                f%chart_limits=[times(1),times(n),minval(values),maxval(values)]
                call normalize(times,f%chart_limits(1),f%chart_limits(2))
                call normalize(values,f%chart_limits(3),f%chart_limits(4))
                call chart_points(times,values,f%chart_x,f%chart_y)
            end associate
            call repaint_interaction(s)
        end associate
    end subroutine update_field_history

    pure subroutine normalize(values,lower,upper)
        real(rk),intent(inout) :: values(:)
        real(rk),value :: lower,upper
        real(rk) :: scale

        if(lower==upper)then
            values=0.5_rk
        else
            scale=max(abs(lower),abs(upper))
            values=(values/scale-lower/scale)/(upper/scale-lower/scale)
        end if
    end subroutine normalize

    pure subroutine chart_points(times,values,x,y)
        real(rk),intent(in) :: times(:),values(:)
        real(rk),allocatable,intent(out) :: x(:),y(:)
        integer,parameter :: pixels=320
        integer :: indices(2*pixels+2),n,i,j,low,high,column,count

        n=size(times)
        indices(1)=1
        count=1
        i=2
        do while(i<n)
            column=min(pixels-1,int(times(i)*pixels))
            low=i
            high=i
            do j=i+1,n-1
                if(min(pixels-1,int(times(j)*pixels))/=column)exit
                if(values(j)<values(low))low=j
                if(values(j)>values(high))high=j
            end do
            count=count+1
            indices(count)=min(low,high)
            if(low/=high)then
                count=count+1
                indices(count)=max(low,high)
            end if
            i=j
        end do
        count=count+1
        indices(count)=n
        x=times(indices(:count))
        y=values(indices(:count))
    end subroutine chart_points

    subroutine paint_field_history(painter,s,bounds)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        real(rk),intent(in) :: bounds(4)
        real(rk) :: x,y,width,left,right,top,bottom,marker(1)
        integer :: align
        if(.not.allocated(s%field_tool))return
        associate(f=>s%field_tool,t=>s%document%timeline)
            if(f%command/=field_probe_command.or..not.allocated(f%chart_x))return
            width=min(416.0_rk,bounds(3)-bounds(1)-16)
            if(width<244.or.bounds(4)-bounds(2)<224)return
            x=bounds(1)+8
            y=bounds(2)+42
            left=x+84
            right=x+width-14
            top=y+30
            bottom=y+100
            call painter%save()
            call painter%setPen(QPen(QColor(studio_frame_edge),1.0_rk))
            call painter%setBrush(QColor(studio_panel_fill))
            call painter%drawRect(x,y,width,128.0_rk)
            call painter%drawRect(left,top,right-left,bottom-top)
            call painter%setFont(QFont(family='Noto Sans',pointSize=9.0_rk))
            call painter%setPen(QPen(QColor(studio_secondary_text),1.0_rk))
            align=ior(Qt_AlignRight,Qt_AlignVCenter)
            call painter%drawText(x+6,y+2,width-12,20.0_rk,Qt_AlignCenter,f%chart_title)
            call painter%drawText(x,top-9,78.0_rk,18.0_rk,align,compact_scalar(f%chart_limits(4)))
            call painter%drawText(x,bottom-9,78.0_rk,18.0_rk,align,compact_scalar(f%chart_limits(3)))
            call painter%drawText(x,bottom+2,width,22.0_rk,Qt_AlignCenter, &
                compact_scalar(f%chart_limits(1))//' s    ·    Time    ·    '//compact_scalar(f%chart_limits(2))//' s')
            if(t%ready.and.t%index==s%document%field_index(f%target))then
                marker=t%time
                if(marker(1)>=f%chart_limits(1).and.marker(1)<=f%chart_limits(2))then
                    call normalize(marker,f%chart_limits(1),f%chart_limits(2))
                    marker=left+marker*(right-left)
                    call painter%drawLine(marker(1),top,marker(1),bottom)
                end if
            end if
            call painter%setPen(QPen(QColor(studio_active_edge),1.75_rk))
            if(f%chart_count==1)then
                call painter%drawLine((left+right)/2-2,(top+bottom)/2,(left+right)/2+2,(top+bottom)/2)
            else
                call painter%drawPolyline(left+f%chart_x*(right-left),bottom-f%chart_y*(bottom-top))
            end if
            call painter%restore()
        end associate
    end subroutine paint_field_history
end module forcad_studio_field_controls
