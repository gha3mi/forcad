! Paint read-only ForCAD data. No spline evaluation is performed here.
module forcad_studio_live_plots
    use qt, only: QBrush, QColor, QFont, QFontMetrics, QPainter, QPainter_Antialiasing, QPainter_TextAntialiasing, &
        QPen, Qt_DashDotDotLine, Qt_DashDotLine, Qt_DashLine, Qt_DotLine, Qt_NoBrush, Qt_NoPen, Qt_SolidLine
    use forcad_studio_state, only: studio_t, dp, axis_rgb
    use forcad_studio_patch, only: single_patch_plot
    use forcad_studio_theme, only: studio_divider, studio_frame_edge, studio_heading, studio_secondary_text,studio_panel_fill,studio_active_edge
    use forcad_studio_knot_interaction, only: knot_selection,knot_drag_position
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type, external)
    private
    public :: paint_live_basis

    integer, parameter :: key_limit=8
    real(dp), parameter :: chart_text_size=10.0_dp, axis_title_size=10.5_dp
    real(dp), parameter :: legend_swatch_start=13.0_dp, legend_swatch_end=36.0_dp, legend_label_offset=43.0_dp
    integer, parameter :: line_styles(5)=[Qt_SolidLine,Qt_DashLine,Qt_DashDotLine,Qt_DotLine,Qt_DashDotDotLine]
contains
    subroutine paint_live_basis(painter,s,plot)
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(single_patch_plot), intent(in) :: plot
        type(QColor) :: colors(key_limit), axis_color
        type(QFontMetrics) :: metrics
        real(dp), allocatable :: xs(:),ys(:),peaks(:)
        real(dp) :: width,height,xlo,xhi,ylo,yhi,step,l,r,t,b,probe,knot
        real(dp) :: tick_width,font_height,ascent,descent,title_x,title_half,legend_width,legend_step,legend_first
        real(dp) :: x,y,value,a,legend_text_width,horizontal_tick_width,probe_width,probe_x,badge_left,row_pitch
        integer :: axis,npoint,nfunction,nactive,nkey,keys(key_limit),i,j,k,ny,nx,legend_rows,legend_capacity,y_stride,active
        character :: axis_name
        character(:), allocatable :: title,probe_text,legend_summary
        logical :: derivative,show_probe,show_knot

        width=real(s%basis%width(),dp)
        height=real(s%basis%height(),dp)
        call backdrop(painter,width,height)
        if (.not.s%live_scene%valid.or..not.plot%valid) then
            call unavailable(painter,width,height)
            return
        end if
        if (.not.allocated(plot%parameters).or..not.allocated(plot%values)) then
            call unavailable(painter,width,height)
            return
        end if
        npoint=size(plot%parameters)
        nfunction=size(plot%values,2)
        if (npoint<1.or.nfunction<1.or.size(plot%values,1)/=npoint) then
            call unavailable(painter,width,height)
            return
        end if
        if (.not.all(ieee_is_finite(plot%parameters)).or. &
            .not.all(ieee_is_finite(plot%values))) then
            call unavailable(painter,width,height)
            return
        end if
        if (s%live_scene%dimension<1.or.s%live_scene%dimension>3) then
            call unavailable(painter,width,height)
            return
        end if
        derivative=s%basis_derivative
        axis=s%knot_axis
        if (axis<1.or.axis>s%live_scene%dimension) then
            call unavailable(painter,width,height)
            return
        end if
        axis_name=achar(iachar('u')+axis-1)
        axis_color=QColor(axis_rgb(1,axis),axis_rgb(2,axis),axis_rgb(3,axis))
        xlo=s%live_scene%bounds(1,axis)
        xhi=s%live_scene%bounds(2,axis)
        if (.not.all(ieee_is_finite([xlo,xhi])).or.xhi<=xlo) then
            call unavailable(painter,width,height)
            return
        end if
        if (.not.ieee_is_finite(xhi-xlo)) then
            call unavailable(painter,width,height)
            return
        end if
        allocate(peaks(nfunction),xs(npoint),ys(npoint))
        do j=1,nfunction
            peaks(j)=maxval(abs(plot%values(:,j)))
        end do
        nactive=count(peaks>0.0_dp)
        colors=[QColor('#76d8ee'),QColor('#f6be6c'),QColor('#9de49b'),QColor('#b29cff'), &
            QColor('#f09ac5'),QColor('#e3de86'),QColor('#64d8bc'),QColor('#e8a189')]
        probe=s%live_probe%parameters(axis)
        show_probe=s%basis_probe_guide.and.s%live_probe%valid
        show_probe=show_probe.and.ieee_is_finite(probe).and.probe>=xlo.and.probe<=xhi
        probe_text=''
        if(show_probe)probe_text=achar(iachar('U')+axis-1)//' = '//tick_text(probe)

        call painter%setFont(QFont(family='Noto Sans',pointSize=chart_text_size))
        metrics=painter%fontMetrics()
        font_height=real(metrics%height(),dp)
        ascent=real(metrics%ascent(),dp)
        descent=real(metrics%descent(),dp)
        probe_width=real(metrics%horizontalAdvance(probe_text),dp)+14.0_dp
        t=max(12.0_dp,0.5_dp*font_height+4.0_dp)
        if(show_probe)t=font_height+15.0_dp
        b=height-2.0_dp*font_height-13.0_dp
        if (b-t<24.0_dp) then
            call metrics%delete()
            call unavailable(painter,width,height)
            return
        end if
        call ordinate_limits(plot%values,max(2,min(5,int((b-t)/(font_height+6.0_dp)))),derivative,ylo,yhi,step)
        if (.not.all(ieee_is_finite([ylo,yhi,step])).or.yhi<=ylo.or.step<=0.0_dp) then
            call metrics%delete()
            call unavailable(painter,width,height)
            return
        end if
        ny=max(1,min(12,nint((yhi-ylo)/step)))
        row_pitch=(b-t)/ny
        y_stride=max(1,ceiling((font_height+3.0_dp)/row_pitch))
        tick_width=0.0_dp
        do i=0,ny
            tick_width=max(tick_width,real(metrics%horizontalAdvance(tick_text(ylo+real(i,dp)*step)),dp))
        end do
        horizontal_tick_width=0.0_dp
        do i=0,4
            value=xlo+(0.25_dp*i)*(xhi-xlo)
            horizontal_tick_width=max(horizontal_tick_width,real(metrics%horizontalAdvance(tick_text(value)),dp))
        end do
        ! Reserve a line for the count of dimmed traces when the key cannot fit them all.
        legend_step=max(16.0_dp,font_height+2.0_dp)
        legend_capacity=max(1,int((height-12.0_dp)/legend_step))
        if(nactive>min(key_limit,legend_capacity))legend_capacity=max(1,legend_capacity-1)
        nkey=min(nactive,key_limit,legend_capacity)
        active=active_basis_column(s)
        if(active>nfunction)active=0
        if(active>0)then
            if(peaks(active)<=0.0_dp)active=0
        end if
        call choose_keys(peaks,keys,nkey,active)
        legend_summary=''
        if(nactive>nkey)legend_summary='+'//integer_text(nactive-nkey)//' dimmed'
        legend_rows=nkey
        if(len(legend_summary)>0)legend_rows=legend_rows+1
        legend_text_width=0.0_dp
        legend_width=max(9.0_dp,0.5_dp*horizontal_tick_width+4.0_dp)
        if(s%basis_legend.and.nkey>0)then
            do k=1,nkey
                legend_text_width=max(legend_text_width,real(metrics%horizontalAdvance(series_text(keys(k),derivative)),dp))
            end do
            legend_width=max(legend_width,legend_text_width+legend_label_offset+4.0_dp, &
                real(metrics%horizontalAdvance(legend_summary),dp)+12.0_dp)
        end if
        call metrics%delete()
        title='Rᵢ'
        if (derivative) title='∂Rᵢ/∂'//axis_name
        call painter%setFont(QFont(family='Noto Sans',pointSize=axis_title_size,italic=.true.))
        metrics=painter%fontMetrics()
        title_x=5.0_dp+real(metrics%ascent(),dp)
        title_half=0.5_dp*real(metrics%horizontalAdvance(title),dp)
        l=max(45.0_dp,title_x+real(metrics%descent(),dp)+tick_width+14.0_dp)
        call metrics%delete()
        r=width-legend_width-5.0_dp
        if (r-l<45.0_dp) then
            call unavailable(painter,width,height)
            return
        end if
        nx=4
        if (r-l<max(240.0_dp,4.0_dp*(horizontal_tick_width+8.0_dp))) nx=2
        if (r-l<2.0_dp*(horizontal_tick_width+8.0_dp)) nx=1
        call painter%fillRect(l,t,r-l,b-t,QColor(studio_panel_fill))
        call painter%setBrush(QBrush(style=Qt_NoBrush))
        call painter%setPen(QPen(QColor(studio_divider),1.0_dp))
        call painter%drawRect(l,t,r-l,b-t)
        do i=1,nx-1
            x=l+real(i,dp)*(r-l)/real(nx,dp)
            call painter%drawLine(x,t,x,b)
        end do
        do i=1,ny-1
            value=ylo+real(i,dp)*step
            y=b-(value-ylo)/(yhi-ylo)*(b-t)
            if (abs(value)<step*1.0e-8_dp) then
                call painter%setPen(QPen(QColor(123,150,161,165),1.0_dp,Qt_DashLine))
            else
                call painter%setPen(QPen(QColor(studio_divider),0.8_dp))
            end if
            call painter%drawLine(l,y,r,y)
        end do
        call painter%setPen(QPen(QColor(169,189,202),1.0_dp))
        call painter%drawLine(l,t,l,b)
        call painter%drawLine(l,b,r,b)
        do i=0,ny
            if (i/=ny.and.mod(i,y_stride)/=0) cycle
            if (i>0.and.i<ny.and.real(ny-i,dp)*row_pitch<font_height+3.0_dp) cycle
            value=ylo+real(i,dp)*step
            if (abs(value)<step*1.0e-8_dp) value=0.0_dp
            y=b-real(i,dp)*(b-t)/real(ny,dp)
            call painter%setPen(QPen(QColor(190,207,222),0.8_dp))
            call painter%drawLine(l-4.0_dp,y,l,y)
            call label_right(painter,l-7.0_dp,y,tick_text(value),chart_text_size)
        end do
        do i=0,nx
            a=real(i,dp)/real(nx,dp)
            x=l+a*(r-l)
            call painter%setPen(QPen(QColor(190,207,222),0.8_dp))
            call painter%drawLine(x,b,x,b+4.0_dp)
            call label_center(painter,x,b+font_height+4.0_dp,tick_text(xlo+a*(xhi-xlo)),chart_text_size)
        end do

        ! Point arrays are already evaluated by ForCAD. Only map them to pixels.
        xs=l+(plot%parameters-xlo)/(xhi-xlo)*(r-l)
        call painter%save()
        call painter%setClipRect(l-1.0_dp,t-2.0_dp,r-l+2.0_dp,b-t+3.0_dp)
        do j=1,nfunction
            if (any(keys(:nkey)==j).or.peaks(j)==0.0_dp) cycle
            ys=b-(plot%values(:,j)-ylo)/(yhi-ylo)*(b-t)
            call painter%setPen(QPen(QColor(151,181,191,85),1.0_dp,line_styles(mod(j-1,5)+1)))
            call draw_trace(painter,xs,ys)
        end do
        do k=1,nkey
            j=keys(k)
            if(j==active)cycle
            ys=b-(plot%values(:,j)-ylo)/(yhi-ylo)*(b-t)
            call painter%setPen(QPen(colors(mod(j-1,key_limit)+1),1.9_dp,line_styles(mod(j-1,5)+1)))
            call draw_trace(painter,xs,ys)
        end do
        if(active>0)then
            ys=b-(plot%values(:,active)-ylo)/(yhi-ylo)*(b-t)
            call painter%setPen(QPen(QColor(studio_panel_fill),5.0_dp))
            call draw_trace(painter,xs,ys)
            call painter%setPen(QPen(QColor(studio_active_edge),2.8_dp))
            call draw_trace(painter,xs,ys)
        end if
        if(s%domain_edit_knots)then
            show_knot=knot_drag_position(s,knot)
            if(.not.show_knot)show_knot=knot_selection(s,knot)
            if(show_knot.and.knot>xlo.and.knot<xhi)then
                x=l+(knot-xlo)/(xhi-xlo)*(r-l)
                call painter%setPen(QPen(QColor('#ffbf68'),1.4_dp,Qt_DashLine))
                call painter%drawLine(x,t,x,b)
            end if
        end if
        if (show_probe) then
            probe_x=l+(probe-xlo)/(xhi-xlo)*(r-l)
            call painter%setPen(QPen(QColor(axis_rgb(1,axis),axis_rgb(2,axis),axis_rgb(3,axis),160),1.0_dp,Qt_DotLine))
            call painter%drawLine(probe_x,t,probe_x,b)
        end if
        call painter%restore()
        if (show_probe) then
            call painter%setPen(QPen(style=Qt_NoPen))
            call painter%setBrush(axis_color)
            call painter%drawPolygon([probe_x-3.5_dp,probe_x+3.5_dp,probe_x],[t-3.0_dp,t-3.0_dp,t+3.0_dp])
            badge_left=max(7.0_dp,min(r-probe_width,probe_x-0.5_dp*probe_width))
            call painter%setPen(QPen(QColor(axis_rgb(1,axis),axis_rgb(2,axis),axis_rgb(3,axis),88),1.0_dp))
            call painter%setBrush(QColor(studio_heading))
            call painter%drawRect(badge_left,5.0_dp,probe_width,font_height+4.0_dp)
            call label(painter,badge_left+7.0_dp,7.0_dp+ascent,probe_text,chart_text_size,axis_color)
        end if

        if(s%basis_legend.and.nkey>0)then
            legend_first=0.5_dp*(t+b)-0.5_dp*real(legend_rows-1,dp)*legend_step
            legend_first=max(0.5_dp*font_height+6.0_dp,min(legend_first, &
                height-6.0_dp-0.5_dp*font_height-real(legend_rows-1,dp)*legend_step))
            call painter%setPen(QPen(QColor(studio_frame_edge),0.8_dp))
            call painter%drawLine(r+7.0_dp,max(5.0_dp,legend_first-0.5_dp*font_height),r+7.0_dp, &
                min(height-5.0_dp,legend_first+real(legend_rows-1,dp)*legend_step+0.5_dp*font_height))
            do k=1,nkey
                j=keys(k)
                y=legend_first+real(k-1,dp)*legend_step
                if(j==active)then
                    call painter%setPen(QPen(QColor(studio_active_edge),2.8_dp))
                    call painter%fillRect(r+legend_swatch_start+8.0_dp,y-3.5_dp,7.0_dp,7.0_dp,QColor(studio_active_edge))
                else
                    call painter%setPen(QPen(colors(mod(j-1,key_limit)+1),1.9_dp,line_styles(mod(j-1,5)+1)))
                end if
                call painter%drawLine(r+legend_swatch_start,y,r+legend_swatch_end,y)
                call label(painter,r+legend_label_offset,y+0.5_dp*(ascent-descent),series_text(j,derivative),chart_text_size)
            end do
            if (len(legend_summary)>0) then
                call label(painter,r+9.0_dp,legend_first+nkey*legend_step+0.5_dp*(ascent-descent), &
                           legend_summary,9.5_dp,QColor(studio_secondary_text))
            end if
        end if
        call label_center(painter,0.5_dp*(l+r),height-4.0_dp,axis_name,axis_title_size,axis_color,italic=.true.)
        call painter%save()
        call painter%translate(title_x,0.5_dp*(t+b)+title_half)
        call painter%rotate(-90.0_dp)
        call label(painter,0.0_dp,0.0_dp,title,axis_title_size,italic=.true.)
        call painter%restore()
    end subroutine paint_live_basis

    subroutine ordinate_limits(values,divisions,derivative,lower,upper,step)
        real(dp), intent(in) :: values(:,:)
        integer, intent(in) :: divisions
        logical, intent(in) :: derivative
        real(dp), intent(out) :: lower,upper,step
        real(dp) :: raw,magnitude,fraction,span
        integer :: exponent_value
        lower=min(0.0_dp,minval(values))
        upper=max(0.0_dp,maxval(values))
        if (upper==lower) then
            upper=1.0_dp
            if (derivative) lower=-1.0_dp
        end if
        span=upper-lower
        step=0.0_dp
        if (.not.ieee_is_finite(span).or.span<=0.0_dp) return
        raw=max(tiny(1.0_dp),span/real(divisions,dp))
        exponent_value=floor(log10(raw))
        magnitude=10.0_dp**exponent_value
        if (magnitude==0.0_dp.or..not.ieee_is_finite(magnitude)) return
        fraction=raw/magnitude
        if (fraction<=1.0_dp) then
            step=magnitude
        else if (fraction<=2.0_dp) then
            step=2.0_dp*magnitude
        else if (fraction<=2.5_dp) then
            step=2.5_dp*magnitude
        else if (fraction<=5.0_dp) then
            step=5.0_dp*magnitude
        else
            step=10.0_dp*magnitude
        end if
        lower=real(floor(lower/step),dp)*step
        upper=real(ceiling(upper/step),dp)*step
    end subroutine ordinate_limits

    integer function active_basis_column(s)result(column)
        type(studio_t),intent(in) :: s
        integer :: member,first,last
        column=0
        if(s%selected_control<=0)return
        if(s%selected_multipatch==0)then
            column=s%selected_control
        else if(s%shared_controls%valid)then
            associate(c=>s%shared_controls)
                member=findloc(c%members,s%live_scene%variant,dim=1)
                if(member==0)return
                first=c%offsets(member)+1
                last=c%offsets(member+1)
                column=findloc(c%map(first:last),s%selected_control,dim=1)
            end associate
        end if
    end function active_basis_column

    subroutine choose_keys(peaks,keys,count,active)
        real(dp), intent(in) :: peaks(:)
        integer, intent(in) :: count,active
        integer, intent(out) :: keys(key_limit)
        real(dp), allocatable :: remaining(:)
        integer :: i,j,selected,swap
        keys=0
        remaining=peaks
        if(active>0)remaining(active)=huge(1.0_dp)
        do i=1,count
            selected=maxloc(remaining,dim=1)
            keys(i)=selected
            remaining(selected)=-1.0_dp
        end do
        do i=2,count
            j=i
            do while (j>1)
                if (keys(j-1)<keys(j)) exit
                swap=keys(j-1); keys(j-1)=keys(j); keys(j)=swap
                j=j-1
            end do
        end do
    end subroutine choose_keys

    subroutine draw_trace(p,x,y)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: x(:),y(:)
        if (size(x)==1) then
            call p%drawEllipse(x(1)-1.5_dp,y(1)-1.5_dp,3.0_dp,3.0_dp)
        else
            call p%drawPolyline(x,y)
        end if
    end subroutine draw_trace

    subroutine backdrop(p,w,h)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: w,h
        call p%fillRect(0.0_dp,0.0_dp,w,h,QColor('#131e27'))
        call p%setRenderHint(QPainter_Antialiasing)
        call p%setRenderHint(QPainter_TextAntialiasing)
    end subroutine backdrop

    subroutine unavailable(p,w,h)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: w,h
        call label_center(p,0.5_dp*w,0.5_dp*h,'Basis functions unavailable',10.0_dp,color=QColor(175,195,206))
    end subroutine unavailable

    subroutine label(p,x,y,text,size,color,italic)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: x,y,size
        character(*), intent(in) :: text
        type(QColor), intent(in), optional :: color
        logical, intent(in), optional :: italic
        logical :: slanted
        slanted=.false.
        if (present(italic)) slanted=italic
        call p%setFont(QFont(family='Noto Sans',pointSize=size,italic=slanted))
        call p%setPen(QColor(237,243,247))
        if (present(color)) call p%setPen(color)
        call p%drawText(x,y,text)
    end subroutine label

    subroutine label_center(p,x,y,text,size,color,italic)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: x,y,size
        character(*), intent(in) :: text
        type(QColor), intent(in), optional :: color
        logical, intent(in), optional :: italic
        type(QFontMetrics) :: metrics
        logical :: slanted
        real(dp) :: left
        slanted=.false.
        if (present(italic)) slanted=italic
        call p%setFont(QFont(family='Noto Sans',pointSize=size,italic=slanted))
        metrics=p%fontMetrics()
        left=x-0.5_dp*real(metrics%horizontalAdvance(text),dp)
        call metrics%delete()
        call label(p,left,y,text,size,color,slanted)
    end subroutine label_center

    subroutine label_right(p,x,y,text,size)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: x,y,size
        character(*), intent(in) :: text
        type(QFontMetrics) :: metrics
        real(dp) :: left,baseline
        call p%setFont(QFont(family='Noto Sans',pointSize=size))
        metrics=p%fontMetrics()
        left=x-real(metrics%horizontalAdvance(text),dp)
        baseline=y+0.5_dp*real(metrics%ascent()-metrics%descent(),dp)
        call metrics%delete()
        call label(p,left,baseline,text,size)
    end subroutine label_right

    function integer_text(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text
        character(32) :: buffer
        write(buffer,'(i0)') value
        text=trim(buffer)
    end function integer_text

    function subscript(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text,plain
        character(3), parameter :: digits(0:9)=[character(3)::'₀','₁','₂','₃','₄','₅','₆','₇','₈','₉']
        integer :: i,digit
        plain=integer_text(value)
        text=''
        do i=1,len(plain)
            digit=iachar(plain(i:i))-iachar('0')
            if (digit>=0.and.digit<=9) text=text//digits(digit)
        end do
    end function subscript

    function series_text(column,derivative) result(text)
        integer, intent(in) :: column
        logical, intent(in) :: derivative
        character(:), allocatable :: text
        text='R'
        if (derivative) text=text//'′'
        text=text//subscript(column-1)
    end function series_text

    function tick_text(value) result(text)
        real(dp), intent(in) :: value
        character(:), allocatable :: text,mantissa,exponent_text
        character(40) :: buffer
        integer :: e,exponent_value,last
        if (value==0.0_dp) then
            text='0'
            return
        end if
        if (abs(value)>=10000.0_dp.or.abs(value)<0.001_dp) then
            write(buffer,'(es18.2e3)') value
            text=trim(adjustl(buffer))
            e=index(text,'E')
            if (e==0) return
            mantissa=text(:e-1)
            read(text(e+1:),*) exponent_value
            exponent_text=integer_text(exponent_value)
            last=len(mantissa)
            do while (last>1)
                if (mantissa(last:last)/='0') exit
                last=last-1
            end do
            if (mantissa(last:last)=='.') last=last-1
            text=mantissa(:last)//'e'//exponent_text
        else
            write(buffer,'(f20.4)') value
            text=trim(adjustl(buffer))
            last=len(text)
            do while (last>1)
                if (text(last:last)/='0') exit
                last=last-1
            end do
            if (text(last:last)=='.') last=last-1
            text=text(:last)
        end if
    end function tick_text
end module forcad_studio_live_plots
