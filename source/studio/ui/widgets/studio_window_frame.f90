module studio_window_frame
    use, intrinsic :: iso_c_binding, only: c_bool, c_int, c_ptr, c_associated
    use qt, only: QMouseEvent, QPoint, QPointF, QPushButton, QRect, QSize, QTabBar, QWidget, QtfEventFilter, &
        Qt_LeftButton, Qt_SizeHorCursor, Qt_SizeVerCursor, Qt_SizeFDiagCursor, Qt_SizeBDiagCursor
    implicit none(type,external)
    private
    public :: window_frame, install_window_frame, layout_window_grips

    integer, parameter :: horizontal(8)=[-1,0,1,-1,1,-1,0,1], vertical(8)=[-1,-1,-1,0,0,1,1,1]
    integer, parameter :: edge_width=5, corner_width=12
    type :: window_frame
        type(QWidget) :: window, title, grips(8)
        type(QTabBar) :: tabs
        type(QPushButton) :: maximize
        type(QPoint) :: press
        type(QRect) :: initial
        integer :: grip=0, drag_distance=0
        logical :: move_pending=.false., manual_drag=.false.
    end type

    interface
        integer(c_int) function studio_window_drag_distance() bind(C)
            import c_int
            implicit none(type,external)
        end function
        logical(c_bool) function studio_start_window_gesture(widget,x,y) bind(C)
            import c_bool,c_int,c_ptr
            implicit none(type,external)
            type(c_ptr),value :: widget
            integer(c_int),value :: x,y
        end function
    end interface

contains

    subroutine install_window_frame(frame,window,title,tabs,maximize)
        type(window_frame),target,intent(inout) :: frame
        class(QWidget),intent(in) :: window,title
        type(QTabBar),intent(in) :: tabs
        type(QPushButton),intent(in) :: maximize
        integer :: i,cursor

        frame%window=window
        frame%title=title
        frame%tabs=tabs
        frame%maximize=maximize
        frame%drag_distance=studio_window_drag_distance()
        call watch_pointer(frame,title)
        call watch_pointer(frame,tabs)
        do i=1,size(frame%grips)
            frame%grips(i)=QWidget(window)
            call frame%grips(i)%setProperty('studioResizeGrip',i)
            if(horizontal(i)==0)then
                cursor=Qt_SizeVerCursor
            else if(vertical(i)==0)then
                cursor=Qt_SizeHorCursor
            else
                cursor=merge(Qt_SizeFDiagCursor,Qt_SizeBDiagCursor,horizontal(i)==vertical(i))
            end if
            call frame%grips(i)%setCursor(cursor)
            call watch_pointer(frame,frame%grips(i))
        end do
        call layout_window_grips(frame)
    end subroutine

    subroutine watch_pointer(frame,widget)
        type(window_frame),target,intent(inout) :: frame
        class(QWidget),intent(in) :: widget
        type(QtfEventFilter) :: events

        events=QtfEventFilter(widget)
        call events%mousePressEvent%connect(pointer_press,frame)
        call events%mouseMoveEvent%connect(pointer_move,frame)
        call events%mouseReleaseEvent%connect(pointer_release,frame)
        call events%mouseDoubleClickEvent%connect(title_double_click,frame)
    end subroutine

    subroutine layout_window_grips(frame)
        type(window_frame),intent(inout) :: frame
        integer :: i,w,h,x,y,gw,gh
        logical :: enabled

        if(frame%window%isNull())return
        enabled=.not.(frame%window%isMaximized().or.frame%window%boolProperty('fullScreen'))
        w=frame%window%width()
        h=frame%window%height()
        do i=1,size(frame%grips)
            if(enabled)then
                gw=corner_width
                gh=corner_width
                x=merge(0,w-gw,horizontal(i)<0)
                y=merge(0,h-gh,vertical(i)<0)
                if(horizontal(i)==0)then
                    x=corner_width
                    gw=w-2*corner_width
                    gh=edge_width
                    y=merge(0,h-gh,vertical(i)<0)
                else if(vertical(i)==0)then
                    y=corner_width
                    gh=h-2*corner_width
                    gw=edge_width
                    x=merge(0,w-gw,horizontal(i)<0)
                end if
                call frame%grips(i)%setGeometry(QRect(x,y,gw,gh))
            end if
            call frame%grips(i)%setVisible(enabled)
        end do
    end subroutine

    logical function on_title(frame,global) result(draggable)
        type(window_frame),intent(in) :: frame
        type(QPoint),intent(in) :: global
        type(QWidget) :: child
        type(QPoint) :: pos
        type(QRect) :: bounds
        pos=frame%title%mapFromGlobal(global)
        draggable=.false.
        bounds=frame%title%rect()
        if(.not.bounds%contains(pos))return
        child=frame%window%childAt(frame%window%mapFromGlobal(global))
        if(child%isNull())return
        draggable=c_associated(child%ptr,frame%title%ptr)
        if(draggable)return
        draggable=child%inherits('QLabel')
        if(child%inherits('QTabBar'))then
            pos=frame%tabs%mapFromGlobal(global)
            draggable=frame%tabs%tabAt(pos%x,pos%y)<0
        end if
    end function

    subroutine pointer_press(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(QPointF) :: global
        type(QWidget) :: child
        integer :: i
        select type(frame=>data)
        type is(window_frame)
            if(event%button()/=Qt_LeftButton)return
            frame%move_pending=.false.
            frame%manual_drag=.false.
            if(frame%window%boolProperty('fullScreen'))return
            global=event%globalPosition()
            frame%press=global%toPoint()
            child=frame%window%childAt(frame%window%mapFromGlobal(frame%press))
            i=0
            if(.not.child%isNull())i=child%intProperty('studioResizeGrip',0)
            frame%grip=i
            frame%initial=frame%window%geometry()
            if(i>0)then
                if(frame%window%isMaximized())return
                frame%manual_drag=.not.studio_start_window_gesture(frame%window%ptr,horizontal(i),vertical(i))
            else
                if(.not.on_title(frame,frame%press))return
                frame%move_pending=.true.
            end if
            call event%accept()
        end select
    end subroutine

    subroutine pointer_move(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(QPointF) :: global
        type(QPoint) :: pos,delta
        type(QRect) :: rect
        type(QSize) :: smallest,largest
        integer :: i
        select type(frame=>data)
        type is(window_frame)
            if(iand(event%buttons(),Qt_LeftButton)==0)return
            if(.not.(frame%move_pending.or.frame%manual_drag))return
            global=event%globalPosition()
            pos=global%toPoint()
            delta=QPoint(pos%x-frame%press%x,pos%y-frame%press%y)
            if(frame%move_pending)then
                if(delta%manhattanLength()<frame%drag_distance)return
                frame%move_pending=.false.
                frame%manual_drag=.not.studio_start_window_gesture(frame%window%ptr,0,0)
            end if
            call event%accept()
            if(.not.frame%manual_drag.or.frame%window%isMaximized().or.frame%window%boolProperty('fullScreen'))return
            rect=frame%initial
            i=frame%grip
            if(i==0)then
                call frame%window%move(rect%x+delta%x,rect%y+delta%y)
            else
                smallest=frame%window%minimumSize()
                largest=frame%window%maximumSize()
                rect%width=max(smallest%width,min(largest%width,rect%width+horizontal(i)*delta%x))
                rect%height=max(smallest%height,min(largest%height,rect%height+vertical(i)*delta%y))
                if(horizontal(i)<0)rect%x=rect%x+frame%initial%width-rect%width
                if(vertical(i)<0)rect%y=rect%y+frame%initial%height-rect%height
                call frame%window%setGeometry(rect)
            end if
        end select
    end subroutine

    subroutine pointer_release(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        select type(frame=>data)
        type is(window_frame)
            if(event%button()/=Qt_LeftButton)return
            frame%move_pending=.false.
            frame%manual_drag=.false.
        end select
    end subroutine

    subroutine title_double_click(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(QPointF) :: global
        select type(frame=>data)
        type is(window_frame)
            if(event%button()/=Qt_LeftButton.or.frame%window%boolProperty('fullScreen'))return
            global=event%globalPosition()
            if(.not.on_title(frame,global%toPoint()))return
            frame%move_pending=.false.
            frame%manual_drag=.false.
            call event%accept()
            call frame%maximize%click()
        end select
    end subroutine
end module studio_window_frame
