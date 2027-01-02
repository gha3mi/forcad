module forcad_studio_viewport_depth
    use, intrinsic :: iso_c_binding, only: c_int32_t,c_int64_t,c_ptr,c_f_pointer,c_associated,c_null_ptr
    use forcad_render, only: raster_t => raster
    use forcad_studio_viewport_camera, only: viewport_thread_count
    use qt, only: QColor,QImage,QImage_Format_ARGB32_Premultiplied,QPainter,QPainter_SmoothPixmapTransform
    implicit none(type,external)
    private

    type, public :: viewport_image_t
        type(QImage) :: image
        integer(c_int32_t),pointer :: pixels(:,:)=>null()
    contains
        procedure :: create
        procedure :: draw
        procedure :: release
    end type viewport_image_t

    type, extends(raster_t), public :: viewport_depth_t
    contains
        procedure :: paint
    end type viewport_depth_t

contains

    subroutine create(self,extent,layer)
        class(viewport_image_t),intent(inout) :: self
        integer,intent(in) :: extent(2)
        type(QImage),optional,intent(inout) :: layer
        integer(c_int64_t) :: pitch
        type(c_ptr) :: address

        if(c_associated(self%image%ptr))call self%release()
        if(any(extent<1))return
        if(present(layer))then
            ! Keep a rejected layer with its caller. A resumed pass must have
            ! exactly the same dimensions, format and premultiplied alpha.
            if(layer%isNull())return
            if(layer%width()/=extent(1).or.layer%height()/=extent(2))return
            if(layer%format()/=QImage_Format_ARGB32_Premultiplied)return
            self%image%ptr=layer%ptr
            layer%ptr=c_null_ptr
        else
            self%image=QImage(extent(1),extent(2),QImage_Format_ARGB32_Premultiplied)
            if(self%image%isNull())return
            if(self%image%format()/=QImage_Format_ARGB32_Premultiplied)return
        end if
        ! Request writable storage once on the GUI thread. Detachment can
        ! change the stride, so measure it after acquiring the address.
        address=self%image%bits()
        if(.not.c_associated(address))return
        pitch=self%image%bytesPerLine()
        if(pitch<4_c_int64_t*extent(1).or.mod(pitch,4_c_int64_t)/=0)return
        if(self%image%sizeInBytes()<pitch*extent(2))return
        call c_f_pointer(address,self%pixels,[int(pitch/4),extent(2)])
    end subroutine create

    subroutine draw(self,painter,origin,extent,step)
        class(viewport_image_t),intent(inout) :: self
        type(QPainter),intent(inout) :: painter
        integer,intent(in) :: origin(2),extent(2),step

        nullify(self%pixels)
        if(step==1)then
            call painter%drawImage(origin(1),origin(2),self%image)
        else
            call painter%save()
            call painter%setRenderHint(QPainter_SmoothPixmapTransform)
            call painter%drawImage(origin(1),origin(2),extent(1)*step,extent(2)*step,self%image)
            call painter%restore()
        end if
    end subroutine draw

    subroutine release(self)
        class(viewport_image_t),intent(inout) :: self

        nullify(self%pixels)
        call self%image%delete()
    end subroutine release

    subroutine paint(self,painter)
        class(viewport_depth_t),intent(in) :: self
        type(QPainter),intent(inout) :: painter
        type(viewport_image_t) :: frame
        integer(c_int32_t) :: pixel
        integer(c_int32_t),allocatable :: row(:)
        integer :: x,y,alpha,rgb(3),extent(2),origin(2),step

        call self%image_bounds(origin,extent,step)
        if(.not.self%is_ready().or.any(extent<1))return
        call frame%create(extent)
        if(frame%image%isNull())then
            call frame%release()
            return
        end if
        if(associated(frame%pixels))then
            !$omp parallel do default(none) schedule(static) shared(self,extent,frame) &
            !$omp if(product(extent)>=150000) num_threads(viewport_thread_count(extent(2),128))
            do y=1,extent(2)
                call self%resolve_row(y,frame%pixels(:extent(1),y))
            end do
            !$omp end parallel do
        else
            allocate(row(extent(1)))
            call frame%image%fill(QColor(0,0,0,0))
            do y=1,extent(2)
                call self%resolve_row(y,row)
                do x=1,extent(1)
                    pixel=row(x)
                    alpha=ibits(pixel,24,8)
                    if(alpha==0)cycle
                    rgb=[ibits(pixel,16,8),ibits(pixel,8,8),ibits(pixel,0,8)]
                    if(alpha<255)rgb=(255*rgb+alpha/2)/alpha
                    call frame%image%setPixelColor(x-1,y-1,QColor(rgb(1),rgb(2),rgb(3),alpha))
                end do
            end do
        end if
        call frame%draw(painter,origin,extent,step)
        call frame%release()
    end subroutine paint

end module forcad_studio_viewport_depth
