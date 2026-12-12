module studio_viewport_depth
    use, intrinsic :: iso_c_binding, only: c_int32_t,c_int,c_ptr,c_f_pointer,c_associated
    use forcad_raster, only: face_raster,quad_may_cover_sample
    use studio_viewport_camera, only: viewport_thread_count
    use qt, only: QColor,QImage,QPainter,QPainter_SmoothPixmapTransform
    implicit none(type,external)
    private
    public :: quad_may_cover_sample

    type, extends(face_raster), public :: viewport_depth_t
    contains
        procedure :: paint
    end type viewport_depth_t

    interface
        function studio_image_argb32_pixels(image,stride) bind(C) result(address)
            import :: c_ptr,c_int
            implicit none(type, external)
            type(c_ptr),value :: image
            integer(c_int),intent(out) :: stride
            type(c_ptr) :: address
        end function studio_image_argb32_pixels
    end interface

contains

    subroutine paint(self,painter)
        class(viewport_depth_t),intent(in) :: self
        type(QPainter),intent(inout) :: painter
        type(QImage) :: image
        integer(c_int32_t) :: pixel
        integer(c_int32_t),allocatable :: row(:)
        integer(c_int32_t),pointer :: image_pixels(:,:)
        integer(c_int) :: stride
        type(c_ptr) :: address
        integer :: x,y,alpha,rgb(3),extent(2),origin(2),step

        call self%image_bounds(origin,extent,step)
        if(.not.self%ready().or.any(extent<1))return
        image=QImage(extent(1),extent(2))
        if(image%isNull())then
            call image%delete()
            return
        end if
        address=studio_image_argb32_pixels(image%ptr,stride)
        if(c_associated(address))then
            call c_f_pointer(address,image_pixels,[int(stride),extent(2)])
            !$omp parallel do default(none) schedule(static) shared(self,extent,image_pixels) &
            !$omp if(product(extent)>=150000) num_threads(viewport_thread_count())
            do y=1,extent(2)
                call self%resolve_row(y,image_pixels(:extent(1),y))
            end do
            !$omp end parallel do
        else
            allocate(row(extent(1)))
            call image%fill(QColor(0,0,0,0))
            do y=1,extent(2)
                call self%resolve_row(y,row)
                do x=1,extent(1)
                    pixel=row(x)
                    alpha=ibits(pixel,24,8)
                    if(alpha==0)cycle
                    rgb=[ibits(pixel,16,8),ibits(pixel,8,8),ibits(pixel,0,8)]
                    if(alpha<255)rgb=(255*rgb+alpha/2)/alpha
                    call image%setPixelColor(x-1,y-1,QColor(rgb(1),rgb(2),rgb(3),alpha))
                end do
            end do
        end if
        if(step==1)then
            call painter%drawImage(origin(1),origin(2),image)
        else
            extent=extent*step
            call painter%save()
            call painter%setRenderHint(QPainter_SmoothPixmapTransform)
            call painter%drawImage(origin(1),origin(2),extent(1),extent(2),image)
            call painter%restore()
        end if
        call image%delete()
    end subroutine paint

end module studio_viewport_depth
