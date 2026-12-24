module forcad_progressive
    !! Tile scheduling and scene-linear accumulation for still images.
    use, intrinsic :: iso_fortran_env, only: int64,real32,dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_camera, only: output_ray
    use forcad_raster, only: grid_lighting,raster_texture,diffuse_path,follow_ray
    use forcad_texture, only: max_ray_depth
    implicit none(type,external)
    private

    type,public :: render_settings
        integer :: samples=16,bounces=1,scale=1,seed=0
        real(dp) :: seconds=0,tolerance=0,aperture=0,focus=0,occlusion=0
    contains
        procedure :: valid
    end type

    type,public :: progressive_image
        type(render_settings) :: settings
        real(real32),allocatable :: rgb(:,:,:)
        real(real32),allocatable,private :: variance(:,:)
        integer :: passes=0,offset=0
        logical :: finished=.false.,unsupported=.false.
        real(dp) :: error=0
        real(dp),private :: sum_m2=0
    contains
        procedure :: initialize
        procedure :: advance
    end type

contains

    pure logical function valid(self)
        class(render_settings),intent(in) :: self
        real(dp) :: limits(5)
        limits=[self%seconds,self%tolerance,self%aperture,self%focus,self%occlusion]
        valid=all(ieee_is_finite(limits)).and.all(limits>=0).and.self%tolerance<=1.and. &
            self%samples>=1.and.self%samples<=1000000.and.self%seed>=0.and. &
            self%bounces>=0.and.self%bounces<=max_ray_depth.and.self%scale>=1.and. &
            self%scale<=8.and.(self%occlusion==0.or.self%bounces==0)
    end function

    subroutine initialize(self,settings,width,height,budget,ok)
        class(progressive_image),intent(out) :: self
        type(render_settings),intent(in) :: settings
        integer,intent(in) :: width,height
        integer(int64),intent(in) :: budget
        logical,intent(out) :: ok
        integer :: w,h,stat
        integer(int64) :: pixels

        ok=.false.
        if(.not.settings%valid().or.min(width,height)<1)return
        pixels=int(width,int64)*height
        if(pixels>huge(w)/settings%scale**2)return
        pixels=pixels*settings%scale**2
        ! Include the resolved 32-bit display buffer in the reservation.
        if(pixels>budget/merge(20,16,settings%tolerance>0))return
        w=width*settings%scale
        h=height*settings%scale
        allocate(self%rgb(3,w,h),stat=stat)
        if(stat/=0)return
        if(settings%tolerance>0)then
            allocate(self%variance(w,h),stat=stat)
            if(stat/=0)then
                deallocate(self%rgb)
                return
            end if
        end if
        self%settings=settings
        ok=.true.
    end subroutine

    pure subroutine sample_pixel(light,images,settings,x,y,pixel,pass,front,rgb,unsupported)
        type(grid_lighting),intent(in) :: light
        type(raster_texture),intent(in),optional :: images(:)
        type(render_settings),intent(in) :: settings
        integer,intent(in) :: x,y,pixel,pass
        real(dp),intent(in) :: front
        real(dp),intent(out) :: rgb(3)
        logical,intent(inout) :: unsupported
        type(diffuse_path) :: path
        real(dp) :: uv(2),lens(2),origin(3),ray(3),angle

        ! Scramble absolute pixel and pass identifiers, never a worker or tile ID.
        path%state=modulo(pixel*73856093_int64+pass*19349663_int64+settings%seed*83492791_int64,2147483646_int64)
        path%state=1+modulo(path%state*path%state,2147483646_int64)
        path%remaining=settings%bounces
        path%occlusion=settings%occlusion
        uv=0.5_dp
        if(settings%samples>1)call path%uniform(uv)
        uv=([x-1,y-1]+uv)/settings%scale
        lens=0
        if(light%camera%distance>0.and.settings%aperture>0)then
            call path%uniform(lens)
            angle=2*acos(-1.0_dp)*lens(2)
            lens=0.5_dp*settings%aperture*sqrt(lens(1))*[cos(angle),sin(angle)]
        end if
        call output_ray(light%camera,uv,front,lens,settings%focus,origin,ray)
        call follow_ray(light,origin,ray,max_ray_depth,images,rgb,unsupported,path)
    end subroutine

    subroutine advance(self,light,images,packet,threads,elapsed)
        !! The caller owns a read-only scene for one bounded packet. Return
        !! before servicing cancellation, edits or deallocation on the GUI thread.
        class(progressive_image),intent(inout) :: self
        type(grid_lighting),intent(in) :: light
        type(raster_texture),optional,intent(in) :: images(:)
        integer,intent(in) :: packet,threads
        real(dp),intent(in) :: elapsed
        integer :: w,h,i,x,y,n,last
        real(dp) :: front,value(3),delta(3)
        logical :: issue

        if(self%finished.or..not.allocated(self%rgb).or.packet<1)return
        if(.not.associated(light%visibility).or..not.associated(light%scene))return
        if(self%settings%seconds>0.and.elapsed>=self%settings%seconds)then
            self%finished=.true.
            return
        end if
        w=size(self%rgb,2)
        h=size(self%rgb,3)
        last=self%offset+min(packet,w*h-self%offset)
        n=self%passes+1
        front=light%visibility%front_distance(light%camera%center,light%camera%basis(3,:))
        issue=.false.
        !$omp parallel do default(shared) private(x,y,value,delta) reduction(.or.:issue) &
        !$omp num_threads(max(1,threads)) schedule(dynamic,32) if(threads>1.and.packet>=128)
        do i=self%offset,last-1
            x=mod(i,w)+1
            y=i/w+1
            call sample_pixel(light,images,self%settings,x,y,i,n,front,value,issue)
            if(n==1)then
                self%rgb(:,x,y)=real(value,real32)
                if(allocated(self%variance))self%variance(x,y)=0
            else
                delta=value-real(self%rgb(:,x,y),dp)
                self%rgb(:,x,y)=self%rgb(:,x,y)+real(delta/n,real32)
                if(allocated(self%variance))self%variance(x,y)=self%variance(x,y)+real(sum(delta**2)*(n-1)/n,real32)
            end if
        end do
        !$omp end parallel do
        ! Reduce just this packet, in pixel order. Avoid scanning the entire
        ! image at a pass boundary on the UI thread.
        if(allocated(self%variance).and.n>=4)then
            do i=self%offset,last-1
                self%sum_m2=self%sum_m2+self%variance(1+mod(i,w),1+i/w)
            end do
        end if
        self%unsupported=self%unsupported.or.issue
        self%offset=last
        if(last<w*h)return
        self%offset=0
        self%passes=n
        self%finished=n>=self%settings%samples
        if(allocated(self%variance).and.n>=4)then
            ! RMS standard error across RGB channels, in scene-linear units.
            self%error=sqrt(self%sum_m2/(3.0_dp*w*h*n*(n-1)))
            self%sum_m2=0
            self%finished=self%finished.or.self%error<=self%settings%tolerance
        end if
    end subroutine
end module forcad_progressive
