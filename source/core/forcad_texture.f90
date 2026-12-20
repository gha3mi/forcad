! Immutable RGB texture data and projection onto native tensor-product face grids.
module forcad_texture
    use, intrinsic :: iso_fortran_env, only: int32,dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private

    type :: mip_level
        integer(int32),allocatable :: pixels(:,:)
    end type

    type,public :: raster_texture
        integer(int32),allocatable :: pixels(:,:) !! RGB packed as 0x00RRGGBB, indexed (column,row), top row first.
        type(mip_level),allocatable :: mips(:)
    contains
        procedure :: prepare => prepare_texture
    end type

    type,public :: raster_mapping
        logical :: planar=.false.,repeat=.true.
        real(dp) :: scale(2)=1,offset(2)=0,rotation=0 !! Tile lengths, translation in tiles, counterclockwise degrees.
        real(dp) :: origin(3)=0,x(3)=[1,0,0],y(3)=[0,1,0]
    contains
        procedure :: valid => valid_mapping
    end type

    ! A binding holds the image index in the caller's array, never a copy of the pixels.
    type,public :: texture_binding
        private
        integer,public :: image=0
        logical :: planar,wrap
        integer :: width
        real(dp) :: transform(2,3),offset(2),step(2),intervals(2),highlight(3)
    end type

    type,public :: texture_quad
        private
        logical :: wrap
        real(dp) :: origin(2),u(2),v(2),uv(2),highlight(3)
    end type

    ! Filter colors in linear light. The inverse lookup has enough precision to
    ! round-trip all 256 sRGB values without a power operation per sample.
    integer :: channel
    real(dp),parameter :: linear(0:255)=[(merge(channel/(255*12.92_dp), &
        ((channel/255.0_dp+0.055_dp)/1.055_dp)**2.4_dp,channel<=10),channel=0,255)]
    integer,parameter :: levels=4096
    integer,parameter :: srgb(0:levels)=[(nint(255*merge(12.92_dp*channel/levels, &
        1.055_dp*(real(channel,dp)/levels)**(1/2.4_dp)-0.055_dp,channel<=12)),channel=0,levels)]

    public :: move_texture,bind_texture,map_texture_quad,texture_color

contains

    pure logical function valid_mapping(self) result(valid)
        class(raster_mapping),intent(in) :: self
        real(dp),parameter :: tol=1.0e-10_dp

        valid=.false.
        if(.not.all(ieee_is_finite([self%scale,self%offset,self%rotation,self%origin,self%x,self%y])))return
        if(any(self%scale<tiny(1.0_dp)).or.any(abs(self%x)>1+tol).or.any(abs(self%y)>1+tol))return
        valid=abs(dot_product(self%x,self%y))<=tol.and.abs(dot_product(self%x,self%x)-1)<=tol.and. &
            abs(dot_product(self%y,self%y)-1)<=tol
    end function

    subroutine move_texture(from,to)
        type(raster_texture),intent(inout) :: from
        type(raster_texture),intent(out) :: to

        call move_alloc(from%pixels,to%pixels)
        call move_alloc(from%mips,to%mips)
    end subroutine

    subroutine prepare_texture(self,status)
        class(raster_texture),intent(inout) :: self
        integer,intent(out),optional :: status
        integer :: extent(2),n,i,stat

        if(present(status))status=1
        if(allocated(self%mips))deallocate(self%mips)
        if(.not.allocated(self%pixels))return
        if(any(shape(self%pixels)<1))return
        extent=shape(self%pixels)
        n=0
        do while(any(extent>1))
            extent=(extent+1)/2
            n=n+1
        end do
        allocate(self%mips(n),stat=stat)
        if(stat/=0)return
        extent=shape(self%pixels)
        do i=1,n
            extent=(extent+1)/2
            allocate(self%mips(i)%pixels(extent(1),extent(2)),stat=stat)
            if(stat/=0)then
                deallocate(self%mips)
                return
            end if
            if(i==1)then
                call downsample(self%pixels,self%mips(i)%pixels)
            else
                call downsample(self%mips(i-1)%pixels,self%mips(i)%pixels)
            end if
        end do
        if(present(status))status=0
    end subroutine

    pure function linear_rgb(pixel) result(rgb)
        integer(int32),intent(in) :: pixel
        real(dp) :: rgb(3)

        rgb=[linear(ibits(pixel,16,8)),linear(ibits(pixel,8,8)),linear(ibits(pixel,0,8))]
    end function

    pure subroutine downsample(source,target)
        integer(int32),intent(in) :: source(:,:)
        integer(int32),intent(out) :: target(:,:)
        integer :: x,y,i,j,rgb(3)
        real(dp) :: average(3),step(2),lo(2),hi(2),weight

        ! Integrate the exact source footprint so odd dimensions do not bias the last texel.
        step=real(shape(source),dp)/shape(target)
        do y=1,size(target,2)
            do x=1,size(target,1)
                lo=step*[x-1,y-1]
                hi=min(real(shape(source),dp),step*[x,y])
                average=0
                do j=1+int(lo(2)),ceiling(hi(2))
                    do i=1+int(lo(1)),ceiling(hi(1))
                        weight=product(min(hi,real([i,j],dp))-max(lo,real([i-1,j-1],dp)))
                        average=average+linear_rgb(source(i,j))*weight
                    end do
                end do
                rgb=srgb(nint(average*(levels/product(step))))
                target(x,y)=ior(shiftl(rgb(1),16),ior(shiftl(rgb(2),8),rgb(3)))
            end do
        end do
    end subroutine

    subroutine bind_texture(binding,image,mapping,counts,source_counts,center,basis,screen,scale,highlight)
        !! Use the index of the prepared image in the texture array supplied at draw time.
        !! An omitted camera uses world XYZ directly. The default mapping uses normalized
        !! NURBS parameters in the supplied face grid order (UV, VW or WU).
        type(texture_binding),intent(out) :: binding
        integer,intent(in) :: image
        type(raster_mapping),intent(in) :: mapping
        integer,intent(in) :: counts(2)
        integer,intent(in),optional :: source_counts(2)
        real(dp),intent(in),optional :: center(3),basis(3,3),screen(2),scale,highlight(3)
        real(dp) :: c,s,angle

        if(image<1.or.any(counts<2))return
        if(.not.mapping%valid())return
        binding%highlight=0
        if(present(highlight))binding%highlight=highlight
        binding%width=counts(1)
        binding%intervals=counts-1
        if(present(source_counts))binding%intervals=max(counts,source_counts)-1
        binding%step=binding%intervals/(counts-1)
        binding%planar=mapping%planar
        binding%wrap=mapping%repeat
        angle=mod(mapping%rotation,360.0_dp)*(acos(-1.0_dp)/180)
        c=cos(angle)
        s=sin(angle)
        binding%offset=-mapping%offset
        if(mapping%planar)then
            binding%transform(1,:)=(c*mapping%x+s*mapping%y)/mapping%scale(1)
            binding%transform(2,:)=(-s*mapping%x+c*mapping%y)/mapping%scale(2)
            ! Fold the inverse orthographic projection into the two planar rows once per face.
            if(present(scale))then
                if(.not.(present(center).and.present(basis).and.present(screen)).or.scale<=0)return
                binding%offset=binding%offset+matmul(binding%transform,center-mapping%origin)
                binding%transform=matmul(binding%transform,transpose(basis))
                binding%transform(:,:2)=binding%transform(:,:2)/scale
                binding%offset=binding%offset-matmul(binding%transform(:,:2),screen)
            else
                binding%offset=binding%offset-matmul(binding%transform,mapping%origin)
            end if
        else
            binding%transform(:,1)=[c,-s]/mapping%scale
            binding%transform(:,2)=[s,c]/mapping%scale
            binding%transform(:,3)=0
        end if
        if(.not.all(ieee_is_finite(binding%transform)).or..not.all(ieee_is_finite(binding%offset)))return
        binding%image=image
    end subroutine

    pure subroutine map_texture_quad(binding,images,points,base,pixel_step,quad,level)
        type(raster_texture),intent(in) :: images(:)
        type(texture_binding),intent(in) :: binding
        real(dp),intent(in) :: points(3,4)
        integer,intent(in) :: base,pixel_step
        type(texture_quad),intent(out) :: quad
        integer,intent(out) :: level
        real(dp) :: xy(2),lo(2),hi(2),du(2),dv(2),a(2),b(2),dx(2),dy(2),extent(2),footprint,det

        level=-1
        if(binding%image<1.or.binding%image>size(images))return
        if(.not.allocated(images(binding%image)%mips).or..not.allocated(images(binding%image)%pixels))return
        if(binding%planar)then
            quad%origin=binding%offset+matmul(binding%transform,points(:,1))
            quad%u=matmul(binding%transform,points(:,2)-points(:,1))
            quad%v=matmul(binding%transform,points(:,4)-points(:,1))
            quad%uv=matmul(binding%transform,points(:,3)-points(:,4))-quad%u
        else
            ! Recover the original sample indices even for a decimated navigation grid.
            xy=[mod(base-1,binding%width),(base-1)/binding%width]
            lo=anint(xy*binding%step)/binding%intervals
            hi=anint((xy+1)*binding%step)/binding%intervals
            quad%origin=binding%offset+matmul(binding%transform(:,:2),lo)
            quad%u=binding%transform(:,1)*(hi(1)-lo(1))
            quad%v=binding%transform(:,2)*(hi(2)-lo(2))
            quad%uv=0
        end if
        ! Leave room for all four bilinear terms before wrapping a finite coordinate.
        if(.not.all(abs([quad%origin,quad%u,quad%v,quad%uv])<=huge(1.0_dp)/8))return
        ! Estimate the texel footprint from the inverse screen Jacobian at the quad center.
        a=0.5_dp*(points(:2,2)-points(:2,1)+points(:2,3)-points(:2,4))
        b=0.5_dp*(points(:2,4)-points(:2,1)+points(:2,3)-points(:2,2))
        det=a(1)*b(2)-a(2)*b(1)
        level=0
        if(abs(det)>tiny(det))then
            extent=real(shape(images(binding%image)%pixels),dp)*pixel_step
            du=(quad%u+0.5_dp*quad%uv)*extent
            dv=(quad%v+0.5_dp*quad%uv)*extent
            dx=(du*b(2)-dv*a(2))/det
            dy=(dv*a(1)-du*b(1))/det
            footprint=max(dot_product(dx,dx),dot_product(dy,dy))
            if(.not.ieee_is_finite(footprint))then
                level=size(images(binding%image)%mips)
            else if(footprint>=2)then
                level=min(size(images(binding%image)%mips),exponent(footprint)/2)
            end if
        end if
        quad%highlight=binding%highlight
        quad%wrap=binding%wrap
    end subroutine

    pure function texture_color(quad,pixels,uv,light) result(rgb)
        integer(int32),contiguous,intent(in) :: pixels(:,:)
        type(texture_quad),intent(in) :: quad
        real(dp),intent(in) :: uv(2),light(3)
        real(dp) :: rgb(3),st(2),f(2),a(3),b(3)
        integer :: lo(2),hi(2),extent(2)

        st=quad%origin+uv(1)*quad%u+uv(2)*(quad%v+uv(1)*quad%uv)
        ! Positive V points up, while decoded image rows run down from the top.
        st(2)=1-st(2)
        extent=shape(pixels)
        if(quad%wrap)then
            st=st-aint(st)
            where(st<0)st=st+1
            st=st*extent-0.5_dp
            lo=floor(st)
            f=st-lo
            hi=lo+1
            where(lo<0)lo=extent-1
            where(hi>=extent)hi=0
        else
            st=max(0.0_dp,min(1.0_dp,st))*extent-0.5_dp
            lo=floor(st)
            f=st-lo
            hi=min(lo+1,extent-1)
            lo=max(0,lo)
        end if
        lo=lo+1
        hi=hi+1
        a=(1-f(1))*linear_rgb(pixels(lo(1),lo(2)))+f(1)*linear_rgb(pixels(hi(1),lo(2)))
        b=(1-f(1))*linear_rgb(pixels(lo(1),hi(2)))+f(1)*linear_rgb(pixels(hi(1),hi(2)))
        ! Leave selection and hover highlights visible even on black texels.
        rgb=linear(nint(max(0.0_dp,min(255.0_dp,light-quad%highlight))))
        rgb=srgb(nint(levels*((1-f(2))*a+f(2)*b)*rgb))+quad%highlight
    end function
end module forcad_texture
