! Immutable RGB texture data and projection onto native tensor-product face grids.
module forcad_texture
    use forcad_kinds, only: rk
    use forcad_camera, only: viewport_camera,default_camera,view_position,projection_weight,camera_visible
    use forcad_utils, only: coordinate_frame,frame_from_points
    use, intrinsic :: iso_fortran_env, only: int32,int64,dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private

    integer,parameter,public :: projection_uv=0,projection_planar=1,projection_cylindrical=2,projection_spherical=3, &
        projection_box=4,projection_triplanar=5,projection_uvw=6
    character(11),parameter :: projections(0:projection_uvw)=[character(11) :: &
        'uv','planar','cylindrical','spherical','box','triplanar','uvw']
    real(dp),parameter :: pi=acos(-1.0_dp)
    ! Local YZ, XZ and XY. Opposite normals and reversed face parameterizations agree.
    integer,parameter :: planes(2,3)=reshape([2,3,1,3,1,2],[2,3])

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
        integer :: projection=projection_uv
        logical :: repeat=.true.
        real(dp) :: scale(2)=1,offset(2)=0,rotation=0 !! Tile lengths, translation in tiles, counterclockwise degrees.
        real(dp) :: origin(3)=0,x(3)=[1,0,0],y(3)=[0,1,0]
        logical :: patch_local=.false. !! Resolve the spatial frame from the control net at draw time.
    contains
        procedure :: valid => valid_mapping
    end type

    ! A binding holds the image index in the caller's array, never a copy of the pixels.
    type,public :: texture_binding
        private
        integer,public :: image=0
        type(viewport_camera) :: camera=default_camera
        logical :: wrap
        integer :: width,projection,face=0
        real(dp) :: frame(3,3),origin(3),tile(2,2),offset(2),step(2),intervals(2),highlight(3)
    end type

    type,public :: texture_quad
        private
        logical :: wrap
        integer :: projection
        ! Bilinear coefficients in texture space for UV and planar, local XYZ otherwise.
        real(dp) :: origin(3),u(3),v(3),uv(3),highlight(3),tile(2,2),offset(2),normal(3,3)
    end type

    ! Filter colors in linear light. The inverse lookup has enough precision to
    ! round-trip all 256 sRGB values without a power operation per sample.
    integer :: channel
    real(dp),parameter :: linear(0:255)=[(merge(channel/(255*12.92_dp), &
        ((channel/255.0_dp+0.055_dp)/1.055_dp)**2.4_dp,channel<=10),channel=0,255)]
    integer,parameter :: levels=4096
    integer,parameter :: srgb(0:levels)=[(nint(255*merge(12.92_dp*channel/levels, &
        1.055_dp*(real(channel,dp)/levels)**(1/2.4_dp)-0.055_dp,channel<=12)),channel=0,levels)]

    public :: grayscale,move_texture,bind_texture,map_texture_quad,texture_color,patch_texture_frame
    public :: projection_name,projection_code,projection_lengths,valid_uvw_extent
    public :: srgb_to_linear,linear_to_srgb

contains

    pure elemental real(dp) function srgb_to_linear(channel) result(value)
        !! Decode a continuous sRGB channel (0 to 255) to linear intensity.
        real(dp),intent(in) :: channel
        integer :: index

        value=0
        if(.not.ieee_is_finite(channel))return
        value=max(0.0_dp,min(255.0_dp,channel))
        index=int(value)
        if(value==index)then
            value=linear(index)
        else if(value<=255*0.04045_dp)then
            value=value/(255*12.92_dp)
        else
            value=((value/255+0.055_dp)/1.055_dp)**2.4_dp
        end if
    end function srgb_to_linear

    pure elemental real(dp) function linear_to_srgb(value) result(channel)
        !! Encode display intensity as an unrounded sRGB channel (0 to 255).
        real(dp),intent(in) :: value

        channel=0
        if(.not.ieee_is_finite(value))return
        if(value>=1)then
            channel=255
        else if(value<=0.0031308_dp)then
            channel=255*12.92_dp*max(0.0_dp,value)
        else
            channel=255*(1.055_dp*value**(1.0_dp/2.4_dp)-0.055_dp)
        end if
    end function linear_to_srgb

    ! A scalar field is sampled as normalized linear intensity. Reuse the
    ! display conversion from the texture filter for all three channels.
    pure integer(int32) function grayscale(linear_intensity) result(pixel)
        real(dp),intent(in) :: linear_intensity

        pixel=srgb(nint(levels*max(0.0_dp,min(1.0_dp,linear_intensity))))*int(z'010101',int32)
    end function grayscale

    pure function projection_name(projection) result(name)
        integer,intent(in) :: projection
        character(len(projections)) :: name

        name=''
        if(projection>=projection_uv.and.projection<=projection_uvw)name=projections(projection)
    end function

    pure integer function projection_code(name) result(projection)
        character(*),intent(in) :: name

        projection=findloc(projections,name,dim=1)-1
    end function

    pure function projection_lengths(projection) result(lengths)
        !! True for tile scales measured in model length units.
        integer,intent(in) :: projection
        logical :: lengths(2)

        select case(projection)
        case(projection_planar,projection_box,projection_triplanar)
            lengths=.true.
        case(projection_cylindrical)
            lengths=[.false.,.true.]
        case default
            lengths=.false.
        end select
    end function

    !> Six square faces in one row. Each 2:1 reduction must preserve all six boundaries.
    pure logical function valid_uvw_extent(dims) result(valid)
        integer,intent(in) :: dims(2)

        valid=.false.
        if(dims(2)<2.or.dims(2)>1024)return
        valid=dims(1)==6*dims(2).and.popcnt(dims(2))==1
    end function

    pure logical function valid_mapping(self) result(valid)
        class(raster_mapping),intent(in) :: self
        real(dp),parameter :: tol=1.0e-10_dp

        valid=.false.
        if(self%projection<projection_uv.or.self%projection>projection_uvw)return
        if(.not.all(ieee_is_finite([self%scale,self%offset,self%rotation,self%origin,self%x,self%y])))return
        if(self%patch_local.or.self%projection==projection_uvw)then
            if(any(self%origin/=0).or.any(self%x/=[1,0,0]).or.any(self%y/=[0,1,0]))return
            if(self%patch_local.and.(self%projection==projection_uv.or.self%projection==projection_uvw))return
            if(self%projection==projection_uvw)then
                valid=.not.self%repeat.and.all(self%scale==1).and.all(self%offset==0).and.self%rotation==0
                return
            end if
        end if
        if(any(self%scale<tiny(1.0_dp)).or.any(abs(self%x)>1+tol).or.any(abs(self%y)>1+tol))return
        valid=abs(dot_product(self%x,self%y))<=tol.and.abs(dot_product(self%x,self%x)-1)<=tol.and. &
            abs(dot_product(self%y,self%y)-1)<=tol
    end function

    !> Attach a spatial projection to the first control and the U and V tangents.
    !! Controls are Cartesian columns in U-fastest order. For collapsed corners
    !! try W, then a noncollinear pair from the net. Never use a display grid.
    !! A live linear transform acts on the two tangents. The caller moves the
    !! origin with the same pivot and translation used for the patch.
    pure subroutine patch_texture_frame(controls,counts,frame,ok,linear)
        real(dp),intent(in) :: controls(:,:)
        integer,intent(in) :: counts(3)
        type(coordinate_frame),intent(out) :: frame
        logical,intent(out) :: ok
        real(dp),intent(in),optional :: linear(3,3)
        real(dp) :: x(3),edge(3)
        integer :: i,j,n,plane
        logical :: have_x

        ok=.false.
        if(size(controls,1)/=3.or.any(counts<[2,2,1]))return
        n=size(controls,2)
        if(int(counts(1),int64)*counts(2)>n)return
        plane=counts(1)*counts(2)
        if(int(plane,int64)*counts(3)/=n)return
        have_x=.false.
        do i=1,n+2
            select case(i)
            case(1)
                j=2
            case(2)
                j=1+counts(1)
            case(3)
                if(counts(3)==1)cycle
                j=1+plane
            case default
                j=i-2
                if(j==2.or.j==1+counts(1).or.j==1+plane)cycle
            end select
            edge=controls(:,j)-controls(:,1)
            if(present(linear))edge=matmul(linear,edge)
            if(all(edge==0))cycle
            if(.not.have_x)then
                x=edge
                have_x=.true.
                cycle
            end if
            call frame_from_points([0.0_rk,0.0_rk,0.0_rk],real(x,rk),real(edge,rk),frame,ok)
            if(.not.ok)cycle
            frame%origin=real(controls(:,1),rk)
            return
        end do
    end subroutine patch_texture_frame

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

        ! An exact 2:1 reduction has four unit weights. Keep the same
        ! summation order in linear light and skip all footprint clipping.
        if(all(shape(source)==2*shape(target)))then
            do y=1,size(target,2)
                j=2*y-1
                do x=1,size(target,1)
                    i=2*x-1
                    average=linear_rgb(source(i,j))+linear_rgb(source(i+1,j))
                    average=average+linear_rgb(source(i,j+1))
                    average=average+linear_rgb(source(i+1,j+1))
                    rgb=srgb(nint(average*(levels/4.0_dp)))
                    target(x,y)=ior(shiftl(rgb(1),16),ior(shiftl(rgb(2),8),rgb(3)))
                end do
            end do
            return
        end if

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

    pure function cross(a,b) result(c)
        real(dp),intent(in) :: a(3),b(3)
        real(dp) :: c(3)

        c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
    end function

    subroutine bind_texture(binding,image,mapping,counts,source_counts,center,basis,screen,scale,highlight,face,attachment,camera)
        !! Use the index of the prepared image in the texture array supplied at draw time.
        !! An omitted camera uses world XYZ directly. The default mapping uses normalized
        !! NURBS parameters in the supplied face grid order (UV, VW or WU).
        !! For UVW, face 1 to 6 selects U min/max, V min/max or W min/max. A surface uses W min.
        !! Supply the frame from patch_texture_frame for a patch-local mapping.
        type(texture_binding),intent(out) :: binding
        integer,intent(in) :: image
        type(raster_mapping),intent(in) :: mapping
        integer,intent(in) :: counts(2)
        integer,intent(in),optional :: source_counts(2),face
        real(dp),intent(in),optional :: center(3),basis(3,3),screen(2),scale,highlight(3)
        type(coordinate_frame),intent(in),optional :: attachment
        type(viewport_camera),intent(in),optional :: camera
        real(dp) :: c,s,angle,origin(3),x(3),y(3)

        if(image<1.or.any(counts<2))return
        if(.not.mapping%valid())return
        if(present(camera))then
            if(camera%scale<=0)return
            binding%camera=camera
        end if
        binding%highlight=0
        if(present(highlight))binding%highlight=highlight
        binding%width=counts(1)
        binding%intervals=counts-1
        if(present(source_counts))binding%intervals=max(counts,source_counts)-1
        binding%step=binding%intervals/(counts-1)
        binding%projection=mapping%projection
        binding%wrap=mapping%repeat
        if(mapping%projection==projection_uvw)then
            binding%face=5
            if(present(face))binding%face=face
            if(binding%face<1.or.binding%face>6)return
            binding%projection=projection_uv
        end if
        angle=mod(mapping%rotation,360.0_dp)*(pi/180)
        c=cos(angle)
        s=sin(angle)
        binding%offset=-mapping%offset
        if(mapping%projection==projection_cylindrical)then
            ! Turns and model lengths are incommensurate. Rotate in tile space.
            binding%tile(:,1)=[c,-s]/mapping%scale(1)
            binding%tile(:,2)=[s,c]/mapping%scale(2)
        else
            binding%tile(:,1)=[c,-s]/mapping%scale
            binding%tile(:,2)=[s,c]/mapping%scale
        end if
        if(binding%projection/=projection_uv)then
            if(mapping%patch_local)then
                if(.not.present(attachment))return
                if(.not.attachment%valid())return
                origin=real(attachment%origin,dp)
                x=real(attachment%axes(:,1),dp)
                y=real(attachment%axes(:,2),dp)
            else
                origin=mapping%origin
                x=mapping%x
                y=mapping%y
            end if
            binding%frame(1,:)=x
            binding%frame(2,:)=y
            binding%frame(3,:)=cross(x,y)
            binding%origin=0
            ! Fold the inverse camera and the planar tile transform into the frame once per face.
            if(mapping%projection==projection_planar)then
                binding%frame(1,:)=(c*x+s*y)/mapping%scale(1)
                binding%frame(2,:)=(-s*x+c*y)/mapping%scale(2)
                binding%origin(:2)=binding%offset
            end if
            if(present(camera).or.present(scale))then
                if(.not.present(camera))then
                    if(.not.(present(center).and.present(basis).and.present(screen)).or.scale<=0)return
                    binding%camera%center=center
                    binding%camera%basis=basis
                    binding%camera%screen=screen
                    binding%camera%scale=scale
                end if
                associate(cam=>binding%camera)
                    binding%origin=binding%origin+matmul(binding%frame,cam%center-origin)
                    binding%frame=matmul(binding%frame,transpose(cam%basis))
                    ! Perspective must undo the divide at each corner using its own depth.
                    if(cam%distance<=0)then
                        binding%frame(:,:2)=binding%frame(:,:2)/cam%scale
                        binding%origin=binding%origin-matmul(binding%frame(:,:2),cam%screen)
                    end if
                end associate
            else
                binding%origin=binding%origin-matmul(binding%frame,origin)
            end if
            if(.not.all(ieee_is_finite(binding%frame)).or..not.all(ieee_is_finite(binding%origin)))return
        end if
        if(.not.all(ieee_is_finite(binding%tile)))return
        binding%image=image
    end subroutine

    pure function angular_uv(point,sphere) result(st)
        real(dp),intent(in) :: point(3)
        logical,intent(in) :: sphere
        real(dp) :: st(2),r
        real(dp),parameter :: tol=32*epsilon(1.0_dp)

        ! Longitude increases from +X towards +Y. Pick U=0 on the axis and
        ! suppress roundoff across the cut when undoing a tilted camera.
        r=hypot(point(1),point(2))
        st(1)=0
        if(r>tol*abs(point(3)).and.(point(1)<0.or.abs(point(2))>tol*r))then
            st(1)=atan2(point(2),point(1))/(2*pi)
            if(st(1)<0)st(1)=st(1)+1
        end if
        st(2)=point(3)
        if(sphere)then
            st(2)=0.5_dp
            if(r>0.or.point(3)/=0)st(2)=st(2)+atan2(point(3),r)/pi
        end if
    end function

    pure subroutine angular_projection(quad,extent,du,dv)
        type(texture_quad),intent(inout) :: quad
        real(dp),intent(in) :: extent(2)
        real(dp),intent(out) :: du(2),dv(2)
        real(dp) :: mid(3),a(3),b(3),bound(3),radius,span,texels,p(2),q(2),r(2),s(2)
        logical :: sphere

        sphere=quad%projection==projection_spherical
        a=quad%u+0.5_dp*quad%uv
        b=quad%v+0.5_dp*quad%uv
        mid=quad%origin+0.5_dp*(quad%u+b)
        bound=0.5_dp*(abs(a)+abs(b))+0.25_dp*abs(quad%uv)
        if(.not.sphere)bound(3)=0
        span=norm2(bound)
        radius=hypot(mid(1),mid(2))
        texels=maxval(extent*(abs(quad%tile(:,1))+abs(quad%tile(:,2))))
        ! Away from the cut and poles, the angular curvature is bounded by the
        ! inverse squared distance to the axis. Interpolate only below 1/16 texel.
        if(radius>2*span.and.(mid(1)<0.or.abs(mid(2))>bound(2)))then
            if(texels*(span/(radius-span))**2<0.125_dp*pi)then
                p=angular_uv(quad%origin,sphere)
                q=angular_uv(quad%origin+quad%u,sphere)
                r=angular_uv(quad%origin+quad%u+quad%v+quad%uv,sphere)
                s=angular_uv(quad%origin+quad%v,sphere)
                quad%projection=projection_planar
                quad%origin(:2)=quad%offset+matmul(quad%tile,p)
                quad%u(:2)=matmul(quad%tile,q-p)
                quad%v(:2)=matmul(quad%tile,s-p)
                quad%uv(:2)=matmul(quad%tile,r-s)-quad%u(:2)
                du=quad%u(:2)+0.5_dp*quad%uv(:2)
                dv=quad%v(:2)+0.5_dp*quad%uv(:2)
                return
            end if
        end if
        ! Evaluate large cells at the actual bilinear hit. Use the short arcs
        ! between opposite edge midpoints for filtering, even across the cut.
        du=angular_uv(mid+0.5_dp*a,sphere)-angular_uv(mid-0.5_dp*a,sphere)
        dv=angular_uv(mid+0.5_dp*b,sphere)-angular_uv(mid-0.5_dp*b,sphere)
        du(1)=du(1)-anint(du(1))
        dv(1)=dv(1)-anint(dv(1))
        du=matmul(quad%tile,du)
        dv=matmul(quad%tile,dv)
    end subroutine

    pure function plane_weights(quad,uv) result(weight)
        type(texture_quad),intent(in) :: quad
        real(dp),intent(in) :: uv(2)
        real(dp) :: weight(3),normal(3),length2

        normal=quad%normal(:,1)+uv(1)*quad%normal(:,2)+uv(2)*quad%normal(:,3)
        length2=dot_product(normal,normal)
        if(length2<=tiny(length2))then
            weight=[0,0,1]
        else if(quad%projection==projection_box)then
            weight=0
            weight(maxloc(abs(normal),dim=1))=1
        else
            weight=normal**2/length2
        end if
    end function

    ! Squared texel footprint at the quad center from the inverse screen Jacobian.
    pure real(dp) function texel_footprint(du,dv,a,b,det) result(footprint)
        real(dp),intent(in) :: du(2),dv(2),a(2),b(2),det
        real(dp) :: dx(2),dy(2)

        dx=(du*b(2)-dv*a(2))/det
        dy=(dv*a(1)-du*b(1))/det
        footprint=max(dot_product(dx,dx),dot_product(dy,dy))
    end function

    pure subroutine map_texture_quad(binding,images,points,base,pixel_step,quad,level)
        type(raster_texture),intent(in) :: images(:)
        type(texture_binding),intent(in) :: binding
        real(dp),intent(in) :: points(3,4)
        integer,intent(in) :: base,pixel_step
        type(texture_quad),intent(out) :: quad
        integer,intent(out) :: level
        real(dp) :: xy(2),lo(2),hi(2),du(2),dv(2),a(2),b(2),extent(2),footprint,det
        real(dp) :: weight(3),factor,u(3),v(3),uv(3),xyz(3,4),mid(3)
        integer :: i,side

        level=-1
        if(binding%image<1.or.binding%image>size(images))return
        if(.not.allocated(images(binding%image)%mips).or..not.allocated(images(binding%image)%pixels))return
        quad%projection=binding%projection
        extent=real(shape(images(binding%image)%pixels),dp)*pixel_step
        xyz=points
        if(binding%camera%distance>0)then
            do i=1,4
                xyz(:,i)=view_position(binding%camera,points(:,i))
            end do
        end if
        ! Only spatial projections need the third local coordinate.
        if(binding%projection==projection_uv)then
            if(binding%face>0)then
                if(.not.valid_uvw_extent(shape(images(binding%image)%pixels)))return
                ! The baked endpoints are texel centers, so a face spans n-1 intervals.
                extent=real(size(images(binding%image)%pixels,2)-1,dp)*pixel_step
            end if
            ! Recover the original sample indices even for a decimated navigation grid.
            xy=[mod(base-1,binding%width),(base-1)/binding%width]
            lo=anint(xy*binding%step)/binding%intervals
            hi=anint((xy+1)*binding%step)/binding%intervals
            quad%origin(:2)=binding%offset+matmul(binding%tile,lo)
            quad%u(:2)=binding%tile(:,1)*(hi(1)-lo(1))
            quad%v(:2)=binding%tile(:,2)*(hi(2)-lo(2))
            quad%uv(:2)=0
        else
            quad%origin(:2)=binding%origin(:2)+matmul(binding%frame(:2,:),xyz(:,1))
            quad%u(:2)=matmul(binding%frame(:2,:),xyz(:,2)-xyz(:,1))
            quad%v(:2)=matmul(binding%frame(:2,:),xyz(:,4)-xyz(:,1))
            quad%uv(:2)=matmul(binding%frame(:2,:),xyz(:,3)-xyz(:,4))-quad%u(:2)
        end if
        ! Leave room for all four bilinear terms before wrapping a finite coordinate.
        if(.not.all(abs([quad%origin(:2),quad%u(:2),quad%v(:2),quad%uv(:2)])<=huge(1.0_dp)/8))return
        if(quad%projection>projection_planar)then
            associate(z=>binding%frame(3,:))
                quad%origin(3)=binding%origin(3)+dot_product(z,xyz(:,1))
                quad%u(3)=dot_product(z,xyz(:,2)-xyz(:,1))
                quad%v(3)=dot_product(z,xyz(:,4)-xyz(:,1))
                quad%uv(3)=dot_product(z,xyz(:,3)-xyz(:,4))-quad%u(3)
            end associate
            if(.not.all(abs([quad%origin(3),quad%u(3),quad%v(3),quad%uv(3)])<=huge(1.0_dp)/8))return
            quad%tile=binding%tile
            quad%offset=binding%offset
            if(quad%projection/=projection_spherical)then
                factor=max(1.0_dp,maxval(abs([quad%origin,quad%u,quad%v,quad%uv])))
            else
                factor=1
            end if
            if(any(abs(quad%tile)>(huge(factor)/16)/factor).or.any(abs(quad%offset)>huge(factor)/8))return
        end if
        select case(quad%projection)
        case(projection_cylindrical,projection_spherical)
            call angular_projection(quad,extent,du,dv)
        case(projection_box,projection_triplanar)
            ! The unnormalized normal of a bilinear surface is affine in local u,v.
            ! Rescale together before crossing so even extreme model units are safe.
            factor=max(tiny(1.0_dp),maxval(abs([quad%u,quad%v,quad%uv])))
            u=quad%u/factor
            v=quad%v/factor
            uv=quad%uv/factor
            quad%normal(:,1)=cross(u,v)
            quad%normal(:,2)=cross(u,uv)
            quad%normal(:,3)=cross(uv,v)
        case default
            du=quad%u(:2)+0.5_dp*quad%uv(:2)
            dv=quad%v(:2)+0.5_dp*quad%uv(:2)
        end select
        a=0.5_dp*(points(:2,2)-points(:2,1)+points(:2,3)-points(:2,4))
        b=0.5_dp*(points(:2,4)-points(:2,1)+points(:2,3)-points(:2,2))
        if(binding%camera%distance>0)then
            ! Differentiate the projected surface at its center for mip selection.
            mid=sum(xyz,dim=2)*0.25_dp
            associate(cam=>binding%camera)
                if(camera_visible(cam,mid(3)))then
                    u=0.5_dp*(xyz(:,2)-xyz(:,1)+xyz(:,3)-xyz(:,4))
                    v=0.5_dp*(xyz(:,4)-xyz(:,1)+xyz(:,3)-xyz(:,2))
                    factor=cam%scale/projection_weight(cam,mid(3))
                    a=factor*(u(:2)+mid(:2)*(u(3)/(cam%distance-mid(3))))
                    b=factor*(v(:2)+mid(:2)*(v(3)/(cam%distance-mid(3))))
                end if
            end associate
        end if
        det=a(1)*b(2)-a(2)*b(1)
        level=0
        if(abs(det)>tiny(det))then
            if(quad%projection==projection_box.or.quad%projection==projection_triplanar)then
                weight=plane_weights(quad,[0.5_dp,0.5_dp])
                footprint=0
                do i=1,3
                    if(weight(i)==0)cycle
                    du=matmul(quad%tile,quad%u(planes(:,i))+0.5_dp*quad%uv(planes(:,i)))
                    dv=matmul(quad%tile,quad%v(planes(:,i))+0.5_dp*quad%uv(planes(:,i)))
                    footprint=footprint+weight(i)*texel_footprint(du*extent,dv*extent,a,b,det)
                end do
            else
                footprint=texel_footprint(du*extent,dv*extent,a,b,det)
            end if
            if(.not.ieee_is_finite(footprint))then
                level=size(images(binding%image)%mips)
            else if(footprint>=2)then
                level=min(size(images(binding%image)%mips),exponent(footprint)/2)
            end if
        end if
        if(binding%face>0)then
            ! Fit the UV coefficients to this face at the chosen level. Never sample
            ! a level that merges adjacent faces, or interpolate across a face border.
            side=size(images(binding%image)%pixels,2)
            level=min(level,trailz(side))
            factor=1.0_dp/shiftr(side,level)
            xy=[1.0_dp/6,1.0_dp]
            quad%origin(:2)=([binding%face-1,0]+0.5_dp*factor+(1-factor)*quad%origin(:2))*xy
            quad%u(:2)=quad%u(:2)*(1-factor)*xy
            quad%v(:2)=quad%v(:2)*(1-factor)*xy
        end if
        quad%highlight=binding%highlight
        quad%wrap=binding%wrap
    end subroutine

    pure function texture_color(quad,pixels,uv,light,linear_light) result(rgb)
        !! In linear mode, light and the returned radiance are both unbounded.
        !! The caller composites UI highlights after display conversion.
        integer(int32),contiguous,intent(in) :: pixels(:,:)
        type(texture_quad),intent(in) :: quad
        real(dp),intent(in) :: uv(2),light(3)
        logical,optional,intent(in) :: linear_light
        real(dp) :: rgb(3),st(2),point(3),color(3),weight(3)
        integer :: i

        st=quad%origin(:2)+uv(1)*quad%u(:2)+uv(2)*(quad%v(:2)+uv(1)*quad%uv(:2))
        if(quad%projection>projection_planar)then
            point(:2)=st
            point(3)=quad%origin(3)+uv(1)*quad%u(3)+uv(2)*(quad%v(3)+uv(1)*quad%uv(3))
            if(quad%projection==projection_box.or.quad%projection==projection_triplanar)then
                weight=plane_weights(quad,uv)
                color=0
                do i=1,3
                    if(weight(i)==0)cycle
                    st=quad%offset+matmul(quad%tile,point(planes(:,i)))
                    color=color+weight(i)*sample_rgb(pixels,st,quad%wrap)
                end do
            else
                st=quad%offset+matmul(quad%tile,angular_uv(point,quad%projection==projection_spherical))
                color=sample_rgb(pixels,st,quad%wrap)
            end if
        else
            color=sample_rgb(pixels,st,quad%wrap)
        end if
        if(present(linear_light))then
            if(linear_light)then
                rgb=color*light
                return
            end if
        end if
        ! Leave selection and hover highlights visible even on black texels.
        rgb=linear(nint(max(0.0_dp,min(255.0_dp,light-quad%highlight))))
        rgb=srgb(nint(levels*color*rgb))+quad%highlight
    end function

    pure function sample_rgb(pixels,coords,wrap) result(color)
        integer(int32),contiguous,intent(in) :: pixels(:,:)
        real(dp),intent(in) :: coords(2)
        logical,intent(in) :: wrap
        real(dp) :: color(3),st(2),f(2),a(3),b(3)
        integer :: lo(2),hi(2),extent(2)

        ! Positive V points up, while decoded image rows run down from the top.
        st=[coords(1),1-coords(2)]
        extent=shape(pixels)
        if(wrap)then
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
        color=(1-f(2))*a+f(2)*b
    end function
end module forcad_texture
