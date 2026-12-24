! Direct emitters in scene units. Camera space is right, down, toward the eye.
module forcad_lights
    use forcad_camera, only: viewport_camera,camera_pose,projection_weight
    use, intrinsic :: iso_fortran_env, only: dp=>real64,real32
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private

    public :: prepare_lights,same_source
    integer,parameter,public :: max_area_samples=256
    integer,parameter,public :: light_directional=1,light_point=2,light_spot=3,light_rectangle=4,light_disk=5
    real(dp),parameter :: pi=acos(-1.0_dp)
    real(dp),parameter :: max_signal=real(huge(1.0_real32),dp) !! Scene-linear frame storage.
    real(dp),parameter :: min_length=sqrt(tiny(1.0_dp)),max_length=sqrt(huge(1.0_dp))/8

    type,public :: light_source
        !! Directions follow emitted rays. Positions and sizes use model units.
        integer :: kind=light_directional
        logical :: visible=.true.,camera=.false. !! Camera coordinates are relative to the target.
        real(dp) :: position(3)=0,direction(3)=[0,0,-1],up(3)=[0,1,0]
        real(dp) :: color(3)=1,temperature=0 !! Linear RGB or a positive temperature in Kelvin.
        real(dp) :: intensity=1 !! Directional illuminance (lx), point/spot intensity (cd) or area luminance (cd/m²).
        real(dp) :: inner=15,outer=30 !! Spot half angles in degrees.
        real(dp) :: width=1,height=1 !! Full dimensions. Width is the disk diameter.
        real(dp) :: cutoff=0 !! Optional support radius. Zero keeps inverse-square falloff unbounded.
        logical :: shadows=.false.
        integer :: samples=4 !! Finite source budget. Point, spot and directional use a single ray.
        integer :: casters=7,receivers=7 !! Bit masks for surfaces (1), volumes (2) and mesh faces (4).
        real(dp) :: tolerance=0 !! Minimum ray distance in model units. Zero selects automatic bias.
    contains
        procedure :: valid => source_valid
        procedure :: issue => source_issue
    end type

    type :: emitter
        integer :: kind,samples,casters,receivers
        real(dp) :: axis(3),rgb(3),tolerance,cutoff,inner,outer,min_distance2
        real(dp),allocatable :: position(:,:)
    end type

    type,public :: prepared_lights
        !! Read-only during shading. Rebuild on source, model scale or camera pose changes.
        type(emitter),allocatable :: items(:)
        integer :: receivers=0
        logical :: bounded=.false.
    contains
        procedure :: count => source_count
        procedure :: candidates => region_sources
    end type
contains

    pure elemental logical function same_source(a,b) result(equal)
        type(light_source),intent(in) :: a,b
        equal=a%kind==b%kind.and.(a%visible.eqv.b%visible).and.(a%camera.eqv.b%camera).and. &
            all(a%position==b%position).and.all(a%direction==b%direction).and.all(a%up==b%up).and. &
            all(a%color==b%color).and.a%temperature==b%temperature.and.a%intensity==b%intensity.and. &
            a%inner==b%inner.and.a%outer==b%outer.and.a%width==b%width.and.a%height==b%height.and.a%cutoff==b%cutoff.and. &
            (a%shadows.eqv.b%shadows).and.a%samples==b%samples.and.a%tolerance==b%tolerance.and. &
            a%casters==b%casters.and.a%receivers==b%receivers
    end function

    pure logical function source_valid(self,metres_per_unit) result(ok)
        class(light_source),intent(in) :: self
        real(dp),optional,intent(in) :: metres_per_unit
        ok=self%issue(metres_per_unit)==''
    end function

    pure function source_issue(self,metres_per_unit) result(message)
        class(light_source),intent(in) :: self
        real(dp),optional,intent(in) :: metres_per_unit
        character(96) :: message
        real(dp) :: basis(3,3),values(20),peak,power
        logical :: ok

        message='Choose a directional, point, spot, rectangular or disk light.'
        if(self%kind<light_directional.or.self%kind>light_disk)return
        message='Use finite light properties.'
        values=[self%position,self%direction,self%up,self%color,self%temperature,self%intensity, &
            self%inner,self%outer,self%width,self%height,self%cutoff,self%tolerance]
        if(.not.all(ieee_is_finite(values)))return
        message='Use zero or a representable normal value for each light property.'
        if(any(values/=0.and.abs(values)<tiny(1.0_dp)))return
        message='Choose 1 to 256 samples for a finite light.'
        if(self%samples<1.or.self%samples>max_area_samples)return
        message='Select surfaces, volumes or meshes for shadow casters and receivers.'
        if(min(self%casters,self%receivers)<0.or.max(self%casters,self%receivers)>7)return
        message='Use a nonnegative shadow tolerance in model units.'
        if(self%tolerance<0.or.self%tolerance>max_length)return
        message='Use a nonzero light direction.'
        if(self%kind/=light_point.and.maxval(abs(self%direction))<tiny(1.0_dp))return
        if(self%kind==light_rectangle)then
            message='Use a nonzero up vector that is not parallel to the light direction.'
            call emitter_axes(self,basis,ok)
            if(.not.ok)return
        end if
        message='Use nonnegative linear RGB components.'
        if(any(self%color<0))return
        message='Use 0 for RGB or a temperature between 1000 and 40000 K.'
        if(self%temperature/=0.and.(self%temperature<1000.or.self%temperature>40000))return
        message='Use a nonnegative light intensity.'
        if(self%intensity<0)return
        message='Use half angles with 0 <= inner <= outer < 90 degrees and a positive outer angle.'
        if(self%inner<0.or.self%inner>self%outer.or.self%outer<=0.or.self%outer>=90)return
        message='Use positive light dimensions.'
        if(min(self%width,self%height)<=0)return
        message='Use a nonnegative cutoff distance.'
        if(self%cutoff<0)return
        ! Allow for rotations, offsets, areas and squared distances in model coordinates.
        message='Light position, orientation or size exceeds the numerical range.'
        if(maxval(abs([self%position,self%direction,self%up,self%width,self%height,self%cutoff]))>max_length)return
        if(min(self%width,self%height)<min_length.or.(self%cutoff>0.and.self%cutoff<min_length))return
        if(present(metres_per_unit))then
            message='Use a finite positive model unit scale.'
            if(.not.ieee_is_finite(metres_per_unit))return
            if(metres_per_unit<min_length.or.metres_per_unit>max_length)return
        end if

        ! Check multiplicative gains in log space before they can overflow.
        ! Point/spot readings from a stream are validated again once units are known.
        peak=merge(1.0_dp,maxval(self%color),self%temperature>0)
        if(peak>0.and.self%intensity>0)then
            message='Light color, intensity and size exceed the numerical range.'
            power=log(peak)+log(self%intensity)-log(pi)
            if(power>=log(huge(1.0_dp)).or.power<=log(tiny(1.0_dp)))return
            if(self%kind==light_point.or.self%kind==light_spot)then
                if(.not.present(metres_per_unit))then
                    message=''
                    return
                end if
                power=power-2*log(metres_per_unit)
            else if(self%kind==light_rectangle)then
                power=power+log(self%width)+log(self%height)-log(real(merge(self%samples,4,self%shadows),dp))
            else if(self%kind==light_disk)then
                power=power+2*log(self%width)+log(pi/(4*merge(self%samples,4,self%shadows)))
            end if
            if(power>log(max_signal).or.power<log(tiny(1.0_dp)))return
        end if
        message=''
    end function

    pure subroutine emitter_axes(source,basis,ok)
        type(light_source),intent(in) :: source
        real(dp),intent(out) :: basis(3,3)
        logical,intent(out) :: ok
        real(dp) :: axis(3),up(3),length

        axis=source%direction/maxval(abs(source%direction))
        up=source%up
        if(source%kind==light_disk)then
            up=0
            up(minloc(abs(axis),dim=1))=1
        end if
        call camera_pose(axis,[0.0_dp,0.0_dp,0.0_dp],up,basis,length,ok)
    end subroutine

    pure integer function source_count(self) result(n)
        class(prepared_lights),intent(in) :: self
        n=0
        if(allocated(self%items))n=size(self%items)
    end function

    pure function emission_color(source) result(rgb)
        type(light_source),intent(in) :: source
        real(dp) :: rgb(3)
        ! Three-band Planck approximation, normalized against 6500 K.
        ! The wavelength term cancels in the ratio. No external color tables.
        real(dp),parameter :: wavelength_nm(3)=[610,550,460],c2=1.4387768775e7_dp
        real(dp),parameter :: white(3)=exp(c2/(wavelength_nm*6500))-1

        rgb=source%color
        if(source%temperature>0)then
            rgb=white/(exp(c2/(wavelength_nm*source%temperature))-1)
            rgb=rgb/maxval(rgb)
        end if
    end function

    subroutine prepare_lights(input,camera,metres_per_unit,prepared,ok)
        !! Resolve camera-space geometry and radiometry once for all materials and bands.
        type(light_source),intent(in) :: input(:)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: metres_per_unit
        type(prepared_lights),intent(out) :: prepared
        logical,intent(out) :: ok
        type(emitter),allocatable :: items(:)
        real(dp) :: center(3),basis(3,3),axis(3),u(3),v(3),area
        integer :: i,n,status
        logical :: valid

        ok=.false.
        if(.not.ieee_is_finite(metres_per_unit))return
        if(metres_per_unit<min_length.or.metres_per_unit>max_length)return
        n=0
        do i=1,size(input)
            if(.not.input(i)%valid(metres_per_unit))return
            if(enabled(input(i)))n=n+1
        end do
        if(n==0)then
            ok=.true.
            return
        end if
        allocate(items(n),stat=status)
        if(status/=0)return
        n=0
        do i=1,size(input)
            if(.not.enabled(input(i)))cycle
            n=n+1
            associate(s=>input(i),light=>items(n))
                light%kind=s%kind
                light%casters=merge(s%casters,0,s%shadows)
                light%receivers=merge(s%receivers,0,light%casters/=0)
                light%tolerance=s%tolerance
                prepared%receivers=ior(prepared%receivers,light%receivers)
                light%rgb=emission_color(s)*(s%intensity/pi)
                light%cutoff=0
                light%samples=1
                if(s%kind==light_rectangle.or.s%kind==light_disk)light%samples=merge(s%samples,4,s%shadows)
                allocate(light%position(3,light%samples),stat=status)
                if(status/=0)return
                light%axis=0
                light%position=0
                light%inner=0
                light%outer=0
                if(s%kind/=light_point)then
                    axis=s%direction/maxval(abs(s%direction))
                    light%axis=axis/norm2(axis)
                    if(.not.s%camera)light%axis=matmul(camera%basis,light%axis)
                end if
                if(s%kind/=light_directional)then
                    center=s%position
                    if(.not.s%camera)center=matmul(camera%basis,s%position-camera%center)
                    light%position(:,1)=center
                    light%cutoff=s%cutoff
                end if
                if(s%kind==light_point.or.s%kind==light_spot)then
                    ! Point/spot intensity is measured at one metre. Convert squared
                    ! distances once so per-sample rays can stay in model coordinates.
                    light%rgb=light%rgb/metres_per_unit/metres_per_unit
                    if(s%kind==light_spot)then
                        light%inner=cos(s%inner*(pi/180))
                        light%outer=cos(s%outer*(pi/180))
                    end if
                else if(s%kind==light_rectangle.or.s%kind==light_disk)then
                    call emitter_axes(s,basis,valid)
                    if(.not.valid)return
                    ! The two-point Gauss rule on each axis integrates second moments.
                    ! A four-point ring at R/sqrt(2) does the same on the disk.
                    if(s%kind==light_disk)then
                        area=pi*(s%width/2)**2
                        u=basis(1,:)*(s%width/4)
                        v=basis(2,:)*(s%width/4)
                    else
                        area=s%width*s%height
                        u=basis(1,:)*(s%width/sqrt(12.0_dp))
                        v=basis(2,:)*(s%height/sqrt(12.0_dp))
                    end if
                    if(.not.s%camera)then
                        u=matmul(camera%basis,u)
                        v=matmul(camera%basis,v)
                    end if
                    call area_positions(light,center,u,v)
                    ! Area and distance squared scale together, independent of model units.
                    light%rgb=light%rgb*(area/light%samples)
                end if
                ! Bound irradiance at scales below the frame's representable range.
                light%min_distance2=maxval(light%rgb)/max_signal
                if(.not.all(ieee_is_finite([light%rgb,light%axis])).or..not.all(ieee_is_finite(light%position)))return
            end associate
        end do
        prepared%bounded=any(items%cutoff>0)
        call move_alloc(items,prepared%items)
        ok=.true.
    contains
        pure logical function enabled(source)
            type(light_source),intent(in) :: source
            enabled=source%visible.and.source%intensity>0.and.(source%temperature>0.or.any(source%color>0))
        end function
    end subroutine

    pure subroutine area_positions(light,center,u,v)
        type(emitter),intent(inout) :: light
        real(dp),intent(in) :: center(3),u(3),v(3)
        real(dp) :: t,theta,r
        integer :: j

        ! Preserve four-point quadrature for the ordinary lighting path. Other
        ! budgets distribute equal areas deterministically in the emitter plane.
        select case(light%samples)
        case(1)
            light%position(:,1)=center
        case(4)
            light%position(:,1)=center-u-v
            light%position(:,2)=center+u-v
            light%position(:,3)=center-u+v
            light%position(:,4)=center+u+v
        case default
            do j=1,light%samples
                t=(j-0.5_dp)/light%samples
                theta=(j-1)*(3-sqrt(5.0_dp))
                if(light%kind==light_disk)then
                    r=2*sqrt(t)
                    light%position(:,j)=center+r*(cos(pi*theta)*u+sin(pi*theta)*v)
                else
                    light%position(:,j)=center+sqrt(3.0_dp)*((2*t-1)*u+(modulo(theta+1,2.0_dp)-1)*v)
                end if
            end do
        end select
    end subroutine

    pure subroutine region_sources(self,points,camera,indices)
        !! Produce a compact index only for bounded lighting. The camera inverse is
        !! monotone in depth, so the four products of the intervals enclose every point.
        class(prepared_lights),intent(in) :: self
        real(dp),intent(in) :: points(:,:)
        type(viewport_camera),intent(in) :: camera
        integer,allocatable,intent(out) :: indices(:)
        real(dp) :: lo(3),hi(3),weights(2),corner(4),pad(3)
        integer :: i,j,n,status

        if(.not.self%bounded.or.size(points,2)==0)return
        lo=minval(points,dim=2)
        hi=maxval(points,dim=2)
        weights=[projection_weight(camera,lo(3)),projection_weight(camera,hi(3))]
        do i=1,2
            corner=[(lo(i)-camera%screen(i))*weights,(hi(i)-camera%screen(i))*weights]/camera%scale
            lo(i)=minval(corner)
            hi(i)=maxval(corner)
        end do
        ! Uncertain bounds must retain every emitter. Keep enough headroom
        ! for the round-off margin even at extreme projection scales.
        if(.not.all(ieee_is_finite([lo,hi])))return
        if(maxval(abs([lo,hi]))>huge(1.0_dp)/2)return
        pad=32*epsilon(1.0_dp)*max(1.0_dp,abs(lo),abs(hi))
        lo=lo-pad
        hi=hi+pad
        n=0
        do i=1,size(self%items)
            associate(light=>self%items(i))
                if(light%cutoff>0)then
                    do j=1,light%samples
                        if(all(light%position(:,j)>=lo-light%cutoff.and.light%position(:,j)<=hi+light%cutoff))exit
                    end do
                    if(j>light%samples)then
                        ! Keep the implicit identity list until the first exclusion.
                        ! If scratch space is unavailable the full list is still valid.
                        if(.not.allocated(indices))then
                            allocate(indices(size(self%items)-1),stat=status)
                            if(status/=0)return
                            do j=1,n
                                indices(j)=j
                            end do
                        end if
                        cycle
                    end if
                end if
            end associate
            n=n+1
            if(allocated(indices))indices(n)=i
        end do
        if(allocated(indices))then
            if(n<size(indices))indices=indices(:n)
        end if
    end subroutine
end module forcad_lights
