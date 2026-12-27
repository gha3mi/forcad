module forcad_raster
    use forcad_environment, only: environment_cache
    use forcad_visibility, only: visibility_hit,refract_ray,absorption_factor,visibility_index,projected_quad,quad_map,cross2,quad_point
    use forcad_lights, only: max_area_samples,prepared_lights,light_directional,light_spot,light_rectangle,light_disk
    use forcad_texture, only: raster_texture,raster_mapping,move_texture,texture_binding,bind_texture, &
        texture_quad,map_texture_quad,texture_color,srgb_to_linear,linear_to_srgb, &
        surface_detail,detail_frame,prepare_detail,sample_detail, &
        projection_name,projection_code,projection_lengths, &
        projection_uv,projection_planar,projection_cylindrical,projection_spherical,projection_box,projection_triplanar, &
        projection_uvw,valid_uvw_extent,patch_texture_frame
    use forcad_utils, only: quad_grid_offsets
    use forcad_camera, only: viewport_camera,default_camera,view_position,projection_weight,camera_visible, &
        camera_ray,projected_bounds,projected_hull,unproject_vertex, &
        clip_projected_segment,clip_projected_polygon,projected_fraction
    use, intrinsic :: iso_fortran_env, only: int8,int32,int64,real32,dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type, external)
    private

    public :: raster_texture,raster_mapping,move_texture,texture_binding,bind_texture
    public :: projection_name,projection_code,projection_lengths,projection_uv,projection_planar,projection_cylindrical, &
        projection_spherical,projection_box,projection_triplanar,projection_uvw,valid_uvw_extent,patch_texture_frame
    public :: bounds_occluded, shade_grid_colors, prepare_raster_order, group_visible_samples
    public :: display_input,display_color,display_row,environment_row
    public :: mesh_shadow_color,projected_face_light,shade_sample_grid,render_grid
    public :: quad_may_cover_sample, projected_face_hit

    real(dp),parameter :: main_light(3)=[-0.38_dp,-0.45_dp,0.808_dp],fill_light(3)=[0.78_dp,0.32_dp,0.54_dp]
    real(dp),parameter :: view(3)=[0.0_dp,0.0_dp,1.0_dp]
    real(dp),parameter :: key_dir(3)=main_light/sqrt(sum(main_light**2)),fill_dir(3)=fill_light/sqrt(sum(fill_light**2))
    real(dp),parameter :: key_half(3)=(key_dir+view)/sqrt(sum((key_dir+view)**2))
    real(dp),parameter :: fill_half(3)=(fill_dir+view)/sqrt(sum((fill_dir+view)**2))
    real(dp),parameter,public :: max_raster_exposure=8.0_dp,max_raster_intensity=8.0_dp

    integer,parameter,public :: transfer_srgb=1,transfer_linear=2

    type, public :: raster_light
        real(dp) :: exposure=0.0_dp    !! Stops applied to total linear light.
        real(dp) :: direction(3)=key_dir    !! Unit vector to the key in camera coordinates (right, down, toward viewer).
        real(dp) :: intensity=1.0_dp   !! Multiplier for the key alone.
        logical :: point=.false.       !! Use a point source in place of the directional key.
        real(dp) :: position(3)=0.0_dp !! Same coordinates as the grid (screen X/Y, model depth).
        real(dp) :: range=1.0_dp       !! Model distance where the point key falls to half intensity.
        logical :: hdr=.false.          !! Resolve shaded samples in scene-linear light.
        real(dp) :: white_balance(3)=1.0_dp !! Linear RGB gains.
        real(dp) :: compression=0.0_dp !! Highlight shoulder, from zero to one.
        integer :: transfer=transfer_srgb
    contains
        procedure :: valid => light_valid
    end type raster_light

    ! A small descriptor per visible face. All quads use the same material
    ! table and original images, independent of visibility from the camera.
    type, public :: ray_finish
        real(dp) :: rgb(3)=255,metallic=0,roughness=0.5_dp,opacity=1
        integer :: material=0,binding=0,width=0
    end type

    type, public :: ray_scene
        integer,allocatable :: first(:,:) !! (kind-1, object) -> first face, zero when absent.
        type(ray_finish),allocatable :: faces(:)
        type(texture_binding),allocatable :: bindings(:)
        type(surface_detail),allocatable :: details(:)
    contains
        procedure :: lookup => ray_lookup
    end type

    type, public :: diffuse_path
        integer(int64) :: state=1
        integer :: remaining=0
        real(dp) :: occlusion=0
        logical :: primary=.true.
    contains
        procedure :: uniform
    end type
    public :: follow_ray,display_rgb_row

    type, public :: grid_lighting
        real(dp) :: scale,base(3),tint(3),amount
        ! Unit fractions. Two unset channels retain the original CAD lighting.
        real(dp) :: metallic=-1.0_dp,roughness=-1.0_dp
        type(raster_light) :: light=raster_light()
        type(viewport_camera) :: camera=default_camera
        type(prepared_lights),pointer :: sources=>null() !! Shared, immutable for the duration of a frame.
        type(visibility_index),pointer :: visibility=>null()
        integer :: receiver=2 !! Same kind as a visibility_quad.
        type(environment_cache),pointer :: environment=>null()
        type(surface_detail),pointer :: detail=>null() !! Optional shared finish, immutable during rasterization.
        type(ray_scene),pointer :: scene=>null()
        integer :: object=0
    end type grid_lighting

    interface shade_grid_colors
        module procedure shade_grid_channels,shade_lit_grid
    end interface shade_grid_colors

    ! Quantities shared by every vertex of a constant material.
    type :: surface_terms
        logical :: active,point,shadows,sky_light,detailed
        real(dp) :: base(3),metallic,anisotropy,coat,tangent(3)
        real(dp) :: roughness
        real(dp) :: direction(3),halfway(3),ambient(3),key_diffuse(3),fill_diffuse(3)
        real(dp) :: key_reflection(3),fill_reflection(3),alpha2,k,gain
        real(dp) :: source_diffuse(3),source_reflection(3)
        integer :: count
    end type surface_terms

    ! The light list belongs to the grid. A texel changes only the stack-resident terms.
    type,extends(surface_terms) :: surface_response
        integer,allocatable :: indices(:)
    end type surface_response

    ! Per-row conversion parameters. Exposure never changes cached radiance.
    type :: display_transform
        real(dp) :: gain(3)=1.0_dp,compression=0.0_dp
        integer :: transfer=transfer_srgb
    end type

    type, public :: radiance_pixel
        private
        real(real32) :: rgba(4)=0  !! Premultiplied scene radiance and fractional coverage.
        integer(int32) :: overlay=0 !! Premultiplied display colors for selection, lines and mesh.
    end type

    type :: quad_shading
        real(dp) :: base(3),u(3),v(3),uv(3)
    end type quad_shading

    integer, parameter, public :: raster_sample_counts(*)=[1,2,4,8,16,32,64]
    integer, parameter :: max_samples=maxval(raster_sample_counts)
    real(dp), parameter :: empty_depth=-huge(1.0_dp)

    type, public :: raster_order
        integer :: index=0
        integer,private,allocatable :: owner(:,:,:)
        ! Optional band-local visibility buffer. Keep the winning cell and
        ! the first sample that would have shaded it in the immediate path.
        integer,private,allocatable :: head(:)
        integer,private,allocatable :: cells(:,:,:)
        integer(int8),private,allocatable :: trigger(:,:,:)
        integer,private :: base=0
        logical,private :: resolve=.false.
    contains
        procedure :: pending => pending_grid
    end type raster_order

    type, public :: face_raster
        private
        logical,public :: unsupported_boundary=.false.
        ! Hints are local to the current raster band. Lights sharing a slot
        ! can only cause an extra test, never a shared visibility result.
        integer :: blocker(8)=0
        real(dp),allocatable :: depth(:,:,:)
        integer(int32),allocatable :: colors(:,:,:)
        real(real32),allocatable :: radiance(:,:,:,:)
        type(display_transform) :: display
        type(viewport_camera) :: camera=default_camera
        real(dp) :: principal(2)=0
        integer :: samples=0,pixel_step=1,sample_rows=1,samples_per_row=1
        real(dp) :: offsets(2,max_samples)=0.0_dp,sample_margin=0.0_dp
        integer :: origin(2)=[0,0], extent(2)=[0,0], first(2)=[1,1], last(2)=[0,0]
    contains
        procedure :: initialize
        procedure :: ready
        procedure :: cover_full_frame
        procedure :: shaded_grid
        procedure :: shaded_quad
        procedure :: section_polygon
        procedure :: flat_quad
        procedure :: line
        procedure :: polyline
        procedure :: grid_edges
        procedure :: image_bounds
        procedure :: resolve_row
        procedure :: depth_at
    end type face_raster


contains

    subroutine initialize(self,width,height,x_origin,y_origin,multisample,pixel_step,rows,sample_count,display,camera)
        class(face_raster),intent(out) :: self
        integer,intent(in) :: width,height
        integer,intent(in),optional :: x_origin,y_origin,pixel_step
        logical,intent(in),optional :: multisample
        integer,intent(in),optional :: rows(2)
        integer,intent(in),optional :: sample_count
        type(raster_light),intent(in),optional :: display
        type(viewport_camera),intent(in),optional :: camera
        integer :: allocation_status,first,last,x,y,lane

        if(width<=0.or.height<=0)return
        if(present(camera))self%camera=camera
        if(present(pixel_step))self%pixel_step=max(1,pixel_step)
        self%extent=1+([width,height]-1)/self%pixel_step
        first=1
        last=self%extent(2)
        if(present(rows))then
            first=max(first,rows(1))
            last=min(last,rows(2))
            if(first>last)return
        end if
        self%sample_margin=8.0_dp*spacing(real(maxval(self%extent),dp))
        self%samples=4
        if(present(multisample))then
            if(.not.multisample)self%samples=1
        end if
        if(present(sample_count))self%samples=sample_count
        if(.not.any(self%samples==raster_sample_counts))return
        select case(self%samples)
        case(2,4)
            self%sample_rows=2
        case(8,16)
            self%sample_rows=4
        case(32,64)
            self%sample_rows=8
        case default
            self%sample_rows=1
        end select
        self%samples_per_row=self%samples/self%sample_rows
        lane=0
        do y=0,self%sample_rows-1
            do x=0,self%sample_rows-1
                if(self%samples_per_row<self%sample_rows.and.mod(x+y,2)/=0)cycle
                lane=lane+1
                self%offsets(:,lane)=([x,y]+0.5_dp)/self%sample_rows
            end do
        end do
        allocate(self%depth(self%samples,self%extent(1),first:last),stat=allocation_status)
        if(allocation_status/=0)return
        allocate(self%colors(self%samples,self%extent(1),first:last),stat=allocation_status)
        if(allocation_status/=0)then
            deallocate(self%depth)
            return
        end if
        if(present(display))then
            if(display%hdr)then
                allocate(self%radiance(4,self%samples,self%extent(1),first:last),stat=allocation_status)
                if(allocation_status/=0)then
                    deallocate(self%depth,self%colors)
                    return
                end if
                self%radiance=0
                self%display=display_parameters(display)
            end if
        end if
        self%depth=empty_depth
        self%colors=0_int32
        if(present(x_origin))self%origin(1)=x_origin
        if(present(y_origin))self%origin(2)=y_origin
        self%principal=(self%camera%screen-self%origin)/self%pixel_step
        self%first=[self%extent(1),last]
    end subroutine initialize

    logical function ready(self)
        class(face_raster),intent(in) :: self

        ready=allocated(self%depth)
    end function ready

    subroutine cover_full_frame(self)
        class(face_raster),intent(inout) :: self

        if(.not.self%ready())return
        self%first=[1,lbound(self%depth,3)]
        self%last=[self%extent(1),ubound(self%depth,3)]
    end subroutine cover_full_frame

    pure logical function quad_may_cover_sample(self,points) result(covered)
        class(face_raster),intent(in) :: self
        real(dp),intent(in) :: points(3,4)
        real(dp) :: bounds(4)

        if(self%camera%distance>0)then
            bounds=projected_bounds(self%camera,points)
            covered=.false.
            if(any(bounds(:2)>bounds(3:)))return
        else
            bounds=[minval(points(1,:)),minval(points(2,:)),maxval(points(1,:)),maxval(points(2,:))]
        end if
        covered=bounds_may_cover_sample(self,bounds(:2),bounds(3:))
    end function quad_may_cover_sample

    pure logical function bounds_may_cover_sample(self,lo,hi) result(covered)
        class(face_raster),intent(in) :: self
        real(dp),intent(in) :: lo(2),hi(2)
        real(dp) :: lower,upper,sample_step,first_sample
        integer :: axis

        ! At full resolution sample rows are spaced at exact binary fractions.
        ! Index the last candidate center directly, without dividing per axis.
        if(self%pixel_step==1)then
            covered=.false.
            do axis=1,2
                if(.not.((hi(axis)-lo(axis))*self%sample_rows<1))cycle
                lower=max(0.0_dp,lo(axis)-self%origin(axis)-self%sample_margin)
                upper=min(real(self%extent(axis),dp),hi(axis)-self%origin(axis)+self%sample_margin)
                if(lower>upper)return
                if(int(upper*self%sample_rows+0.5_dp,int64)<lower*self%sample_rows+0.5_dp)return
            end do
            covered=.true.
            return
        end if
        sample_step=real(self%pixel_step,dp)/self%sample_rows
        covered=.false.
        do axis=1,2
            lower=lo(axis)-self%origin(axis)
            upper=hi(axis)-self%origin(axis)
            if(.not.(upper-lower<sample_step))cycle
            first_sample=self%offsets(axis,1)*self%pixel_step
            lower=max(0.0_dp,lower-self%sample_margin*self%pixel_step)
            upper=min(real(self%extent(axis),dp)*self%pixel_step,upper+self%sample_margin*self%pixel_step)
            if(lower>upper)return
            if(first_sample+sample_step*ceiling((lower-first_sample)/sample_step,kind=int64)>upper)return
        end do
        covered=.true.
    end function bounds_may_cover_sample

    pure logical function light_valid(self) result(ok)
        class(raster_light),intent(in) :: self
        real(dp),parameter :: tol=128*epsilon(1.0_dp)

        ok=all(ieee_is_finite([self%exposure,self%direction,self%intensity,self%position,self%range, &
            self%white_balance,self%compression]))
        if(.not.ok)return
        ok=abs(self%exposure)<=max_raster_exposure.and.self%intensity>=0.and.self%intensity<=max_raster_intensity &
            .and.maxval(abs(self%direction))<=1+tol
        if(.not.ok)return
        ok=abs(sum(self%direction**2)-1)<=tol.and.self%range>=tiny(self%range) &
            .and.all(self%white_balance>=0.and.self%white_balance<=8) &
            .and.self%compression>=0.and.self%compression<=1 &
            .and.(self%transfer==transfer_srgb.or.self%transfer==transfer_linear)
    end function light_valid

    pure function display_parameters(light) result(output)
        type(raster_light),intent(in) :: light
        type(display_transform) :: output

        output=display_transform()
        if(.not.light%valid())return
        output%gain=light%white_balance*2.0_dp**light%exposure
        output%compression=light%compression
        output%transfer=light%transfer
    end function

    pure function display_input(rgb,light) result(input)
        !! Exposed, white-balanced linear RGB before tone mapping.
        real(dp),intent(in) :: rgb(3)
        type(raster_light),intent(in) :: light
        real(dp) :: input(3)
        type(display_transform) :: output

        output=display_parameters(light)
        input=apply_gain(rgb,output)
    end function

    pure function apply_gain(rgb,output) result(input)
        real(dp),intent(in) :: rgb(3)
        type(display_transform),intent(in) :: output
        real(dp) :: input(3)

        input=0
        where(ieee_is_finite(rgb))input=rgb
        input=output%gain*max(0.0_dp,min(real(huge(1.0_real32),dp),input))
    end function

    pure function encode_display(input,compression,transfer) result(rgb)
        real(dp),intent(in) :: input(3),compression
        integer,intent(in) :: transfer
        real(dp) :: rgb(3)

        rgb=input/(1+compression*input)
        if(transfer==transfer_linear)then
            rgb=255*min(1.0_dp,rgb)
        else
            rgb=linear_to_srgb(rgb)
        end if
    end function

    pure function display_color(rgb,light) result(channels)
        !! Unrounded display codes in [0,255] for a scene-linear color.
        real(dp),intent(in) :: rgb(3)
        type(raster_light),intent(in) :: light
        real(dp) :: channels(3)
        type(display_transform) :: output

        output=display_parameters(light)
        channels=encode_display(apply_gain(rgb,output),output%compression,output%transfer)
    end function

    pure subroutine environment_row(environment,camera,light,y,pixels)
        !! Background rays leave the model's coverage, depth and picking buffers untouched.
        type(environment_cache),intent(in) :: environment
        type(viewport_camera),intent(in) :: camera
        type(raster_light),intent(in) :: light
        integer,intent(in) :: y
        integer(int32),intent(out) :: pixels(:)
        type(display_transform) :: output
        real(dp) :: origin(3),toward_eye(3),ray(3),rgb(3)
        integer :: x

        output=display_parameters(light)
        if(.not.light%hdr)then
            output%gain=2.0_dp**light%exposure
            output%compression=1
            output%transfer=transfer_srgb
        end if
        call camera_ray(camera,[0.5_dp,y-0.5_dp],origin,toward_eye)
        do x=1,size(pixels)
            ray=-toward_eye/norm2(toward_eye)
            rgb=apply_gain(environment%sky(ray),output)
            pixels(x)=packed_rgba(nint(encode_display(rgb,output%compression,output%transfer)),255)
            if(camera%distance<=0)then
                pixels(2:)=pixels(1)
                return
            end if
            toward_eye=toward_eye-camera%basis(1,:)/(camera%scale*camera%distance)
        end do
    end subroutine

    function shade_sample_grid(points,counts,scale,base,tint,amount,metallic,roughness,light,camera) result(rgb)
        real(dp),contiguous,intent(in) :: points(:,:)
        real(dp),intent(in) :: scale,base(3),tint(3),amount
        integer,intent(in) :: counts(2)
        real(dp),optional,intent(in) :: metallic,roughness
        type(raster_light),optional,intent(in) :: light
        type(viewport_camera),optional,intent(in) :: camera
        real(dp),allocatable :: rgb(:,:)
        call shade_grid_colors(points,counts,scale,base,tint,amount,rgb,metallic,roughness,light,camera)
    end function shade_sample_grid

    subroutine shade_grid_channels(points,counts,scale,base,tint,amount,rgb,metallic,roughness,light,camera)
        real(dp),contiguous,intent(in) :: points(:,:)
        real(dp),intent(in) :: scale,base(3),tint(3),amount
        integer,intent(in) :: counts(2)
        real(dp),allocatable,intent(out) :: rgb(:,:)
        real(dp),optional,intent(in) :: metallic,roughness
        type(raster_light),optional,intent(in) :: light
        type(viewport_camera),optional,intent(in) :: camera
        type(grid_lighting) :: lighting

        lighting=grid_lighting(scale,base,tint,amount)
        if(present(metallic))lighting%metallic=metallic
        if(present(roughness))lighting%roughness=roughness
        if(present(light))lighting%light=light
        if(present(camera))lighting%camera=camera
        call shade_lit_grid(points,counts,lighting,rgb)
    end subroutine shade_grid_channels

    subroutine shade_lit_grid(points,counts,lighting,rgb)
        real(dp),contiguous,intent(in) :: points(:,:)
        integer,intent(in) :: counts(2)
        type(grid_lighting),intent(in) :: lighting
        real(dp),allocatable,intent(out) :: rgb(:,:)
        integer :: vertex,start,column
        type(surface_response) :: surface

        if(any(counts<1).or.size(points,1)/=3.or.size(points,2)/=product(counts).or.lighting%scale<=0)then
            allocate(rgb(3,0))
            return
        end if
        call prepare_surface(lighting,surface,points)
        allocate(rgb(3,product(counts)))
        do start=1,size(points,2),counts(1)
            do column=0,counts(1)-1
                vertex=start+column
                rgb(:,vertex)=lit_vertex(points,vertex,column,counts(1),lighting,surface,surface%detailed)
            end do
        end do
    end subroutine shade_lit_grid

    pure function half_vector(direction) result(h)
        real(dp),intent(in) :: direction(3)
        real(dp) :: h(3),length

        h=direction+view
        h(3)=max(0.0_dp,h(3))
        ! At opposite incidence the key cannot illuminate a visible normal.
        length=norm2(h)
        if(length>tiny(length))h=h/length
    end function half_vector

    pure subroutine prepare_surface(lighting,surface,points)
        real(dp),intent(in) :: points(:,:)
        type(grid_lighting),intent(in) :: lighting
        type(surface_response),intent(out) :: surface
        type(raster_light) :: light
        real(dp) :: metallic,roughness,base(3)

        surface%active=lighting%metallic>=0.0_dp.or.lighting%roughness>=0.0_dp.or.lighting%light%hdr
        surface%detailed=.false.
        if(associated(lighting%detail))surface%detailed=lighting%detail%active().and.lighting%detail%valid()
        if(surface%detailed)surface%active=.true.
        surface%sky_light=.false.
        if(associated(lighting%environment))then
            associate(sky=>lighting%environment%settings)
                surface%sky_light=sky%enabled.and.(sky%diffuse.or.sky%specular)
            end associate
            if(surface%sky_light)surface%active=.true.
        end if
        surface%count=0
        surface%shadows=.false.
        if(associated(lighting%sources))then
            surface%count=lighting%sources%count()
            if(surface%count>0)then
                surface%active=.true.
                call lighting%sources%candidates(points,lighting%camera,surface%indices)
                if(allocated(surface%indices))surface%count=size(surface%indices)
                if(associated(lighting%visibility).and.surface%count>0.and.lighting%receiver>=2.and.lighting%receiver<=4)then
                    surface%shadows=btest(lighting%sources%receivers,lighting%receiver-2)
                end if
            end if
        end if
        if(.not.surface%active)return
        light=lighting%light
        ! Preserve visibility for direct Core callers with malformed light settings.
        if(.not.light%valid())light=raster_light()
        surface%gain=2.0_dp**light%exposure
        surface%point=light%point.and.light%intensity>0
        metallic=max(0.0_dp,min(1.0_dp,lighting%metallic))
        roughness=merge(min(1.0_dp,lighting%roughness),0.5_dp,lighting%roughness>=0.0_dp)
        base=srgb_to_linear(lighting%base)

        surface%base=base
        surface%metallic=metallic
        surface%roughness=roughness
        surface%anisotropy=0
        surface%coat=0
        surface%direction=light%direction
        if(surface%detailed)then
            surface%anisotropy=lighting%detail%anisotropy
            surface%coat=lighting%detail%clearcoat
            return
        end if
        call set_reflectance(surface%surface_terms,light,lighting%camera%distance>0,1.0_dp)
    end subroutine prepare_surface

    pure subroutine set_reflectance(surface,light,perspective,specular)
        type(surface_terms),intent(inout) :: surface
        type(raster_light),intent(in) :: light
        logical,intent(in) :: perspective
        real(dp),intent(in) :: specular
        real(dp) :: f0(3),diffuse(3),metallic,roughness,base(3)

        metallic=surface%metallic
        roughness=surface%roughness
        base=surface%base
        f0=0.04_dp*specular*(1-metallic)+metallic*base
        diffuse=(1-metallic)*base
        ! Diffuse transport needs material reflectance independent of key intensity.
        surface%source_diffuse=(1-f0)*diffuse
        surface%source_reflection=f0
        surface%ambient=0.22_dp*(surface%source_diffuse+f0)
        if(surface%point.or.perspective)then
            ! Keep the normal-incidence terms. The Schlick factor varies by vertex.
            surface%key_reflection=f0
        else
            surface%halfway=key_half
            if(any(light%direction/=key_dir))surface%halfway=half_vector(light%direction)
            surface%key_reflection=f0+(1-f0)*(1-surface%halfway(3))**5
        end if
        surface%key_diffuse=light%intensity*((1-surface%key_reflection)*diffuse)
        surface%key_reflection=light%intensity*surface%key_reflection
        surface%fill_reflection=f0
        if(.not.perspective)surface%fill_reflection=f0+(1-f0)*(1-fill_half(3))**5
        surface%fill_diffuse=(1-surface%fill_reflection)*diffuse
        ! Keep the GGX lobe finite even at zero roughness and normal incidence.
        surface%alpha2=max(roughness**4,1.0e-6_dp)
        surface%k=(roughness+1)**2/8
    end subroutine set_reflectance

    pure function direct_light(surface,normal,direction,halfway,diffuse,reflection,nv) result(rgb)
        real(dp),intent(in) :: nv
        type(surface_terms),intent(in) :: surface
        real(dp),intent(in) :: normal(3),direction(3),halfway(3),diffuse(3),reflection(3)
        real(dp) :: rgb(3),nl,nh,visibility,distribution

        nl=max(0.0_dp,dot_product(normal,direction))
        nh=max(0.0_dp,min(1.0_dp,dot_product(normal,halfway)))
        ! GGX distribution with Schlick-Smith visibility. Light strengths absorb 1/pi.
        distribution=surface%alpha2/(nh*nh*(surface%alpha2-1)+1)**2
        visibility=0.25_dp/((nl*(1-surface%k)+surface%k)*(nv*(1-surface%k)+surface%k))
        rgb=nl*(diffuse+distribution*visibility*reflection)
    end function direct_light

    pure function view_half(direction,toward_eye) result(h)
        real(dp),intent(in) :: direction(3),toward_eye(3)
        real(dp) :: h(3),length

        h=direction+toward_eye
        length=norm2(h)
        if(length>tiny(length))h=h/length
    end function

    pure function varying_light(surface,normal,direction,toward_eye,diffuse,reflection,power) result(rgb)
        type(surface_terms),intent(in) :: surface
        real(dp),intent(in) :: normal(3),direction(3),toward_eye(3),diffuse(3),reflection(3),power
        real(dp) :: rgb(3),h(3),fresnel

        h=view_half(direction,toward_eye)
        fresnel=(1-max(0.0_dp,min(1.0_dp,dot_product(toward_eye,h))))**5
        if(surface%detailed)then
            rgb=layered_light(surface,normal,direction,h,toward_eye,fresnel,diffuse,reflection,power)
            return
        end if
        rgb=direct_light(surface,normal,direction,h,(1-fresnel)*diffuse,reflection+(power-reflection)*fresnel, &
            max(0.0_dp,dot_product(toward_eye,normal)))
    end function

    ! Anisotropic GGX with separable Smith masking. The two widths preserve
    ! the projected area of the isotropic distribution before clamping.
    pure function layered_light(surface,n,l,h,v,fresnel,diffuse,reflection,power) result(rgb)
        type(surface_terms),intent(in) :: surface
        real(dp),intent(in) :: n(3),l(3),h(3),v(3),fresnel,diffuse(3),reflection(3),power
        real(dp) :: rgb(3),f(3),nv,nl,nh,aspect,ax,ay,gloss,coat,attenuation,energy
        real(dp),parameter :: coat_width=0.04_dp

        nv=min(1.0_dp,dot_product(n,v))
        nl=min(1.0_dp,dot_product(n,l))
        rgb=0
        if(min(nv,nl)<=0)return
        nh=max(0.0_dp,min(1.0_dp,dot_product(n,h)))
        aspect=sqrt(1-0.9_dp*surface%anisotropy)
        ax=min(1.0_dp,sqrt(surface%alpha2)/aspect)
        ay=sqrt(surface%alpha2)*aspect
        gloss=specular_lobe(ax,ay)
        f=reflection+(power-reflection)*fresnel
        ! Reserve grazing reflection from the diffuse lobe on both paths.
        energy=(1-(1-nv)**5)*(1-(1-nl)**5)
        rgb=nl*(energy*diffuse+gloss*f)
        if(surface%coat<=0)return
        ! A dielectric film transmits only the fraction it does not reflect.
        coat=surface%coat*(0.04_dp+0.96_dp*fresnel)
        attenuation=(1-surface%coat*(0.04_dp+0.96_dp*(1-nv)**5))*(1-surface%coat*(0.04_dp+0.96_dp*(1-nl)**5))
        rgb=attenuation*rgb+nl*power*coat*specular_lobe(coat_width,coat_width)
    contains
        pure real(dp) function specular_lobe(x,y) result(value)
            real(dp),intent(in) :: x,y
            real(dp) :: slope,mask_l,mask_v,delta,ht,lt,vt

            delta=x*x-y*y
            ht=dot_product(h,surface%tangent)
            lt=dot_product(l,surface%tangent)
            vt=dot_product(v,surface%tangent)
            slope=nh**2+ht**2/x**2+max(0.0_dp,1-nh**2-ht**2)/y**2
            mask_l=nl+sqrt(nl**2+(1-nl**2)*y**2+delta*lt**2)
            mask_v=nv+sqrt(nv**2+(1-nv**2)*y**2+delta*vt**2)
            value=1/(x*y*slope**2*mask_l*mask_v)
        end function specular_lobe
    end function layered_light

    pure function point_key(surface,normal,vertex,lighting,toward_eye) result(rgb)
        real(dp),intent(in) :: toward_eye(3)
        type(surface_terms),intent(in) :: surface
        real(dp),intent(in) :: normal(3),vertex(3)
        type(grid_lighting),intent(in) :: lighting
        real(dp) :: rgb(3),ray(3),distance,ratio,attenuation

        rgb=0
        associate(light=>lighting%light)
            if(lighting%camera%distance>0)then
                ray=view_position(lighting%camera,light%position)-vertex
            else
                ray=light%position-vertex
                ray(:2)=ray(:2)/lighting%scale
            end if
            distance=norm2(ray)
            ! Coincident points have no incident direction. A distant source contributes no light.
            if(.not.(distance>tiny(distance).and.distance<=huge(distance)))return
            if(dot_product(normal,ray)<=0)return
            ray=ray/distance
            ! Evaluate 1 / (1 + (distance / range)**2) without squaring a large ratio.
            ratio=(min(distance,light%range)/max(distance,light%range))**2
            attenuation=merge(1.0_dp,ratio,distance<=light%range)/(1+ratio)
            rgb=attenuation*varying_light(surface,normal,ray,toward_eye,surface%key_diffuse,surface%key_reflection,light%intensity)
        end associate
    end function point_key

    pure subroutine project_light(surface,normal,position,lighting,toward_eye,indices,receiver,sum_rgb,blocker)
        real(dp),intent(out) :: sum_rgb(3)
        integer,optional,intent(inout) :: blocker(:)
        integer,intent(in) :: receiver
        integer,optional,intent(in) :: indices(:)
        !! Irradiance-weighted GGX contribution, before exposure and tone mapping.
        type(surface_terms),intent(in) :: surface
        type(grid_lighting),intent(in) :: lighting
        real(dp),intent(in) :: normal(3),position(3),toward_eye(3)
        real(dp) :: p(3),ray(3),distance2,cosine,attenuation,t,world(3),limit,total
        logical :: mesh,blocked,cast,hidden(max_area_samples)
        integer :: i,j,k,n
        real(dp) :: direction(3,max_area_samples),distance(max_area_samples),strength(max_area_samples),rays(3,max_area_samples)

        p=position
        if(lighting%camera%distance==0)p=view_position(lighting%camera,position)
        if(surface%shadows)world=lighting%camera%center+matmul(transpose(lighting%camera%basis),p)
        mesh=receiver==4
        total=0
        sum_rgb=0
        do i=1,surface%count
            j=i
            if(present(indices))j=indices(i)
            associate(light=>lighting%sources%items(j))
                cast=surface%shadows
                if(cast)cast=btest(light%receivers,receiver-2)
                n=0
                do k=1,light%samples
                    if(light%kind==light_directional)then
                        ray=-light%axis
                        if(.not.mesh.and.dot_product(normal,ray)<=0)cycle
                        attenuation=1
                        limit=huge(1.0_dp)
                    else
                        ray=light%position(:,k)-p
                        if(.not.mesh.and.dot_product(normal,ray)<=0)cycle
                        distance2=dot_product(ray,ray)
                        if(.not.(distance2>tiny(distance2).and.distance2<=huge(distance2)))cycle
                        attenuation=1/max(distance2,light%min_distance2)
                        if(light%cutoff>0)then
                            ! The artistic support window fades smoothly to zero. It never
                            ! replaces the physical inverse-square term with a range curve.
                            if(distance2>=light%cutoff**2)cycle
                            t=distance2/(light%cutoff**2)
                            attenuation=attenuation*(1-t*t)**2
                        end if
                        limit=sqrt(distance2)
                        ray=ray/limit
                        if(light%kind==light_spot)then
                            cosine=-dot_product(ray,light%axis)
                            if(cosine<light%outer)cycle
                            if(cosine<light%inner)then
                                t=(cosine-light%outer)/(light%inner-light%outer)
                                attenuation=attenuation*t*t*(3-2*t)
                            end if
                        else if(light%kind==light_rectangle.or.light%kind==light_disk)then
                            cosine=-dot_product(ray,light%axis)
                            if(cosine<=0)cycle
                            attenuation=attenuation*cosine
                        end if
                    end if
                    blocked=.false.
                    if(cast)then
                        if(light%samples>=8)then
                            ! Keep accepted samples in quadrature order, including for
                            ! back-facing, cropped or partially shadowed emitters.
                            n=n+1
                            direction(:,n)=ray
                            distance(n)=limit
                            strength(n)=attenuation
                            rays(:,n)=matmul(transpose(lighting%camera%basis),ray)
                            cycle
                        end if
                        if(present(blocker))then
                            call lighting%visibility%trace_shadow(world,matmul(transpose(lighting%camera%basis),ray), &
                                limit,light%casters,light%tolerance,blocked,blocker(1+mod(j-1,size(blocker))))
                        else
                            blocked=lighting%visibility%blocked(world,matmul(transpose(lighting%camera%basis),ray), &
                                limit,light%casters,light%tolerance)
                        end if
                    end if
                    call contribute(ray,attenuation,light%rgb,blocked,sum_rgb,total)
                end do
                if(n>0)then
                    call lighting%visibility%trace_shadows(world,rays(:,:n),distance(:n),light%casters,light%tolerance,hidden(:n))
                    do k=1,n
                        call contribute(direction(:,k),strength(k),light%rgb,hidden(k),sum_rgb,total)
                    end do
                end if
            end associate
        end do
        if(mesh)sum_rgb=1-sum_rgb/(3+total)
    contains
        pure subroutine contribute(dir,factor,color,occluded,sum_rgb,total)
            real(dp),intent(in) :: dir(3),factor,color(3)
            logical,intent(in) :: occluded
            real(dp),intent(inout) :: sum_rgb(3),total
            real(dp) :: weight

            if(mesh)then
                ! Mesh fills are display ink. Preserve their hue and the ambient
                ! contribution instead of applying the material response to them.
                weight=factor*sum(color)
                total=total+weight
                if(occluded)sum_rgb=sum_rgb+weight
                return
            end if
            if(occluded)return
            sum_rgb=sum_rgb+factor*color*varying_light(surface,normal,dir,toward_eye, &
                surface%source_diffuse,surface%source_reflection,1.0_dp)
        end subroutine
    end subroutine

    pure function mesh_shadow_color(points,rgb,lighting) result(color)
        !! Modulate the existing flat display color at a cell or section centroid.
        real(dp),intent(in) :: points(:,:),rgb(3)
        type(grid_lighting),intent(in) :: lighting
        type(surface_response) :: surface
        real(dp) :: center(3),color(3)
        integer :: i

        color=rgb
        if(lighting%receiver/=4.or.size(points,2)==0)return
        call prepare_surface(lighting,surface,points)
        if(.not.surface%shadows)return
        center=0
        do i=1,size(points,2)
            if(lighting%camera%distance>0)then
                center=center+view_position(lighting%camera,points(:,i))
            else
                center=center+points(:,i)
            end if
        end do
        center=center/size(points,2)
        call project_light(surface%surface_terms,view,center,lighting,view,surface%indices,4,color)
        color=linear_to_srgb(srgb_to_linear(rgb)*color)
    end function

    pure function environment_light(surface,normal,lighting,toward_eye) result(rgb)
        type(surface_terms),intent(in) :: surface
        real(dp),intent(in) :: normal(3),toward_eye(3)
        type(grid_lighting),intent(in) :: lighting
        real(dp) :: rgb(3),world(3),reflectance(3),nv,coat

        rgb=0
        nv=max(0.0_dp,min(1.0_dp,dot_product(normal,toward_eye)))
        coat=surface%coat*(0.04_dp+0.96_dp*(1-nv)**5)
        associate(sky=>lighting%environment,basis=>lighting%camera%basis)
            if(sky%settings%diffuse)then
                world=matmul(transpose(basis),normal)
                rgb=surface%source_diffuse*sky%irradiance(world)
            end if
            if(sky%settings%specular)then
                if(surface%detailed)rgb=rgb*(1-(1-nv)**5)
                world=matmul(transpose(basis),2*nv*normal-toward_eye)
                reflectance=surface%source_reflection
                reflectance=reflectance+max(0.0_dp,1-surface%roughness-reflectance)*(1-nv)**5
                rgb=rgb+reflectance*sky%reflection(world,surface%roughness)
                if(coat>0)rgb=(1-coat)*rgb+coat*sky%reflection(world,0.2_dp)
            else if(coat>0)then
                rgb=(1-coat)*rgb
            end if
        end associate
    end function

    pure subroutine surface_color(surface,normal,vertex,lighting,toward_eye,rgb,indices,emission,ray_kind,blocker)
        real(dp),intent(out) :: rgb(3)
        integer,optional,intent(inout) :: blocker(:)
        ! Secondary hits use their own caster mask and stay in linear radiance.
        integer,optional,intent(in) :: ray_kind
        integer :: receiver
        integer,optional,intent(in) :: indices(:)
        real(dp),optional,intent(in) :: emission(3)
        real(dp),intent(in) :: toward_eye(3)
        type(surface_terms),intent(in) :: surface
        real(dp),intent(in) :: normal(3),vertex(3)
        type(grid_lighting),intent(in) :: lighting
        real(dp) :: key(3),fill(3),direct(3)

        if(surface%point)then
            key=point_key(surface,normal,vertex,lighting,toward_eye)
        else if(lighting%camera%distance>0.or.surface%detailed)then
            key=varying_light(surface,normal,surface%direction,toward_eye,surface%key_diffuse,surface%key_reflection, &
                lighting%light%intensity)
        else
            key=direct_light(surface,normal,surface%direction,surface%halfway,surface%key_diffuse,surface%key_reflection,normal(3))
        end if
        if(lighting%camera%distance>0.or.surface%detailed)then
            fill=varying_light(surface,normal,fill_dir,toward_eye,surface%fill_diffuse,surface%fill_reflection,1.0_dp)
        else
            fill=direct_light(surface,normal,fill_dir,fill_half,surface%fill_diffuse,surface%fill_reflection,normal(3))
        end if
        rgb=surface%ambient+key+0.325_dp*fill
        if(surface%count>0)then
            receiver=lighting%receiver
            if(present(ray_kind))receiver=ray_kind
            call project_light(surface,normal,vertex,lighting,toward_eye,indices,receiver,direct,blocker)
            rgb=rgb+direct
        end if
        if(surface%sky_light)rgb=rgb+environment_light(surface,normal,lighting,toward_eye)
        if(present(emission))rgb=rgb+emission
        if(.not.present(ray_kind).and..not.lighting%light%hdr)rgb=encode_display(surface%gain*rgb,1.0_dp,transfer_srgb)
    end subroutine surface_color

    pure function lit_vertex(points,vertex,column,width,lighting,surface,normals) result(rgb)
        logical,intent(in) :: normals
        real(dp),contiguous,intent(in) :: points(:,:)
        integer,intent(in) :: vertex,column,width
        type(grid_lighting),intent(in) :: lighting
        type(surface_response),intent(in) :: surface
        real(dp),parameter :: halfway(3)=[-0.204_dp,-0.241_dp,0.948_dp]
        real(dp) :: a(3),b(3),normal(3),length,light,gloss,color(3)
        real(dp) :: rgb(3),position(3),toward_eye(3),h(3)
        integer :: fa,fb,sa,sb

        fa=merge(1,0,column>0)
        fb=merge(1,0,column<width-1)
        sa=merge(width,0,vertex>width)
        sb=merge(width,0,vertex<=size(points,2)-width)
        toward_eye=view
        h=halfway
        if(lighting%camera%distance>0)then
            associate(cam=>lighting%camera)
                position=view_position(cam,points(:,vertex))
                a=view_position(cam,points(:,vertex+fb))-view_position(cam,points(:,vertex-fa))
                b=view_position(cam,points(:,vertex+sb))-view_position(cam,points(:,vertex-sa))
                toward_eye=[0.0_dp,0.0_dp,cam%distance]-position
                length=norm2(toward_eye)
                if(length>tiny(length))toward_eye=toward_eye/length
                h=view_half(key_dir,toward_eye)
            end associate
        else
            position=points(:,vertex)
            a=points(1:3,vertex+fb)-points(1:3,vertex-fa)
            b=points(1:3,vertex+sb)-points(1:3,vertex-sa)
            a(:2)=a(:2)/lighting%scale
            b(:2)=b(:2)/lighting%scale
        end if
        normal=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
        ! Avoid repeated rescaling of ordinary normals. Retain the scaled
        ! norm where squaring could underflow or overflow.
        length=maxval(abs(normal))
        if(length>sqrt(tiny(length)).and.length<sqrt(huge(length)/3))then
            length=sqrt(dot_product(normal,normal))
        else if(length>0)then
            length=norm2(normal)
        end if
        if(length>tiny(1.0_dp))then
            if(lighting%camera%distance>0)then
                normal=sign(1.0_dp,dot_product(toward_eye,normal))*normal/length
            else
                ! Preserve the sign of a zero Z component at orthographic silhouettes.
                normal=sign(1.0_dp,normal(3))*normal/length
            end if
        else
            normal=[0.0_dp,0.0_dp,1.0_dp]
        end if
        if(normals)then
            rgb=normal
            return
        end if
        if(surface%active)then
            call surface_color(surface%surface_terms,normal,position,lighting,toward_eye,color,surface%indices)
        else
            light=0.56_dp+0.40_dp*max(0.0_dp,dot_product(normal,main_light))+0.13_dp*max(0.0_dp,dot_product(normal,fill_light))
            gloss=24.0_dp*max(0.0_dp,dot_product(normal,h))**16
            color=min(255.0_dp,light*lighting%base+gloss)
        end if
        rgb=color
        if(.not.lighting%light%hdr)rgb=(1.0_dp-lighting%amount)*color+lighting%amount*lighting%tint
    end function lit_vertex

    ! Trace only on materials which requested scene rays. A hit is shaded once
    ! in linear light. Tone mapping and selection overlays belong to the primary.
    pure recursive subroutine trace_boundary(light,detail,origin,incident,normal,kind,object,depth,images,rgb,unsupported)
        type(grid_lighting),intent(in) :: light
        type(surface_detail),intent(in) :: detail
        type(raster_texture),optional,intent(in) :: images(:)
        real(dp),intent(in) :: origin(3),incident(3),normal(3)
        integer,intent(in) :: kind,object,depth
        real(dp),intent(inout) :: rgb(3)
        logical,intent(inout) :: unsupported
        real(dp) :: reflected(3),transmitted(3),exit(3),factor(3),f,mirror,through,value(3),result(3)
        logical :: tir,ok
        integer :: remaining

        remaining=min(depth,detail%ray_depth)
        if(remaining<=0.or..not.detail%rays())return
        mirror=detail%reflection
        through=(1-mirror)*detail%transmission
        result=(1-mirror-through)*rgb
        if(through>0)then
            call refract_ray(incident,normal,1/detail%ior,transmitted,f,tir)
            exit=origin
            factor=1
            if(detail%boundary==0)then
                ! Parallel faces of a sheet with negligible thickness. Sum the
                ! repeated internal reflections without tracing two coincident walls.
                transmitted=incident
                f=2*f/(1+f)
            else
                if(kind/=3.or.object<=0)then
                    unsupported=.true.
                    return
                end if
                call leave_volume(light,object,detail,exit,transmitted,factor,ok)
                if(.not.ok)then
                    unsupported=.true.
                    return
                end if
            end if
            mirror=mirror+through*f
            through=through*(1-f)
            if(through>0)then
                call follow_ray(light,exit,transmitted,remaining-1,images,value,unsupported)
                result=result+through*factor*value
            end if
        end if
        if(mirror>0)then
            reflected=incident-2*dot_product(incident,normal)*normal
            call follow_ray(light,origin,reflected,remaining-1,images,value,unsupported)
            result=result+mirror*value
        end if
        rgb=result
    end subroutine

    pure real(dp) function ray_tolerance(camera,origin) result(tolerance)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: origin(3)

        ! The projection round trip can lose several ulps of the camera-relative
        ! coordinates even on a face lying exactly on a world coordinate plane.
        tolerance=32*epsilon(1.0_dp)*maxval(abs(origin-camera%center))
    end function

    pure subroutine leave_volume(light,object,detail,point,ray,factor,ok)
        type(grid_lighting),intent(in) :: light
        integer,intent(in) :: object
        type(surface_detail),intent(in) :: detail
        real(dp),intent(inout) :: point(3),ray(3)
        real(dp),intent(out) :: factor(3)
        logical,intent(out) :: ok
        type(visibility_hit) :: hit
        real(dp) :: outgoing(3),f
        logical :: tir
        integer :: i

        ! A single dielectric medium. Never guess which medium to enter at
        ! intersecting shells, missing exits or coincident boundaries.
        ok=.false.
        factor=1
        do i=1,4*detail%ray_depth
            call light%visibility%nearest(point,ray,huge(1.0_dp),7,ray_tolerance(light%camera,point),hit)
            if(hit%kind/=3.or.hit%object/=object.or.hit%ambiguous)return
            if(all(hit%normal==0))return
            point=point+hit%distance*ray
            factor=factor*absorption_factor(detail%tint,hit%distance,detail%absorption_distance)
            call refract_ray(ray,hit%normal,detail%ior,outgoing,f,tir)
            ray=outgoing
            if(tir)cycle
            factor=factor*(1-f)
            ok=.true.
            return
        end do
    end subroutine

    pure subroutine uniform(self,pair)
        !! Independent per-path state. Use wide products so no integer overflow
        !! or shared random stream depends on compiler, tile order or threads.
        class(diffuse_path),intent(inout) :: self
        real(dp),intent(out) :: pair(2)
        integer :: i
        do i=1,2
            self%state=modulo(48271_int64*self%state,2147483647_int64)
            pair(i)=real(self%state,dp)/2147483647.0_dp
        end do
    end subroutine

    pure subroutine diffuse_direction(path,normal,ray)
        type(diffuse_path),intent(inout) :: path
        real(dp),intent(in) :: normal(3)
        real(dp),intent(out) :: ray(3)
        real(dp) :: pair(2),axis(3),perpendicular(3),angle

        call path%uniform(pair)
        angle=2*acos(-1.0_dp)*pair(2)
        axis=[-normal(2),normal(1),0.0_dp]
        if(abs(normal(3))>0.9_dp)axis=[0.0_dp,-normal(3),normal(2)]
        axis=axis/norm2(axis)
        perpendicular=normal([2,3,1])*axis([3,1,2])-normal([3,1,2])*axis([2,3,1])
        ray=sqrt(1-pair(1))*normal+sqrt(pair(1))*(cos(angle)*axis+sin(angle)*perpendicular)
    end subroutine

    pure recursive subroutine follow_ray(light,origin,ray,depth,images,rgb,unsupported,path)
        type(grid_lighting),intent(in) :: light
        real(dp),intent(in) :: origin(3),ray(3)
        integer,intent(in) :: depth
        type(raster_texture),optional,intent(in) :: images(:)
        real(dp),intent(out) :: rgb(3)
        logical,intent(inout) :: unsupported
        type(diffuse_path),optional,intent(in) :: path
        type(diffuse_path) :: next
        real(dp) :: indirect(3),outgoing(3)
        type(visibility_hit) :: hit
        type(surface_detail) :: detail
        type(surface_terms) :: terms
        real(dp) :: world(3),normal(3),p(3),albedo(3),emission(3),opacity,behind(3)
        integer :: i

        rgb=0
        call light%visibility%nearest(origin,ray,huge(1.0_dp),7,ray_tolerance(light%camera,origin),hit)
        if(hit%kind==0)then
            if(present(path))then
                ! Sky irradiance is already part of surface_color. A diffuse
                ! miss must not add another copy of that same contribution.
                if(.not.path%primary)return
                rgb=srgb_to_linear([12.0_dp,20.0_dp,30.0_dp])
                if(associated(light%environment))then
                    if(.not.light%environment%settings%background)return
                end if
            end if
            if(associated(light%environment))then
                associate(sky=>light%environment)
                    if(sky%settings%enabled.and.(sky%settings%specular.or.sky%settings%background))rgb=sky%sky(ray)
                end associate
            end if
            return
        end if
        world=origin+hit%distance*ray
        normal=hit%normal
        if(dot_product(normal,ray)>0)normal=-normal
        if(all(normal==0))normal=-ray
        associate(scene=>light%scene)
            i=scene%lookup(hit)
            if(i==0)then
                unsupported=.true.
                return
            end if
            associate(finish=>scene%faces(i))
                if(finish%material>0)then
                    if(allocated(scene%details))then
                        if(finish%material<=size(scene%details))detail=scene%details(finish%material)
                    end if
                end if
                if(.not.detail%valid())then
                    unsupported=.true.
                    return
                end if
                terms%roughness=finish%roughness
                terms%metallic=finish%metallic
                call sample_hit(scene,finish,detail,hit,images,normal,terms,albedo,emission,opacity)
                opacity=opacity*finish%opacity
                terms%base=srgb_to_linear(finish%rgb)*albedo
            end associate
        end associate
        terms%active=.true.
        terms%detailed=.true.
        terms%point=light%light%point.and.light%light%intensity>0
        terms%direction=light%light%direction
        terms%anisotropy=detail%anisotropy
        terms%coat=detail%clearcoat
        terms%count=0
        terms%sky_light=.false.
        terms%shadows=.false.
        if(associated(light%environment))then
            associate(sky=>light%environment%settings)
                terms%sky_light=sky%enabled.and.(sky%diffuse.or.sky%specular)
            end associate
        end if
        if(associated(light%sources).and.hit%kind/=4)then
            terms%count=light%sources%count()
            terms%shadows=btest(light%sources%receivers,hit%kind-2)
        end if
        call set_reflectance(terms,light%light,.true.,detail%specular)
        associate(cam=>light%camera)
            p=matmul(cam%basis,world-cam%center)
            if(cam%distance==0)p(:2)=cam%screen+cam%scale*p(:2)
            terms%tangent=matmul(cam%basis,terms%tangent)
            call surface_color(terms,matmul(cam%basis,normal),p,light,-matmul(cam%basis,ray),rgb,ray_kind=hit%kind)
        end associate
        if(present(path))then
            next=path
            if(path%occlusion>0)then
                call diffuse_direction(next,normal,outgoing)
                if(light%visibility%blocked(world,outgoing,path%occlusion,7,ray_tolerance(light%camera,world)))then
                    rgb=max(0.0_dp,rgb-terms%ambient)
                end if
            else if(path%remaining>0.and.terms%metallic<1.and.any(terms%base>0))then
                ! Cosine-weighted sampling cancels the Lambertian cosine / pi.
                ! Continue one diffuse path, leaving specular paths bounded by
                ! the existing material depth and never forking both recursively.
                next%remaining=path%remaining-1
                next%primary=.false.
                call diffuse_direction(next,normal,outgoing)
                call follow_ray(light,world,outgoing,depth,images,indirect,unsupported,next)
                rgb=rgb+indirect*terms%source_diffuse
            end if
        end if
        if(hit%ambiguous.and.detail%transmission>0.and.detail%boundary==1)then
            unsupported=.true.
        else if(depth>0.and.detail%rays())then
            call trace_boundary(light,detail,world,ray,normal,hit%kind,hit%object,depth,images,rgb,unsupported)
        end if
        rgb=rgb+emission
        if(opacity<1.and.depth>0)then
            call follow_ray(light,world,ray,depth-1,images,behind,unsupported)
            rgb=opacity*rgb+(1-opacity)*behind
        end if
    end subroutine

    ! The index stores native quads in world coordinates, including offscreen
    ! objects. Use their original grid indices with a world-space texture binding.
    pure subroutine sample_hit(scene,finish,detail,hit,images,normal,terms,albedo,emission,opacity)
        type(ray_scene),intent(in) :: scene
        type(ray_finish),intent(in) :: finish
        type(surface_detail),intent(in) :: detail
        type(visibility_hit),intent(in) :: hit
        type(raster_texture),optional,intent(in) :: images(:)
        real(dp),intent(inout) :: normal(3)
        type(surface_terms),intent(inout) :: terms
        real(dp),intent(out) :: albedo(3),emission(3),opacity
        type(texture_quad) :: pattern
        type(detail_frame) :: frame
        integer :: base,level,id

        call prepare_detail(frame,hit%xyz,default_camera,1.0_dp)
        if(present(images).and.finish%binding>0.and.finish%width>1.and.hit%cell>0.and.allocated(scene%bindings))then
            if(finish%binding<=size(scene%bindings))then
                associate(binding=>scene%bindings(finish%binding))
                    base=hit%cell+(hit%cell-1)/(finish%width-1)
                    call map_texture_quad(binding,images,hit%xyz,base,1,pattern,level)
                    if(level>=0)then
                        id=binding%image
                        call sample_detail(detail,frame,hit%uv,normal,terms%tangent,terms%roughness,terms%metallic,opacity, &
                            emission,albedo,pattern,images(id)%pixels)
                        return
                    end if
                end associate
            end if
        end if
        call sample_detail(detail,frame,hit%uv,normal,terms%tangent,terms%roughness,terms%metallic,opacity,emission,albedo)
    end subroutine

    pure integer function ray_lookup(self,hit) result(i)
        class(ray_scene),intent(in) :: self
        type(visibility_hit),intent(in) :: hit
        integer :: side

        i=0
        if(.not.allocated(self%first).or..not.allocated(self%faces))return
        if(size(self%first,1)<3.or.hit%kind<2.or.hit%kind>4.or. &
            hit%object<lbound(self%first,2).or.hit%object>ubound(self%first,2))return
        side=merge(hit%face,1,hit%kind==3)
        if(side<1.or.side>6)return
        i=self%first(hit%kind-1,hit%object)
        if(i<=0.or.i>size(self%faces)-side+1)then
            i=0
        else
            i=i+side-1
        end if
    end function

    pure subroutine shade_fragment(shading,uv,projected,surface,lighting,frame,pattern,texels,data,rgb,opacity, &
            images,unsupported,blocker)
        integer,intent(inout) :: blocker(:)
        type(raster_texture),optional,intent(in) :: images(:)
        logical,intent(inout) :: unsupported
        real(dp) :: origin(3),ray(3),axis(3),limit
        logical :: issue
        type(detail_frame),intent(in) :: frame
        type(texture_quad),optional,intent(in) :: pattern
        integer(int32),optional,contiguous,intent(in) :: texels(:,:),data(:,:)
        real(dp),intent(out) :: rgb(3),opacity
        type(surface_terms) :: sample
        real(dp) :: albedo(3),emission(3)
        type(quad_shading),intent(in) :: shading
        real(dp),intent(in) :: uv(2),projected(3)
        type(surface_response),intent(in) :: surface
        type(grid_lighting),intent(in) :: lighting
        real(dp) :: normal(3),position(3),toward_eye(3),length

        normal=interpolate_shading(shading,uv)
        length=norm2(normal)
        toward_eye=view
        position=projected
        if(lighting%camera%distance>0)then
            position=view_position(lighting%camera,projected)
            toward_eye=[0.0_dp,0.0_dp,lighting%camera%distance]-position
            toward_eye=toward_eye/norm2(toward_eye)
        end if
        if(length>tiny(length))then
            normal=normal/length
        else
            normal=toward_eye
        end if
        opacity=1
        if(surface%detailed)then
            sample=surface%surface_terms
            call sample_detail(lighting%detail,frame,uv,normal,sample%tangent,sample%roughness,sample%metallic, &
                opacity,emission,albedo,pattern,texels,data)
            if(opacity<=0)then
                rgb=0
                return
            end if
            sample%base=sample%base*albedo
            call set_reflectance(sample,lighting%light,.true.,lighting%detail%specular)
            if(lighting%detail%rays().and.associated(lighting%scene).and.associated(lighting%visibility))then
                call surface_color(sample,normal,position,lighting,toward_eye,rgb,surface%indices, &
                    ray_kind=lighting%receiver,blocker=blocker)
                origin=unproject_vertex(lighting%camera,projected)
                ray=-matmul(transpose(lighting%camera%basis),toward_eye)
                axis=matmul(transpose(lighting%camera%basis),normal)
                issue=.false.
                call trace_boundary(lighting,lighting%detail,origin,ray,axis,lighting%receiver,lighting%object, &
                    lighting%detail%ray_depth,images,rgb,issue)
                if(issue.and..not.unsupported)then
                    ! Bands can shade the back of a closed volume before the front
                    ! writes depth. Report only unresolved paths visible to the eye.
                    limit=huge(1.0_dp)
                    if(lighting%camera%distance>0)limit=(lighting%camera%distance-position(3))/toward_eye(3)
                    unsupported=.not.lighting%visibility%blocked(origin,-ray,limit,7,ray_tolerance(lighting%camera,origin))
                end if
                rgb=rgb+emission
                if(.not.lighting%light%hdr)rgb=encode_display(sample%gain*rgb,1.0_dp,transfer_srgb)
            else
                call surface_color(sample,normal,position,lighting,toward_eye,rgb,surface%indices,emission,blocker=blocker)
            end if
        else
            call surface_color(surface%surface_terms,normal,position,lighting,toward_eye,rgb,surface%indices,blocker=blocker)
        end if
        if(.not.lighting%light%hdr)rgb=(1-lighting%amount)*rgb+lighting%amount*lighting%tint
    end subroutine shade_fragment

    pure real(dp) function projected_face_light(points,vertices,scale,camera) result(light)
        type(viewport_camera),intent(in),optional :: camera
        real(dp), intent(in) :: points(:,:),scale
        integer, intent(in) :: vertices(4)
        real(dp) :: a(3),b(3),normal(3),length

        logical :: perspective

        perspective=.false.
        if(present(camera))perspective=camera%distance>0
        if(perspective)then
            a=view_position(camera,points(:,vertices(2)))-view_position(camera,points(:,vertices(1)))
            b=view_position(camera,points(:,vertices(4)))-view_position(camera,points(:,vertices(1)))
        else
            a=points(:,vertices(2))-points(:,vertices(1))
            b=points(:,vertices(4))-points(:,vertices(1))
            a(:2)=a(:2)/scale; b(:2)=b(:2)/scale
        end if
        normal=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
        length=norm2(normal)
        light=0.0_dp
        if(length>tiny(1.0_dp))light=abs(dot_product(normal/length,[-0.35_dp,-0.45_dp,0.82_dp]))
    end function projected_face_light

    ! Before the perspective divide, each corner has a linear screen numerator.
    ! Subtracting the ray at each depth gives two bilinear equations in native UV.
    ! This still works for a folded quad and corners beyond the near plane.
    pure subroutine undo_divide(camera,points,principal,linear)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:),principal(2)
        real(dp),intent(out) :: linear(3,size(points,2))
        integer :: i

        do i=1,size(points,2)
            linear(:2,i)=(points(:2,i)-principal)*projection_weight(camera,points(3,i))
            linear(3,i)=points(3,i)
        end do
    end subroutine

    pure subroutine perspective_sample(map,camera,offset,uv,depth,hit)
        type(projected_quad),intent(in) :: map
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: offset(2)
        real(dp),intent(out) :: uv(2),depth
        logical,intent(out) :: hit
        type(projected_quad) :: ray

        ray=map
        ray%origin(:2)=map%origin(:2)-offset*((camera%distance-map%origin(3))/camera%distance)
        ray%u(:2)=map%u(:2)+offset*(map%u(3)/camera%distance)
        ray%v(:2)=map%v(:2)+offset*(map%v(3)/camera%distance)
        ray%uv(:2)=map%uv(:2)+offset*(map%uv(3)/camera%distance)
        ray%a=cross2(ray%uv(:2),ray%u(:2))
        ray%det=cross2(ray%u(:2),ray%v(:2))
        call quad_point(ray,[0.0_dp,0.0_dp],uv,depth,hit,.true.,camera%distance-camera%near)
    end subroutine

    pure subroutine projected_face_hit(points,xy,weights,depth,hit,camera)
        type(viewport_camera),optional,intent(in) :: camera
        real(dp),intent(in) :: points(:,:),xy(2)
        real(dp),intent(out) :: weights(:),depth
        logical,intent(out) :: hit
        real(dp) :: relative(3,size(weights))
        integer :: i

        hit=.false.
        weights=0
        depth=-huge(1.0_dp)
        if(size(points,1)/=3.or.size(points,2)/=size(weights).or.size(weights)<3)return
        if(.not.all(ieee_is_finite(xy)).or..not.all(ieee_is_finite(points)))return
        if(present(camera))then
            if(camera%distance>0)then
                if(.not.camera_visible(camera,minval(points(3,:))))return
                call undo_divide(camera,points,camera%screen,relative)
                do i=1,size(weights)
                    relative(:2,i)=relative(:2,i)-(xy-camera%screen)*((camera%distance-points(3,i))/camera%distance)
                end do
                call face_hit(relative,[0.0_dp,0.0_dp],weights,depth,hit,camera%distance-camera%near)
                return
            end if
        end if
        call face_hit(points,xy,weights,depth,hit)
    end subroutine projected_face_hit

    pure subroutine face_hit(points,xy,weights,depth,hit,limit)
        real(dp),optional,intent(in) :: limit
        real(dp),intent(in) :: points(:,:),xy(2)
        real(dp),intent(out) :: weights(:),depth
        logical,intent(out) :: hit
        real(dp) :: uv(2),x(size(weights)),t(size(weights)),fraction,edge(2),relative(2),scale,edge_depth
        integer :: edges(size(weights)),i,j,k,pair,count

        hit=.false.
        weights=0
        depth=-huge(1.0_dp)
        if(any(xy<minval(points(:2,:),dim=2)).or.any(xy>maxval(points(:2,:),dim=2)))return
        if(size(weights)==4)then
            call quad_point(quad_map(points),xy,uv,depth,hit,.false.,limit)
            if(hit)weights=[(1-uv(1))*(1-uv(2)),uv(1)*(1-uv(2)),uv(1)*uv(2),(1-uv(1))*uv(2)]
        else
            call polygon_crossings(points,xy(2),edges,x,t,count)
            do pair=1,count-1,2
                if(x(pair+1)<=x(pair).or.xy(1)<x(pair).or.xy(1)>x(pair+1))cycle
                fraction=(xy(1)-x(pair))/(x(pair+1)-x(pair))
                do k=pair,pair+1
                    i=edges(k)
                    j=mod(i,size(weights))+1
                    weights(i)=weights(i)+(1-t(k))*merge(1-fraction,fraction,k==pair)
                    weights(j)=weights(j)+t(k)*merge(1-fraction,fraction,k==pair)
                end do
                depth=dot_product(points(3,:),weights)
                if(present(limit))then
                    if(depth>limit)then
                        depth=-huge(1.0_dp)
                        weights=0
                        cycle
                    end if
                end if
                hit=.true.
                return
            end do
        end if
        if(hit)return
        scale=8*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(points(:2,:))))
        do i=1,size(weights)
            j=mod(i,size(weights))+1
            edge=points(:2,j)-points(:2,i)
            relative=xy-points(:2,i)
            fraction=0
            if(dot_product(edge,edge)>tiny(scale))fraction=max(0.0_dp,min(1.0_dp,dot_product(relative,edge)/dot_product(edge,edge)))
            if(maxval(abs(relative-fraction*edge))>scale)cycle
            edge_depth=points(3,i)+fraction*(points(3,j)-points(3,i))
            if(edge_depth<depth)cycle
            if(present(limit))then
                if(edge_depth>limit)cycle
            end if
            weights=0
            weights(i)=1-fraction
            weights(j)=fraction
            depth=edge_depth
            hit=.true.
        end do
    end subroutine face_hit

    pure subroutine polygon_crossings(points,y,edges,x,t,count)
        real(dp),intent(in) :: points(:,:),y
        integer,intent(out) :: edges(:),count
        real(dp),intent(out) :: x(:),t(:)
        integer :: i,j,k
        real(dp) :: f,at

        count=0
        do i=1,size(points,2)
            j=mod(i,size(points,2))+1
            if(y<=min(points(2,i),points(2,j)).or.y>max(points(2,i),points(2,j)))cycle
            f=(y-points(2,i))/(points(2,j)-points(2,i))
            at=points(1,i)+f*(points(1,j)-points(1,i))
            k=count
            do while(k>0)
                if(x(k)<=at)exit
                x(k+1)=x(k)
                t(k+1)=t(k)
                edges(k+1)=edges(k)
                k=k-1
            end do
            x(k+1)=at
            t(k+1)=f
            edges(k+1)=i
            count=count+1
        end do
    end subroutine polygon_crossings

    pure function raster_rows(self,rows) result(active)
        class(face_raster),intent(in) :: self
        integer,intent(in),optional :: rows(2)
        integer :: active(2)

        active=[lbound(self%depth,3),ubound(self%depth,3)]
        if(present(rows))then
            active(1)=max(active(1),rows(1))
            active(2)=min(active(2),rows(2))
        end if
    end function raster_rows

    subroutine prepare_raster_order(self,order,rows,batches)
        class(face_raster),intent(in) :: self
        integer,optional,intent(in) :: batches
        type(raster_order),allocatable,intent(out) :: order
        integer,intent(in),optional :: rows(2)
        integer :: active(2),status

        if(.not.self%ready())return
        active=raster_rows(self,rows)
        if(active(1)>active(2))return
        allocate(order)
        allocate(order%owner(self%samples,self%extent(1),active(1):active(2)),stat=status)
        if(status/=0)then
            deallocate(order)
            return
        end if
        order%owner=0
        ! Opt in only for opaque grids with stable, unique indices. If this
        ! extra allocation fails, retain normal depth testing and shading.
        if(.not.present(batches))return
        if(batches<1.or.size(order%owner,kind=int64)>huge(0))return
        allocate(order%cells(self%samples,self%extent(1),active(1):active(2)),stat=status)
        if(status/=0)return
        allocate(order%trigger(self%samples,self%extent(1),active(1):active(2)),stat=status)
        if(status==0)allocate(order%head(batches),stat=status)
        if(status/=0)then
            deallocate(order%cells)
            if(allocated(order%trigger))deallocate(order%trigger)
            return
        end if
        ! Negative marks an immediate grid, zero a deferred grid with no winners.
        order%head=-1
    end subroutine prepare_raster_order

    pure logical function pending_grid(self,group) result(pending)
        class(raster_order),intent(in) :: self
        integer,intent(in) :: group

        pending=.false.
        if(.not.self%resolve)return
        if(group>0.and.group<=size(self%head))pending=self%head(group)>0
    end function pending_grid

    subroutine group_visible_samples(order)
        !! Finish opaque coverage before shading the same grids. Reuse the
        !! tie-breaker array as links, in scanline order within each grid.
        type(raster_order),intent(inout) :: order
        integer :: x,y,s,i,group

        if(.not.allocated(order%head).or.order%resolve)return
        if(all(order%head<0))return
        order%resolve=.true.
        i=size(order%owner)
        do y=ubound(order%owner,3),lbound(order%owner,3),-1
            do x=size(order%owner,2),1,-1
                do s=size(order%owner,1),1,-1
                    group=order%owner(s,x,y)
                    if(group>0.and.group<=size(order%head))then
                        if(order%head(group)>=0)then
                            order%owner(s,x,y)=order%head(group)
                            order%head(group)=i
                        end if
                    end if
                    i=i-1
                end do
            end do
        end do
    end subroutine

    pure subroutine visible_sample(order,x,y,s)
        type(raster_order),intent(in) :: order
        integer,intent(out) :: x,y,s
        integer :: pixel,i
        i=order%head(order%index)-1
        s=mod(i,size(order%owner,1))+1
        pixel=i/size(order%owner,1)
        x=mod(pixel,size(order%owner,2))+1
        y=pixel/size(order%owner,2)+lbound(order%owner,3)
    end subroutine

    subroutine shaded_grid(self,points,colors,width,rows,order)
        class(face_raster),intent(inout) :: self
        real(dp),contiguous,intent(in) :: points(:,:),colors(:,:)
        integer,intent(in) :: width
        integer,intent(in),optional :: rows(2)
        type(raster_order),optional,intent(inout) :: order

        call render_grid(self,points,width,rows,order,colors=colors)
    end subroutine shaded_grid

    subroutine render_grid(self,points,width,rows,order,lighting,colors,texture,images,ticks)
        ! Optional worker-local clock ticks for coverage/fill and vertex shading respectively.
        integer(int64),optional,intent(inout) :: ticks(2)
        integer(int64) :: started,finished,lit_start,lit_end,shading
        type(texture_binding),optional,intent(in) :: texture
        type(raster_texture),optional,intent(in) :: images(:)
        class(face_raster),intent(inout) :: self
        real(dp),contiguous,intent(in) :: points(:,:)
        real(dp),optional,contiguous,intent(in) :: colors(:,:)
        type(grid_lighting),optional,intent(in) :: lighting
        type(surface_response) :: surface
        integer,intent(in) :: width
        integer,intent(in),optional :: rows(2)
        type(raster_order),optional,intent(inout) :: order
        integer,parameter :: slots=256,strip_width=24
        integer :: strip,end_cell
        real(dp) :: lo(3),hi(3)
        logical :: defer,resolve
        integer :: ix,iy,sample
        integer :: offsets(4),column_offsets(4),start,base,vertices(4),active(2),keys(slots),k,slot
        real(dp) :: cache(3,slots),pos(3,4),lower(2),upper(2)
        integer :: first(2),last(2)
        real(dp) :: ymin,ymax,quad(3,4),rgb(3,4),xmin,xmax,bounds(4),limit
        integer(int32) :: overlay

        surface%shadows=.false.
        surface%detailed=.false.
        if(.not.self%ready())return
        if(width<2.or.size(points,1)/=3)return
        if(mod(size(points,2),width)/=0)return
        if(present(lighting))then
            if(lighting%scale<=0)return
            call prepare_surface(lighting,surface,points)
            keys(:min(slots,size(points,2)))=0
        else
            if(.not.present(colors))return
            if(any(shape(points)/=shape(colors)))return
        end if
        active=raster_rows(self,rows)
        if(active(1)>active(2))return
        if(present(order))then
            if(.not.allocated(order%owner))return
            if(size(order%owner,1)/=self%samples.or.size(order%owner,2)/=self%extent(1))return
            if(lbound(order%owner,3)>active(1).or.ubound(order%owner,3)<active(2))return
        end if
        resolve=.false.
        defer=.false.
        if(present(order))then
            resolve=order%resolve
            if(resolve)then
                if(.not.order%pending(order%index))return
                if(.not.(surface%shadows.or.surface%detailed))return
            else if(allocated(order%head))then
                ! Keep variable opacity and transmission on the immediate path.
                ! Hidden transmissive surfaces may report unsupported boundaries.
                defer=surface%shadows.or.surface%detailed
                if(order%index<1.or.order%index>size(order%head))defer=.false.
                if(surface%detailed)then
                    if(lighting%detail%channel(3)>0.or.lighting%detail%transmission>0)defer=.false.
                end if
                if(defer)order%head(order%index)=0
            end if
        end if
        if(present(ticks))then
            shading=0
            call system_clock(started)
        end if
        overlay=0
        if(allocated(self%radiance))overlay=selection_ink(lighting,255)
        offsets=quad_grid_offsets(width)
        ! Compute columns once per grid instead of dividing at each vertex cache miss.
        column_offsets=offsets-merge(width,0,offsets>=width)
        xmin=self%origin(1)
        xmax=xmin+self%extent(1)*real(self%pixel_step,dp)
        ymin=self%origin(2)+(active(1)-1)*real(self%pixel_step,dp)
        ymax=self%origin(2)+active(2)*real(self%pixel_step,dp)
        limit=huge(1.0_dp)
        if(self%camera%distance>0)limit=self%camera%distance-self%camera%near
        if(resolve)then
            ! Visit only cells that won samples. The original grid and vertex
            ! cache still supply normals, including neighbors outside the band.
            do while(order%head(order%index)>0)
                call visible_sample(order,ix,iy,sample)
                base=order%cells(sample,ix,iy)
                if(base<1.or.base>=size(points,2)-width)return
                start=base-mod(base-1,width)
                vertices=base+offsets
                quad=points(:,vertices)
                call local_quad(self,quad,pos)
                lower=0
                upper=0
                first=1
                last=1
                order%base=base
                call paint_cell()
            end do
        else
            do start=1,size(points,2)-width,width
                if(all(points(2,start:start+2*width-1)<ymin).or.all(points(2,start:start+2*width-1)>ymax))then
                    if(self%camera%distance<=0)cycle
                    if(maxval(points(3,start:start+2*width-1))<=limit)cycle
                end if
                ! Test whole strips before individual quads on wide refined grids.
                ! No reordering, and near-plane crossings retain per-cell clipping.
                do strip=start,start+width-2,strip_width
                    end_cell=min(strip+strip_width-1,start+width-2)
                    if(width>2*strip_width.and.end_cell-strip>=7)then
                        lo=points(:,strip)
                        hi=lo
                        do k=strip,end_cell+1
                            lo=min(lo,points(:,k),points(:,k+width))
                            hi=max(hi,points(:,k),points(:,k+width))
                        end do
                        if(lo(3)>limit)cycle
                        if(hi(3)<=limit)then
                            if(hi(2)<ymin.or.lo(2)>ymax.or.hi(1)<xmin.or.lo(1)>xmax)cycle
                            if(bounds_occluded(self,lo,hi,rows))cycle
                        end if
                    end if
                    do base=strip,end_cell
                        vertices=base+offsets
                        quad=points(:,vertices)
                        ! Reuse the screen bounds for band culling, sample coverage and rasterization.
                        if(self%camera%distance>0.and.maxval(quad(3,:))>limit)then
                            if(minval(quad(3,:))>limit)cycle
                            bounds=projected_bounds(self%camera,quad)
                            lower=bounds(:2)
                            upper=bounds(3:)
                            if(upper(2)<ymin.or.lower(2)>ymax)cycle
                        else
                            lower(2)=minval(quad(2,:))
                            upper(2)=maxval(quad(2,:))
                            if(upper(2)<ymin.or.lower(2)>ymax)cycle
                            lower(1)=minval(quad(1,:))
                            upper(1)=maxval(quad(1,:))
                        end if
                        if(upper(1)<xmin.or.lower(1)>xmax)cycle
                        ! With one sample, the span test below already checks the exact center.
                        if(self%samples>1)then
                            if(.not.bounds_may_cover_sample(self,lower,upper))cycle
                        end if
                        if(.not.visible_quad(self,quad,rows,pos,lower,upper,first,last))cycle
                        if(defer)order%base=base
                        call paint_cell()
                    end do
                end do
            end do
        end if
        if(present(order))order%base=0
        if(present(ticks))then
            call system_clock(finished)
            ticks=ticks+[finished-started-shading,shading]
        end if
    contains
        subroutine paint_cell()
            ! The coverage pass records only depth, cell and sample. Compute
            ! vertex normals once, when resolving the surviving samples.
            if(defer)then
                call fill_quad(self,pos,lower,upper,first,last,255,[0.0_dp,0.0_dp,0.0_dp],overlay,order=order)
                return
            end if
            if(present(lighting))then
                if(present(ticks))call system_clock(lit_start)
                do k=1,4
                    slot=1+mod(vertices(k)-1,slots)
                    if(keys(slot)/=vertices(k))then
                        cache(:,slot)=lit_vertex(points,vertices(k),base-start+column_offsets(k),width, &
                            lighting,surface,surface%shadows.or.surface%detailed)
                        keys(slot)=vertices(k)
                    end if
                    rgb(:,k)=cache(:,slot)
                end do
                if(present(ticks))then
                    call system_clock(lit_end)
                    shading=shading+(lit_end-lit_start)
                end if
            else
                rgb=colors(:,vertices)
            end if
            if(.not.resolve.and..not.all(ieee_is_finite(rgb)))return
            if(present(texture).and.present(images))then
                call textured_fill(self,pos,lower,upper,first,last,255,rgb,texture,images,quad,base,overlay,order, &
                    lighting,surface)
            else
                call fill_quad(self,pos,lower,upper,first,last,255,rgb(:,1),overlay,rgb,order,lighting=lighting,surface=surface,images=images)
            end if
        end subroutine paint_cell
    end subroutine render_grid

    pure real(dp) function depth_ceiling(lo,hi) result(ceiling)
        real(dp),intent(in) :: lo,hi

        real(dp) :: margin

        margin=sqrt(epsilon(hi))*max(1.0_dp,abs(lo),abs(hi))
        ceiling=huge(hi)
        if(hi<=huge(hi)-margin)ceiling=hi+margin
    end function depth_ceiling

    pure logical function bounds_occluded(self,lo,hi,rows) result(hidden)
        class(face_raster),intent(in) :: self
        real(dp),intent(in) :: lo(3),hi(3)
        integer,intent(in),optional :: rows(2)
        integer :: first(2),last(2),active(2)
        real(dp) :: lower(2),upper(2)

        hidden=.false.
        if(.not.allocated(self%depth))return
        if(.not.all(ieee_is_finite([lo,hi])))return
        if(any(lo>hi))return
        if(self%camera%distance>0)then
            if(.not.camera_visible(self%camera,hi(3)))return
        end if
        lower=(lo(:2)-self%origin)/self%pixel_step-self%offsets(:,self%samples)-self%sample_margin
        upper=(hi(:2)-self%origin)/self%pixel_step-self%offsets(:,1)+self%sample_margin
        if(.not.all(ieee_is_finite(lower)).or..not.all(ieee_is_finite(upper)))return
        lower=max(lower,0.0_dp)
        upper=min(upper,real(self%extent-1,dp))
        active=raster_rows(self,rows)
        lower(2)=max(lower(2),real(active(1)-1,dp))
        upper(2)=min(upper(2),real(active(2)-1,dp))
        hidden=.true.
        if(any(lower>upper))return
        first=1+ceiling(lower)
        last=1+floor(upper)
        if(any(first>last))return
        hidden=span_occluded(self,first,last,lo(3),hi(3))
    end function bounds_occluded

    pure logical function span_occluded(self,first,last,lo,hi) result(hidden)
        class(face_raster),intent(in) :: self
        integer,intent(in) :: first(2),last(2)
        real(dp),intent(in) :: lo,hi
        real(dp) :: nearest
        integer :: x,y

        hidden=.false.
        if(self%depth(1,first(1),first(2))<=hi)return
        if(self%depth(1,last(1),last(2))<=hi)return
        nearest=depth_ceiling(lo,hi)
        if(self%samples>1)then
            do y=first(2),last(2)
                do x=first(1),last(1)
                    if(.not.all(self%depth(:,x,y)>nearest))return
                end do
            end do
        else
            do y=first(2),last(2)
                if(.not.all(self%depth(1,first(1):last(1),y)>nearest))return
            end do
        end if
        hidden=.true.
    end function span_occluded

    subroutine shaded_quad(self,points,colors,opacity,rows,texture,base,images,lighting)
        type(grid_lighting),optional,intent(in) :: lighting
        type(texture_binding),optional,intent(in) :: texture
        type(raster_texture),optional,intent(in) :: images(:)
        integer,optional,intent(in) :: base
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: points(3,4),colors(3,4)
        integer,intent(in) :: opacity
        integer,optional,intent(in) :: rows(2)

        if(.not.all(ieee_is_finite(colors)))return
        call draw_quad(self,points,opacity,colors(:,1),rows,colors,texture,base,images,lighting)
    end subroutine shaded_quad

    subroutine flat_quad(self,points,rgb,opacity,rows)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: points(3,4),rgb(3)
        integer,intent(in) :: opacity
        integer,optional,intent(in) :: rows(2)

        call draw_quad(self,points,opacity,rgb,rows)
    end subroutine flat_quad

    pure integer(int32) function selection_ink(lighting,alpha) result(overlay)
        type(grid_lighting),optional,intent(in) :: lighting
        integer,intent(in) :: alpha

        overlay=0
        if(.not.present(lighting))return
        if(.not.ieee_is_finite(lighting%amount).or..not.all(ieee_is_finite(lighting%tint)))return
        if(lighting%amount>0)overlay=fragment_color(lighting%tint,nint(alpha*min(1.0_dp,lighting%amount)))
    end function

    pure subroutine store_sample(z,color,s,x,y,depth,fragment,alpha,order,stored)
        real(dp),intent(inout) :: z
        integer(int32),intent(inout) :: color
        integer,intent(in) :: s,x,y,alpha
        real(dp),intent(in) :: depth
        integer(int32),intent(in) :: fragment
        type(raster_order),optional,intent(inout) :: order
        logical,optional,intent(out) :: stored

        if(alpha==255)then
            if(present(order))then
                if(depth==z)then
                    if(order%index<order%owner(s,x,y))then
                        if(present(stored))stored=.false.
                        return
                    end if
                end if
                order%owner(s,x,y)=order%index
            end if
            z=depth
            color=fragment
        else
            color=blend_sample(fragment,color,alpha)
        end if
        if(present(stored))stored=.true.
    end subroutine

    subroutine store_radiance(self,s,x,y,depth,fragment,alpha,order,linear)
        class(face_raster),intent(inout) :: self
        integer,intent(in) :: s,x,y,alpha
        real(dp),intent(in) :: depth
        integer(int32),intent(in) :: fragment
        type(raster_order),optional,intent(inout) :: order
        real(dp),intent(in),optional :: linear(3)
        real(real32) :: weight
        logical :: stored

        call store_sample(self%depth(s,x,y),self%colors(s,x,y),s,x,y,depth,fragment,alpha,order,stored)
        if(.not.stored)return
        ! Coverage is split between linear light and display-space overlays.
        ! Both layers occlude the old sample by the full foreground opacity.
        associate(rgba=>self%radiance(:,s,x,y))
            if(alpha==255)then
                rgba=0
            else
                rgba=rgba*(real(255-alpha,real32)/255)
            end if
            if(present(linear))then
                weight=real(alpha-ibits(fragment,24,8),real32)/255
                rgba(:3)=rgba(:3)+weight*real(max(0.0_dp,min(real(huge(weight),dp),linear)),real32)
                rgba(4)=rgba(4)+weight
            end if
        end associate
    end subroutine

    subroutine convex_fill(self,pos,first,last,slope,alpha,fragment,map,planar,shading,order,pattern,texels)
        logical,intent(in) :: planar
        type(texture_quad),intent(in),optional :: pattern
        integer(int32),intent(in),optional,contiguous :: texels(:,:)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: pos(3,4),slope(2)
        integer,intent(in) :: first(2),last(2),alpha
        integer(int32),intent(in) :: fragment
        type(projected_quad),intent(in) :: map
        type(quad_shading),intent(in),optional :: shading
        type(raster_order),optional,intent(inout) :: order
        real(dp) :: uv(2),hit_depth,sample_depth,shade(3)
        integer(int32) :: ink
        logical :: hit
        real(dp) :: sx(2),sy,d,lo,hi,depth_limit
        integer :: row,lane,s,x,y,first_x,last_x,side,next,sides(4),n,k
        real(dp) :: ymin(4),ymax(4),dxdy(4),xmin(4),pad,zmax,span_pad

        zmax=maxval(pos(3,:))
        depth_limit=depth_ceiling(minval(pos(3,:)),zmax)
        pad=self%sample_margin+128*epsilon(1.0_dp)*maxval(abs(pos(:2,:)))
        do side=1,4
            next=mod(side,4)+1
            if(pos(2,side)<=pos(2,next))then
                ymin(side)=pos(2,side)
                ymax(side)=pos(2,next)
                xmin(side)=pos(1,side)
            else
                ymin(side)=pos(2,next)
                ymax(side)=pos(2,side)
                xmin(side)=pos(1,next)
            end if
            dxdy(side)=0
            if(ymax(side)>ymin(side))dxdy(side)=(pos(1,next)-pos(1,side))/(pos(2,next)-pos(2,side))
        end do
        do y=first(2),last(2)
            do row=1,self%samples,self%samples_per_row
                sy=y-1+self%offsets(2,row)
                n=0
                do side=1,4
                    if(sy<=ymin(side).or.sy>ymax(side))cycle
                    n=n+1
                    sides(n)=side
                end do
                if(.not.planar.and.any(abs(sy-pos(2,:))<=pad))then
                    ! A nearly horizontal edge or a vertex can belong to either
                    ! scanline. Test the whole row with the native quad solver.
                    lo=first(1)-1
                    hi=last(1)
                else
                    if(n/=2)cycle
                    do k=1,2
                        side=sides(k)
                        sx(k)=xmin(side)+(sy-ymin(side))*dxdy(side)
                    end do
                    lo=minval(sx)
                    hi=maxval(sx)
                    if(.not.planar)then
                        span_pad=pad*(1+maxval(abs(dxdy(sides(:2)))))
                        lo=lo-span_pad
                        hi=hi+span_pad
                    end if
                end if
                do lane=0,self%samples_per_row-1
                    s=row+lane
                    if(.not.planar)then
                        ! For warped faces the span only rejects outside samples.
                        ! Retain bilinear depth, edge ownership and interpolation.
                        first_x=1+ceiling(max(real(first(1)-1,dp),min(real(last(1),dp),lo-self%offsets(1,s))))
                        last_x=1+floor(max(real(first(1)-2,dp),min(real(last(1)-1,dp),hi-self%offsets(1,s))))
                        do x=first_x,last_x
                            if(self%depth(s,x,y)>zmax)cycle
                            call quad_point(map,[x-1+self%offsets(1,s),sy],uv,hit_depth,hit,.true.)
                            if(.not.hit.or.hit_depth<self%depth(s,x,y))cycle
                            ink=fragment
                            if(present(shading))ink=fragment_color(interpolate_shading(shading,uv),alpha)
                            call store_sample(self%depth(s,x,y),self%colors(s,x,y),s,x,y,hit_depth,ink,alpha,order)
                        end do
                        cycle
                    end if
                    ! For a single column the half-open span is just a sample
                    ! test. Subtract the same offsets as the general scanline.
                    if(first(1)==last(1))then
                        first_x=first(1)
                        if(lo-self%offsets(1,s)>=first_x-1.or.hi-self%offsets(1,s)<first_x-1)cycle
                        last_x=first_x
                    else
                        first_x=2+floor(max(real(first(1)-2,dp),min(real(last(1),dp),lo-self%offsets(1,s))))
                        last_x=1+floor(max(real(first(1)-2,dp),min(real(last(1)-1,dp),hi-self%offsets(1,s))))
                        if(first_x>last_x)cycle
                    end if
                    d=pos(3,1)+(first_x-1+self%offsets(1,s)-pos(1,1))*slope(1)+(sy-pos(2,1))*slope(2)
                    if(present(shading))then
                        do x=first_x,last_x
                            sample_depth=min(d,depth_limit)
                            d=d+slope(1)
                            if(sample_depth<self%depth(s,x,y))cycle
                            call quad_point(map,[x-1+self%offsets(1,s),sy],uv,hit_depth,hit,.false.)
                            if(.not.hit)cycle
                            shade=interpolate_shading(shading,uv)
                            if(present(pattern))shade=texture_color(pattern,texels,uv,shade,linear_light=allocated(self%radiance))
                            if(allocated(self%radiance))then
                                call store_radiance(self,s,x,y,sample_depth,fragment,alpha,order,shade)
                            else
                                ink=fragment_color(shade,alpha)
                                call store_sample(self%depth(s,x,y),self%colors(s,x,y),s,x,y,sample_depth,ink,alpha,order)
                            end if
                        end do
                        cycle
                    end if
                    ! Test the output mode once per span for solid mesh and CAD colors.
                    if(allocated(self%radiance))then
                        do x=first_x,last_x
                            sample_depth=min(d,depth_limit)
                            d=d+slope(1)
                            if(sample_depth<self%depth(s,x,y))cycle
                            call store_radiance(self,s,x,y,sample_depth,fragment,alpha,order)
                        end do
                    else
                        do x=first_x,last_x
                            sample_depth=min(d,depth_limit)
                            d=d+slope(1)
                            if(sample_depth<self%depth(s,x,y))cycle
                            call store_sample(self%depth(s,x,y),self%colors(s,x,y),s,x,y,sample_depth,fragment,alpha,order)
                        end do
                    end if
                end do
            end do
        end do
    end subroutine convex_fill

    logical function visible_quad(self,points,rows,pos,lower,upper,first,last) result(visible)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: points(3,4)
        integer,intent(in),optional :: rows(2)
        real(dp),intent(inout) :: lower(2),upper(2)
        real(dp),intent(out) :: pos(3,4)
        integer,intent(out) :: first(2),last(2)

        visible=.false.
        if(.not.all(ieee_is_finite(points)))return
        lower=lower-self%origin
        upper=upper-self%origin
        if(self%pixel_step/=1)then
            lower=lower/self%pixel_step
            upper=upper/self%pixel_step
        end if
        call face_sample_span(self,lower,upper,first,last,rows)
        if(any(first>last))return
        if(span_occluded(self,first,last,minval(points(3,:)),maxval(points(3,:))))return
        visible=.true.
        call local_quad(self,points,pos)
    end function visible_quad

    pure subroutine local_quad(self,points,pos)
        class(face_raster),intent(in) :: self
        real(dp),intent(in) :: points(3,4)
        real(dp),intent(out) :: pos(3,4)
        pos(1,:)=points(1,:)-self%origin(1)
        pos(2,:)=points(2,:)-self%origin(2)
        pos(3,:)=points(3,:)
        if(self%pixel_step/=1)pos(:2,:)=pos(:2,:)/self%pixel_step
    end subroutine

    subroutine draw_quad(self,points,opacity,rgb,rows,colors,texture,base,images,lighting)
        type(grid_lighting),optional,intent(in) :: lighting
        type(texture_binding),optional,intent(in) :: texture
        type(raster_texture),optional,intent(in) :: images(:)
        integer,optional,intent(in) :: base
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: points(3,4),rgb(3)
        integer,intent(in) :: opacity
        integer,optional,intent(in) :: rows(2)
        real(dp),optional,intent(in) :: colors(3,4)
        real(dp) :: pos(3,4),lower(2),upper(2),bounds(4)
        integer :: first(2),last(2)
        integer(int32) :: overlay

        type(surface_response) :: surface

        if(opacity<=0.or..not.self%ready())return
        if(.not.all(ieee_is_finite(rgb)))return
        overlay=0
        if(allocated(self%radiance))overlay=selection_ink(lighting,min(opacity,255))
        if(self%camera%distance>0)then
            bounds=projected_bounds(self%camera,points)
            lower=bounds(:2)
            upper=bounds(3:)
            if(any(lower>upper))return
        else
            lower=[minval(points(1,:)),minval(points(2,:))]
            upper=[maxval(points(1,:)),maxval(points(2,:))]
        end if
        if(.not.visible_quad(self,points,rows,pos,lower,upper,first,last))return
        surface%shadows=.false.
        surface%detailed=.false.
        if(present(lighting).and.present(colors))then
            if(associated(lighting%detail))call prepare_surface(lighting,surface,points)
        end if
        if(present(texture).and.present(images).and.present(base).and.present(colors))then
            call textured_fill(self,pos,lower,upper,first,last,min(opacity,255),colors,texture,images,points,base,overlay, &
                lighting=lighting,surface=surface)
        else
            call fill_quad(self,pos,lower,upper,first,last,min(opacity,255),rgb,overlay,colors,lighting=lighting,surface=surface,images=images)
        end if
    end subroutine draw_quad

    ! Keep texture setup and its array descriptor out of the ordinary CAD path.
    subroutine textured_fill(self,pos,lower,upper,first,last,alpha,colors,texture,images,points,base,overlay,order,lighting,surface)
        type(grid_lighting),optional,intent(in) :: lighting
        type(surface_response),optional,intent(in) :: surface
        integer(int32),intent(in) :: overlay
        type(raster_texture),intent(in) :: images(:)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: pos(3,4),lower(2),upper(2),colors(3,4),points(3,4)
        integer,intent(in) :: first(2),last(2),alpha,base
        type(texture_binding),intent(in) :: texture
        type(raster_order),optional,intent(inout) :: order
        type(texture_quad) :: pattern
        integer :: level,id

        call map_texture_quad(texture,images,points,base,self%pixel_step,pattern,level)
        select case(level)
        case(-1)
            call fill_quad(self,pos,lower,upper,first,last,alpha,colors(:,1),overlay,colors,order, &
                lighting=lighting,surface=surface,images=images)
        case(0)
            call fill_quad(self,pos,lower,upper,first,last,alpha,colors(:,1),overlay,colors,order,pattern, &
                images(texture%image)%pixels,lighting,surface,images=images)
        case default
            ! Pass allocatable components directly. An associate name can trigger
            ! a full texture copy per quad for contiguous dummy arguments.
            id=texture%image
            if(allocated(images(id)%mips(level)%data))then
                call fill_quad(self,pos,lower,upper,first,last,alpha,colors(:,1),overlay,colors,order,pattern, &
                    images(id)%mips(level)%pixels,lighting,surface,images(id)%mips(level)%data,images)
            else
                ! Fall back to the original numeric channels if the filter cache is full.
                call fill_quad(self,pos,lower,upper,first,last,alpha,colors(:,1),overlay,colors,order,pattern, &
                    images(id)%mips(level)%pixels,lighting,surface,images(id)%pixels,images)
            end if
        end select
    end subroutine textured_fill

    pure subroutine hull_span(hull,ymin,ymax,lo,hi)
        ! A clipped, possibly folded quad is contained in the convex hull of
        ! its projected candidates. Every extreme in this row is a vertex or
        ! the intersection of a segment between two candidates with a row edge.
        real(dp),intent(in) :: hull(:,:),ymin,ymax
        real(dp),intent(out) :: lo,hi
        integer :: i,j
        real(dp) :: x,y,dy,other,t

        lo=huge(lo)
        hi=-huge(hi)
        do i=1,size(hull,2)
            y=hull(2,i)
            if(y>=ymin.and.y<=ymax)then
                lo=min(lo,hull(1,i))
                hi=max(hi,hull(1,i))
                cycle
            end if
            other=merge(ymin,ymax,y<ymin)
            do j=1,size(hull,2)
                if(y<ymin.and.hull(2,j)<ymin)cycle
                if(y>ymax.and.hull(2,j)>ymax)cycle
                dy=hull(2,j)-y
                t=(other-y)/dy
                x=(1-t)*hull(1,i)+t*hull(1,j)
                lo=min(lo,x)
                hi=max(hi,x)
            end do
        end do
    end subroutine

    subroutine fill_quad(self,pos,lo_bounds,hi_bounds,first,last,alpha,rgb,overlay,colors,order,pattern,texels,lighting,surface,data,images)
        type(raster_texture),optional,intent(in) :: images(:)
        integer(int32),optional,contiguous,intent(in) :: data(:,:)
        type(grid_lighting),optional,intent(in) :: lighting
        type(surface_response),optional,intent(in) :: surface
        integer(int32),intent(in) :: overlay
        type(texture_quad),intent(in),optional :: pattern
        integer(int32),intent(in),optional,contiguous :: texels(:,:)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: pos(3,4),rgb(3),lo_bounds(2),hi_bounds(2)
        integer,intent(in) :: alpha,first(2),last(2)
        real(dp),optional,intent(in) :: colors(3,4)
        type(raster_order),optional,intent(inout) :: order
        type(projected_quad) :: map,linear_map
        real(dp) :: linear(3,4)
        type(quad_shading) :: shading
        real(dp) :: uv(2),depth,xy(2),zmax,slope(2),jac(4),vdet,shade(3)
        real(dp) :: axis(2),diagonal(2),offsets(4),strip_min,strip_max,strip_pad,offset
        logical :: use_strip,perspective,crossing,planar
        real(dp) :: lower(2),upper(2),padding(2)
        real(dp) :: t(4),span(4),sy,lo,hi
        integer :: edges(4),ix,jx,k,scan_rows,count,n
        type(viewport_camera) :: local
        real(dp) :: hull(2,6)
        integer :: x,y,s
        integer(int32) :: fragment
        logical :: hit,smooth,per_pixel,lit,detailed,recording,resolve,stored
        integer :: trigger,prev_x,prev_y
        real(dp) :: illumination(3),opacity,points(3,4)
        integer :: coverage
        integer(int32) :: ink
        type(detail_frame) :: frame

        detailed=.false.
        per_pixel=.false.
        if(present(surface))then
            detailed=surface%detailed
            per_pixel=surface%shadows.or.detailed
        end if
        recording=.false.
        resolve=.false.
        if(present(order))then
            resolve=order%resolve
            recording=order%base>0.and..not.resolve.and..not.present(colors)
        end if
        coverage=alpha
        ink=overlay
        if(detailed)then
            points=pos
            points(:2,:)=pos(:2,:)*self%pixel_step+spread(self%origin,2,4)
            call prepare_detail(frame,points,lighting%camera,lighting%scale)
        end if

        zmax=maxval(pos(3,:))
        lower=lo_bounds
        upper=hi_bounds
        map=quad_map(pos)
        smooth=.false.
        if(present(colors))then
            shading%base=rgb
            shading%u=colors(:,2)-rgb
            shading%v=colors(:,4)-rgb
            shading%uv=colors(:,3)-colors(:,4)-shading%u
            smooth=any(shading%u/=0).or.any(shading%v/=0).or.any(shading%uv/=0)
            if(per_pixel.or.present(pattern).or.allocated(self%radiance))then
                smooth=.true.
            else if(smooth.and.maxval(upper-lower)>=1.5_dp)then
                smooth=.not.uniform_display_color(colors)
            end if
        end if
        if(.not.smooth.and..not.recording)fragment=fragment_color(rgb,alpha)
        perspective=self%camera%distance>0
        crossing=.false.
        if(perspective)then
            crossing=.not.camera_visible(self%camera,zmax)
            call undo_divide(self%camera,pos,self%principal,linear)
            linear_map=quad_map(linear)
        else if(.not.recording.and..not.per_pixel.and.map%det/=0)then
            slope=[map%u(3)*map%v(2)-map%v(3)*map%u(2),map%u(1)*map%v(3)-map%v(1)*map%u(3)]/map%det
            planar=abs(map%uv(3)-dot_product(slope,map%uv(:2)))<=64*epsilon(1.0_dp)*maxval(abs(pos(3,:)))
            if(planar.or.(last(1)-first(1)>=3.and..not.present(pattern).and..not.allocated(self%radiance)))then
                vdet=cross2(map%uv(:2),map%v(:2))
                jac=[map%det,map%det-map%a,map%det+vdet,map%det-map%a+vdet]
                if(all(jac>=0).or.all(jac<=0))then
                    ! Leave nearly collapsed warped projections to the general path.
                    if(planar.or.minval(abs(jac))>sqrt(epsilon(1.0_dp))*maxval(abs(jac)))then
                        if(smooth)then
                            call convex_fill(self,pos,first,last,slope,alpha,overlay,map,planar,shading,order,pattern,texels)
                        else
                            call convex_fill(self,pos,first,last,slope,alpha,fragment,map,planar,order=order)
                        end if
                        return
                    end if
                end if
            end if
        end if
        if(resolve)then
            ! A later grid may cover the first subsample but leave others
            ! visible. Reconstruct illumination at the original location.
            prev_x=0
            prev_y=0
            do while(order%head(order%index)>0)
                call visible_sample(order,x,y,s)
                if(order%cells(s,x,y)/=order%base)exit
                order%head(order%index)=order%owner(s,x,y)
                if(x/=prev_x.or.y/=prev_y)then
                    trigger=order%trigger(s,x,y)
                    xy=real([x-1,y-1],dp)+self%offsets(:,trigger)
                    call sample_position()
                    call illuminate()
                    prev_x=x
                    prev_y=y
                end if
                shade=illumination
                ! Plain albedo varies across the pixel even when light is shared.
                if(present(pattern).and..not.detailed)then
                    xy=real([x-1,y-1],dp)+self%offsets(:,s)
                    call sample_position()
                    shade=texture_color(pattern,texels,uv,shade,linear_light=allocated(self%radiance))
                end if
                if(allocated(self%radiance))then
                    depth=self%depth(s,x,y)
                    call store_radiance(self,s,x,y,depth,ink,255,linear=shade)
                else
                    self%colors(s,x,y)=fragment_color(shade,255)
                end if
            end do
            return
        end if
        padding=self%sample_margin+128*epsilon(1.0_dp)*max(abs(lower),abs(upper))
        lower=lower-padding
        upper=upper+padding
        scan_rows=0
        n=0
        ! A near-plane crossing can span the whole screen while covering
        ! only a few samples. Bound the row, leaving hit and depth tests intact.
        if(last(1)-first(1)>12.and.crossing)then
            local=self%camera
            local%screen=self%principal
            call projected_hull(local,pos,hull,n)
        else if(last(1)-first(1)>12)then
            vdet=cross2(map%uv(:2),map%v(:2))
            jac=[map%det,map%det-map%a,map%det+vdet,map%det-map%a+vdet]
            if(all(jac>=0).or.all(jac<=0))scan_rows=self%sample_rows
        end if
        use_strip=.not.crossing.and.all(last-first>=2).and.maxval(max(abs(lower),abs(upper)))<sqrt(huge(1.0_dp))/8
        if(use_strip)then
            diagonal=pos(:2,3)-pos(:2,1)
            axis=pos(:2,4)-pos(:2,2)
            if(sum(abs(axis))>sum(abs(diagonal)))diagonal=axis
            axis=[-diagonal(2),diagonal(1)]
            offsets=axis(1)*(pos(1,:)-pos(1,1))+axis(2)*(pos(2,:)-pos(2,1))
            strip_pad=dot_product(abs(axis),padding)
            strip_min=minval(offsets)-strip_pad
            strip_max=maxval(offsets)+strip_pad
        end if
        do y=first(2),last(2)
            ix=first(1)
            jx=last(1)
            if(n>0)then
                call hull_span(hull(:,:n),y-1-padding(2),y+padding(2),lo,hi)
                if(lo>hi.or.lo-padding(1)>jx.or.hi+padding(1)<ix-1)cycle
                ix=max(ix,1+floor(max(0.0_dp,lo-padding(1))))
                jx=min(jx,1+ceiling(min(real(jx,dp),hi+padding(1))))
            else if(scan_rows>0)then
                lo=huge(lo)
                hi=-huge(hi)
                do k=1,scan_rows
                    sy=y-1+self%offsets(2,1+(k-1)*self%samples_per_row)
                    call polygon_crossings(pos,sy,edges,span,t,count)
                    if(count<2)cycle
                    lo=min(lo,span(1))
                    hi=max(hi,span(count))
                end do
                if(lo<=hi)then
                    ix=max(ix,1+floor(max(0.0_dp,min(real(jx,dp),lo-1))))
                    jx=min(jx,1+ceiling(max(0.0_dp,min(real(jx,dp),hi))))
                end if
            end if
            do x=ix,jx
                lit=.false.
                trigger=0
                do s=1,self%samples
                    if(self%depth(s,x,y)>zmax)cycle
                    xy=real([x-1,y-1],dp)+self%offsets(:,s)
                    if(any(xy<lower).or.any(xy>upper))cycle
                    if(use_strip)then
                        offset=dot_product(axis,xy-pos(:2,1))
                        if(offset<strip_min.or.offset>strip_max)cycle
                    end if
                    call sample_position()
                    if(.not.hit.or.depth<self%depth(s,x,y))cycle
                    if(recording)then
                        if(trigger==0)trigger=s
                        call store_sample(self%depth(s,x,y),self%colors(s,x,y),s,x,y,depth,0_int32,255,order,stored)
                        if(.not.stored)cycle
                        order%cells(s,x,y)=order%base
                        order%trigger(s,x,y)=int(trigger,int8)
                        cycle
                    end if
                    if(smooth)then
                        if(per_pixel)then
                            ! Evaluate the finish and visibility together once per pixel and quad.
                            ! Coverage, depth and geometric picking keep the original samples.
                            if(.not.lit)then
                                call illuminate()
                                if(detailed)then
                                    coverage=nint(alpha*opacity)
                                    if(overlay/=0)ink=selection_ink(lighting,coverage)
                                end if
                                lit=.true.
                            end if
                            if(coverage==0)cycle
                            shade=illumination
                        else
                            shade=interpolate_shading(shading,uv)
                        end if
                        if(present(pattern).and..not.detailed)then
                            shade=texture_color(pattern,texels,uv,shade,linear_light=allocated(self%radiance))
                        end if
                        if(allocated(self%radiance))then
                            call store_radiance(self,s,x,y,depth,ink,coverage,order,shade)
                            cycle
                        end if
                        fragment=fragment_color(shade,coverage)
                    else if(allocated(self%radiance))then
                        call store_radiance(self,s,x,y,depth,fragment,alpha,order)
                        cycle
                    end if
                    call store_sample(self%depth(s,x,y),self%colors(s,x,y),s,x,y,depth,fragment,coverage,order)
                end do
            end do
        end do
    contains
        subroutine sample_position()
            if(perspective)then
                call perspective_sample(linear_map,self%camera,xy-self%principal,uv,depth,hit)
            else
                call quad_point(map,xy,uv,depth,hit,.true.)
            end if
        end subroutine sample_position

        subroutine illuminate()
            call shade_fragment(shading,uv,[self%origin+xy*self%pixel_step,depth],surface,lighting, &
                frame,pattern,texels,data,illumination,opacity,images,self%unsupported_boundary,self%blocker)
        end subroutine illuminate
    end subroutine fill_quad

    subroutine section_polygon(self,points,rgb)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: points(:,:),rgb(3)
        real(dp) :: pos(3,2*size(points,2)),sx,key(2*size(points,2)),f(2*size(points,2)),z(2),d,t
        integer :: x,y,s,first(2),last(2),edges(2*size(points,2)),next(2),pair,count,nodes(2),n,k
        logical :: perspective
        integer(int32) :: fragment

        if(size(points,1)/=3.or.size(points,2)<3.or..not.self%ready())return
        if(.not.all(ieee_is_finite(points)).or..not.all(ieee_is_finite(rgb)))return
        if(size(points,2)==4)then
            call self%flat_quad(points,rgb,255)
            return
        end if
        perspective=self%camera%distance>0
        if(perspective)then
            call clip_projected_polygon(self%camera,points,pos,n)
            if(n<3)return
        else
            n=size(points,2)
            pos(:,:n)=points
        end if
        pos(1,:n)=pos(1,:n)-self%origin(1)
        pos(2,:n)=pos(2,:n)-self%origin(2)
        if(self%pixel_step/=1)pos(:2,:n)=pos(:2,:n)/self%pixel_step
        call face_sample_span(self,minval(pos(:2,:n),dim=2),maxval(pos(:2,:n),dim=2),first,last)
        fragment=fragment_color(rgb,255)
        do y=first(2),last(2)
            do s=1,self%samples
                call polygon_crossings(pos(:,:n),y-1+self%offsets(2,s),edges,key,f,count)
                do pair=1,count-1,2
                    if(key(pair)>=key(pair+1))cycle
                    nodes=edges(pair:pair+1)
                    next=mod(nodes,n)+1
                    if(perspective)then
                        do k=1,2
                            f(pair+k-1)=projected_fraction(self%camera,pos(3,nodes(k)),pos(3,next(k)),f(pair+k-1))
                        end do
                    end if
                    z=pos(3,nodes)+f(pair:pair+1)*(pos(3,next)-pos(3,nodes))
                    do x=first(1),last(1)
                        sx=x-1+self%offsets(1,s)
                        if(sx<=key(pair).or.sx>key(pair+1))cycle
                        if(perspective)then
                            t=projected_fraction(self%camera,z(1),z(2),(sx-key(pair))/(key(pair+1)-key(pair)))
                            d=z(1)+t*(z(2)-z(1))
                        else
                            d=z(1)+(sx-key(pair))*(z(2)-z(1))/(key(pair+1)-key(pair))
                        end if
                        if(d<self%depth(s,x,y))cycle
                        self%depth(s,x,y)=d
                        self%colors(s,x,y)=fragment
                        if(allocated(self%radiance))self%radiance(:,s,x,y)=0
                    end do
                end do
            end do
        end do
    end subroutine section_polygon

    subroutine face_sample_span(self,lower,upper,first,last,rows)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: lower(2),upper(2)
        integer,intent(out) :: first(2),last(2)
        integer,optional,intent(in) :: rows(2)
        real(dp) :: lo(2),hi(2)
        integer :: active(2)

        lo=lower-self%offsets(:,self%samples)-self%sample_margin
        hi=upper-self%offsets(:,1)+self%sample_margin
        first=1
        last=0
        if(any(hi<0).or.any(lo>real(self%extent-1,dp)))return
        first=ceiling(max(lo,0.0_dp))+1
        last=floor(min(hi,real(self%extent-1,dp)))+1
        active=raster_rows(self,rows)
        first(2)=max(first(2),active(1))
        last(2)=min(last(2),active(2))
        if(.not.present(rows).and.all(first<=last))then
            self%first=min(self%first,first)
            self%last=max(self%last,last)
        end if
    end subroutine face_sample_span

    subroutine line(self,first,last,rgb,opacity,width,bias,rows)
        integer,optional,intent(in) :: rows(2)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: first(3),last(3),rgb(3),width
        integer,intent(in) :: opacity
        real(dp),intent(in),optional :: bias
        real(dp) :: depth_offset
        integer :: alpha

        alpha=min(opacity,255)
        if(.not.self%ready().or.alpha<=0.or.width<=0.0_dp)return
        if(.not.ieee_is_finite(width).or..not.all(ieee_is_finite(rgb)))return
        depth_offset=0.0_dp
        if(present(bias))depth_offset=bias
        if(.not.ieee_is_finite(depth_offset))return
        call raster_line(self,first,last,alpha,fragment_color(rgb,alpha),stroke_radius(self,width),depth_offset, &
            alpha==255.and..not.present(bias),rows)
    end subroutine line

    subroutine polyline(self,points,rgb,opacity,width,bias,rows)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: points(:,:),rgb(3),width,bias
        integer,intent(in) :: opacity
        integer,optional,intent(in) :: rows(2)
        integer(int32) :: fragment
        integer :: alpha,node,active(2)
        real(dp) :: radius,ymin,ymax,xmin,xmax

        alpha=min(opacity,255)
        if(.not.self%ready().or.alpha<=0.or.width<=0.0_dp.or.size(points,2)==0)return
        if(.not.ieee_is_finite(width).or..not.ieee_is_finite(bias).or..not.all(ieee_is_finite(rgb)))return
        fragment=fragment_color(rgb,alpha)
        radius=stroke_radius(self,width)
        if(size(points,2)==1)call raster_line(self,points(:,1),points(:,1),alpha,fragment,radius,bias,.false.,rows)
        active=raster_rows(self,rows)
        ymin=self%origin(2)+(active(1)-1-radius-1.0_dp)*self%pixel_step
        ymax=self%origin(2)+(active(2)+radius+1.0_dp)*self%pixel_step
        xmin=self%origin(1)-(radius+1)*self%pixel_step
        xmax=self%origin(1)+(self%extent(1)+radius+1)*self%pixel_step
        do node=1,size(points,2)-1
            if(max(points(2,node),points(2,node+1))<ymin.or.min(points(2,node),points(2,node+1))>ymax.or. &
                max(points(1,node),points(1,node+1))<xmin.or.min(points(1,node),points(1,node+1))>xmax)then
                if(self%camera%distance<=0)cycle
                if(camera_visible(self%camera,max(points(3,node),points(3,node+1))))cycle
            end if
            call raster_line(self,points(:,node),points(:,node+1),alpha,fragment,radius,bias,.false.,rows)
        end do
    end subroutine polyline

    subroutine grid_edges(self,points,edges,strides,rgb,opacities,width,bias,rows,targets)
        integer,optional,contiguous,intent(in) :: targets(:,:)
        integer,optional,intent(in) :: rows(2)
        class(face_raster),intent(inout) :: self
        real(dp),contiguous,intent(in) :: points(:,:)
        real(dp),intent(in) :: rgb(3),width,bias
        integer(int8),contiguous,intent(in) :: edges(:,:)
        integer,intent(in) :: strides(:),opacities(:)
        integer(int32) :: fragments(size(opacities))
        real(dp) :: radius,ymin,ymax
        integer :: i,node,axis,weight,last,active(2)

        if(.not.self%ready().or.width<=0.0_dp)return
        if(.not.ieee_is_finite(width).or..not.ieee_is_finite(bias).or..not.all(ieee_is_finite(rgb)))return
        radius=stroke_radius(self,width)
        do i=1,size(opacities)
            fragments(i)=fragment_color(rgb,opacities(i))
        end do
        ! Packed exterior nodes preserve order but have variable strides.
        if(present(targets))then
            if(any(shape(targets)/=shape(edges)))return
        end if
        active=raster_rows(self,rows)
        ymin=self%origin(2)+(active(1)-2-radius)*self%pixel_step
        ymax=self%origin(2)+(active(2)+1+radius)*self%pixel_step
        do node=1,size(points,2)
            do axis=1,size(strides)
                weight=int(edges(axis,node))
                if(weight==0)cycle
                if(present(targets))then
                    last=targets(axis,node)
                    if(last<1.or.last>size(points,2))cycle
                else
                    last=node+strides(axis)
                end if
                if(self%camera%distance<=0)then
                    if(max(points(2,node),points(2,last))<ymin.or.min(points(2,node),points(2,last))>ymax)cycle
                end if
                call raster_line(self,points(:,node),points(:,last), &
                    opacities(weight),fragments(weight),radius,bias,.false.,rows)
            end do
        end do
    end subroutine grid_edges

    pure real(dp) function stroke_radius(self,width) result(radius)
        class(face_raster),intent(in) :: self
        real(dp),intent(in) :: width

        radius=0.5_dp*width
        if(self%pixel_step>1)radius=max(0.5_dp,radius/self%pixel_step)
    end function stroke_radius

    subroutine raster_line(self,first,last,alpha,fragment,radius,depth_offset,store_depth,rows)
        integer,optional,intent(in) :: rows(2)
        class(face_raster),intent(inout) :: self
        real(dp),intent(in) :: first(3),last(3),radius,depth_offset
        integer,intent(in) :: alpha
        integer(int32),intent(in) :: fragment
        logical,intent(in) :: store_depth
        real(dp) :: start(2),finish(2),delta(2),v(2),length_squared,pixel_fraction,depth
        real(dp) :: max_depth
        real(dp) :: t_start,t_end,low_t,high_t,lower_x,upper_x,first_sample,last_sample,margin(2),radius_squared
        integer :: x,y,sample,lo,hi,row_lo,row_hi,active(2)
        logical :: short_segment,visible,perspective
        real(dp) :: a(3),b(3)

        if(.not.all(ieee_is_finite(first)).or..not.all(ieee_is_finite(last)))return
        a=first
        b=last
        perspective=self%camera%distance>0
        if(perspective)then
            call clip_projected_segment(self%camera,a,b,visible)
            if(.not.visible)return
        end if
        start=a(:2)-real(self%origin,dp)
        finish=b(:2)-real(self%origin,dp)
        if(self%pixel_step>1)then
            start=start/self%pixel_step
            finish=finish/self%pixel_step
        end if
        delta=finish-start
        length_squared=sum(delta**2)
        if(.not.ieee_is_finite(length_squared))return
        radius_squared=radius**2
        first_sample=self%offsets(1,1)
        last_sample=self%offsets(1,self%samples)
        ! Cull against the actual sample centers even when one raster pixel
        ! covers several screen pixels. Keep the final distance test unchanged.
        margin=(abs(start)+abs(finish)+radius+1.0_dp)*(16.0_dp*epsilon(1.0_dp))
        call line_sample_span(min(start(2),finish(2))-radius,max(start(2),finish(2))+radius, &
            first_sample,last_sample,self%extent(2),margin(2),lo,hi)

        active=raster_rows(self,rows)
        lo=max(lo,active(1))
        hi=min(hi,active(2))
        if(lo>hi)return
        max_depth=max(a(3),b(3))+depth_offset
        max_depth=max_depth+8*epsilon(1.0_dp)*max(1.0_dp,abs(a(3)),abs(b(3)),abs(depth_offset))
        short_segment=maxval(abs(delta))<=2.0_dp
        if(short_segment)then
            call line_sample_span(min(start(1),finish(1))-radius,max(start(1),finish(1))+radius, &
                first_sample,last_sample,self%extent(1),margin(1),row_lo,row_hi)
        end if
        do y=lo,hi
            if(.not.short_segment)then
                low_t=0.0_dp
                high_t=1.0_dp
                if(abs(delta(2))>tiny(1.0_dp))then
                    t_start=(real(y-1,dp)+first_sample-radius-margin(2)-start(2))/delta(2)
                    t_end=(real(y-1,dp)+last_sample+radius+margin(2)-start(2))/delta(2)
                    low_t=max(0.0_dp,min(t_start,t_end))
                    high_t=min(1.0_dp,max(t_start,t_end))
                    if(low_t>high_t)cycle
                end if
                lower_x=start(1)+min(low_t*delta(1),high_t*delta(1))-radius
                upper_x=start(1)+max(low_t*delta(1),high_t*delta(1))+radius
                call line_sample_span(lower_x,upper_x,first_sample,last_sample,self%extent(1),margin(1),row_lo,row_hi)
            end if
            if(row_lo>row_hi)cycle
            if(.not.present(rows))then
                self%first=min(self%first,[row_lo,y])
                self%last=max(self%last,[row_hi,y])
            end if
            do x=row_lo,row_hi
                do sample=1,self%samples
                    if(self%depth(sample,x,y)>max_depth)cycle
                    v=[real(x-1,dp),real(y-1,dp)]+self%offsets(:,sample)-start
                    pixel_fraction=0.0_dp
                    if(length_squared>tiny(1.0_dp))pixel_fraction=max(0.0_dp,min(1.0_dp,dot_product(v,delta)/length_squared))
                    if(sum((v-pixel_fraction*delta)**2)>radius_squared)cycle
                    if(perspective)pixel_fraction=projected_fraction(self%camera,a(3),b(3),pixel_fraction)
                    depth=(1.0_dp-pixel_fraction)*a(3)+pixel_fraction*b(3)+depth_offset
                    if(depth<self%depth(sample,x,y))cycle
                    if(alpha==255)then
                        self%colors(sample,x,y)=fragment
                    else
                        self%colors(sample,x,y)=blend_sample(fragment,self%colors(sample,x,y),alpha)
                    end if
                    if(allocated(self%radiance))self%radiance(:,sample,x,y)= &
                        self%radiance(:,sample,x,y)*(real(255-alpha,real32)/255)
                    if(store_depth)self%depth(sample,x,y)=depth
                end do
            end do
        end do
    end subroutine raster_line

    pure subroutine line_sample_span(lower,upper,first_sample,last_sample,extent,margin,first,last)
        real(dp),intent(in) :: lower,upper,first_sample,last_sample,margin
        integer,intent(in) :: extent
        integer,intent(out) :: first,last
        real(dp) :: lo,hi

        first=1
        last=0
        lo=lower-last_sample-margin
        hi=upper-first_sample+margin
        if(hi<0.0_dp.or.lo>real(extent-1,dp))return
        first=ceiling(max(lo,0.0_dp))+1
        last=floor(min(hi,real(extent-1,dp)))+1
    end subroutine line_sample_span

    pure integer(int32) function packed_rgba(rgb,alpha) result(color)
        integer,intent(in) :: rgb(3),alpha

        color=ior(shiftl(int(alpha,int32),24),ior(shiftl(int(rgb(1),int32),16), &
            ior(shiftl(int(rgb(2),int32),8),int(rgb(3),int32))))
    end function packed_rgba

    pure function interpolate_shading(shading,uv) result(rgb)
        type(quad_shading),intent(in) :: shading
        real(dp),intent(in) :: uv(2)
        real(dp) :: rgb(3)

        rgb=shading%base+uv(1)*shading%u+uv(2)*(shading%v+uv(1)*shading%uv)
    end function interpolate_shading

    pure logical function uniform_display_color(colors) result(uniform)
        real(dp),intent(in) :: colors(3,4)
        real(dp) :: lo,hi,channel,margin
        integer :: i

        uniform=.false.
        do i=1,3
            lo=minval(colors(i,:))
            hi=maxval(colors(i,:))
            if(lo<0.0_dp.or.hi>255.0_dp)return
            channel=anint(lo)
            margin=32*epsilon(1.0_dp)*max(1.0_dp,hi)
            if(lo<=channel-0.5_dp+margin.or.hi>=channel+0.5_dp-margin)return
        end do
        uniform=.true.
    end function uniform_display_color

    pure integer(int32) function fragment_color(rgb,alpha) result(color)
        real(dp),intent(in) :: rgb(3)
        integer,intent(in) :: alpha
        integer :: channels(3)
        real(dp) :: scaled(3)

        scaled=max(0.0_dp,min(255.0_dp,rgb))
        channels=shiftr(int(2*scaled)+1,1)
        if(alpha<255)channels=(channels*alpha+127)/255
        color=packed_rgba(channels,alpha)
    end function fragment_color

    pure integer(int32) function blend_sample(front,back,alpha) result(color)
        integer(int32),value :: front,back
        integer,value :: alpha
        integer :: channels(3),a

        channels=[ibits(front,16,8),ibits(front,8,8),ibits(front,0,8)]+ &
            ([ibits(back,16,8),ibits(back,8,8),ibits(back,0,8)]*(255-alpha)+127)/255
        a=ibits(front,24,8)+(ibits(back,24,8)*(255-alpha)+127)/255
        color=packed_rgba(channels,a)
    end function blend_sample

    pure subroutine image_bounds(self,origin,extent,step)
        class(face_raster),intent(in) :: self
        integer,intent(out) :: origin(2),extent(2),step

        step=self%pixel_step
        extent=max(0,self%last-self%first+1)
        origin=self%origin+(self%first-1)*step
    end subroutine image_bounds

    pure integer(int32) function output_pixel(pixel,output) result(packed)
        type(radiance_pixel),intent(in) :: pixel
        type(display_transform),intent(in) :: output
        integer(int32) :: ink
        real(dp) :: weight,rgb(3)
        integer :: alpha,channels(3)

        ink=pixel%overlay
        packed=ink
        weight=pixel%rgba(4)
        if(weight<=0)return
        rgb=real(pixel%rgba(:3),dp)*(output%gain/weight)
        rgb=encode_display(rgb,output%compression,output%transfer)
        alpha=min(255,nint(weight*255)+ibits(ink,24,8))
        channels=nint(weight*rgb)+[ibits(ink,16,8),ibits(ink,8,8),ibits(ink,0,8)]
        packed=packed_rgba(min(alpha,channels),alpha)
    end function

    pure subroutine display_rgb_row(linear,light,pixels)
        !! Opaque scene-linear output uses the same display transform as HDR.
        real(real32),intent(in) :: linear(:,:)
        type(raster_light),intent(in) :: light
        integer(int32),intent(out) :: pixels(:)
        type(display_transform) :: output
        integer :: i
        output=display_parameters(light)
        do i=1,size(pixels)
            pixels(i)=packed_rgba(nint(encode_display(apply_gain(real(linear(:,i),dp),output), &
                output%compression,output%transfer)),255)
        end do
    end subroutine

    pure subroutine display_row(linear,light,pixels)
        !! Re-display a resolved row without sampling, lighting or depth tests.
        type(radiance_pixel),intent(in) :: linear(:)
        type(raster_light),intent(in) :: light
        integer(int32),intent(out) :: pixels(:)
        type(display_transform) :: output
        integer :: i

        if(size(pixels)/=size(linear))then
            pixels=0
            return
        end if
        output=display_parameters(light)
        do i=1,size(linear)
            pixels(i)=output_pixel(linear(i),output)
        end do
    end subroutine

    pure subroutine resolve_linear(self,y,pixels,linear)
        class(face_raster),intent(in) :: self
        integer,intent(in) :: y
        integer(int32),intent(out) :: pixels(:)
        type(radiance_pixel),optional,intent(out) :: linear(:)
        type(radiance_pixel) :: pixel
        integer :: x,i,s,n,alpha,rgb(3)
        real(dp) :: total(4)

        n=self%samples
        do i=1,size(pixels)
            x=self%first(1)+i-1
            total=0
            do s=1,n
                total=total+self%radiance(:,s,x,y)
            end do
            pixel%rgba=real(total/n,real32)
            associate(ink=>self%colors(:,x,y))
                pixel%overlay=ink(1)
                if(any(ink/=ink(1)))then
                    alpha=sum(ibits(ink,24,8))
                    rgb=[sum(ibits(ink,16,8)),sum(ibits(ink,8,8)),sum(ibits(ink,0,8))]
                    pixel%overlay=packed_rgba((rgb+n/2)/n,(alpha+n/2)/n)
                end if
            end associate
            if(present(linear))linear(i)=pixel
            pixels(i)=output_pixel(pixel,self%display)
        end do
    end subroutine

    pure subroutine resolve_row(self,row,pixels,linear)
        type(radiance_pixel),optional,intent(out) :: linear(:)
        class(face_raster),intent(in) :: self
        integer,intent(in) :: row
        integer(int32),intent(out) :: pixels(:)
        integer(int32) :: pixel,a,b
        integer :: y,x,i,alpha,rgb(3),width

        width=self%last(1)-self%first(1)+1
        y=self%first(2)+row-1
        if(.not.allocated(self%colors).or.width/=size(pixels).or.row<1.or.y>self%last(2))then
            pixels=0
            return
        end if
        if(allocated(self%radiance))then
            if(present(linear))then
                if(size(linear)/=width)then
                    pixels=0
                    return
                end if
            end if
            call resolve_linear(self,y,pixels,linear)
            return
        end if
        if(self%samples==1)then
            pixels=self%colors(1,self%first(1):self%last(1),y)
            return
        end if
        do i=1,width
            x=self%first(1)+i-1
            associate(samples=>self%colors(:,x,y))
                pixel=samples(1)
                if(self%samples==2)then
                    a=pixel
                    b=samples(2)
                    ! Opaque pairs need no unpremultiplication. Round each
                    ! channel up on a half, without carries between bytes.
                    if(ibits(iand(a,b),24,8)==255)then
                        pixels(i)=ior(a,b)-shiftr(iand(ieor(a,b),int(z'00FEFEFE',int32)),1)
                        cycle
                    end if
                end if
                if(all(samples==pixel))then
                    pixels(i)=pixel
                else
                    alpha=sum(ibits(samples,24,8))
                    rgb=[sum(ibits(samples,16,8)),sum(ibits(samples,8,8)),sum(ibits(samples,0,8))]
                    rgb=(255*rgb+alpha/2)/alpha
                    alpha=(alpha+self%samples/2)/self%samples
                    pixels(i)=packed_rgba((rgb*alpha+127)/255,alpha)
                end if
            end associate
        end do
    end subroutine resolve_row

    real(dp) function depth_at(self,x,y) result(depth)
        class(face_raster),intent(in) :: self
        real(dp),intent(in) :: x,y
        real(dp) :: local(2)
        integer :: pixel(2)

        depth=empty_depth
        if(.not.self%ready())return
        local=([x,y]-real(self%origin,dp))/self%pixel_step
        if(.not.all(ieee_is_finite(local)))return
        if(any(local<0.0_dp).or.any(local>=real(self%extent,dp)))return
        pixel=floor(local)+1
        if(pixel(2)<lbound(self%depth,3).or.pixel(2)>ubound(self%depth,3))return
        depth=maxval(self%depth(:,pixel(1),pixel(2)))
    end function depth_at

end module forcad_raster
