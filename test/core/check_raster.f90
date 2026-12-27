module forcad_test_raster
    use, intrinsic :: iso_fortran_env, only: real64,int32
    use forunittest, only: unit_tests
    implicit none
    private
    public :: run_raster_tests
contains

    subroutine check_grid_strips(ut,ti)
        use forcad_raster,only: face_raster,render_grid
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(face_raster) :: grid,reference
        integer,parameter :: width=58
        real(real64) :: points(3,2*width),colors(3,2*width),front(3,4)
        integer :: i,y,vertices(4)
        integer(int32) :: pixels(48),expected(48)
        logical :: ok

        do i=1,width
            points(:,i)=[real(i-6,real64),0.0_real64,1.0_real64]
            points(:,i+width)=points(:,i)+[0,8,0]
            colors(:,i)=[60+i,70,80]
            colors(:,i+width)=[160,120+i,100]
        end do
        front(1,:)=[0,24,24,0]
        front(2,:)=[0,0,8,8]
        front(3,:)=2
        call grid%initialize(48,8,sample_count=4)
        call reference%initialize(48,8,sample_count=4)
        call grid%shaded_quad(front,colors(:,:4),255)
        call reference%shaded_quad(front,colors(:,:4),255)
        call render_grid(grid,points,width,colors=colors)
        do i=1,width-1
            vertices=i+[0,1,width+1,width]
            call reference%shaded_quad(points(:,vertices),colors(:,vertices),255)
        end do
        ok=.true.
        do y=1,8
            call grid%resolve_row(y,pixels)
            call reference%resolve_row(y,expected)
            ok=ok.and.all(pixels==expected)
        end do
        call ut%test(ti)%check(name='Occluded grid strips preserve every visible sample and the partial last strip', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine run_raster_tests(ut,ti,output_dir)
        use forcad_raster, only: face_raster,raster_sample_counts,projected_face_hit,bounds_occluded,raster_order,prepare_raster_order
        character(*),intent(in) :: output_dir
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(face_raster) :: buffer,band
        type(raster_order),allocatable :: order
        real(real64) :: face(3,4),color(3),weights(4),sample(3),depth,section(3,8),section_weights(8)
        integer(int32) :: pixels(12),band_pixels(12)
        integer :: first,last,extent(2),origin(2),step
        integer :: x,y,lane,covered,winding,level,lanes,side
        real(real64) :: xy(2),nearest_depth,shades(3,4)
        real(real64) :: lower(3),upper(3)
        logical :: hit,ok

        face(1,:)=[0,5,7,0]
        face(2,:)=[0,0,6,6]
        face(3,:)=[0,0,8,0]
        color=[180,90,45]
        sample=sum(face,dim=2)/4
        call projected_face_hit(face,sample(:2),weights,depth,hit)
        ok=hit.and.maxval(abs(weights-0.25_real64))<1.0e-12_real64.and.abs(depth-sample(3))<1.0e-12_real64
        face(1,:)=face(1,:)+0.5_real64
        face(2,:)=face(2,:)+0.5_real64
        call buffer%initialize(9,8,multisample=.false.)
        call buffer%shaded_quad(face,spread(color,2,4),255)
        call ut%test(ti)%check(name='Warped four-node face draws and picks its bilinear midpoint',group='forcad_raster', &
            res=ok.and.abs(buffer%depth_at(3.5_real64,3.5_real64)-2)<1.0e-12_real64,expected=.true.)
        ti=ti+1

        ! A warped, cropped grid with a horizontal edge directly through
        ! sample centers. The top and bottom must have one owner at a join.
        face(1,:)=[-1,12,11,0]
        face(2,:)=[0.25_real64,0.25_real64,4.25_real64,4.25_real64]
        face(3,:)=[0,2,5,-1]
        ok=.true.
        do winding=1,2
            call buffer%initialize(12,5,sample_count=2)
            call buffer%cover_full_frame()
            call buffer%shaded_quad(face,spread(color,2,4),255)
            do y=1,5
                call buffer%resolve_row(y,pixels)
                ok=ok.and.ibits(pixels(4),24,8)==merge(128,255,y==1.or.y==5)
            end do
            face=face(:,[1,4,3,2])
        end do
        call ut%test(ti)%check(name='Warped grid scanlines preserve sample ownership at horizontal edges', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0.0_real64,0.5_real64,0.5_real64,0.0_real64]
        face(2,:)=[0,0,1,1]
        face(3,:)=1
        call buffer%initialize(12,1,sample_count=2)
        call buffer%cover_full_frame()
        call buffer%flat_quad(face,[0,253,254]*1.0_real64,255)
        face(1,:)=face(1,:)+0.5_real64
        call buffer%flat_quad(face,[255,254,1]*1.0_real64,255)
        call buffer%resolve_row(1,pixels)
        call ut%test(ti)%check(name='Two opaque samples round odd channel sums up independently', &
            group='forcad_raster',res=pixels(1)==int(z'FF80FE80',int32),expected=.true.)
        ti=ti+1

        face(1,:)=[0,4,0,0]
        face(2,:)=[0,0,0,4]
        face(3,:)=[0,1,1,0]
        call projected_face_hit(face,[0.75_real64,0.75_real64],weights,depth,hit)
        call ut%test(ti)%check(name='Folded quad picks the nearer of its two intersections',group='forcad_raster', &
            res=hit.and.abs(depth-0.75_real64)<1.0e-12_real64,expected=.true.)
        ti=ti+1

        section(1,:)=[0,6,6,4,4,2,2,0]
        section(2,:)=[0,0,5,5,2,2,5,5]
        section(3,:)=3
        call buffer%initialize(8,7,multisample=.false.)
        call buffer%section_polygon(section,color)
        call projected_face_hit(section,[3.5_real64,3.5_real64],section_weights,depth,hit)
        ok=.not.hit.and.buffer%depth_at(3.5_real64,3.5_real64)<0
        call projected_face_hit(section,[5.5_real64,3.5_real64],section_weights,depth,hit)
        call ut%test(ti)%check(name='Section drawing and picking preserve separate spans of a concave cut',group='forcad_raster', &
            res=ok.and.hit.and.abs(depth-3)<1.0e-12_real64.and.buffer%depth_at(5.5_real64,3.5_real64)==3,expected=.true.)
        ti=ti+1

        face(1,:)=[0.13_real64,10.81_real64,11.63_real64,0.41_real64]
        face(2,:)=[0.31_real64,8.29_real64,10.77_real64,2.41_real64]
        face(3,:)=[0,2,5,-1]
        ok=.true.
        do level=1,size(raster_sample_counts)
            lanes=raster_sample_counts(level)
            side=1
            do while(side**2<lanes)
                side=2*side
            end do
            do winding=1,2
                call buffer%initialize(12,12,sample_count=lanes)
                call buffer%cover_full_frame()
                call buffer%flat_quad(face,color,255)
                do y=1,12
                    call buffer%resolve_row(y,pixels)
                    do x=1,12
                        covered=0
                        nearest_depth=-huge(nearest_depth)
                        do lane=0,side**2-1
                            if(lanes<side**2.and.mod(lane+lane/side,2)/=0)cycle
                            xy=[x-1,y-1]+([mod(lane,side),lane/side]+0.5_real64)/side
                            call projected_face_hit(face,xy,weights,depth,hit)
                            if(.not.hit)cycle
                            covered=covered+1
                            nearest_depth=max(nearest_depth,depth)
                        end do
                        ok=ok.and.ibits(pixels(x),24,8)==(255*covered+lanes/2)/lanes
                        if(covered>0)ok=ok.and.abs(buffer%depth_at(x-0.5_real64,y-0.5_real64)-nearest_depth)<1.0e-11_real64
                    end do
                end do
                face=face(:,[1,4,3,2])
            end do
        end do
        call ut%test(ti)%check(name='Thin oblique quad coverage and depth match exact hits for every sample count', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        ! With four samples the left edge passes through the first column
        ! of sample centers and the right edge through the second.
        face(1,:)=[5.25_real64,5.75_real64,5.75_real64,5.25_real64]
        face(2,:)=[0,0,3,3]
        face(3,:)=2
        ok=.true.
        do winding=1,2
            call buffer%initialize(12,3,sample_count=4)
            call buffer%cover_full_frame()
            call buffer%flat_quad(face,color,255)
            call buffer%resolve_row(2,pixels)
            ok=ok.and.ibits(pixels(6),24,8)==128.and.count(pixels/=0)==1
            face=face(:,[1,4,3,2])
        end do
        call ut%test(ti)%check(name='Single-column planar faces preserve half-open sample coverage in either winding', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        call buffer%initialize(12,4,sample_count=3)
        call ut%test(ti)%check(name='Unsupported raster sampling does not allocate a partial frame', &
            group='forcad_raster',res=buffer%ready(),expected=.false.)
        ti=ti+1

        face(1,:)=[0,12,12,0]
        face(2,:)=[0,0,4,4]
        face(3,:)=2
        call buffer%initialize(12,4,multisample=.false.)
        call buffer%cover_full_frame()
        call buffer%flat_quad(face,[0,0,100]*1.0_real64,255)
        call buffer%line([0.5_real64,2.5_real64,0.0_real64],[10.5_real64,2.5_real64,1.0_real64], &
            color,255,1.0_real64,bias=1.5_real64)
        call buffer%resolve_row(3,pixels)
        call ut%test(ti)%check(name='Depth culling keeps the visible end of a biased edge crossing a face', &
            group='forcad_raster',res=ibits(pixels(1),16,8)==0.and.ibits(pixels(11),16,8)==180,expected=.true.)
        ti=ti+1

        ! Compare the same short and oblique edges in raster coordinates and
        ! screen coordinates, including a point exactly on a sample boundary.
        ok=.true.
        face(1,:)=[0.0_real64,1.5_real64,10.5_real64,10.5_real64]
        face(2,:)=[0.5_real64,1.5_real64,4.0_real64,4.0_real64]
        face(3,:)=1
        do level=1,size(raster_sample_counts)
            lanes=raster_sample_counts(level)
            call buffer%initialize(12,6,sample_count=lanes)
            call buffer%cover_full_frame()
            call buffer%polyline(face,color,180,1.0_real64,0.0_real64)
            do step=2,3
                call band%initialize(12*step,6*step,5,9,pixel_step=step,rows=[2,5],sample_count=lanes)
                call band%cover_full_frame()
                section(:,:4)=face
                section(1,:4)=5+step*face(1,:)
                section(2,:4)=9+step*face(2,:)
                call band%polyline(section(:,:4),color,180,real(step,real64),0.0_real64,[2,5])
                do y=2,5
                    call buffer%resolve_row(y,pixels)
                    call band%resolve_row(y-1,band_pixels)
                    ok=ok.and.all(pixels==band_pixels)
                end do
            end do
        end do
        call ut%test(ti)%check(name='Navigation strokes match full detail at the same sample centers', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0,12,11,0]
        face(2,:)=[0,0,4,4]
        face(3,:)=0.5_real64*face(1,:)-face(2,:)
        shades=spread(color,2,4)
        shades(1,:)=color(1)+[-0.42_real64,0.12_real64,0.39_real64,-0.27_real64]
        ok=.true.
        do winding=1,2
            call buffer%initialize(12,4,multisample=.false.)
            call buffer%cover_full_frame()
            call buffer%shaded_quad(face,shades,255)
            do y=1,4
                call buffer%resolve_row(y,pixels)
                do x=1,11
                    xy=[x-0.5_real64,y-0.5_real64]
                    call projected_face_hit(face,xy,weights,depth,hit)
                    ok=ok.and.hit.and.ibits(pixels(x),16,8)==180
                    ok=ok.and.abs(buffer%depth_at(xy(1),xy(2))-depth)<1.0e-12_real64
                end do
            end do
            face(3,3)=face(3,3)+2.0_real64
        end do
        call ut%test(ti)%check(name='Sub-channel shading preserves native planar and warped quad depths', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0,12,12,0]
        shades(1,:)=[0.49_real64,0.51_real64,0.51_real64,0.49_real64]
        shades(2,:)=nearest(0.5_real64,-1.0_real64)
        shades(3,:)=0.5_real64
        call buffer%initialize(12,4,multisample=.false.)
        call buffer%cover_full_frame()
        call buffer%shaded_quad(face,shades,255)
        call buffer%resolve_row(2,pixels)
        ok=all(ibits(pixels(:6),16,8)==0).and.all(ibits(pixels(7:),16,8)==1)
        ok=ok.and.all(ibits(pixels,8,8)==0).and.all(ibits(pixels,0,8)==1)
        call ut%test(ti)%check(name='Shaded gradients keep both sides of a half-channel rounding boundary', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0.13_real64,11.81_real64,11.63_real64,0.41_real64]
        face(2,:)=[0.31_real64,0.29_real64,3.77_real64,3.41_real64]
        face(3,:)=0.63_real64*face(1,:)-0.43_real64*face(2,:)
        call buffer%initialize(12,4,multisample=.false.)
        call buffer%cover_full_frame()
        shades=spread(color,2,4)
        shades(1,:)=shades(1,:)+[0.2_real64,0.3_real64,-0.2_real64,0.0_real64]
        call buffer%shaded_quad(face,shades,255)
        shades(1,:)=30
        shades(2,:)=[160,200,190,185]
        call buffer%shaded_quad(face,shades,255)
        ok=.true.
        do y=1,4
            call buffer%resolve_row(y,pixels)
            ok=ok.and.all(ibits(pixels,16,8)<=30)
        end do
        call ut%test(ti)%check(name='Coincident planar faces keep the same depth order across shading changes', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0,12,12,0]
        face(2,:)=[0,0,3,3]
        face(3,:)=3
        call buffer%initialize(12,4,multisample=.true.)
        call buffer%cover_full_frame()
        call buffer%flat_quad(face,color,255)
        lower=[0,0,1]
        upper=[12,4,2]
        ok=bounds_occluded(buffer,lower,upper,[1,3]).and..not.bounds_occluded(buffer,lower,upper)
        upper=[12,2,3]
        ok=ok.and..not.bounds_occluded(buffer,lower,upper)
        face(1,:)=[0.0_real64,11.5_real64,11.5_real64,0.0_real64]
        face(2,:)=[0,0,4,4]
        call buffer%flat_quad(face,color,255)
        upper=[12,4,2]
        ok=ok.and..not.bounds_occluded(buffer,lower,upper)
        call ut%test(ti)%check(name='Opaque depth culls only fully covered bounds and preserves ties and uncovered samples', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0,12,0,12]
        face(2,:)=[0,0,4,4]
        face(3,:)=2
        call buffer%initialize(12,4,multisample=.true.)
        call buffer%cover_full_frame()
        call prepare_raster_order(buffer,order,[2,3])
        order%index=2
        call buffer%shaded_grid(face,spread(color,2,4),2,[2,3],order)
        order%index=1
        shades=spread(color,2,4)
        shades(1,:)=[40,50,60,70]
        call buffer%shaded_grid(face,shades,2,[2,3],order)
        call buffer%resolve_row(2,pixels)
        ok=all(ibits(pixels,16,8)==180)
        order%index=3
        call buffer%shaded_grid(face,shades,2,[2,3],order)
        call buffer%resolve_row(3,pixels)
        ok=ok.and.all(ibits(pixels,16,8)<=70).and.all(ibits(pixels,16,8)>=40)
        face(3,:)=[3,3,3,4]
        order%index=1
        call buffer%shaded_grid(face,spread(color,2,4),2,[2,3],order)
        call buffer%resolve_row(2,pixels)
        ok=ok.and.all(ibits(pixels,16,8)==180)
        call buffer%resolve_row(1,pixels)
        call ut%test(ti)%check(name='Front-to-back grids use scene order only for equal depths within the active band', &
            group='forcad_raster',res=ok.and.all(pixels==0),expected=.true.)
        ti=ti+1

        ok=.true.
        do lane=1,2
            call buffer%initialize(12*lane,7*lane,5,9,lane==1,lane)
            call buffer%cover_full_frame()
            call draw_test_faces(buffer)
            do first=1,7,3
                last=min(7,first+2)
                call band%initialize(12*lane,7*lane,5,9,lane==1,lane,rows=[first,first+2])
                call band%cover_full_frame()
                call draw_test_faces(band)
                call band%image_bounds(origin,extent,step)
                ok=ok.and.all(origin==[5,9+(first-1)*lane]).and.all(extent==[12,last-first+1]).and.step==lane
                do y=first,last
                    call buffer%resolve_row(y,pixels)
                    call band%resolve_row(y-first+1,band_pixels)
                    ok=ok.and.all(pixels==band_pixels)
                    do x=1,12
                        xy=[5,9]+([x,y]-0.5_real64)*lane
                        ok=ok.and.band%depth_at(xy(1),xy(2))==buffer%depth_at(xy(1),xy(2))
                    end do
                end do
                if(first>1)ok=ok.and.band%depth_at(6.0_real64,9.5_real64)<0.0_real64
            end do
        end do
        call ut%test(ti)%check(name='Raster bands preserve full frame colors and depths at offsets and reduced resolution', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1
        call check_grid_strips(ut,ti)
        call check_visibility(ut,ti)
        call check_progressive(ut,ti)
        call check_ray_optics(ut,ti)
        call check_grid_lighting(ut,ti)
        call check_surface_material(ut,ti)
        call check_material_light(ut,ti)
        call check_point_light(ut,ti)
        call check_project_lights(ut,ti)
        call test_shadow_shading(ut,ti)
        call check_environment(ut,ti)
        call check_rgbe(ut,ti,output_dir)
        call check_sky_shading(ut,ti)
        call check_hdr_display(ut,ti)
        call check_hdr_raster(ut,ti)
        call check_perspective(ut,ti)
        call check_texture(ut,ti)
        call check_surface_detail(ut,ti)
        call check_optics(ut,ti)
        call check_scene_rays(ut,ti)
        call check_projections(ut,ti)
        call check_patch_attachment(ut,ti)
        call check_shared_placement(ut,ti)
        call check_volume_projection(ut,ti)
        call band%initialize(12,7,rows=[8,9])
        call ut%test(ti)%check(name='A band entirely outside the viewport has no pixel storage', &
            group='forcad_raster',res=band%ready(),expected=.false.)
        ti=ti+1
    end subroutine run_raster_tests
    subroutine check_progressive(ut,ti)
        use, intrinsic :: iso_fortran_env, only: int64,real32
        use forcad_visibility, only: visibility_index,visibility_quad
        use forcad_raster, only: grid_lighting,ray_scene,raster_texture,raster_mapping,bind_texture,follow_ray
        use forcad_progressive, only: progressive_image,render_settings
        use forcad_camera, only: viewport_camera,output_ray
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(visibility_index),target :: index
        type(visibility_quad),allocatable :: walls(:)
        type(ray_scene),target :: scene
        type(grid_lighting) :: light
        type(progressive_image) :: image
        type(render_settings) :: settings
        type(raster_texture) :: images(1)
        type(viewport_camera) :: camera
        real(real64) :: origin(3),ray(3),rgb(3),zero,axis(3)
        real(real32) :: direct(3),short(3,4,2),bleed(4,2)
        integer :: status
        logical :: ok,issue

        zero=0
        axis=[0,0,1]
        light%visibility=>index
        light%scene=>scene
        allocate(walls(2),scene%first(3,2),scene%faces(2),scene%details(1),scene%bindings(1))
        walls%kind=2
        walls%face=1
        walls%cell=1
        walls%object=[1,2]
        walls(1)%xyz(1,:)=[-1,6,6,-1]
        walls(1)%xyz(2,:)=[-4,-4,2,2]
        walls(2)%xyz(1,:)=-1
        walls(2)%xyz(2,:)=[-20,20,20,-20]
        walls(2)%xyz(3,:)=[0,0,20,20]
        call index%build(walls,ok)
        scene%first=0
        scene%first(1,:)=[1,2]
        scene%faces(2)%rgb=0
        scene%faces(2)%material=1
        scene%faces(2)%binding=1
        scene%faces(2)%width=2
        scene%details(1)%channel(4)=5
        scene%details(1)%specular=0
        allocate(images(1)%pixels(1,1),source=int(z'ff0000',int32))
        call images(1)%prepare(status)
        call bind_texture(scene%bindings(1),1,raster_mapping(),[2,2])
        call check('Two native walls and an emissive image',ok.and.status==0)
        settings=render_settings(samples=1,bounces=0)
        call render(3)
        direct=image%rgb(:,1,1)
        issue=.false.
        call follow_ray(light,[0.5_real64,-0.5_real64,1.0_real64],-axis,8,images,rgb,issue)
        call check('Zero diffuse bounces preserve direct lighting',.not.issue.and.maxval(abs(rgb-direct))<1.0e-6_real64)
        settings=render_settings(samples=256,seed=192)
        call render(8)
        short=image%rgb
        scene%details(1)%channel(4)=0
        call render(8)
        call check('Only the red emitter bleeds onto the white floor',short(1,1,1)>image%rgb(1,1,1)+0.1.and. &
            all(short(2:,:,:)==image%rgb(2:,:,:)))
        bleed=short(1,:,:)-image%rgb(1,:,:)
        light%light%intensity=4
        call render(8)
        bleed=bleed+image%rgb(1,:,:)
        scene%details(1)%channel(4)=5
        call render(8)
        call check('Key light intensity does not scale reflected emission',maxval(abs(bleed-image%rgb(1,:,:)))<1.0e-5)
        light%light%intensity=1
        call render(3)
        call check('Changing packet boundaries preserves each sample',all(short==image%rgb))
        settings%samples=4096
        call render(8)
        call check('Indirect light approaches a longer reference',maxval(abs(short-image%rgb))<0.09)
        settings=render_settings(bounces=0,tolerance=0.01_real64,scale=2)
        call render(9)
        call check('A uniform floor converges at double resolution',image%passes==4.and.size(image%rgb,2)==8)
        settings%seconds=1
        call image%initialize(settings,4,2,2048_int64,ok)
        call image%advance(light,images,3,1,zero)
        call image%advance(light,images,3,1,2.0_real64)
        call check('A time limit stops between tiles',image%finished.and.image%offset==3)
        call image%initialize(settings,huge(0),huge(0),2048_int64,ok)
        call check('An oversized restart releases the old image',.not.ok.and..not.allocated(image%rgb))
        settings%occlusion=1
        settings%bounces=1
        call check('Ambient occlusion and diffuse transport are separate',.not.settings%valid())
        camera%distance=10.0_real64
        camera%near=0.01_real64
        call output_ray(camera,[zero,zero],zero,[0.2_real64,zero],5.0_real64,origin,ray)
        call check('Aperture rays meet at the requested focus distance', &
            norm2(origin+(5-origin(3))/ray(3)*ray-5*axis)<1.0e-10_real64)

    contains
        subroutine render(packet)
            integer,intent(in) :: packet
            call image%initialize(settings,4,2,2048_int64,ok)
            if(.not.ok)error stop 'Progressive test image allocation failed'
            do while(.not.image%finished)
                call image%advance(light,images,packet,1,zero)
            end do
        end subroutine

        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed
            call ut%test(ti)%check(name=name,group='forcad_progressive',res=passed,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine check_progressive


    subroutine check_scene_rays(ut,ti)
        use forcad_visibility, only: visibility_index,visibility_quad
        use forcad_environment, only: environment_cache,environment_settings,prepare_environment
        use forcad_raster, only: face_raster,grid_lighting,render_grid,transfer_linear,ray_scene
        use forcad_texture, only: surface_detail,raster_texture,raster_mapping,bind_texture
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(visibility_index),target :: index
        type(visibility_quad),allocatable :: walls(:)
        type(ray_scene),target :: scene
        type(environment_cache),target :: sky
        type(environment_settings) :: settings
        type(surface_detail),target :: detail
        type(grid_lighting) :: light
        type(face_raster) :: buffer
        type(raster_texture) :: images(1)
        real(real64) :: grid(3,4)
        integer :: color(3),other(3),status
        logical :: ok

        grid(1,:)=[0,1,0,1]
        grid(2,:)=[0,0,1,1]
        grid(3,:)=0
        light%scale=1
        light%base=0
        light%tint=0
        light%amount=0
        light%light%hdr=.true.
        light%light%transfer=transfer_linear
        light%light%intensity=0
        light%detail=>detail
        light%visibility=>index
        light%scene=>scene
        light%object=1
        allocate(scene%first(3,1),scene%faces(1),scene%details(1),scene%bindings(1))
        scene%first(:,1)=[1,0,0]
        scene%faces(1)%material=1
        scene%faces(1)%width=2
        scene%faces(1)%rgb=0
        settings%enabled=.true.
        settings%background=.true.
        settings%horizon=1
        settings%ground=1
        settings%zenith=[0,0,1]
        call prepare_environment(settings,sky,ok)
        light%environment=>sky
        detail%reflection=1
        call render(color)
        call check('A mirror miss returns sky radiance without a second output transform',ok.and.all(color==[0,0,255]))

        call wall(2.0_real64,2)
        allocate(images(1)%pixels(1,1),source=int(z'ff0000',int32))
        call images(1)%prepare(status)
        call bind_texture(scene%bindings(1),1,raster_mapping(),[2,2])
        scene%faces(1)%binding=1
        scene%details(1)%channel(4)=5
        scene%details(1)%specular=0
        call render(color)
        call check('A nearby textured emitter replaces the reflected sky',status==0.and.all(color==[255,0,0]))
        light%light%hdr=.false.
        call render(color)
        call check('A mirror also resolves a nearby emitter in CAD output',color(1)>150.and.maxval(color(2:))==0)
        light%light%hdr=.true.
        scene%details(1)=surface_detail(reflection=1.0_real64)
        scene%faces(1)%binding=0
        detail%ray_depth=1
        call render(color)
        detail%ray_depth=2
        call render(other)
        call check('The ray budget stops a second mirror at its local finish',maxval(color)<30.and.all(other==255))

        light%receiver=3
        detail=surface_detail(transmission=1.0_real64,ior=1.0_real64,absorption_distance=1.0_real64)
        detail%tint=[0.5_real64,0.25_real64,1.0_real64]
        call index%clear()
        call render(color)
        call check('Thin sheets transmit without a fictitious absorption path',all(color==255).and..not.buffer%unsupported_boundary)
        detail%boundary=1
        call render(color)
        call check('A missing exit preserves the local finish and reports an open boundary', &
            buffer%unsupported_boundary.and.maxval(color)<30)
        call wall(1.0_real64,3)
        call render(color)
        call check('A back face shaded before its opaque front does not report a missing exit',.not.buffer%unsupported_boundary)
        ! Tiny reprojection error on a face at the world origin must not
        ! turn the entry itself into an apparently valid exit.
        light%camera%center(3)=100
        grid(3,:)=-100+8*spacing(100.0_real64)
        call wall(0.0_real64,3)
        call render(color)
        call check('A closed ray cannot exit through its own rounded entry point',buffer%unsupported_boundary)
        light%camera%center(3)=0
        grid(3,:)=0
        call wall(-1.0_real64,3)
        call render(color)
        call wall(-2.0_real64,3)
        call render(other)
        call check('Doubling the path length squares the surviving fraction of each linear channel', &
            maxval(abs(color-[128,64,255]))<=1.and.maxval(abs(other-[64,16,255]))<=1.and..not.buffer%unsupported_boundary)
        call wall(-1.0_real64,2)
        call render(color)
        call check('Another object before the volume exit is an unsupported nested medium',buffer%unsupported_boundary)
        detail=surface_detail(ior=1.0_real64,ray_depth=1)
        ok=detail%valid().and..not.detail%active()
        detail%ray_depth=8
        ok=ok.and.detail%valid()
        detail%ray_depth=9
        ok=ok.and..not.detail%valid()
        detail=surface_detail(ior=0.99_real64)
        ok=ok.and..not.detail%valid()
        detail=surface_detail(transmission=1.01_real64)
        call check('Core validates the scene ray budget and physical ranges',ok.and..not.detail%valid())

    contains
        subroutine wall(z,kind)
            real(real64),intent(in) :: z
            integer,intent(in) :: kind
            logical :: ready

            allocate(walls(1))
            walls(1)%kind=kind
            walls(1)%object=1
            walls(1)%face=1
            walls(1)%cell=1
            walls(1)%xyz(1,:)=[-1,2,2,-1]
            walls(1)%xyz(2,:)=[-2,-2,1,1]
            walls(1)%xyz(3,:)=z
            call index%build(walls,ready)
            if(.not.ready)error stop 'Scene ray test wall could not be indexed'
        end subroutine

        subroutine render(rgb)
            integer,intent(out) :: rgb(3)
            integer(int32) :: pixel(1)

            call buffer%initialize(1,1,sample_count=4,display=light%light)
            call render_grid(buffer,grid,2,lighting=light,images=images)
            call buffer%resolve_row(1,pixel)
            rgb=ibits(pixel(1),[16,8,0],8)
        end subroutine

        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed

            call ut%test(ti)%check(name=name,group='forcad_raster',res=passed,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine check_scene_rays

    subroutine check_optics(ut,ti)
        use forcad_raster, only: face_raster,grid_lighting,render_grid,transfer_linear
        use forcad_texture, only: raster_texture,texture_binding,bind_texture,raster_mapping,surface_detail
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(surface_detail),target :: detail
        type(grid_lighting) :: lighting
        type(face_raster) :: buffer
        type(texture_binding) :: texture
        type(raster_texture) :: image(1)
        real(real64),parameter :: one=1.0_real64,zero=0.0_real64,white(3)=[255,255,255]*one
        real(real64) :: grid(3,4),axis(3),energy(3),t,mu,r,phi,base,x,y,peak
        integer(int32) :: pixel(1)
        integer :: i,j,k
        logical :: ok
        integer,parameter :: rings=64,sectors=24

        grid(1,:)=[0,1,0,1]
        grid(2,:)=[0,0,1,1]
        grid(3,:)=2
        lighting=grid_lighting(one,white,white,zero,metallic=zero,roughness=0.5_real64,detail=detail)
        lighting%light%hdr=.true.
        lighting%light%compression=one
        lighting%light%transfer=transfer_linear
        axis=[zero,zero,one]
        ! Integrate the key alone under unit white illumination. The raster
        ! absorbs 1/pi. A quadratic elevation grid resolves the clearcoat peak.
        do k=1,3
            detail=surface_detail(albedo=.false.)
            if(k==2)detail%anisotropy=0.9_real64
            if(k==3)detail%clearcoat=one
            lighting%metallic=merge(one,zero,k==2)
            base=response(axis,zero)
            energy(k)=0
            do i=1,rings
                t=(i-0.5_real64)/rings
                mu=1-t*t
                r=sqrt(1-mu**2)
                do j=1,sectors
                    phi=(j-0.5_real64)*2*acos(-one)/sectors
                    energy(k)=energy(k)+4*t*(response([r*cos(phi),r*sin(phi),mu],one)-base)/(rings*sectors)
                end do
            end do
        end do
        call ut%test(ti)%check(name='White furnace bounds diffuse, anisotropic metal and coated reflected energy', &
            group='forcad_raster',res=all(energy>0.6_real64.and.energy<1.02_real64),expected=.true.)
        ti=ti+1
        peak=response(axis,one)
        detail%clearcoat=0
        base=response(axis,one)
        detail%specular=0
        x=response(axis,one)
        call ut%test(ti)%check(name='Coat adds a narrow peak and reducing specular lowers the dielectric highlight', &
            group='forcad_raster',res=peak>base.and.base>x,expected=.true.)
        ti=ti+1
        lighting%metallic=one
        detail%anisotropy=0.8_real64
        x=response([0.6_real64,zero,0.8_real64],one)
        y=response([zero,0.6_real64,0.8_real64],one)
        call ut%test(ti)%check(name='Anisotropy stretches the highlight along the native tangent', &
            group='forcad_raster',res=x>y,expected=.true.)
        ti=ti+1

        allocate(image(1)%pixels(1,1))
        call image(1)%prepare()
        call bind_texture(texture,1,raster_mapping(),[2,2])
        detail=surface_detail(channel=[0,0,1,3,0,0],albedo=.false.)
        lighting%base=0
        image(1)%pixels=255
        call buffer%initialize(1,1,sample_count=4,display=lighting%light)
        call render_grid(buffer,grid,2,lighting=lighting,texture=texture,images=image)
        call buffer%resolve_row(1,pixel)
        ok=pixel(1)==0.and.buffer%depth_at(zero,zero)<zero
        image(1)%pixels=int(z'8000ff')
        call render_grid(buffer,grid,2,lighting=lighting,texture=texture,images=image)
        call buffer%resolve_row(1,pixel)
        call ut%test(ti)%check(name='Zero opacity leaves depth untouched and half opacity composites channel emission', &
            group='forcad_raster',res=ok.and.ibits(pixel(1),24,8)==128.and.abs(ibits(pixel(1),0,8)-64)<=1,expected=.true.)
        ti=ti+1
        image(1)%pixels=int(z'ff0000')
        call render_grid(buffer,grid,2,lighting=lighting,texture=texture,images=image)
        call buffer%resolve_row(1,pixel)
        call ut%test(ti)%check(name='Full opacity writes the exact original grid depth and occludes the previous sample', &
            group='forcad_raster',res=pixel(1)==int(z'ff000000',int32).and.buffer%depth_at(zero,zero)==2,expected=.true.)
        ti=ti+1
    contains
        real(real64) function response(direction,intensity)
            real(real64),intent(in) :: direction(3),intensity
            integer :: red

            lighting%light%direction=direction
            lighting%light%intensity=intensity
            call buffer%initialize(1,1,sample_count=1,display=lighting%light)
            call render_grid(buffer,grid,2,lighting=lighting)
            call buffer%resolve_row(1,pixel)
            red=ibits(pixel(1),16,8)
            response=real(red,real64)/max(1,255-red)
        end function response
    end subroutine check_optics

    subroutine check_visibility(ut,ti)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_visibility, only: visibility_index,visibility_quad,visibility_hit,visibility_storage
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(visibility_index) :: scene
        type(visibility_quad),allocatable :: faces(:),next(:)
        type(visibility_hit) :: hit
        real(real64),parameter :: zero=0,one=1,half=0.5_real64,thin=1.0e-9_real64
        real(real64),parameter :: up(3)=[zero,zero,one],far=huge(one)
        real(real64) :: origin(3),ray(3)
        real(real64) :: rays(3,56),limits(56)
        logical :: hidden(56),expected(56)
        logical :: ok,valid,blocked
        integer :: i,leaf,first_leaf

        allocate(faces(1))
        faces(1)%xyz(1,:)=[0,4,0,0]
        faces(1)%xyz(2,:)=[0,0,0,4]
        faces(1)%xyz(3,:)=[0,1,1,0]
        call scene%build(faces,valid)
        origin=[0.75_real64,0.75_real64,zero]
        call scene%nearest(origin,up,one,1,zero,hit)
        ok=valid.and.hit%kind==2.and.abs(hit%distance-0.25_real64)<1.0e-12_real64
        origin(3)=0.25_real64
        call scene%nearest(origin,up,one,1,zero,hit)
        call ut%test(ti)%check(name='A folded quad keeps its second crossing after rejecting self-contact', &
            group='forcad_visibility',res=ok.and.hit%kind==2.and.abs(hit%distance-half)<1.0e-12_real64,expected=.true.)
        ti=ti+1

        allocate(faces(20))
        do i=1,size(faces)
            faces(i)%object=i
            faces(i)%xyz(1,:)=[0,1,1,0]+i-1
            faces(i)%xyz(2,:)=[0,0,1,1]
            faces(i)%xyz(3,:)=one
        end do
        faces(2)%kind=3
        faces(2)%face=5
        faces(3)%kind=4
        faces(3)%part=12
        faces(3)%cell=24
        faces(3)%face=6
        faces(3)%xyz(3,3)=3
        next=faces
        call scene%build(faces,valid)
        origin=[2+half,half,zero]
        call scene%nearest(origin,up,far,7,zero,hit)
        ok=valid.and.scene%count()==20.and..not.allocated(faces).and.hit%kind==4.and.hit%object==3.and.hit%face==6.and. &
            hit%part==12.and.hit%cell==24.and.maxval(abs(hit%uv-half))<1.0e-12_real64
        ok=ok.and.all(hit%xyz==next(3)%xyz).and.norm2(hit%normal*sqrt(3*one)-[-1,-1,1])<1.0e-12_real64
        call ut%test(ti)%check(name='A warped mesh keeps native corners, bilinear depth and normal, cell, part and face identity', &
            group='forcad_visibility',res=ok.and.abs(hit%distance-1.5_real64)<1.0e-12_real64,expected=.true.)
        ti=ti+1
        ok=.not.scene%blocked(origin,up,far,3,zero).and.scene%blocked(origin,up,far,4,zero)
        origin=[one,half,zero]
        ok=ok.and.scene%blocked(origin,up,far,1,zero).and.scene%blocked(origin,up,far,2,zero)
        call ut%test(ti)%check(name='Adjacent patches have no light leak at a shared edge with either mask', &
            group='forcad_visibility',res=ok.and..not.scene%blocked(origin,up,far,4,zero),expected=.true.)
        ti=ti+1
        origin=[one+half,half,zero]
        ok=.not.scene%blocked(origin,up,one,7,zero).and..not.scene%blocked(origin,up,half,7,zero).and. &
            scene%blocked(origin,up,one+thin,7,zero)
        origin(3)=one
        call ut%test(ti)%check(name='Open ray endpoints exclude the receiver and any faces behind the emitter', &
            group='forcad_visibility',res=ok.and..not.scene%blocked(origin,up,far,7,zero),expected=.true.)
        ti=ti+1
        origin=[one+half,half,one-thin]
        ok=scene%blocked(origin,up,far,7,zero).and..not.scene%blocked(origin,up,far,7,2*thin)
        ray=[one,zero,4*thin]
        call ut%test(ti)%check(name='Thin gaps and grazing rays block light until the model tolerance excludes them', &
            group='forcad_visibility',res=ok.and.scene%blocked(origin,ray,far,7,zero),expected=.true.)
        ti=ti+1

        leaf=0
        origin=[half,half,zero]
        call scene%trace_shadow(origin,up,far,1,zero,blocked,leaf)
        first_leaf=leaf
        ok=blocked.and.leaf>0
        call scene%trace_shadow(origin,up,one,1,zero,blocked,leaf)
        ok=ok.and..not.blocked
        call scene%trace_shadow(origin,up,far,2,zero,blocked,leaf)
        ok=ok.and..not.blocked
        origin(1)=19+half
        call scene%trace_shadow(origin,up,far,1,zero,blocked,leaf)
        call ut%test(ti)%check(name='Shadow hints recheck distance and masks and fall back across the tree', &
            group='forcad_visibility',res=ok.and.blocked.and.leaf/=first_leaf,expected=.true.)
        ti=ti+1

        origin=[one+half,half,one-thin]
        leaf=huge(leaf)
        call scene%trace_shadow(origin,up,far,7,zero,blocked,leaf)
        ok=blocked.and.leaf>0.and.leaf<huge(leaf)
        next(2)%xyz(1,:)=next(2)%xyz(1,:)+1.0e6_real64
        call scene%refit(next,valid)
        call scene%trace_shadow(origin,up,far,7,zero,blocked,leaf)
        call ut%test(ti)%check(name='Invalid and pre-refit hints cannot produce stale shadows', &
            group='forcad_visibility',res=valid.and.ok.and..not.blocked,expected=.true.)
        ti=ti+1
        ok=valid.and..not.scene%blocked(origin,up,far,7,zero)
        origin=[1.0e6_real64+1+half,half,2*one]
        call scene%nearest(origin,-up,far,7,zero,hit)
        call ut%test(ti)%check(name='Refit moves an offscreen blocker beyond the old root and retains the volume face', &
            group='forcad_visibility',res=ok.and.hit%kind==3.and.hit%object==2.and.hit%face==5.and.hit%distance==one,expected=.true.)
        ti=ti+1
        ok=scene%bytes()==visibility_storage(20_int64).and.visibility_storage(0_int64)==0
        ok=ok.and.visibility_storage(20000000_int64)>huge(0_int32).and.visibility_storage(20000000_int64)<huge(0_int64)
        call ut%test(ti)%check(name='Ray storage matches retained arrays and estimates large scenes with 64-bit counts', &
            group='forcad_visibility',res=ok.and.visibility_storage(huge(0_int64))==huge(0_int64),expected=.true.)
        ti=ti+1
        call scene%take_faces(next)
        ok=scene%count()==0.and..not.scene%blocked(origin,-up,far,7,zero)
        next%kind=4
        next(2)%cell=7
        call scene%refit(next,valid)
        ok=ok.and.valid.and..not.allocated(next).and..not.scene%blocked(origin,-up,far,2,zero)
        call scene%nearest(origin,-up,far,4,zero,hit)
        call ut%test(ti)%check(name='Recycled ray faces rebuild masks and identity without retaining the prior buffer', &
            group='forcad_visibility',res=ok.and.hit%kind==4.and.hit%object==2.and.hit%cell==7,expected=.true.)
        ti=ti+1
        allocate(faces(1))
        call scene%refit(faces,valid)
        ok=.not.valid.and.scene%blocked(origin,-up,far,7,zero)
        faces(1)%xyz(1,1)=ieee_value(one,ieee_quiet_nan)
        call scene%build(faces,valid)
        call scene%clear()
        call ut%test(ti)%check(name='Changed topology requires rebuild and invalid input never installs a partial tree', &
            group='forcad_visibility',res=ok.and..not.valid.and.scene%count()==0.and..not.scene%blocked(origin,-up,far,7,zero), &
            expected=.true.)
        ti=ti+1

        ! Scramble a thin plane across all three radix passes. More than
        ! 1024 columns share sort keys, but each ray must hit its own face.
        deallocate(faces)
        allocate(faces(4103))
        do i=1,size(faces)
            faces(i)%object=mod(391*i,4103)-2051
            faces(i)%kind=2+mod(i,3)
            faces(i)%xyz(1,:)=[0,1,1,0]+faces(i)%object
            faces(i)%xyz(2,:)=[0,0,1,1]
            faces(i)%xyz(3,:)=-one
        end do
        call scene%build(faces,ok)
        do i=1,scene%count()
            origin=[mod(391*i,4103)-2051+half,half,zero]
            call scene%nearest(origin,-up,far,ibset(0,mod(i,3)),zero,hit)
            if(hit%kind/=2+mod(i,3).or.hit%object/=floor(origin(1)).or.hit%distance/=one)ok=.false.
        end do
        call ut%test(ti)%check(name='Spatial ordering preserves exact hits, masks and identity for coincident keys', &
            group='forcad_visibility',res=ok.and.scene%count()==4103,expected=.true.)
        ti=ti+1

        ! Compare to independent rays, including a parallel slab, mixed signs,
        ! multiple blocking leaves and a light exactly at the receiver distance.
        origin=[zero,half,zero]
        do i=1,size(limits)
            ray=[real(i-28,real64)/4,zero,-one]
            rays(:,i)=ray/norm2(ray)
            limits(i)=merge(one,2*norm2(ray),mod(i,3)==0)
            expected(i)=scene%blocked(origin,rays(:,i),limits(i),5,zero)
        end do
        call scene%trace_shadows(origin,rays,limits,5,zero,hidden)
        call ut%test(ti)%check(name='Shared shadow search preserves each light distance, caster mask and blocking leaf', &
            group='forcad_visibility',res=any(expected).and..not.all(expected).and.all(hidden.eqv.expected),expected=.true.)
        ti=ti+1

        ! A narrow beam only reaches the end of the tree. Alternate illuminated
        ! and blocked segments, then test invalid input without losing valid rays.
        origin=[2001+half,half,zero]
        do i=1,size(limits)
            rays(:,i)=[thin*i,-thin*i,-one]
            limits(i)=merge(2*one,one,mod(i,2)==0)
        end do
        call scene%trace_shadows(origin,rays,limits,7,zero,hidden)
        ok=all(hidden.eqv.(limits>one))
        rays(3,2)=ieee_value(one,ieee_quiet_nan)
        call scene%trace_shadows(origin,rays,limits,7,zero,hidden)
        call ut%test(ti)%check(name='A bad shadow sample does not change neighboring rays',group='forcad_visibility', &
            res=ok.and..not.hidden(2).and.all(hidden(3:).eqv.(limits(3:)>one)),expected=.true.)
        ti=ti+1

        ! All keys tie. Traverse the tree from the far end of the sorted range.
        allocate(faces(17))
        do i=1,size(faces)
            faces(i)%object=i
            faces(i)%xyz(1,:)=[0,1,1,0]
            faces(i)%xyz(2,:)=[0,0,1,1]
            faces(i)%xyz(3,:)=one
        end do
        next=faces
        call scene%build(faces,valid)
        origin=[one,half,zero]
        ray=[-0.6_real64,zero,0.8_real64]
        call scene%nearest(origin,ray,far,1,zero,hit)
        ok=valid.and.hit%ambiguous.and.abs(hit%distance-1.25_real64)<1.0e-12_real64.and. &
            .not.scene%blocked(origin,ray,one,1,zero)
        next(17)%xyz(3,:)=half
        call scene%refit(next,valid)
        call scene%nearest(origin,ray,one,1,zero,hit)
        call ut%test(ti)%check(name='Coincident leaves report ambiguity and refit exposes the nearest oblique crossing', &
            group='forcad_visibility',res=ok.and.valid.and.hit%object==17.and..not.hit%ambiguous.and. &
            abs(hit%distance-0.625_real64)<1.0e-12_real64,expected=.true.)
        ti=ti+1
    end subroutine check_visibility

    subroutine check_ray_optics(ut,ti)
        use forcad_visibility, only: visibility_index,visibility_quad,visibility_hit,refract_ray,absorption_factor
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(visibility_index) :: scene
        type(visibility_quad),allocatable :: faces(:),next(:)
        type(visibility_hit) :: hit
        real(real64),parameter :: zero=0,one=1,half=0.5_real64,far=huge(one),tol=1.0e-12_real64
        real(real64),parameter :: up(3)=[zero,zero,one],tint(3)=[0.25_real64,one,zero]
        real(real64) :: origin(3),ray(3),outgoing(3),fresnel,factor(3)
        logical :: ok,valid,tir
        integer :: i

        ! The common edge at x=0 spans two branches of the index.
        allocate(faces(8))
        do i=1,size(faces)
            faces(i)%kind=3
            faces(i)%object=merge(1,2,i<=4)
            faces(i)%cell=i
            faces(i)%xyz(1,:)=[0,1,1,0]+i-5
            faces(i)%xyz(2,:)=[0,0,1,1]
            faces(i)%xyz(3,:)=one
        end do
        faces(5)%xyz(3,:)=one+2*epsilon(one)
        faces(6)%xyz(3,:)=[1,2,2,1]
        next=faces
        call scene%build(faces,valid)
        call scene%nearest([-one,half,zero],up,far,7,zero,hit)
        ok=valid.and.hit%object==1.and..not.hit%ambiguous
        call scene%nearest([zero,half,zero],up,far,7,zero,hit)
        call ut%test(ti)%check(name='A smooth cell seam is unique but coincident volume IDs are ambiguous across branches', &
            group='forcad_visibility',res=ok.and.hit%object==1.and.hit%ambiguous,expected=.true.)
        ti=ti+1
        call scene%nearest([one,half,zero],up,far,7,zero,hit)
        ok=hit%object==2.and.hit%ambiguous
        next(5)%xyz(3,:)=one+1.0e-9_real64
        call scene%refit(next,valid)
        call scene%nearest([zero,half,zero],up,far,7,zero,hit)
        call ut%test(ti)%check(name='Conflicting normals make a crossing ambiguous while a thin gap preserves the nearest face', &
            group='forcad_visibility',res=ok.and.valid.and.hit%object==1.and..not.hit%ambiguous,expected=.true.)
        ti=ti+1

        allocate(faces(2))
        faces(1)%object=1
        faces(1)%xyz(1,:)=[-half,half,half,-half]
        faces(1)%xyz(2,:)=[-half,-half,half,half]
        faces(1)%xyz(3,:)=faces(1)%xyz(1,:)
        faces(2)%object=2
        faces(2)%xyz(1,:)=-1.0e-6_real64
        faces(2)%xyz(2,:)=faces(1)%xyz(1,:)
        faces(2)%xyz(3,:)=faces(1)%xyz(2,:)
        do i=1,2
            faces(i)%xyz=faces(i)%xyz+1.0e6_real64
        end do
        call scene%build(faces,valid)
        origin=1.0e6_real64+up
        call scene%nearest(origin,-up,far,7,zero,hit)
        ok=valid.and.hit%object==1.and..not.hit%ambiguous
        origin=origin-hit%distance*up
        ray=-up+2*dot_product(up,hit%normal)*hit%normal
        call scene%nearest(origin,ray,far,7,zero,hit)
        call ut%test(ti)%check(name='A translated mirror reflects a ray to a nearby target without hitting itself', &
            group='forcad_visibility',res=ok.and.hit%object==2.and.abs(hit%distance-1.0e-6_real64)<1.0e-10_real64,expected=.true.)
        ti=ti+1

        call refract_ray(-up,up,one/1.5_real64,outgoing,fresnel,tir)
        ok=.not.tir.and.norm2(outgoing+up)<tol.and.abs(fresnel-0.04_real64)<tol
        ray=[half,zero,-sqrt(3*one)*half]
        call refract_ray(ray,-up,one/1.5_real64,outgoing,fresnel,tir)
        ok=ok.and..not.tir.and.norm2(outgoing-[one,zero,-sqrt(8*one)]/3)<tol
        call ut%test(ti)%check(name='Glass obeys Snell and Fresnel at normal and oblique incidence with either winding', &
            group='forcad_visibility',res=ok.and.abs(fresnel-0.04152262597582155_real64)<tol,expected=.true.)
        ti=ti+1
        ray=[sqrt(3*one)*half,zero,-half]
        call refract_ray(ray,up,1.5_real64,outgoing,fresnel,tir)
        call ut%test(ti)%check(name='Total internal reflection returns a unit mirror ray and full reflected energy', &
            group='forcad_visibility',res=tir.and.fresnel==one.and.norm2(outgoing-ray-up)<tol,expected=.true.)
        ti=ti+1
        ray=[one,zero,zero]
        call refract_ray(ray,up,one,outgoing,fresnel,tir)
        ok=.not.tir.and.fresnel==zero.and.all(outgoing==ray)
        call refract_ray(ray,up,nearest(one,-one),outgoing,fresnel,tir)
        call ut%test(ti)%check(name='Grazing refraction remains finite at and just below matched indices', &
            group='forcad_visibility',res=ok.and..not.tir.and.fresnel==one.and.abs(norm2(outgoing)-one)<tol,expected=.true.)
        ti=ti+1

        factor=absorption_factor(tint,one,2*one)
        ok=norm2(factor-[half,one,zero])<tol
        factor=absorption_factor(tint,4*one,2*one)
        call ut%test(ti)%check(name='Half and double the absorption distance give square root and squared tint', &
            group='forcad_visibility',res=ok.and.norm2(factor-tint*tint)<tol,expected=.true.)
        ti=ti+1
        ok=all(absorption_factor(tint,zero,one)==one).and.all(absorption_factor(tint,one,zero)==one)
        factor=absorption_factor(tint,far,tiny(one))
        call ut%test(ti)%check(name='Disabled absorption and extreme optical lengths keep black and clear channels finite', &
            group='forcad_visibility',res=ok.and.all(factor==[zero,one,zero]),expected=.true.)
        ti=ti+1
    end subroutine check_ray_optics

    subroutine check_grid_lighting(ut,ti)
        use forcad_raster, only: grid_lighting
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(grid_lighting) :: lighting

        lighting=grid_lighting(2.0_real64,[real(real64)::128,90,160],[real(real64)::220,195,90],0.3_real64)
        call ut%test(ti)%check(name='On-demand grid lighting preserves colors and depths across bands, subpixel cells and cache reuse', &
            group='forcad_raster',res=matching_grid_shades(lighting),expected=.true.)
        ti=ti+1
        lighting%metallic=0.8_real64
        lighting%roughness=0.25_real64
        call ut%test(ti)%check(name='Material grid lighting matches precomputed shades and depths for every sample count', &
            group='forcad_raster',res=matching_grid_shades(lighting),expected=.true.)
        ti=ti+1
        lighting%light%direction=[real(real64)::3,-4,0]/5
        lighting%light%exposure=-1.5_real64
        lighting%light%intensity=2.5_real64
        call ut%test(ti)%check(name='Custom lighting matches precomputed colors and depths on narrow grid cells', &
            group='forcad_raster',res=matching_grid_shades(lighting),expected=.true.)
        ti=ti+1
        lighting%light%point=.true.
        lighting%light%position=[real(real64)::14,12,4]
        lighting%light%range=3
        call ut%test(ti)%check(name='Point lighting matches precomputed shaded colors and depths in every raster band', &
            group='forcad_raster',res=matching_grid_shades(lighting),expected=.true.)
        ti=ti+1
    end subroutine check_grid_lighting

    logical function matching_grid_shades(lighting) result(ok)
        use forcad_raster, only: face_raster,raster_sample_counts,grid_lighting,render_grid,shade_grid_colors
        use, intrinsic :: iso_fortran_env, only: int64
        type(grid_lighting),intent(in) :: lighting
        integer(int64) :: ticks(2)
        type(face_raster) :: reference,band
        integer,parameter :: width=257,height=13
        real(real64) :: grid(3,width*height)
        real(real64),allocatable :: colors(:,:)
        integer(int32) :: pixels(12),expected(12)
        integer :: i,j,lane,x,y,step

        do j=1,height
            do i=1,width
                grid(:,i+(j-1)*width)=[4.0_real64+i/16.0_real64,8.0_real64+j, &
                    sin(i*0.19_real64)*cos(j*0.4_real64)]
            end do
        end do
        call shade_grid_colors(grid,[width,height],lighting,colors)
        ok=.true.
        do lane=1,size(raster_sample_counts)
            do step=1,2
                call reference%initialize(12*step,7*step,5,9,pixel_step=step,sample_count=raster_sample_counts(lane))
                call reference%cover_full_frame()
                call reference%shaded_grid(grid,colors,width)
                call band%initialize(12*step,7*step,5,9,pixel_step=step,rows=[2,5],sample_count=raster_sample_counts(lane))
                call band%cover_full_frame()
                if(step==1)then
                    call render_grid(band,grid,width,rows=[2,5],lighting=lighting)
                else
                    ticks=[3_int64,7_int64]
                    call render_grid(band,grid,width,rows=[2,5],lighting=lighting,ticks=ticks)
                    ok=ok.and.all(ticks>=[3_int64,7_int64])
                end if
                do y=2,5
                    call reference%resolve_row(y,expected)
                    call band%resolve_row(y-1,pixels)
                    ok=ok.and.all(pixels==expected).and.any(expected/=0)
                    do x=1,12
                        ok=ok.and.reference%depth_at(5.5_real64+(x-1)*step,9.5_real64+(y-1)*step)== &
                            band%depth_at(5.5_real64+(x-1)*step,9.5_real64+(y-1)*step)
                    end do
                end do
            end do
        end do
    end function matching_grid_shades

    subroutine check_surface_material(ut,ti)
        use forcad_raster, only: shade_sample_grid
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        real(real64),parameter :: zero=0.0_real64,one=1.0_real64,half=0.5_real64,tol=1.0e-9_real64
        real(real64),parameter :: base(3)=[real(real64)::0,5,200],tint(3)=[real(real64)::90,60,30]
        real(real64) :: grid(3,4),cad(3),key(3),normal(3)
        real(real64),allocatable :: colors(:,:),metal(:,:),matte(:,:)
        logical :: ok

        grid(1,:)=[0,1,0,1]
        grid(2,:)=[0,0,1,1]
        grid(3,:)=0
        colors=shade_sample_grid(grid,[2,2],one,base,tint,zero)
        cad=(0.56_real64+0.40_real64*0.808_real64+0.13_real64*0.54_real64)*base+24*0.948_real64**16
        call ut%test(ti)%check(name='An unassigned surface keeps the original CAD lighting',group='forcad_raster', &
            res=maxval(abs(colors-spread(cad,2,4)))<tol,expected=.true.)
        ti=ti+1

        ! Low and high sRGB channels exercise both transfer function branches.
        metal=shade_sample_grid(grid,[2,2],one,base,tint,zero,metallic=one)
        colors=shade_sample_grid(grid,[2,2],one,base,tint,zero,roughness=half)
        ok=maxval(abs(metal(:,1)-[0.005434844115_real64,4.514159218689_real64,158.180127528826_real64]))<tol
        ok=ok.and.maxval(abs(colors(:,1)-[52.416303910594_real64,53.693751334137_real64,172.072338729378_real64]))<tol
        call ut%test(ti)%check(name='Metal and dielectric response use linear light and independent channel defaults', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        colors=shade_sample_grid(grid,[2,2],one,base,tint,half,one,half)
        call ut%test(ti)%check(name='Selection tint is applied after material shading in display space',group='forcad_raster', &
            res=maxval(abs(colors-half*(metal+spread(tint,2,4))))<tol,expected=.true.)
        ti=ti+1

        ! Aim the normal at the key light half vector, where a mirror lobe peaks.
        key=[-0.38_real64,-0.45_real64,0.808_real64]
        normal=key/norm2(key)+[zero,zero,one]
        grid(3,:)=-(grid(1,:)*normal(1)+grid(2,:)*normal(2))/normal(3)
        metal=shade_sample_grid(grid,[2,2],one,base,tint,zero,one,zero)
        matte=shade_sample_grid(grid,[2,2],one,base,tint,zero,one,one)
        ok=all(ieee_is_finite(metal)).and.minval(metal)>=zero.and.maxval(metal)<=255
        call ut%test(ti)%check(name='At mirror alignment a polished surface has a bounded, brighter highlight',group='forcad_raster', &
            res=ok.and.all(metal(3,:)>matte(3,:)),expected=.true.)
        ti=ti+1

        grid=zero
        colors=shade_sample_grid(grid,[2,2],one,base,tint,zero,zero,zero)
        ok=all(ieee_is_finite(colors)).and.minval(colors)>=zero.and.maxval(colors)<=255
        call ut%test(ti)%check(name='Degenerate grid normals keep material shading finite',group='forcad_raster', &
            res=ok,expected=.true.)
        ti=ti+1
    end subroutine check_surface_material

    subroutine check_material_light(ut,ti)
        use forcad_raster, only: raster_light,grid_lighting,shade_grid_colors,face_raster,render_grid
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        real(real64),parameter :: zero=0.0_real64,one=1.0_real64,front(3)=[zero,zero,one]
        real(real64),parameter :: base(3)=[real(real64)::1,90,160]
        type(raster_light) :: light
        type(grid_lighting) :: lighting
        type(face_raster) :: buffer
        real(real64) :: grid(3,4),radiance(0:3)
        real(real64),allocatable :: reference(:,:),colors(:,:)
        integer(int32) :: pixel(2)
        integer :: i
        logical :: ok

        ok=light%valid()
        light=raster_light(-8*one,front,zero)
        ok=ok.and.light%valid()
        light%direction=huge(one)
        ok=ok.and..not.light%valid()
        light=raster_light(8*one,-front,8*one)
        ok=ok.and.light%valid()
        light%intensity=-one
        ok=ok.and..not.light%valid()
        light=raster_light(exposure=9*one)
        ok=ok.and..not.light%valid()
        light=raster_light(intensity=ieee_value(one,ieee_quiet_nan))
        call ut%test(ti)%check(name='Material lights require finite bounded settings and a unit direction', &
            group='forcad_raster',res=ok.and..not.light%valid(),expected=.true.)
        ti=ti+1

        grid(1,:)=[zero,one,zero,one]/2
        grid(2,:)=[zero,zero,one,one]/2
        grid(3,:)=2
        lighting=grid_lighting(one,base,base,zero)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        lighting%light=raster_light(8*one,front,8*one)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Exposure and key light changes leave unassigned CAD colors identical', &
            group='forcad_raster',res=all(colors==reference),expected=.true.)
        ti=ti+1

        ! Recover linear radiance from the dark red channel below the sRGB knee.
        lighting%metallic=one
        lighting%roughness=one
        do i=0,3
            lighting%light=raster_light(merge(one,zero,i==3),front,real(min(i,2),real64))
            call shade_grid_colors(grid,[2,2],lighting,colors)
            radiance(i)=colors(1,1)/(255*12.92_real64-colors(1,1))
        end do
        ok=radiance(0)>0.and.radiance(1)>radiance(0)
        ok=ok.and.abs(radiance(2)-2*radiance(1)+radiance(0))<1.0e-12_real64
        call ut%test(ti)%check(name='Intensity scales the key alone and one exposure stop doubles total linear light', &
            group='forcad_raster',res=ok.and.abs(radiance(3)-2*radiance(2))<1.0e-12_real64,expected=.true.)
        ti=ti+1

        lighting%roughness=zero
        lighting%light=raster_light(direction=front,intensity=zero)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        lighting%light=raster_light(direction=-front,intensity=8*one)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='A light opposite the viewer has a finite response with no front-facing highlight', &
            group='forcad_raster',res=all(ieee_is_finite(colors)).and.all(colors==reference),expected=.true.)
        ti=ti+1

        ! A half-pixel square covers four of the sixteen samples in this pixel.
        ok=.true.
        do i=1,2
            if(i==2)lighting%light%direction=front
            call buffer%initialize(1,1,sample_count=16)
            call render_grid(buffer,grid,2,lighting=lighting)
            call buffer%resolve_row(1,pixel(i:i))
            ok=ok.and.ibits(pixel(i),24,8)==64.and.buffer%depth_at(zero,zero)==2
        end do
        call ut%test(ti)%check(name='A subpixel mirror catches the key highlight without changing coverage or depth', &
            group='forcad_raster',res=ok.and.ibits(pixel(2),0,8)==64.and.ibits(pixel(1),0,8)<64,expected=.true.)
        ti=ti+1
    end subroutine check_material_light

    subroutine check_project_lights(ut,ti)
        use forcad_lights, only: light_source,prepared_lights,prepare_lights,same_source,light_point,light_spot, &
            light_rectangle,light_disk
        use forcad_raster, only: grid_lighting,shade_grid_colors
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(grid_lighting) :: lighting
        type(light_source) :: sources(2)
        type(prepared_lights),target :: prepared
        real(real64),parameter :: one=1.0_real64,zero=0.0_real64,tol=1.0e-10_real64
        real(real64),parameter :: front(3)=[zero,zero,one],base(3)=[real(real64)::180,180,180]
        real(real64) :: grid(3,4),single(3),point(3),warm(3)
        real(real64),allocatable :: reference(:,:),colors(:,:)
        integer,allocatable :: indices(:)
        integer :: kind
        logical :: valid,ok

        grid(1,:)=[0,1,0,1]
        grid(2,:)=[0,0,1,1]
        grid(3,:)=0
        lighting=grid_lighting(one,base,base,zero)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        sources(1)=light_source(intensity=zero)
        sources(2)=light_source(visible=.false.)
        call prepare_lights(sources,lighting%camera,one,prepared,valid)
        lighting%sources=>prepared
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Zero-power and hidden lights leave ordinary CAD shading unchanged', &
            group='forcad_lights',res=valid.and.prepared%count()==0.and.all(colors==reference),expected=.true.)
        ti=ti+1

        lighting%light%hdr=.true.
        call shade_grid_colors(grid,[2,2],lighting,reference)
        sources=light_source(direction=-2*front,intensity=20*one)
        call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        single=colors(:,1)-reference(:,1)
        ok=valid.and.all(single>one)
        call prepare_lights(sources,lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Two project sources add in linear HDR before exposure and tone mapping', &
            group='forcad_lights',res=ok.and.valid.and.maxval(abs(colors(:,1)-reference(:,1)-2*single))<tol,expected=.true.)
        ti=ti+1

        sources(1)=light_source(kind=light_point,position=front,intensity=20*one)
        call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        point=colors(:,1)-reference(:,1)
        ok=valid.and.maxval(abs(point-single))<tol
        sources(1)%position=2000*front
        call prepare_lights(sources(:1),lighting%camera,0.001_real64,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Candela and lux agree at one metre and 2000 mm gives one quarter the irradiance', &
            group='forcad_lights',res=ok.and.valid.and.maxval(abs(colors(:,1)-reference(:,1)-point/4))<tol,expected=.true.)
        ti=ti+1

        sources(1)=light_source(kind=light_spot,position=front,inner=20*one,outer=30*one,intensity=20*one)
        call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        ok=valid.and.maxval(abs(colors(:,1)-reference(:,1)-point))<tol.and.all(colors(:,2:)==reference(:,2:))
        sources(1)%outer=70
        call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Spot lights illuminate the axis and fade smoothly between cone half angles', &
            group='forcad_lights',res=ok.and.valid.and.all(colors(:,2)>reference(:,2)).and.all(colors(:,2)<colors(:,1)), &
            expected=.true.)
        ti=ti+1

        ok=.true.
        do kind=light_rectangle,light_disk
            sources(1)=light_source(kind=kind,position=front)
            call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
            call shade_grid_colors(grid,[2,2],lighting,colors)
            single=colors(:,1)-reference(:,1)
            ok=ok.and.valid.and.all(single>zero)
            sources(1)%position=1000*front
            sources(1)%width=1000
            sources(1)%height=1000
            call prepare_lights(sources(:1),lighting%camera,0.001_real64,prepared,valid)
            call shade_grid_colors(grid,[2,2],lighting,colors)
            ok=ok.and.valid.and.maxval(abs(colors(:,1)-reference(:,1)-single))<tol
            sources(1)%direction=front
            call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
            call shade_grid_colors(grid,[2,2],lighting,colors)
            ok=ok.and.valid.and.all(colors==reference)
        end do
        call ut%test(ti)%check(name='Rectangles and disks emit from one side and preserve luminance under unit changes', &
            group='forcad_lights',res=ok,expected=.true.)
        ti=ti+1

        sources(1)=light_source(temperature=2500*one,color=[zero,zero,one])
        call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        warm=colors(:,1)-reference(:,1)
        ok=valid.and.warm(1)>warm(2).and.warm(2)>warm(3)
        sources(1)%temperature=0
        call prepare_lights(sources(:1),lighting%camera,one,prepared,valid)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        ok=ok.and.valid.and.all(colors(1:2,:)==reference(1:2,:)).and.all(colors(3,:)>reference(3,:))
        call ut%test(ti)%check(name='Temperature replaces the linear RGB tint until the temperature is cleared', &
            group='forcad_lights',res=ok,expected=.true.)
        ti=ti+1

        sources(1)=light_source(kind=light_point,position=front,cutoff=2*one)
        sources(2)=sources(1)
        sources(2)%camera=.true.
        lighting%camera%center=[real(real64)::10,0,0]
        call prepare_lights(sources,lighting%camera,one,prepared,valid)
        call prepared%candidates(grid,lighting%camera,indices)
        ok=valid.and.allocated(indices).and..not.same_source(sources(1),sources(2))
        if(ok)ok=size(indices)==1.and.all(indices==2)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        ok=ok.and.all(colors(:,1)>reference(:,1))
        lighting%camera%center=0
        call prepare_lights(sources,lighting%camera,one,prepared,valid)
        single=colors(:,1)-reference(:,1)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Bounded world and camera lamps separate after target motion and recombine exactly', &
            group='forcad_lights',res=ok.and.valid.and.maxval(abs(colors(:,1)-reference(:,1)-2*single))<tol,expected=.true.)
        ti=ti+1

        sources(1)=light_source(kind=light_rectangle,up=front)
        ok=.not.sources(1)%valid()
        sources(1)=light_source(kind=light_spot,inner=60*one)
        ok=ok.and..not.sources(1)%valid()
        sources(1)=light_source(temperature=one)
        ok=ok.and..not.sources(1)%valid()
        sources(1)=light_source(width=ieee_value(one,ieee_quiet_nan))
        call prepare_lights(sources,lighting%camera,one,prepared,valid)
        ok=ok.and..not.valid.and.prepared%count()==0
        call prepare_lights(sources(2:),lighting%camera,zero,prepared,valid)
        call ut%test(ti)%check(name='Invalid source properties and model scales never install partial lighting', &
            group='forcad_lights',res=ok.and..not.valid.and.prepared%count()==0,expected=.true.)
        ti=ti+1

        sources(1)=light_source(kind=light_rectangle,width=1.0e120_real64,height=1.0e120_real64,intensity=1.0e120_real64)
        ok=.not.sources(1)%valid()
        sources(1)=light_source(intensity=huge(one),color=base)
        ok=ok.and..not.sources(1)%valid()
        sources(1)=light_source(kind=light_point,intensity=1.0e37_real64)
        ok=ok.and.sources(1)%valid(one).and..not.sources(1)%valid(0.001_real64)
        call prepare_lights(sources,lighting%camera,0.001_real64,prepared,valid)
        call ut%test(ti)%check(name='Source edits reject overflowing color, area and model-scale products before shading', &
            group='forcad_lights',res=ok.and..not.valid.and.prepared%count()==0,expected=.true.)
        ti=ti+1
    end subroutine check_project_lights

    subroutine check_point_light(ut,ti)
        use forcad_raster, only: raster_light,grid_lighting,shade_grid_colors
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(grid_lighting) :: lighting
        type(raster_light) :: light
        real(real64),parameter :: zero=0.0_real64,one=1.0_real64,front(3)=[zero,zero,one],tol=1.0e-10_real64
        real(real64),parameter :: base(3)=[real(real64)::135,180,90]
        real(real64) :: grid(3,4)
        real(real64),allocatable :: reference(:,:),colors(:,:)
        logical :: ok

        light=raster_light(point=.true.,position=3*front)
        ok=light%valid()
        light%range=zero
        ok=ok.and..not.light%valid()
        light%range=one
        light%position(1)=ieee_value(one,ieee_quiet_nan)
        call ut%test(ti)%check(name='Point sources require finite coordinates and a positive range', &
            group='forcad_raster',res=ok.and..not.light%valid(),expected=.true.)
        ti=ti+1

        grid(1,:)=[zero,one,zero,one]
        grid(2,:)=[zero,zero,one,one]
        grid(3,:)=2
        lighting=grid_lighting(one,base,base,zero)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        light=raster_light(point=.true.,position=3*front)
        lighting%light=light
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='A point source leaves unassigned CAD shading unchanged', &
            group='forcad_raster',res=all(colors==reference),expected=.true.)
        ti=ti+1

        lighting%roughness=0.7_real64
        lighting%light=raster_light(direction=front,intensity=0.5_real64)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        lighting%light=light
        call shade_grid_colors(grid,[2,2],lighting,colors)
        ok=all(abs(colors(:,1)-reference(:,1))<tol).and.all(colors(:,1)>colors(:,4))
        call ut%test(ti)%check(name='At one range the point key matches a half-strength directional key head-on', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        ! Zoom, translate the camera and move the light above the opposite corner.
        call move_alloc(colors,reference)
        lighting%scale=8
        grid(:2,:)=8*grid(:2,:)+20
        lighting%light%position=[real(real64)::28,28,3]
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Point illumination follows the source and uses model distances after zoom and pan', &
            group='forcad_raster',res=all(abs(colors-reference(:,4:1:-1))<tol),expected=.true.)
        ti=ti+1

        lighting%light=raster_light(intensity=zero)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        lighting%light=raster_light(point=.true.,position=grid(:,1))
        call shade_grid_colors(grid,[2,2],lighting,colors)
        ok=all(ieee_is_finite(colors)).and.all(colors==reference)
        lighting%light%position(3)=3
        lighting%light%range=tiny(one)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Coincidence and an extreme distance to range ratio retain the finite ambient and fill terms', &
            group='forcad_raster',res=ok.and.all(colors==reference),expected=.true.)
        ti=ti+1
    end subroutine check_point_light

    subroutine check_hdr_display(ut,ti)
        use forcad_raster, only: raster_light,display_input,display_color,transfer_srgb,transfer_linear, &
            grid_lighting,shade_grid_colors
        use forcad_texture, only: srgb_to_linear,linear_to_srgb
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        real(real64),parameter :: one=1.0_real64,zero=0.0_real64,tol=1.0e-12_real64
        real(real64),parameter :: gray(3)=0.18_real64,black(3)=zero,white(3)=255*one
        type(raster_light) :: light
        type(grid_lighting) :: lighting
        real(real64) :: input(3),grid(3,4),nan,encoded(0:255)
        real(real64),allocatable :: reference(:,:),colors(:,:)
        integer :: i
        logical :: ok

        encoded=[(real(i,real64),i=0,255)]
        ok=maxval(abs(linear_to_srgb(srgb_to_linear(encoded))-encoded))<tol
        ok=ok.and.abs(srgb_to_linear(127.5_real64)-0.214041140482233_real64)<tol
        light=raster_light(hdr=.true.,transfer=transfer_srgb,compression=zero)
        ok=ok.and.all(display_color(black,light)==zero)
        call ut%test(ti)%check(name='sRGB round trips every byte and encodes neutral 18 percent gray as 118', &
            group='forcad_raster',res=ok.and.all(nint(display_color(gray,light))==118),expected=.true.)
        ti=ti+1

        nan=ieee_value(one,ieee_quiet_nan)
        ok=all(ieee_is_finite(display_color([nan,zero,one],light)))
        light%compression=nan
        ok=ok.and..not.light%valid()
        light%compression=2
        ok=ok.and..not.light%valid()
        light%compression=one
        light%white_balance=[zero,one,8*one]
        ok=ok.and.light%valid()
        light%white_balance(1)=nan
        ok=ok.and..not.light%valid()
        light%white_balance(1)=-one
        ok=ok.and..not.light%valid()
        light%white_balance(1)=9
        ok=ok.and..not.light%valid()
        light%white_balance=one
        light%transfer=-1
        call ut%test(ti)%check(name='Display settings reject invalid gains, compression and transfer and contain nonfinite input', &
            group='forcad_raster',res=ok.and..not.light%valid(),expected=.true.)
        ti=ti+1

        light=raster_light(hdr=.true.,white_balance=[one,one/2,2*one],compression=0.5_real64,transfer=transfer_linear)
        input=display_input(gray,light)
        ok=maxval(abs(input-gray*light%white_balance))<tol
        light%exposure=one
        ok=ok.and.maxval(abs(display_input(gray,light)-2*input))<tol
        call ut%test(ti)%check(name='One exposure stop doubles white-balanced light before highlight compression', &
            group='forcad_raster',res=ok.and.maxval(abs(display_color(gray,light)-510*input/(1+input)))<tol,expected=.true.)
        ti=ti+1

        grid(1,:)=[0,1,0,1]
        grid(2,:)=[0,0,1,1]
        grid(3,:)=2
        lighting=grid_lighting(one,white,black,zero,metallic=one,roughness=zero)
        lighting%light=raster_light(hdr=.true.,direction=[zero,zero,one])
        call shade_grid_colors(grid,[2,2],lighting,reference)
        lighting%amount=one
        light%direction=lighting%light%direction
        lighting%light=light
        call shade_grid_colors(grid,[2,2],lighting,colors)
        ok=all(ieee_is_finite(colors)).and.minval(colors)>one
        call ut%test(ti)%check(name='Mirror radiance above one is independent of UI tint and display settings', &
            group='forcad_raster',res=ok.and.all(colors==reference),expected=.true.)
        ti=ti+1
    end subroutine check_hdr_display

    subroutine check_hdr_raster(ut,ti)
        use forcad_raster, only: raster_light,transfer_linear,transfer_srgb,face_raster,radiance_pixel,display_row,grid_lighting
        use forcad_texture, only: texture_quad,texture_binding,raster_texture,raster_mapping,bind_texture, &
            map_texture_quad,texture_color
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        real(real64),parameter :: one=1.0_real64,zero=0.0_real64,bright(3)=[real(real64)::4,2,1]
        type(face_raster) :: buffer
        type(raster_light) :: light
        type(radiance_pixel) :: row(1)
        type(grid_lighting) :: lighting
        type(texture_binding) :: binding
        type(texture_quad) :: quad
        type(raster_texture) :: image(1)
        real(real64) :: face(3,4),colors(3,4),sample(3)
        integer(int32) :: pixel(1),gradient(2)
        integer :: level
        logical :: ok

        face(1,:)=[0,1,1,0]
        face(2,:)=[0,0,1,1]
        face(3,:)=2
        colors=spread(bright,2,4)
        light=raster_light(hdr=.true.,compression=zero,transfer=transfer_linear)
        call buffer%initialize(1,1,sample_count=1,display=light)
        call buffer%shaded_quad(face,colors,255)
        call buffer%resolve_row(1,pixel,linear=row)
        ok=ibits(pixel(1),0,24)==int(z'FFFFFF',int32).and.buffer%depth_at(zero,zero)==2
        light%exposure=-3
        call display_row(row,light,pixel)
        ok=ok.and.ibits(pixel(1),0,24)==int(z'804020',int32)
        light%exposure=zero
        call display_row(row,light,pixel)
        call ut%test(ti)%check(name='A cached radiance row recovers clipped highlights without shading again', &
            group='forcad_raster',res=ok.and.ibits(pixel(1),0,24)==int(z'FFFFFF',int32),expected=.true.)
        ti=ti+1

        ! All four corners fit in the same integer bin, but their linear intensities differ.
        call buffer%initialize(2,1,sample_count=1,display=light)
        face(1,:)=[0,2,2,0]
        colors=spread([one,3*one,3*one,one]/8,1,3)
        call buffer%shaded_quad(face,colors,255)
        call buffer%resolve_row(1,gradient)
        ok=all(ibits(gradient,0,24)==[48,80]*65793)

        ! Adjacent white and black halves form a single pixel of half intensity before sRGB encoding.
        light%transfer=transfer_srgb
        call buffer%initialize(1,1,sample_count=16,display=light)
        face(1,:)=[zero,one/2,one/2,zero]
        colors=one
        call buffer%shaded_quad(face,colors,255)
        face(1,:)=face(1,:)+one/2
        colors=zero
        call buffer%shaded_quad(face,colors,255)
        call buffer%resolve_row(1,pixel)
        ok=ok.and.ibits(pixel(1),24,8)==255.and.ibits(pixel(1),0,24)==188*65793
        call ut%test(ti)%check(name='Interpolation and antialiasing resolve in linear light before display conversion', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        face(1,:)=[0,3,3,0]
        face(2,:)=[0,0,3,3]
        image(1)%pixels=reshape([0_int32,16777215_int32],[2,1])
        call image(1)%prepare()
        call bind_texture(binding,1,raster_mapping(),[2,2],highlight=bright)
        call map_texture_quad(binding,image,face,1,1,quad,level)
        sample=texture_color(quad,image(1)%pixels,[one/2,one/2],bright,linear_light=.true.)
        call ut%test(ti)%check(name='Texture filtering preserves bright linear light and leaves selection tint to the UI', &
            group='forcad_raster',res=level==0.and.all(sample==bright/2),expected=.true.)
        ti=ti+1

        ! Sample the middle of the image with 50 percent opacity. A missing texture would encode white.
        face(:2,:)=face(:2,:)-1
        colors=one
        call bind_texture(binding,1,raster_mapping(),[2,2])
        call buffer%initialize(1,1,sample_count=1,display=light)
        call buffer%shaded_quad(face,colors,128,texture=binding,base=1,images=image)
        call buffer%resolve_row(1,pixel)
        ok=ibits(pixel(1),24,8)==128.and.ibits(pixel(1),0,24)==94*65793
        call ut%test(ti)%check(name='Translucent HDR textures retain opacity and premultiply after display conversion', &
            group='forcad_raster',res=ok.and.buffer%depth_at(zero,zero)<zero,expected=.true.)
        ti=ti+1

        ! A half-strength red selection is a display annotation, not a light.
        call buffer%initialize(1,1,sample_count=4,display=light)
        lighting=grid_lighting(one,[one,one,one],[255*one,zero,zero],one/2,light=light)
        colors=0
        call buffer%shaded_quad(face,colors,255,lighting=lighting)
        call buffer%resolve_row(1,pixel,linear=row)
        ok=pixel(1)==int(z'FF800000',int32)
        light%white_balance=0
        light%exposure=8
        call display_row(row,light,pixel)
        call ut%test(ti)%check(name='Selection keeps its display color under exposure and white balance changes', &
            group='forcad_raster',res=ok.and.pixel(1)==int(z'FF800000',int32),expected=.true.)
        ti=ti+1

        ! Mix a translucent white layer over black before applying the output transfer.
        light=raster_light(hdr=.true.)
        call buffer%initialize(1,1,sample_count=1,display=light)
        call buffer%shaded_quad(face,colors,255)
        face(3,:)=3
        colors=1
        call buffer%shaded_quad(face,colors,128)
        call buffer%resolve_row(1,pixel)
        ok=pixel(1)==int(z'FFBCBCBC',int32).and.buffer%depth_at(zero,zero)==2
        call buffer%flat_quad(face,[17,90,201]*one,255)
        call buffer%resolve_row(1,pixel,linear=row)
        light%exposure=-8
        call display_row(row,light,pixel)
        call ut%test(ti)%check(name='HDR blends transparent light before transfer and leaves opaque mesh ink unchanged', &
            group='forcad_raster',res=ok.and.pixel(1)==int(z'FF115AC9',int32).and.buffer%depth_at(zero,zero)==3,expected=.true.)
        ti=ti+1
    end subroutine check_hdr_raster

    subroutine check_perspective(ut,ti)
        use forcad_camera, only: viewport_camera,project_view
        use forcad_raster, only: face_raster,projected_face_hit,grid_lighting,shade_grid_colors, &
            raster_texture,raster_mapping,texture_binding,bind_texture,projection_planar,render_grid
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_camera) :: camera
        type(face_raster) :: buffer
        type(grid_lighting) :: lighting
        type(raster_texture) :: image(1)
        type(texture_binding) :: binding
        type(raster_mapping) :: mapping
        real(real64),parameter :: mid=6.5_real64,near=2.5_real64,tol=1.0e-11_real64,white(3)=[255,255,255]
        real(real64) :: view(3,4),face(3,4),section(3,5),weight(4),w(5),depth,colors(3,4)
        real(real64),allocatable :: lit(:,:)
        integer(int32) :: pixels(32)
        integer :: i,x,y,covered
        real(real64) :: xy(2)
        logical :: hit,ok

        ! At the face center the true u and v are both 1/2. Ignoring perspective
        ! would put the same sample one third of the way along its bottom edge.
        camera%screen=near
        camera%scale=2
        camera%distance=10
        camera%near=2
        view(1,:)=[0,3,3,0]
        view(2,:)=[0,0,3,3]
        view(3,:)=[0,5,5,0]
        do i=1,4
            face(:,i)=project_view(camera,view(:,i))
        end do
        call projected_face_hit(face,[mid,mid],weight,depth,hit,camera)
        ok=hit.and.maxval(abs(weight-0.25_real64))<tol.and.abs(depth-near)<tol
        call buffer%initialize(32,32,1,1,sample_count=1,camera=camera)
        call buffer%flat_quad(face,white,255)
        call ut%test(ti)%check(name='Perspective face raster and picks recover the same model depth and weights', &
            group='forcad_raster',res=ok.and.abs(buffer%depth_at(mid,mid)-near)<tol,expected=.true.)
        ti=ti+1

        image(1)%pixels=reshape([16711680,65280,255,16777215],[2,2])
        call image(1)%prepare()
        colors=255
        ok=.true.
        do i=1,2
            if(i==2)then
                mapping%projection=projection_planar
                mapping%scale=3
                mapping%y=[0,-1,0]
            end if
            call bind_texture(binding,1,mapping,[2,2],camera=camera)
            call buffer%initialize(32,32,1,1,sample_count=1,camera=camera)
            call buffer%cover_full_frame()
            call render_grid(buffer,face(:,[1,2,4,3]),2,colors=colors,texture=binding,images=image)
            call buffer%resolve_row(6,pixels)
            ok=ok.and.pixels(6)==int(z'FFBCBCBC',int32)
        end do
        call ut%test(ti)%check(name='Perspective UV and spatial texture filtering agree at the model midpoint', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        section(:,:4)=face
        section(:,5)=0.5_real64*(face(:,1)+face(:,4))
        call buffer%initialize(32,32,sample_count=1,camera=camera)
        call buffer%section_polygon(section,white)
        call projected_face_hit(section,[mid,mid],w,depth,hit,camera)
        ok=hit.and.abs(depth-near)<tol.and.abs(buffer%depth_at(mid,mid)-depth)<tol
        call buffer%initialize(32,32,sample_count=1,camera=camera)
        call buffer%line(face(:,1),face(:,2),white,255,1.0_real64)
        call ut%test(ti)%check(name='Section fills and mesh edges interpolate perspective depth in model units', &
            group='forcad_raster',res=ok.and.abs(buffer%depth_at(mid,near)-near)<tol,expected=.true.)
        ti=ti+1

        ! Two vertices reach the eye plane. The clipped edge is at x=26.5.
        view(3,:)=[0,10,10,0]
        do i=1,4
            face(:,i)=project_view(camera,view(:,i))
        end do
        call projected_face_hit(face,[mid,mid],weight,depth,hit,camera)
        ok=hit.and.abs(depth-4)<tol
        call buffer%initialize(32,32,sample_count=1,camera=camera)
        call buffer%flat_quad(face,white,255)
        call projected_face_hit(face,[mid+21,mid],weight,depth,hit,camera)
        ok=ok.and..not.hit.and.abs(buffer%depth_at(mid,mid)-4)<tol.and.buffer%depth_at(mid+21,mid)<0
        call buffer%line(face(:,1),face(:,2),white,255,1.0_real64)
        call ut%test(ti)%check(name='Near clipping rejects hidden hits and strokes without losing the visible quad', &
            group='forcad_raster',res=ok.and.buffer%depth_at(mid+21,near)<0.and.abs(buffer%depth_at(mid,near)-4)<tol,expected=.true.)
        ti=ti+1

        view(3,:)=0
        do i=1,4
            face(:,i)=project_view(camera,view(:,i))
        end do
        lighting=grid_lighting(camera%scale,white,white,0.0_real64,metallic=1.0_real64,roughness=0.1_real64,camera=camera)
        lighting%light%direction=[0,0,1]
        lighting%light%hdr=.true.
        call shade_grid_colors(face(:,[1,2,4,3]),[2,2],lighting,lit)
        ok=all(lit(:,1)>lit(:,2))
        lighting%light%point=.true.
        lighting%light%position=project_view(camera,[0.0_real64,0.0_real64,5.0_real64])
        call shade_grid_colors(face(:,[1,2,4,3]),[2,2],lighting,lit)
        call ut%test(ti)%check(name='Perspective highlights follow the eye on both directional and point lit faces', &
            group='forcad_raster',res=ok.and.all(lit(:,1)>lit(:,2)),expected=.true.)
        ti=ti+1

        ! A tilted, warped strip crossing the near plane. Compare every
        ! subsample of a cropped band with the independent native pick path.
        camera%near=0.001_real64
        view(1,:)=[-6,9,10,-7]
        view(2,:)=[-2,7,9,-1]
        view(3,:)=[12,0,1,11]
        do i=1,4
            face(:,i)=project_view(camera,view(:,i))
        end do
        call buffer%initialize(64,48,3,5,pixel_step=2,rows=[2,18],sample_count=1,camera=camera)
        call render_grid(buffer,face(:,[1,2,4,3]),2,rows=[2,18],colors=colors)
        ok=.true.
        covered=0
        do y=2,18
            do x=1,32
                xy=[3+2*x-1,5+2*y-1]
                call projected_face_hit(face,xy,weight,depth,hit,camera)
                if(hit)then
                    covered=covered+1
                    ok=ok.and.abs(buffer%depth_at(xy(1),xy(2))-depth)<tol
                else
                    ok=ok.and.buffer%depth_at(xy(1),xy(2))<0
                end if
            end do
        end do
        call ut%test(ti)%check(name='Near-clipped perspective strips retain the exact picked coverage and depth', &
            group='forcad_raster',res=ok.and.covered>0.and.covered<32*17,expected=.true.)
        ti=ti+1
    end subroutine check_perspective

    subroutine check_surface_detail(ut,ti)
        use forcad_texture, only: surface_detail,detail_frame,prepare_detail,sample_detail,same_detail, &
            raster_texture,raster_mapping,bind_texture,map_texture_quad,texture_quad,texture_binding, &
            projection_planar,projection_box,projection_triplanar,projection_uvw,grayscale,srgb_to_linear
        use forcad_camera, only: viewport_camera,project_vertices,default_camera
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        use, intrinsic :: iso_fortran_env, only: dp=>real64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(surface_detail) :: detail,other
        type(detail_frame) :: frame
        type(raster_texture) :: image(1)
        type(texture_binding) :: binding
        type(texture_quad) :: pattern
        type(raster_mapping) :: mapping
        type(viewport_camera) :: camera
        real(dp),parameter :: mid(2)=[0.5_dp,0.5_dp],tol=1.0e-12_dp
        real(dp),parameter :: face(3,4)=reshape([0,0,0, 4,0,0, 4,4,0, 0,4,0],[3,4])
        real(dp) :: base(3),normal(3),tangent(3),roughness,metallic,opacity,emission(3),albedo(3)
        real(dp) :: world(3,6),points(3,6),expected(3),saved(3)
        integer :: status,level,i
        logical :: ok

        ok=detail%valid().and..not.detail%active().and.same_detail(detail,other)
        other%strength(1)=100
        ok=ok.and.other%valid().and..not.other%active().and..not.same_detail(detail,other)
        other%albedo=.false.
        ok=ok.and.other%active()
        other=surface_detail(specular=0.0_dp,anisotropy=1.0_dp,clearcoat=1.0_dp)
        call ut%test(ti)%check(name='Inactive map strengths persist and optical limits activate shading', &
            group='forcad_texture',res=ok.and.other%valid().and.other%active(),expected=.true.)
        ti=ti+1

        other=surface_detail(channel=[4,3,2,5,1,5])
        ok=other%valid().and.other%active()
        other%channel(6)=1
        ok=ok.and..not.other%valid()
        other%channel=[5,0,0,0,0,0]
        ok=ok.and..not.other%valid()
        other%channel=[0,0,0,6,0,0]
        ok=ok.and..not.other%valid()
        other=surface_detail(specular=-1.0_dp)
        ok=ok.and..not.other%valid()
        other=surface_detail(clearcoat=1.1_dp)
        ok=ok.and..not.other%valid()
        other=surface_detail()
        other%strength(2)=101
        ok=ok.and..not.other%valid()
        other%strength(2)=ieee_value(0.0_dp,ieee_quiet_nan)
        call ut%test(ti)%check(name='Detail validation rejects invalid channel types, scales and optical values', &
            group='forcad_texture',res=ok.and..not.other%valid(),expected=.true.)
        ti=ti+1

        base=[0,0,1]
        image(1)%pixels=reshape([int(z'4080C0',int32)],[1,1])
        call image(1)%prepare()
        detail=surface_detail(channel=[1,2,3,5,0,0],albedo=.false.)
        detail%strength(:4)=[2,1,2,4]
        call sample_at(face,mid)
        ok=abs(roughness-128.0_dp/255)<tol.and.abs(metallic-roughness)<tol.and.opacity==1.and.all(albedo==1)
        call ut%test(ti)%check(name='Raw RGB maps replace finish, multiply opacity and permit emission above one', &
            group='forcad_texture',res=ok.and.maxval(abs(emission-[256,512,768]/255.0_dp))<tol,expected=.true.)
        ti=ti+1

        detail=surface_detail(channel=[0,0,0,4,0,0])
        call sample_at(face,mid)
        expected=dot_product([0.2126_dp,0.7152_dp,0.0722_dp],[64,128,192]/255.0_dp)
        ok=maxval(abs(emission-expected))<tol.and.abs(albedo(2)-srgb_to_linear(128.0_dp))<tol
        call ut%test(ti)%check(name='Luminance uses data bytes while albedo decodes sRGB from the same image', &
            group='forcad_texture',res=ok.and.roughness==0.75_dp.and.metallic==0.25_dp,expected=.true.)
        ti=ti+1

        image(1)%pixels=reshape([0,16777215,16777215,0],[2,2])
        call image(1)%prepare()
        ok=.not.allocated(image(1)%mips(1)%data)
        call image(1)%prepare_data(status)
        if(status/=0)error stop 'Could not prepare numeric mips'
        call image(1)%prepare_data(status)
        ok=ok.and.status==0
        detail=surface_detail(channel=[1,0,0,0,0,0])
        call bind_texture(binding,1,mapping,[2,2])
        call map_texture_quad(binding,image,face,1,4,pattern,level)
        normal=base
        call prepare_detail(frame,face,camera)
        associate(mip=>image(1)%mips(1))
            call sample_detail(detail,frame,mid,normal,tangent,roughness,metallic,opacity,emission,albedo, &
                pattern,mip%pixels,mip%data)
        end associate
        ok=ok.and.level==1.and.abs(roughness-128.0_dp/255)<tol.and.abs(albedo(1)-srgb_to_linear(188.0_dp))<tol
        image(1)%pixels=reshape([0,255,0],[3,1])
        call image(1)%prepare()
        call image(1)%prepare_data()
        call ut%test(ti)%check(name='Lazy numeric mips average even and odd footprints independently of color', &
            group='forcad_texture',res=ok.and.all(image(1)%mips(2)%data==85),expected=.true.)
        ti=ti+1

        image(1)%pixels=reshape([grayscale(0.5_dp)],[1,1])
        call image(1)%prepare()
        call sample_at(face,mid,field=.true.)
        call ut%test(ti)%check(name='Baked scalar fields recover linear intensities for surface maps', &
            group='forcad_texture',res=abs(roughness-0.5_dp)<0.005_dp.and.roughness==albedo(1),expected=.true.)
        ti=ti+1

        detail=surface_detail(channel=[0,0,0,0,1,5])
        image(1)%pixels=int(z'8080FF',int32)
        call sample_at(face,mid)
        ok=all(normal==base).and.all(tangent==[1,0,0])
        image(1)%pixels=int(z'FFFFFF',int32)
        detail%strength(6)=0
        call sample_at(face,mid)
        call ut%test(ti)%check(name='Flat normal and constant height preserve the surface exactly at any strength', &
            group='forcad_texture',res=ok.and.all(normal==base),expected=.true.)
        ti=ti+1

        detail%strength(6)=1
        call sample_at(face(:,[2,1,4,3]),mid)
        ok=maxval(abs(normal-[-1,1,1]/sqrt(3.0_dp)))<tol.and.abs(dot_product(normal,tangent))<tol
        call sample_at(face(:,[4,3,2,1]),mid)
        call ut%test(ti)%check(name='Mirroring either native UV axis flips only its normal component', &
            group='forcad_texture',res=ok.and.maxval(abs(normal-[1,-1,1]/sqrt(3.0_dp)))<tol,expected=.true.)
        ti=ti+1

        call sample_at(face(:,[1,1,3,4]),0*mid)
        ok=all(normal==base).and.abs(norm2(tangent)-1)<tol.and.abs(dot_product(normal,tangent))<tol
        call sample_at(face(:,[1,1,1,1]),mid)
        call ut%test(ti)%check(name='Collapsed edges and cells leave the normal intact with a finite unit tangent', &
            group='forcad_texture',res=ok.and.all(normal==base).and.abs(norm2(tangent)-1)<tol,expected=.true.)
        ti=ti+1

        image(1)%pixels=reshape([255,255,0,0],[2,2])
        call image(1)%prepare()
        detail=surface_detail(channel=[0,0,0,0,3,0])
        detail%strength(5)=0.5_dp
        call sample_at(face,mid)
        ok=maxval(abs(normal-[0,-1,1]/sqrt(2.0_dp)))<tol
        mapping%rotation=90
        call sample_at(face,mid)
        call ut%test(ti)%check(name='Height slopes follow upward V and rotate with the texture axes', &
            group='forcad_texture',res=ok.and.maxval(abs(normal-[1,0,1]/sqrt(2.0_dp)))<tol,expected=.true.)
        ti=ti+1

        ! Adjacent faces with swapped and reversed directions meet along X=4.
        ! The rotated view gives their far corners different perspective weights.
        image(1)%pixels=reshape([int(z'FF80FF',int32)],[1,1])
        call image(1)%prepare()
        detail=surface_detail(channel=[0,0,0,0,0,5])
        world(:,:4)=face
        world(:,5:6)=face(:,2:3)
        world(1,5:6)=8
        camera%basis=reshape([3,0,-4, 0,-5,0, 4,0,3],[3,3])/5.0_dp
        camera%screen=[320,240]
        camera%scale=50
        camera%distance=10
        camera%near=0.01_dp
        call project_vertices(camera,world,points)
        base=camera%basis(:,3)
        expected=(base+camera%basis(:,1))/sqrt(2.0_dp)
        ok=.true.
        do i=projection_planar,projection_triplanar
            if(i/=projection_planar.and.i/=projection_box.and.i/=projection_triplanar)cycle
            mapping=raster_mapping(projection=i)
            call sample_at(points(:,:4),[1.0_dp,0.25_dp])
            saved=normal
            call sample_at(points(:,[3,2,5,6]),[0.75_dp,0.0_dp])
            ok=ok.and.maxval(abs(saved-normal))<tol.and.maxval(abs(normal-expected))<tol
        end do
        call ut%test(ti)%check(name='Projected normal maps agree across a swapped join in a rotated perspective view', &
            group='forcad_texture',res=ok,expected=.true.)
        ti=ti+1

        camera=default_camera
        base=[0,0,1]
        mapping=raster_mapping(projection=projection_uvw,repeat=.false.)
        image(1)%pixels=reshape([(255,i=1,24)],[12,2])
        image(1)%pixels(9:10,:)=0
        call image(1)%prepare()
        detail=surface_detail(channel=[0,0,0,0,3,0])
        call sample_at(face,[1.0_dp,0.5_dp],field=.true.)
        call ut%test(ti)%check(name='UVW height gradients never cross into the adjacent atlas face', &
            group='forcad_texture',res=all(normal==base),expected=.true.)
        ti=ti+1

    contains
        subroutine sample_at(quad,uv,field)
            real(dp),intent(in) :: quad(3,4),uv(2)
            logical,intent(in),optional :: field

            call bind_texture(binding,1,mapping,[2,2],camera=camera,field=field)
            call map_texture_quad(binding,image,quad,1,1,pattern,level)
            if(level/=0)error stop 'Expected base texture level'
            call prepare_detail(frame,quad,camera)
            normal=base
            roughness=0.75_dp
            metallic=0.25_dp
            call sample_detail(detail,frame,uv,normal,tangent,roughness,metallic,opacity,emission,albedo, &
                pattern,image(1)%pixels)
        end subroutine
    end subroutine check_surface_detail

    subroutine check_texture(ut,ti)
        use forcad_raster, only: raster_texture,raster_mapping,move_texture,texture_binding,bind_texture, &
            face_raster,render_grid,projection_planar
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(face_raster) :: buffer
        type(raster_texture) :: image(1)
        type(raster_texture) :: input
        type(raster_mapping) :: mapping
        type(texture_binding) :: texture
        integer(int32),parameter :: red=16711680,green=65280,blue=255,white=16777215
        integer(int32) :: reference(6,6),pixels(6)
        integer :: row,status
        real(real64) :: grid(3,4),refined(3,6),colors(3,6),basis(3,3),center(3)
        logical :: ok

        input%pixels=reshape([red,green,blue,white],[2,2])
        call input%prepare(status)
        call move_texture(input,image(1))
        ok=status==0.and.allocated(image(1)%mips).and..not.allocated(input%pixels).and.mapping%valid()
        mapping%scale(1)=0
        ok=ok.and..not.mapping%valid()
        mapping=raster_mapping(projection=projection_planar)
        mapping%y=mapping%x
        call ut%test(ti)%check(name='Texture preparation transfers all levels and rejects zero scales and parallel axes', &
            group='forcad_raster',res=ok.and..not.mapping%valid(),expected=.true.)
        ti=ti+1

        grid(1,:)=[0,6,0,6]
        grid(2,:)=[0,0,6,6]
        grid(3,:)=0
        colors=255
        mapping=raster_mapping(repeat=.false.)
        call bind_texture(texture,1,mapping,[2,2])
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,grid,2,colors=colors(:,:4),texture=texture,images=image)
        do row=1,6
            call buffer%resolve_row(row,reference(:,row))
        end do
        ok=all(ibits(reference([2,5],2),0,24)==[blue,white]).and.all(ibits(reference([2,5],5),0,24)==[red,green])
        call ut%test(ti)%check(name='Native face UV starts at the lower left and samples the image within one quad', &
            group='forcad_raster',res=ok.and.buffer%depth_at(1.5_real64,4.5_real64)==0,expected=.true.)
        ti=ti+1

        ! Navigation has retained columns 1, 3 and 4 of a four-column source grid.
        refined(1,:)=[0,4,6,0,4,6]
        refined(2,:)=[0,0,0,6,6,6]
        refined(3,:)=0
        call bind_texture(texture,1,mapping,[3,2],[4,2])
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,refined,3,colors=colors,texture=texture,images=image)
        ok=.true.
        do row=1,6
            call buffer%resolve_row(row,pixels)
            ok=ok.and.all(pixels==reference(:,row))
        end do
        call ut%test(ti)%check(name='Decimated display grids retain the original UV coordinates across quad edges', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        mapping%projection=projection_planar
        mapping%origin=[7,8,9]
        mapping%x=[0.6_real64,0.0_real64,0.8_real64]
        mapping%scale=3
        basis(1,:)=mapping%x
        basis(2,:)=mapping%y
        basis(3,:)=[-0.8_real64,0.0_real64,0.6_real64]
        center=mapping%origin+1.5_real64*(mapping%x+mapping%y)
        call bind_texture(texture,1,mapping,[2,2],center=center,basis=basis,screen=[3,3]*1.0_real64,scale=2.0_real64)
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,refined(:,[1,2,4,5]),2,colors=colors(:,:4),texture=texture,images=image)
        call render_grid(buffer,refined(:,[6,3,5,2]),2,colors=colors(:,:4),texture=texture,images=image)
        ok=.true.
        do row=1,6
            call buffer%resolve_row(row,pixels)
            ok=ok.and.all(pixels==reference(:,row))
        end do
        call ut%test(ti)%check(name='A tilted shared frame preserves texture scale and orientation across a swapped reversed join', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        mapping=raster_mapping(offset=[0.5_real64,0.0_real64])
        call bind_texture(texture,1,mapping,[2,2])
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,grid,2,colors=colors(:,:4),texture=texture,images=image)
        call buffer%resolve_row(2,pixels)
        ok=ibits(pixels(2),0,24)==white
        mapping%repeat=.false.
        call bind_texture(texture,1,mapping,[2,2])
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,grid,2,colors=colors(:,:4),texture=texture,images=image)
        call buffer%resolve_row(2,pixels)
        call ut%test(ti)%check(name='A shifted image wraps negative coordinates in repeat mode and clamps to the edge otherwise', &
            group='forcad_raster',res=ok.and.ibits(pixels(2),0,24)==blue,expected=.true.)
        ti=ti+1

        mapping=raster_mapping(rotation=90.0_real64)
        call bind_texture(texture,1,mapping,[2,2])
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,grid,2,colors=colors(:,:4),texture=texture,images=image)
        call buffer%resolve_row(2,pixels)
        call ut%test(ti)%check(name='Rotating the repeated texture counterclockwise maps the red corner to the lower left', &
            group='forcad_raster',res=ibits(pixels(2),0,24)==red,expected=.true.)
        ti=ti+1

        call buffer%initialize(6,6,sample_count=1)
        call buffer%shaded_quad(grid(:,[1,2,4,3]),colors(:,:4),128,texture=texture,base=1,images=image)
        call buffer%resolve_row(2,pixels)
        ok=ibits(pixels(2),24,8)==128.and.ibits(pixels(2),0,24)==shiftl(128,16)
        call ut%test(ti)%check(name='Translucent textures preserve premultiplied opacity and leave depth unchanged', &
            group='forcad_raster',res=ok.and.buffer%depth_at(1.5_real64,1.5_real64)<0,expected=.true.)
        ti=ti+1

        mapping=raster_mapping(scale=[0.01_real64,0.01_real64])
        call bind_texture(texture,1,mapping,[2,2])
        call buffer%initialize(6,6,sample_count=1)
        call render_grid(buffer,grid,2,colors=colors(:,:4),texture=texture,images=image)
        call buffer%resolve_row(2,pixels)
        call ut%test(ti)%check(name='Subpixel tiles converge to a stable mip average in linear light', &
            group='forcad_raster',res=all(ibits(pixels,0,24)==188*65793),expected=.true.)
        ti=ti+1
    end subroutine check_texture

    subroutine check_projections(ut,ti)
        use forcad_raster, only: raster_texture,raster_mapping,texture_binding,bind_texture,face_raster,render_grid, &
            projection_uv,projection_planar,projection_cylindrical,projection_spherical,projection_box,projection_triplanar, &
            projection_code,projection_name,projection_lengths,projection_uvw
        use forcad_texture, only: texture_quad,map_texture_quad,texture_color
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(face_raster) :: buffer
        type(raster_texture) :: image(1)
        type(raster_mapping) :: mapping
        type(texture_binding) :: texture
        type(texture_quad) :: quad
        integer(int32) :: reference(6,6),pixels(6)
        integer :: mode,row,level
        real(real64),parameter :: mid(2)=[0.5_real64,0.5_real64],light(3)=[255,255,255]
        real(real64),parameter :: red(3)=[255,0,0],green(3)=[0,255,0],blue(3)=[0,0,255]
        real(real64) :: grid(3,4),refined(3,6),basis(3,3),colors(3,6)
        logical :: ok

        image(1)%pixels=reshape([16711680,65280,255,16777215],[2,2])
        call image(1)%prepare()
        mapping%projection=projection_uvw+1
        ok=.not.mapping%valid().and.projection_code('custom')==-1.and.projection_name(-1)==''
        do mode=projection_uv,projection_uvw
            ok=ok.and.projection_code(projection_name(mode))==mode
            ok=ok.and.all(projection_lengths(mode).eqv.[mode==projection_planar.or.mode==projection_box.or. &
                mode==projection_triplanar,mode/=projection_uv.and.mode/=projection_spherical.and.mode/=projection_uvw])
        end do
        call ut%test(ti)%check(name='Projection names round trip and only physical tile axes use model units', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        ! A narrow quad straddles the +X seam. Its angular width is much less than one texel.
        grid(1,:)=[1,3,3,1]
        grid(2,:)=[-1,-1,1,1]*0.01_real64
        grid(3,:)=0
        ok=.true.
        do mode=projection_cylindrical,projection_spherical
            mapping=raster_mapping(projection=mode,repeat=.false.)
            if(mode==projection_spherical)mapping%offset(2)=0.5_real64
            call project()
            ok=ok.and.level==0.and.all(sample([0.5_real64,0.25_real64])==light).and. &
                all(sample([0.5_real64,0.75_real64])==blue)
            mapping%repeat=.true.
            mapping%offset(2)=mapping%offset(2)-0.25_real64
            call project()
            ok=ok.and.level==0.and.all(sample(mid)==[188,188,255])
            mapping%scale(1)=0.01_real64
            call project()
            ok=ok.and.level==1
        end do
        call ut%test(ti)%check(name='Longitude wraps at +X and filters the short arc across the seam before scaling', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        mapping=raster_mapping(projection=projection_spherical,repeat=.false.)
        grid(1,:)=[-8,8,8,-8]
        grid(2,:)=[-8,-8,8,8]
        grid(3,:)=4
        call project()
        ok=level==0.and.all(sample(mid)==red).and.all(sample([0.5_real64,0.25_real64])==green).and. &
            all(sample([0.5_real64,0.75_real64])==red)
        grid(3,:)=-4
        call project()
        ok=ok.and.all(sample(mid)==blue)
        grid(3,:)=0
        call project()
        call ut%test(ti)%check(name='Spherical latitude and longitude remain defined at both poles and the origin', &
            group='forcad_raster',res=ok.and.all(sample(mid)==[188,0,188]),expected=.true.)
        ti=ti+1

        ! The midpoint is at local (0,1,1). A quarter turn and a quarter height
        ! tile rotate to (0.25,-0.25), then translate to the blue texel center.
        mapping=raster_mapping(projection=projection_cylindrical,rotation=90.0_real64)
        mapping%origin=[7,8,9]
        mapping%x=[0.6_real64,0.0_real64,0.8_real64]
        mapping%scale=[1,4]
        mapping%offset(2)=-0.5_real64
        basis(1,:)=mapping%y
        basis(2,:)=[-0.8_real64,0.0_real64,0.6_real64]
        basis(3,:)=mapping%x
        grid(1,:)=[0,8,8,0]
        grid(2,:)=[0,0,8,8]
        call bind_texture(texture,1,mapping,[2,2],center=mapping%origin,basis=basis,screen=0*mid,scale=4.0_real64)
        call map_texture_quad(texture,image,grid,1,1,quad,level)
        call ut%test(ti)%check(name='Tilted cylindrical projection rotates turns and physical heights in tile space', &
            group='forcad_raster',res=level==0.and.all(sample(mid)==blue),expected=.true.)
        ti=ti+1

        ! Local midpoint (3,1,3) gives red on YZ, green on XZ and white on XY.
        mapping=raster_mapping(projection=projection_box)
        mapping%scale=4
        grid(1,:)=[1,5,5,1]
        grid(2,:)=[-1,-1,3,3]
        grid(3,:)=[0,6,6,0]
        call project()
        ok=level==0.and.all(sample(mid)==red)
        call map_texture_quad(texture,image,grid(:,[3,2,1,4]),1,1,quad,level)
        ok=ok.and.all(sample(mid)==red)
        grid(3,:)=[0,0,6,6]
        call project()
        ok=ok.and.all(sample(mid)==green)
        grid(3,:)=3
        call project()
        call ut%test(ti)%check(name='Box mapping uses the dominant frame normal and preserves orientation on reversed quads', &
            group='forcad_raster',res=ok.and.all(sample(mid)==light),expected=.true.)
        ti=ti+1

        ! At the center all three squared normal components agree. At (1/4,1/4)
        ! the warped quad is horizontal, with local XY=(2,0).
        mapping%projection=projection_triplanar
        mapping%repeat=.false.
        grid(3,:)=[3,-1,11,-1]
        call project()
        ok=level==0.and.all(sample(mid)==[213,213,156]).and.all(sample(mid/2)==[188,188,255])
        ! The same face in units small enough to overflow an unscaled cross product.
        basis=0
        basis(1,1)=1
        basis(2,2)=1
        basis(3,3)=1
        mapping%scale=4.0e200_real64
        grid(3,:)=grid(3,:)*1.0e200_real64
        call bind_texture(texture,1,mapping,[2,2],center=mapping%origin,basis=basis,screen=0*mid,scale=1.0e-200_real64)
        call map_texture_quad(texture,image,grid,1,1,quad,level)
        ok=ok.and.level==0.and.all(sample(mid)==[213,213,156])
        call ut%test(ti)%check(name='Triplanar filtering blends in linear light with the normal at the bilinear hit', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        refined(1,:)=[0,4,6,0,4,6]
        refined(2,:)=[0,0,0,6,6,6]
        refined(3,:)=0.5_real64*(refined(1,:)+refined(2,:))
        colors=255
        ok=.true.
        do mode=projection_cylindrical,projection_triplanar
            mapping=raster_mapping(projection=mode)
            mapping%origin=[3,3,3]
            where(projection_lengths(mode))mapping%scale=4
            call bind_texture(texture,1,mapping,[2,2])
            call buffer%initialize(6,6,sample_count=1)
            call render_grid(buffer,refined(:,[1,3,4,6]),2,colors=colors(:,:4),texture=texture,images=image)
            do row=1,6
                call buffer%resolve_row(row,reference(:,row))
            end do
            call bind_texture(texture,1,mapping,[3,2],[4,2])
            call buffer%initialize(6,6,sample_count=1)
            call render_grid(buffer,refined,3,colors=colors,texture=texture,images=image)
            do row=1,6
                call buffer%resolve_row(row,pixels)
                ok=ok.and.all(pixels==reference(:,row))
            end do
        end do
        call ut%test(ti)%check(name='Frame projections agree across coarse and decimated quads spanning the projection axis', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1
    contains
        subroutine project()
            call bind_texture(texture,1,mapping,[2,2])
            call map_texture_quad(texture,image,grid,1,1,quad,level)
        end subroutine

        pure function sample(uv) result(color)
            real(real64),intent(in) :: uv(2)
            real(real64) :: color(3)

            color=texture_color(quad,image(1)%pixels,uv,light)
        end function
    end subroutine check_projections

    subroutine check_patch_attachment(ut,ti)
        use forcad_utils, only: coordinate_frame
        use forcad_raster, only: raster_texture,raster_mapping,bind_texture,texture_binding,patch_texture_frame, &
            projection_planar,projection_triplanar,projection_uv,projection_uvw
        use forcad_texture, only: texture_quad,map_texture_quad,texture_color
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(coordinate_frame) :: fixed,placed,dragged
        type(raster_mapping) :: mapping
        type(raster_texture) :: image(1)
        type(texture_binding) :: binding
        type(texture_quad) :: quad
        real(real64) :: net(3,8),moved(3,8),rotation(3,3),grid(3,4),color(3),other(3)
        real(real64),parameter :: shift(3)=[13,-7,11],light(3)=[255,255,255]
        integer :: level,mode
        logical :: ok,valid

        net(:,:4)=reshape([0,0,0, 4,0,0, 0,4,0, 4,4,0],[3,4])
        net(:,5:)=net(:,:4)+spread([0,0,3],2,4)
        rotation=reshape([0,3,4, -5,0,0, 0,-4,3],[3,3])/5.0_real64
        moved=matmul(rotation,net)+spread(shift,2,8)
        call patch_texture_frame(net,[2,2,2],fixed,ok)
        call patch_texture_frame(moved,[2,2,2],placed,valid)
        call ut%test(ti)%check(name='Patch placement follows a translated and tilted volume',group='forcad_raster', &
            res=ok.and.valid.and.maxval(abs(placed%axes-rotation))<1.0e-12_real64.and.all(placed%origin==shift),expected=.true.)
        ti=ti+1
        call patch_texture_frame(net(:,:4),[2,2,1],dragged,ok,rotation)
        call ut%test(ti)%check(name='Live and committed texture axes agree',group='forcad_raster', &
            res=ok.and.maxval(abs(placed%axes-dragged%axes))<1.0e-12_real64,expected=.true.)
        ti=ti+1

        image(1)%pixels=reshape([16711680,65280,255,16777215],[2,2])
        call image(1)%prepare()
        mapping=raster_mapping(patch_local=.true.)
        call bind_texture(binding,1,mapping,[2,2])
        ok=mapping%projection==projection_uv.and..not.mapping%valid().and.binding%image==0
        mapping%projection=projection_uvw
        mapping%repeat=.false.
        ok=ok.and..not.mapping%valid()
        mapping%projection=projection_planar
        call bind_texture(binding,1,mapping,[2,2])
        mapping%origin=shift
        call ut%test(ti)%check(name='Patch attachment requires a spatial projection and a single frame',group='forcad_raster', &
            res=ok.and.binding%image==0.and..not.mapping%valid(),expected=.true.)
        ti=ti+1
        mapping%origin=0
        mapping%scale=6
        ok=.true.
        do mode=projection_planar,projection_triplanar
            mapping%projection=mode
            grid=net(:,[5,6,8,7])
            call bind_texture(binding,1,mapping,[2,2],attachment=fixed)
            call map_texture_quad(binding,image,grid,1,1,quad,level)
            color=texture_color(quad,image(1)%pixels,[0.25_real64,0.65_real64],light)
            grid=moved(:,[5,6,8,7])
            call bind_texture(binding,1,mapping,[2,2],attachment=placed)
            call map_texture_quad(binding,image,grid,1,1,quad,level)
            other=texture_color(quad,image(1)%pixels,[0.25_real64,0.65_real64],light)
            ok=ok.and.binding%image==1.and.maxval(abs(other-color))<1.0e-9_real64
        end do
        call ut%test(ti)%check(name='All spatial projections follow a rigid motion without changing color', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1
        net(:,2)=net(:,1)
        call patch_texture_frame(net,[2,2,2],placed,ok)
        call patch_texture_frame(net(:,:4),[2,2,1],fixed,valid)
        call ut%test(ti)%check(name='Collapsed corners use the next independent directions',group='forcad_raster', &
            res=ok.and.valid.and.placed%valid().and.fixed%valid(),expected=.true.)
        ti=ti+1
        net=0
        call patch_texture_frame(net,[2,2,2],placed,ok)
        call patch_texture_frame(net,[2,3,2],fixed,valid)
        call ut%test(ti)%check(name='Degenerate or incomplete nets cannot supply a patch frame',group='forcad_raster', &
            res=ok.or.valid,expected=.false.)
        ti=ti+1
    end subroutine check_patch_attachment

    subroutine check_shared_placement(ut,ti)
        use forcad_utils, only: coordinate_frame
        use forcad_raster, only: raster_texture,raster_mapping,bind_texture,texture_binding,patch_texture_frame,projection_planar
        use forcad_texture, only: texture_quad,map_texture_quad,texture_color
        use forcad_parameters, only: sample_field
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(raster_texture) :: image(1)
        type(texture_binding) :: binding
        type(texture_quad) :: left,right
        type(coordinate_frame) :: anchor
        type(raster_mapping) :: mapping
        real(real64) :: net(3,6),values(3,5),reference(3,5),t,other(3)
        real(real64),parameter :: light(3)=[255,255,255]
        integer :: i,pass,level
        logical :: ok,valid
        character(:),allocatable :: error

        allocate(image(1)%pixels(16,16))
        call sample_field('(u+v)/2',image(1)%pixels,error)
        if(len(error)>0)error stop error
        call image(1)%prepare()
        mapping=raster_mapping(projection=projection_planar,scale=[8.0_real64,5.0_real64],patch_local=.true.)
        net=reshape([0,0,0, 4,0,0, 0,4,0, 4,4,0, 8,4,0, 8,0,0],[3,6])
        ok=.true.
        do pass=1,2
            if(pass==2)then
                net=matmul(reshape([0,3,4, -5,0,0, 0,-4,3],[3,3])/5.0_real64,net)+spread([13,-7,11],2,6)
                ! Move only the far edge. The common edge and the shared anchor stay fixed.
                net(3,5:6)=net(3,5:6)+2
            end if
            call patch_texture_frame(net(:,:4),[2,2,1],anchor,valid)
            call bind_texture(binding,1,mapping,[2,2],attachment=anchor)
            if(.not.valid.or.binding%image/=1)error stop 'Invalid shared projection'
            call map_texture_quad(binding,image,net(:,[1,2,4,3]),1,1,left,level)
            call map_texture_quad(binding,image,net(:,[4,2,6,5]),1,1,right,level)
            do i=1,5
                t=(i-1)/4.0_real64
                values(:,i)=texture_color(left,image(1)%pixels,[1.0_real64,t],light)
                other=texture_color(right,image(1)%pixels,[1-t,0.0_real64],light)
                ok=ok.and.all(values(:,i)==other)
            end do
            if(pass==1)reference=values
        end do
        call ut%test(ti)%check(name='Projected field agrees on swapped and reversed patch edges',group='forcad_raster', &
            res=ok.and.values(1,1)<values(1,5),expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Shared tile stays in place during rigid motion and remote deformation', &
            group='forcad_raster',res=all(reference==values),expected=.true.)
        ti=ti+1
    end subroutine check_shared_placement

    subroutine check_volume_projection(ut,ti)
        use forcad_raster, only: raster_texture,raster_mapping,texture_binding,bind_texture,projection_uvw,valid_uvw_extent
        use forcad_texture, only: texture_quad,map_texture_quad,texture_color
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(raster_texture) :: image(1)
        type(raster_mapping) :: mapping
        type(texture_binding) :: texture
        type(texture_quad) :: quad
        real(real64),parameter :: white(3)=[255,255,255],lo(2)=[0,0],hi(2)=[1,1]
        real(real64) :: grid(3,4)
        integer :: side,col,row,level
        logical :: ok

        mapping=raster_mapping(projection=projection_uvw)
        ok=.not.mapping%valid().and.valid_uvw_extent([12,2]).and.valid_uvw_extent([6144,1024]).and. &
            .not.valid_uvw_extent([6,1]).and..not.valid_uvw_extent([18,3]).and..not.valid_uvw_extent([25,4])
        mapping%repeat=.false.
        mapping%offset(1)=1
        ok=ok.and..not.mapping%valid()
        mapping%offset=0
        call bind_texture(texture,1,mapping,[2,2],face=7)
        ok=ok.and.texture%image==0
        grid(1,:)=[0,6,6,0]
        grid(2,:)=[0,0,6,6]
        grid(3,:)=0
        call bind_texture(texture,1,mapping,[2,2])
        allocate(image(1)%pixels(4,4),source=0_int32)
        call image(1)%prepare()
        call map_texture_quad(texture,image,grid,1,1,quad,level)
        call ut%test(ti)%check(name='UVW fields require an unshifted, clamped six-face image and a valid face index', &
            group='forcad_raster',res=ok.and.level==-1,expected=.true.)
        ti=ti+1

        ! Red identifies the face. Green and blue encode its two varying coordinates.
        deallocate(image(1)%pixels)
        allocate(image(1)%pixels(24,4))
        do side=1,6
            do row=1,4
                do col=1,4
                    image(1)%pixels((side-1)*4+col,row)=shiftl(side*40,16)+shiftl((col-1)*85,8)+(4-row)*85
                end do
            end do
        end do
        call image(1)%prepare()
        call map_texture_quad(texture,image,grid,1,1,quad,level)
        ok=level==0.and.all(texture_color(quad,image(1)%pixels,lo,white)==[200,0,0])
        do side=1,6
            call bind_texture(texture,1,mapping,[2,2],face=side)
            call map_texture_quad(texture,image,grid,1,1,quad,level)
            ok=ok.and.level==0.and.all(texture_color(quad,image(1)%pixels,lo,white)==[40*side,0,0]).and. &
                all(texture_color(quad,image(1)%pixels,hi,white)==[40*side,255,255])
        end do
        call ut%test(ti)%check(name='UVW reaches both endpoints on each volume face and defaults to W min for surfaces', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        call bind_texture(texture,1,mapping,[3,2],[4,2],face=4)
        call map_texture_quad(texture,image,grid,2,1,quad,level)
        ok=level==0.and.all(texture_color(quad,image(1)%pixels,[0.0_real64,1.0_real64],white)==[160,170,255])
        call ut%test(ti)%check(name='Decimated volume grids keep the original column index and face orientation', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1

        ok=.true.
        do side=1,6
            call bind_texture(texture,1,mapping,[2,2],face=side)
            call map_texture_quad(texture,image,grid,1,4,quad,level)
            ok=ok.and.level==1.and.nint(texture_color_red(1,lo))==side*40.and.nint(texture_color_red(1,hi))==side*40
            call map_texture_quad(texture,image,grid,1,64,quad,level)
            ok=ok.and.level==2.and.nint(texture_color_red(2,lo))==side*40.and.nint(texture_color_red(2,hi))==side*40
        end do
        call ut%test(ti)%check(name='Filtered UVW levels isolate adjacent faces down to one texel per face', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1
    contains
        pure real(real64) function texture_color_red(mip,uv)
            integer,intent(in) :: mip
            real(real64),intent(in) :: uv(2)
            real(real64) :: rgb(3)

            rgb=texture_color(quad,image(1)%mips(mip)%pixels,uv,white)
            texture_color_red=rgb(1)
        end function
    end subroutine check_volume_projection

    subroutine draw_test_faces(buffer)
        use forcad_raster, only: face_raster
        type(face_raster),intent(inout) :: buffer
        real(real64) :: quad(3,4),cut(3,5),rgb(3)

        rgb=[180,90,45]
        quad(1,:)=[3,30,31,2]
        quad(2,:)=[6,9,24,26]
        quad(3,:)=[1,3,7,2]
        call buffer%flat_quad(quad,rgb,255)
        cut(1,:)=[5,10,19,17,9]
        cut(2,:)=[9,7,12,23,21]
        cut(3,:)=4
        call buffer%section_polygon(cut,2*rgb)
        call buffer%line([4,8,7]*1.0_real64,[29,24,6]*1.0_real64,rgb,185,1.5_real64)
    end subroutine draw_test_faces

    subroutine test_shadow_shading(ut,ti)
        use forcad_visibility, only: visibility_index,visibility_quad
        use forcad_lights, only: light_source,prepare_lights,prepared_lights,light_point,light_rectangle,light_disk
        use forcad_raster, only: face_raster,render_grid,grid_lighting,shade_grid_colors,mesh_shadow_color
        use forcad_raster, only: raster_sample_counts,raster_order,prepare_raster_order,group_visible_samples
        use forcad_raster, only: raster_texture,raster_mapping,texture_binding,bind_texture
        type(unit_tests),intent(inout) :: ut
        type(raster_order),allocatable :: order
        type(raster_texture) :: image(1)
        type(texture_binding) :: texture
        real(real64) :: cover(3,4),hidden(3,4)
        integer(int32) :: reference(9)
        integer,parameter :: band(2)=[4,6]
        integer :: samples
        integer,intent(inout) :: ti
        type(face_raster) :: buffer
        type(visibility_index),target :: scene
        type(visibility_quad),allocatable :: faces(:)
        type(prepared_lights),target :: sources
        type(light_source) :: lamp
        type(grid_lighting) :: lighting
        real(real64),parameter :: one=1.0_real64,zero=0.0_real64,base(3)=[real(real64)::140,140,140]
        real(real64) :: grid(3,4),floor_light(3),blocked(3),color(3)
        real(real64),allocatable :: rgb(:,:)
        integer(int32) :: pixels(9)
        integer :: kind
        logical :: ok,valid

        grid(1,:)=[0,9,0,9]
        grid(2,:)=[0,0,9,9]
        grid(3,:)=0
        allocate(faces(1))
        faces(1)%xyz(1,:)=[3,6,6,3]
        faces(1)%xyz(2,:)=[-3,-3,-6,-6]
        faces(1)%xyz(3,:)=1
        call scene%build(faces,ok)
        lamp=light_source(shadows=.true.)
        lighting=grid_lighting(one,base,base,zero,sources=sources,visibility=scene)
        call prepare_lights([lamp],lighting%camera,one,sources,valid)
        call buffer%initialize(9,9,multisample=.false.)
        call render_grid(buffer,grid,2,lighting=lighting)
        call buffer%resolve_row(5,pixels)
        call ut%test(ti)%check(name='A central shadow leaves the corners lit and does not change receiver depth', &
            group='forcad_lights',res=ok.and.valid.and.pixels(2)==pixels(8).and.pixels(2)/=pixels(5).and. &
            buffer%depth_at(4.5_real64,4.5_real64)==0,expected=.true.)
        ti=ti+1

        ! The foreground hides the original lighting sample at x=3.25.
        ! Other samples of the same pixel still show the lower receiver.
        call scene%take_faces(faces)
        faces(1)%xyz(1,:)=[3.5_real64,6*one,6*one,3.5_real64]
        call scene%build(faces,valid)
        cover=grid
        cover(1,[2,4])=3.5_real64
        cover(3,:)=2
        hidden=grid
        hidden(3,:)=-1
        image(1)%pixels=reshape([16711680,65280,255,16777215],[2,2])
        call image(1)%prepare()
        call bind_texture(texture,1,raster_mapping(),[2,2])
        ok=valid
        do samples=1,size(raster_sample_counts)
            call buffer%initialize(9,9,rows=band,sample_count=raster_sample_counts(samples))
            call buffer%cover_full_frame()
            call render_grid(buffer,hidden,2,band,lighting=lighting)
            call render_grid(buffer,grid,2,band,lighting=lighting,texture=texture,images=image)
            call render_grid(buffer,cover,2,band,lighting=lighting)
            call buffer%resolve_row(2,reference)
            call buffer%initialize(9,9,rows=band,sample_count=raster_sample_counts(samples))
            call buffer%cover_full_frame()
            call prepare_raster_order(buffer,order,band,3)
            order%index=1
            call render_grid(buffer,hidden,2,band,order,lighting)
            order%index=2
            call render_grid(buffer,grid,2,band,order,lighting,texture=texture,images=image)
            order%index=3
            call render_grid(buffer,cover,2,band,order,lighting)
            call group_visible_samples(order)
            ok=ok.and..not.order%pending(1).and.order%pending(2).and.order%pending(3)
            order%index=2
            call render_grid(buffer,grid,2,band,order,lighting,texture=texture,images=image)
            order%index=3
            call render_grid(buffer,cover,2,band,order,lighting)
            call buffer%resolve_row(2,pixels)
            ok=ok.and.all(pixels==reference).and..not.order%pending(2).and..not.order%pending(3)
            ok=ok.and.buffer%depth_at(2*one,4*one)==2.and.buffer%depth_at(5*one,4*one)==0
        end do
        call ut%test(ti)%check(name='Deferred shadows preserve partial coverage, texture and depth at every sample count', &
            group='forcad_raster',res=ok,expected=.true.)
        ti=ti+1
        call scene%take_faces(faces)
        faces(1)%xyz(1,:)=[3,6,6,3]
        call scene%build(faces,valid)

        grid(:2,:)=grid(:2,:)+4.5_real64
        lighting%light%hdr=.true.
        lamp=light_source(kind=light_point,position=[4.5_real64,-4.5_real64,2*one],shadows=.true.)
        call prepare_lights([lamp],lighting%camera,one,sources,valid)
        call shade_grid_colors(grid,[2,2],lighting,rgb)
        floor_light=rgb(:,1)
        lamp%casters=2
        call prepare_lights([lamp],lighting%camera,one,sources,valid)
        call shade_grid_colors(grid,[2,2],lighting,rgb)
        ok=valid.and.all(rgb(:,1)>floor_light)
        lamp%casters=1
        lamp%receivers=4
        call prepare_lights([lamp],lighting%camera,one,sources,valid)
        call shade_grid_colors(grid,[2,2],lighting,rgb)
        lighting%receiver=4
        color=mesh_shadow_color(grid(:,:1),base,lighting)
        call ut%test(ti)%check(name='Caster and receiver masks independently control surface and mesh visibility', &
            group='forcad_lights',res=ok.and.valid.and.all(rgb(:,1)>floor_light).and.all(color<base),expected=.true.)
        ti=ti+1

        lighting%receiver=2
        lamp%receivers=1
        do kind=light_rectangle,light_disk
            lamp%kind=kind
            lamp%samples=256
            lamp%width=one
            call prepare_lights([lamp],lighting%camera,one,sources,valid)
            call shade_grid_colors(grid,[2,2],lighting,rgb)
            ok=valid.and.all(rgb(:,1)==floor_light)
            lamp%width=10
            lamp%height=10
            call prepare_lights([lamp],lighting%camera,one,sources,valid)
            call shade_grid_colors(grid,[2,2],lighting,rgb)
            blocked=rgb(:,1)
            nullify(lighting%visibility)
            call shade_grid_colors(grid,[2,2],lighting,rgb)
            lighting%visibility=>scene
            call ut%test(ti)%check(name=merge('Rectangle','Disk     ',kind==light_rectangle)//' extent softens a hard shadow', &
                group='forcad_lights',res=ok.and.valid.and.all(blocked>floor_light).and.all(blocked<rgb(:,1)),expected=.true.)
            ti=ti+1
        end do
        lamp%samples=257
        ok=.not.lamp%valid()
        lamp%samples=1
        lamp%tolerance=-one
        ok=ok.and..not.lamp%valid()
        lamp%tolerance=zero
        lamp%casters=8
        call ut%test(ti)%check(name='Reject invalid shadow budgets, tolerances and masks', &
            group='forcad_lights',res=ok.and..not.lamp%valid(),expected=.true.)
        ti=ti+1
    end subroutine test_shadow_shading

    subroutine check_rgbe(ut,ti,output_dir)
        use, intrinsic :: iso_fortran_env, only: real32,int8,int64
        use forcad_rgbe, only: read_rgbe,write_rgbe,valid_radiance
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: output_dir
        character(*),parameter :: lf=achar(10),header='#?RADIANCE'//lf//'FORMAT=32-bit_rle_rgbe'//lf//lf
        real(real32),allocatable :: pixels(:,:,:)
        character(:),allocatable :: path,error
        integer(int64) :: needed
        integer :: unit,i,j,k
        logical :: ok

        path=output_dir//'panorama.hdr'
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'-Y 1 +X 8'//lf, int([2,2,0,8,-120,-64,8,1,2,3,4,5,6,7,8,-120,0,-120,-126],int8)
        close(unit)
        call read_rgbe(path,pixels,error)
        ok=len(error)==0.and.allocated(pixels)
        if(ok)ok=valid_radiance(pixels).and.all(shape(pixels)==[3,8,1])
        if(ok)ok=all(pixels(1,:,1)==192.5_real32/64).and.pixels(2,8,1)==8.5_real32/64
        call ut%test(ti)%check(name='RGBE decodes mixed literal and repeated channels above display white', &
            group='forcad_rgbe',res=ok,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'+Y 1 -X 2'//achar(13)//lf,int([0,0,0,0,-64,0,0,-126],int8)
        close(unit)
        call read_rgbe(path,pixels,error)
        ok=len(error)==0.and.allocated(pixels)
        if(ok)ok=pixels(1,1,1)>3.and.all(pixels(:,2,1)==0)
        call ut%test(ti)%check(name='Flat RGBE honors reversed scanlines and black pixels',group='forcad_rgbe', &
            res=ok,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'-Y 16 +X 8192'//lf
        do i=1,16
            write(unit)repeat(achar(0),4*8191),int([i,0,0,-126],int8)
        end do
        close(unit)
        call read_rgbe(path,pixels,error)
        ok=len(error)==0.and.allocated(pixels)
        if(ok)ok=all(pixels(1,8192,:)==[(real(i,real32)+0.5_real32,i=1,16)]/64)
        call ut%test(ti)%check(name='Wide RGBE rows cross the input buffer without losing pixels',group='forcad_rgbe', &
            res=ok,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'-Y 4096 +X 8192'//lf
        do j=1,4096
            write(unit)int([2,2,32,0],int8),((-1_int8,0_int8,k=1,64),-64_int8,0_int8,i=1,4)
        end do
        close(unit)
        call read_rgbe(path,pixels,error,max_work_bytes=1024_int64**2,required_bytes=needed)
        call ut%test(ti)%check(name='8K RGBE checks decoded storage against available bytes before allocating', &
            group='forcad_rgbe',res=needed>=384_int64*1024**2.and.len(error)>0.and..not.allocated(pixels),expected=.true.)
        ti=ti+1
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'-Y 1 +X 8'//lf,int([2,2,0,8,8,1,2],int8)
        close(unit)
        call read_rgbe(path,pixels,error)
        ok=len(error)>0.and..not.allocated(pixels)
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'-Y 1 +X 8'//lf,int([2,2,0,8,-119,0],int8)
        close(unit)
        call read_rgbe(path,pixels,error)
        ok=ok.and.len(error)>0.and..not.allocated(pixels)
        open(newunit=unit,file=path,status='replace',action='write',access='stream',form='unformatted')
        write(unit)header//'-Y 8192 +X 8192'//lf
        close(unit)
        call read_rgbe(path,pixels,error)
        call ut%test(ti)%check(name='Truncated, overrun and oversized HDR images leave no partial pixels', &
            group='forcad_rgbe',res=ok.and.len(error)>0.and..not.allocated(pixels),expected=.true.)
        ti=ti+1

        ! The writer requires a new file, independent of the malformed input above.
        path=output_dir//'roundtrip.hdr'
        allocate(pixels(3,8,2),source=0.0_real32)
        pixels(:,2,2)=[2.5_real32,1.25_real32,0.5_real32]
        call write_rgbe(path,pixels,ok)
        call read_rgbe(path,pixels,error)
        ok=ok.and.allocated(pixels).and.len(error)==0
        if(ok)ok=all(pixels(:,:,1)==0).and.maxval(abs(pixels(:,2,2)-[2.5_real32,1.25_real32,0.5_real32]))<0.01_real32
        call ut%test(ti)%check(name='RGBE output retains highlights and black above and below the display range', &
            group='forcad_rgbe',res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_sky_shading(ut,ti)
        use forcad_environment, only: environment_cache,environment_settings,prepare_environment
        use forcad_raster, only: grid_lighting,shade_grid_colors,environment_row
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(environment_cache),target :: sky
        type(environment_settings) :: settings
        type(grid_lighting) :: lighting
        real(real64) :: grid(3,4)
        real(real64),allocatable :: reference(:,:),colors(:,:)
        integer(int32) :: row(4)
        logical :: ok

        grid(1,:)=[0,1,0,1]
        grid(2,:)=[0,0,1,1]
        grid(3,:)=0
        lighting=grid_lighting(1.0_real64,[255,255,255]*1.0_real64,grid(:,1),0.0_real64)
        lighting%light%hdr=.true.
        call shade_grid_colors(grid,[2,2],lighting,reference)
        settings%enabled=.true.
        settings%background=.true.
        settings%zenith=[2,0,0]
        settings%ground=[0,0,1]
        call prepare_environment(settings,sky,ok)
        lighting%environment=>sky
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call environment_row(sky,lighting%camera,lighting%light,1,row)
        call ut%test(ti)%check(name='Orthographic sky looks down the camera axis and does not light a face by itself', &
            group='forcad_environment',res=ok.and.all(colors==reference).and.all(row==int(z'ff0000ff',int32)),expected=.true.)
        ti=ti+1
        settings%background=.false.
        settings%diffuse=.true.
        call prepare_environment(settings,sky,ok)
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Hidden sky can light a face from the opposite direction to the background', &
            group='forcad_environment',res=ok.and.all(colors(1,:)>reference(1,:)).and.all(colors(3,:)==reference(3,:)), &
            expected=.true.)
        ti=ti+1
        settings%diffuse=.false.
        settings%specular=.true.
        call prepare_environment(settings,sky,ok)
        lighting%roughness=0
        nullify(lighting%environment)
        call shade_grid_colors(grid,[2,2],lighting,reference)
        lighting%environment=>sky
        call shade_grid_colors(grid,[2,2],lighting,colors)
        call ut%test(ti)%check(name='Hidden sky can reflect with the material Fresnel response and no diffuse light', &
            group='forcad_environment',res=ok.and.all(abs(colors(1,:)-reference(1,:)-0.08_real64)<1e-10_real64).and. &
            all(colors(2:,:)==reference(2:,:)),expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_environment(ut,ti)
        use, intrinsic :: iso_fortran_env, only: real32,int64
        use forcad_environment, only: environment_cache,environment_settings,prepare_environment
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(environment_cache) :: cache
        type(environment_settings) :: settings
        real(real64),parameter :: x(3)=[1,0,0],y(3)=[0,1,0],z(3)=[0,0,1],tol=1.0e-6_real64
        real(real64) :: direct(3),rough(3),diffuse(3)
        real(real32) :: pixels(3,128,64)
        real(real32),allocatable :: wide(:,:,:)
        integer(int64) :: generation
        logical :: ok,small_disc

        settings%enabled=.true.
        settings%zenith=[3,6,9]
        call prepare_environment(settings,cache,ok)
        call ut%test(ti)%check(name='Lambert sky integration preserves the zenith gradient',group='forcad_environment', &
            res=ok.and.maxval(abs(cache%irradiance(z)-[2,4,6]))<tol.and.maxval(abs(cache%irradiance(-z)))<tol,expected=.true.)
        ti=ti+1

        settings%zenith=0
        settings%sun=.true.
        settings%direction=2*x
        settings%diameter=0.5_real64
        settings%sun_intensity=100000
        settings%rotation=90
        call prepare_environment(settings,cache,ok)
        direct=cache%sky(y)
        diffuse=cache%irradiance(y)
        small_disc=ok.and.all(direct>99999).and.all(diffuse>1.90_real64).and.all(diffuse<1.91_real64).and. &
            maxval(abs(cache%sky(x)))<tol.and.all(cache%irradiance(x)>0)
        settings%diameter=180
        call prepare_environment(settings,cache,ok)
        call ut%test(ti)%check(name='A rotating solar disc retains energy across the horizon',group='forcad_environment', &
            res=ok.and.small_disc.and.maxval(abs(cache%irradiance(x)-50000))<tol,expected=.true.)
        ti=ti+1

        settings%external_sun=.true.
        call prepare_environment(settings,cache,ok)
        call ut%test(ti)%check(name='Explicit sunlight keeps the visible disc without duplicate lighting', &
            group='forcad_environment',res=ok.and.all(cache%sky(y)>99999).and.maxval(abs(cache%irradiance(y)))<tol.and. &
            maxval(abs(cache%reflection(y,0.0_real64)))<tol,expected=.true.)
        ti=ti+1

        settings=environment_settings(enabled=.true.,intensity=2.0_real64)
        pixels=4.0_real32
        call prepare_environment(settings,cache,ok,pixels(:,:1,:1),1_int64)
        call ut%test(ti)%check(name='Constant HDR radiance is preserved across roughness and poles',group='forcad_environment', &
            res=ok.and.maxval(abs(cache%sky(-z)-8))<tol.and.maxval(abs(cache%irradiance(x)-8))<tol.and. &
            maxval(abs(cache%reflection(z,0.35_real64)-8))<tol,expected=.true.)
        ti=ti+1

        pixels=0.0_real32
        pixels(:,59:70,27:38)=20.0_real32
        pixels(:,1,:)=2.0_real32
        pixels(:,2:10,1)=3.0_real32
        call prepare_environment(settings,cache,ok,pixels,2_int64)
        generation=cache%generation
        direct=cache%reflection(x,0.0_real64)
        rough=cache%reflection(x,0.5_real64)
        diffuse=cache%irradiance(x)
        call ut%test(ti)%check(name='A bright lobe broadens with roughness and lights the facing hemisphere', &
            group='forcad_environment',res=ok.and.all(direct>rough).and.all(rough>diffuse).and.all(diffuse>0).and. &
            all(diffuse>cache%irradiance(-x)),expected=.true.)
        ti=ti+1

        call ut%test(ti)%check(name='Panorama wraps at the meridian and converges at the pole',group='forcad_environment', &
            res=maxval(abs(cache%sky(-x+1.0e-10_real64*y)-cache%sky(-x-1.0e-10_real64*y)))<tol.and. &
            maxval(abs(cache%sky(z+1.0e-10_real64*x)-cache%sky(z-1.0e-10_real64*x)))<tol,expected=.true.)
        ti=ti+1

        settings%rotation=90
        settings%intensity=1
        settings%background=.true.
        call prepare_environment(settings,cache,ok,pixels,2_int64)
        call ut%test(ti)%check(name='Rotation, gain and background visibility reuse filtered radiance', &
            group='forcad_environment',res=ok.and.cache%generation==generation.and.maxval(abs(cache%sky(y)-direct/2))<tol.and. &
            maxval(abs(cache%irradiance(y)-diffuse/2))<tol,expected=.true.)
        ti=ti+1

        pixels(1,1,1)=-1.0_real32
        call prepare_environment(settings,cache,ok,pixels,3_int64)
        call ut%test(ti)%check(name='Invalid replacement preserves the previous environment',group='forcad_environment', &
            res=.not.ok.and.cache%generation==generation.and.cache%bytes()>0,expected=.true.)
        ti=ti+1

        allocate(wide(3,4096,2),source=0.0_real32)
        wide(:,2048:2049,:)=4.0_real32
        settings=environment_settings(enabled=.true.)
        call prepare_environment(settings,cache,ok,wide,4_int64)
        call ut%test(ti)%check(name='A full-resolution panorama retains narrow highlights in a 4096-pixel map', &
            group='forcad_environment',res=ok.and.maxval(abs(cache%sky(x)-4))<tol,expected=.true.)
        ti=ti+1
        call prepare_environment(settings,cache,ok,wide,5_int64,max_work_bytes=230000_int64)
        generation=cache%generation
        if(ok)ok=maxval(abs(cache%sky(x)-2))<tol.and.cache%current(wide,5_int64)
        if(ok)call prepare_environment(settings,cache,ok,wide,5_int64,max_work_bytes=0_int64)
        call ut%test(ti)%check(name='Limited memory filters from the source once and keeps the original pixels', &
            group='forcad_environment',res=ok.and.cache%generation==generation.and.all(wide(:,2048,1)==4),expected=.true.)
        ti=ti+1
        call prepare_environment(settings,cache,ok,wide,6_int64,max_work_bytes=0_int64)
        call ut%test(ti)%check(name='Insufficient filter memory preserves the previous panorama',group='forcad_environment', &
            res=.not.ok.and.cache%current(wide,5_int64).and.cache%generation==generation,expected=.true.)
        ti=ti+1

        settings%enabled=.false.
        call prepare_environment(settings,cache,ok)
        call ut%test(ti)%check(name='Disabling the environment releases all cached pixels',group='forcad_environment', &
            res=ok.and.cache%bytes()==0,expected=.true.)
        ti=ti+1
    end subroutine check_environment

end module forcad_test_raster
