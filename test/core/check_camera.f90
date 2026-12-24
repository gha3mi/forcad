module forcad_test_camera
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use forunittest, only: unit_tests
    use forcad_camera, only: viewport_camera,camera_pose,field_of_view,focal_length,configure_perspective, &
        camera_ray,project_vertex,unproject_vertex,project_view,view_position,projection_weight,camera_visible, &
        projected_fraction,projected_bounds,clip_projected_segment,clip_projected_polygon,drag_in_frame
    implicit none
    private
    public :: run_camera_tests

contains

    subroutine run_camera_tests(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_camera) :: camera
        real(dp),parameter :: tol=1.0e-10_dp,up(3)=[0,0,1],world(3,3)=reshape([1,0,0,0,1,0,0,0,1],[3,3])
        real(dp) :: eye(3),target(3),point(3),p(3),q(3),a(3),b(3),o(3),ray(3),bounds(4),frac(2),dx(3)
        real(dp) :: distance,angle,quad(3,4),clipped(3,8),grid(3,12),scale
        integer :: i,n
        logical :: ok,valid

        target=[1,2,-3]
        eye=target+[3,4,12]
        camera%center=target
        camera%screen=[320,200]
        call camera_pose(eye,target,up,camera%basis,distance,valid)
        ok=valid.and.abs(distance-13)<tol.and.dot_product(-camera%basis(2,:),up)>0
        ok=ok.and.maxval(abs(matmul(camera%basis,transpose(camera%basis))-world))<tol
        call ut%test(ti)%check(name='A tilted eye and oblique up define an orthonormal view',group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        point=target+[2,-3,4]
        p=project_vertex(camera,point)
        call camera_ray(camera,p(:2),o,ray)
        ok=norm2(o+p(3)*ray-point)<tol.and.norm2(unproject_vertex(camera,p)-point)<tol
        call ut%test(ti)%check(name='Parallel rays preserve world depth',group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        angle=field_of_view(36.0_dp,50.0_dp)
        ok=abs(focal_length(36.0_dp,angle)-50)<tol.and.focal_length(36.0_dp,180.0_dp)==0
        call configure_perspective(camera,distance,640.0_dp,36.0_dp,50.0_dp,valid)
        ok=ok.and.valid.and.abs(camera%scale*distance-640*50.0_dp/36)<tol
        call ut%test(ti)%check(name='Sensor and focal length determine one horizontal angle',group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        p=project_vertex(camera,point)
        call camera_ray(camera,p(:2),o,ray)
        ok=norm2(o+p(3)*ray-point)<tol.and.norm2(unproject_vertex(camera,p)-point)<tol
        ok=ok.and.norm2(o+distance*ray-eye)<tol
        call ut%test(ti)%check(name='A perspective ray hits the source and eye at their depths',group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        do i=1,2
            dx=[5.0_dp,merge(-2,0,i==2)*1.0_dp,0.0_dp]
            q=project_vertex(camera,point+dx)
            call drag_in_frame(camera,world,point,q(:2)-p(:2),merge(1,4,i==1),0.18_dp,dx,valid)
            ok=ok.and.valid.and.abs(dx(1)-5)<tol.and.abs(dx(2)-merge(-2,0,i==2))<tol.and.dx(3)==0
        end do
        call ut%test(ti)%check(name='Axis and plane drag recover a dimensioned move away from the target', &
            group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        camera%near=1
        a=project_view(camera,[1.0_dp,0.0_dp,10.0_dp])
        b=project_view(camera,[3.0_dp,0.0_dp,14.0_dp])
        call clip_projected_segment(camera,a,b,valid,frac)
        ok=valid.and.maxval(abs(frac-[0.0_dp,0.5_dp]))<tol.and.camera_visible(camera,b(3))
        ok=ok.and.norm2(view_position(camera,b)-[2,0,12])<tol
        ok=ok.and.abs(projected_fraction(camera,a(3),b(3),0.5_dp)-0.75_dp)<tol
        call ut%test(ti)%check(name='Near clipping and interpolation preserve original segment fractions', &
            group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        quad(:,1)=a
        quad(:,2)=project_view(camera,[3.0_dp,0.0_dp,14.0_dp])
        quad(:,3)=project_view(camera,[3.0_dp,3.0_dp,14.0_dp])
        quad(:,4)=project_view(camera,[1.0_dp,3.0_dp,10.0_dp])
        call clip_projected_polygon(camera,quad,clipped,n)
        bounds=projected_bounds(camera,quad)
        ok=n==4.and.all(clipped(3,:n)<=12)
        ok=ok.and.all(minval(clipped(:2,:n),dim=2)>=bounds(:2)).and.all(maxval(clipped(:2,:n),dim=2)<=bounds(3:))
        quad(3,:)=14
        call clip_projected_polygon(camera,quad,clipped,n)
        bounds=projected_bounds(camera,quad)
        ok=ok.and.n==0.and.all(bounds(:2)>bounds(3:))
        call ut%test(ti)%check(name='Clipped polygon stays in conservative bounds and hidden faces disappear', &
            group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        ! Reaching the near plane does not make an off-axis patch visible.
        do i=1,4
            quad(:,i)=project_view(camera,[2.0_dp,-3.0_dp,real(8+2*i,dp)])
        end do
        grid=reshape(quad,shape(grid),pad=quad(:,1))
        bounds=projected_bounds(camera,grid)
        ok=bounds(1)>camera%screen(1).and.bounds(4)<camera%screen(2)
        do i=1,5
            p=project_view(camera,[2.0_dp,-3.0_dp,10.0_dp+0.5_dp*(i-1)])
            ok=ok.and.all(bounds(:2)<=p(:2)).and.all(p(:2)<=bounds(3:))
        end do
        call ut%test(ti)%check(name='A grid crossing the near plane stays on its own side of the optical axis', &
            group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        ! Clipping just the four edges misses this interior point at u=v=0.707.
        quad(:,1)=project_view(camera,[3.0_dp,0.0_dp,8.0_dp])
        quad(:,2)=project_view(camera,[0.0_dp,1.0_dp,8.0_dp])
        quad(:,3)=project_view(camera,[10.0_dp,0.0_dp,16.0_dp])
        quad(:,4)=project_view(camera,[0.0_dp,-1.0_dp,8.0_dp])
        bounds=projected_bounds(camera,quad)
        p=project_view(camera,[3*0.293_dp**2+10*0.707_dp**2,0.0_dp,8+8*0.707_dp**2])
        call clip_projected_polygon(camera,quad,clipped,n)
        ok=p(1)>maxval(clipped(1,:n)).and.p(1)<=bounds(3).and.camera_visible(camera,p(3))
        call ut%test(ti)%check(name='Near-plane bounds include the interior of a warped native quad', &
            group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        do i=-1,1
            scale=10.0_dp**(100*i)
            call configure_perspective(camera,scale,640.0_dp,36.0_dp,50.0_dp,valid)
            p=scale*[0.01_dp,-0.1_dp,0.5_dp]
            ok=ok.and.valid.and.norm2(view_position(camera,project_view(camera,p))/scale-p/scale)<tol
            ok=ok.and.abs(projection_weight(camera,p(3))-0.5_dp)<tol
        end do
        call ut%test(ti)%check(name='The lens preserves small and large model units',group='forcad_camera',res=ok,expected=.true.)
        ti=ti+1

        call camera_pose(eye,target,eye-target,camera%basis,distance,valid)
        ok=.not.valid
        call camera_pose(target,target,up,camera%basis,distance,valid)
        ok=ok.and..not.valid
        call configure_perspective(camera,3.0_dp,640.0_dp,36.0_dp,50.0_dp,valid,near=4.0_dp)
        call ut%test(ti)%check(name='Degenerate camera frames and invalid near planes are rejected', &
            group='forcad_camera',res=ok.and..not.valid,expected=.true.)
        ti=ti+1
    end subroutine
end module forcad_test_camera
