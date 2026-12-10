module benchmark_modeling
    use, intrinsic :: iso_fortran_env, only: real64
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume, nurbs_control_lattice, extrude, revolve, sweep, loft
    use benchmark_timing, only: measurement, checked_abs
    implicit none
    private
    public :: construction, evaluation, measures, edit_patch, fitting, projection, mesh, export_geometry, lattice_scope
    public :: volume_measure
    real(rk), parameter :: zero(3) = 0.0_rk, up(3) = [0.0_rk,0.0_rk,1.0_rk], pi = acos(-1.0_rk)
contains
    subroutine lattice_scope(name,scale,m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_control_lattice) :: lattice
        real(rk), allocatable :: source(:,:),reference(:,:),member(:,:),weights(:),baseline(:,:)
        logical, allocatable :: movable(:),pinned(:)
        character(:),allocatable :: problem
        integer,parameter :: member_rows=64
        integer :: n,first,last,i

        n=2048*scale
        first=n/2+1
        last=first+member_rows-1
        allocate(source(n,3),movable(n),pinned(n))
        do concurrent(i=1:n)
            source(i,:)=[real(i-1,rk)/real(n-1,rk),real(mod(i,17),rk)/16.0_rk,real(mod(i,13),rk)/12.0_rk]
            movable(i)=mod(i,5)/=0
            pinned(i)=mod(i,11)==0
        end do
        call lattice%fit(source,problem,movable=movable)
        if(len(problem)>0)error stop problem
        call lattice%volume%modify_Wc(1.7_rk,14)
        call lattice%grab_influence(source(first,:),0.8_rk,weights,problem)
        if(len(problem)>0)error stop problem
        baseline=lattice%volume%get_Xc()
        call lattice%move_grab(baseline,weights,[0.05_rk,0.0_rk,0.0_rk],problem)
        if(len(problem)>0)error stop problem

        if(name=='lattice-full')then
            call lattice%evaluate(member,problem,pinned(first:last),first=first,last=last)
            if(len(problem)>0)error stop problem
            m%work=count(movable)
            call m%start()
            call lattice%evaluate(reference,problem,pinned)
            call m%stop()
        else
            call lattice%evaluate(reference,problem,pinned)
            if(len(problem)>0)error stop problem
            m%work=count(movable(first:last))
            call m%start()
            call lattice%evaluate(member,problem,pinned(first:last),first=first,last=last)
            call m%stop()
        end if
        if(len(problem)>0)error stop problem
        m%tolerance=real(256.0_rk*epsilon(1.0_rk),real64)
        call m%check(real(maxval(abs(member-reference(first:last,:))),real64))
    end subroutine lattice_scope

    subroutine construction(name, m)
        character(*), intent(in) :: name
        type(measurement), intent(inout) :: m
        type(nurbs_curve) :: edge, sections(2)
        type(nurbs_surface) :: wall, ring
        type(nurbs_volume) :: solid
        real(rk) :: ends(2,3), point(3), expected(3)
        ends(1,:) = [2.0_rk,0.0_rk,0.0_rk]
        ends(2,:) = [2.0_rk,0.0_rk,3.0_rk]
        call edge%set(Xc=ends)
        select case(name)
        case('revolve')
            call m%start()
            wall = revolve(edge, axis_point=zero, axis_direction=up, angle=pi/2)
            call m%stop()
            expected = [0.0_rk,2.0_rk,3.0_rk]
            point = wall%cmp_Xg([1.0_rk,1.0_rk])
        case('extrude')
            call ring%set_ring(center=zero,radius1=1.0_rk,radius2=2.0_rk)
            call m%start()
            solid = extrude(ring,3*up)
            call m%stop()
            if (.not.solid%err%ok) error stop 'Extrusion failed'
            point = solid%cmp_Xg([0.35_rk,0.63_rk,1.0_rk])
            expected = ring%cmp_Xg([0.35_rk,0.63_rk])+3*up
        case('sweep')
            call sections(1)%set_circle(center=zero,radius=2.0_rk)
            call m%start()
            wall = sweep(edge,sections(1),origin=ends(1,:))
            call m%stop()
            expected = [-2.0_rk,0.0_rk,3.0_rk]
            point = wall%cmp_Xg([1.0_rk,0.5_rk])
        case('loft')
            call sections(1)%set_circle(center=zero,radius=2.0_rk)
            call sections(2)%set_circle(center=3*up,radius=1.0_rk)
            call m%start()
            wall = loft(sections)
            call m%stop()
            expected = [1.5_rk,0.0_rk,1.5_rk]
            point = wall%cmp_Xg([0.0_rk,0.5_rk])
        case default
            error stop 'Unknown construction'
        end select
        if (name/='extrude' .and. .not.wall%err%ok) error stop 'Surface construction failed'
        call m%check(real(maxval(checked_abs(point-expected)),real64))
    end subroutine

    subroutine evaluation(scale,m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_curve) :: circle
        type(nurbs_surface) :: panel
        type(nurbs_volume) :: block
        real(rk), allocatable :: uvw(:,:), arc(:,:), tangent(:,:), surface(:,:), sv(:,:), volume(:,:), vw(:,:)
        integer :: n,i
        n = 256*scale**2
        allocate(uvw(n,3))
        do i=1,n
            uvw(i,:) = (real(mod(i*[1,43,79],n),rk)+0.5_rk)/n
        end do
        call circle%set_circle(center=zero,radius=2.0_rk)
        call panel%set_tetragon(L=[2.0_rk,3.0_rk],nc=[2,2])
        call block%set_hexahedron(L=[2.0_rk,3.0_rk,4.0_rk],nc=[2,2,2])
        m%work=6*n
        call m%start()
        arc=circle%cmp_Xg(uvw(:,1))
        tangent=circle%cmp_Xg(uvw(:,1),order=1)
        surface=panel%cmp_Xg(uvw(:,1:2))
        sv=panel%cmp_Xg(uvw(:,1:2),order=[0,1])
        volume=block%cmp_Xg(uvw)
        vw=block%cmp_Xg(uvw,order=[0,0,1])
        call m%stop()
        do i=1,n
            call m%check(real(norm2(checked_abs(arc(i,:)))-2,real64))
            call m%check(real(dot_product(arc(i,:),tangent(i,:)),real64))
            call m%check(real(maxval(checked_abs(surface(i,:)-[2*uvw(i,1),3*uvw(i,2),0.0_rk])),real64))
            call m%check(real(maxval(checked_abs(sv(i,:)-[0.0_rk,3.0_rk,0.0_rk])),real64))
            call m%check(real(maxval(checked_abs(volume(i,:)-[2.0_rk,3.0_rk,4.0_rk]*uvw(i,:))),real64))
            call m%check(real(maxval(checked_abs(vw(i,:)-4*up)),real64))
        end do
    end subroutine

    subroutine measures(m)
        type(measurement), intent(inout) :: m
        type(nurbs_curve) :: circle
        type(nurbs_surface) :: ring
        type(nurbs_volume) :: solid
        real(rk) :: length,area,volume
        call circle%set_circle(center=zero,radius=2.0_rk)
        call ring%set_ring(center=zero,radius1=1.0_rk,radius2=2.0_rk)
        solid=extrude(ring,3*up)
        call m%start()
        call circle%cmp_length(length,ngauss=12)
        call ring%cmp_area(area,ngauss=[12,4])
        call solid%cmp_volume(volume,ngauss=[12,4,3])
        call m%stop()
        if (.not.(circle%err%ok.and.ring%err%ok.and.solid%err%ok)) error stop 'Measure failed'
        call m%check(real(maxval(checked_abs([length/(4*pi),area/(3*pi),volume/(9*pi)]-1)),real64))
    end subroutine

    subroutine volume_measure(scale,m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_surface) :: ring
        type(nurbs_volume) :: solid
        real(rk) :: volume

        call ring%set_ring(center=zero,radius1=1.0_rk,radius2=2.0_rk)
        if (.not.ring%err%ok) error stop 'Volume measure benchmark ring construction failed'
        solid=extrude(ring,3*up)
        if (.not.solid%err%ok) error stop 'Volume measure benchmark extrusion failed'
        call m%start()
        call solid%cmp_volume(volume,ngauss=[12,4,3]*scale)
        call m%stop()
        if (.not.solid%err%ok) error stop 'Volume measure benchmark integration failed'
        call m%check(real(checked_abs(volume/(9*pi)-1.0_rk),real64))
    end subroutine volume_measure

    subroutine edit_patch(name,scale,m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_volume) :: block,left,right
        type(nurbs_surface) :: section
        real(rk), allocatable :: values(:)
        real(rk) :: uvw(3),point(3)
        integer, allocatable :: copies(:),removed(:)
        integer :: i,d,reduced
        call block%set_hexahedron(L=[1.0_rk,1.0_rk,1.0_rk],nc=[3,3,3])
        values=[(real(i,rk)/(scale+1),i=1,scale)]
        copies=[(1,i=1,scale)]
        if (name=='refine') then
            call m%start()
            do d=1,2
                call block%elevate_degree(dir=d,t=1)
                if (.not.block%err%ok) error stop 'Elevation failed'
                call block%insert_knots(dir=d,Xth=values,r=copies)
                if (.not.block%err%ok) error stop 'Insertion failed'
            end do
            call m%stop()
        else if (name=='coarsen') then
            call block%elevate_degree(dir=1,t=1)
            call block%insert_knots(dir=1,Xth=values,r=copies)
            call m%start()
            call block%remove_knots(dir=1,Xth=values,r=copies,removed=removed)
            if (.not.block%err%ok.or.any(removed/=copies)) error stop 'Removal failed'
            call block%reduce_degree(dir=1,t=1,tol=1.0e-9_rk,reduced=reduced)
            call m%stop()
            if (.not.block%err%ok.or.reduced/=1) error stop 'Reduction failed'
        else
            call m%start()
            call block%split(dir=1,Xt=0.4_rk,left=left,right=right)
            section=block%slice(dir=1,Xt=0.4_rk)
            call m%stop()
            if (.not.(left%err%ok.and.right%err%ok.and.section%err%ok)) error stop 'Split or section failed'
        end if
        do i=0,20
            uvw=[real(i,rk)/20,real(mod(i,7),rk)/6,real(mod(i,9),rk)/8]
            if(name=='split-section') then
                uvw(1)=0.4_rk
                point=left%cmp_Xg(uvw)
                call m%check(real(maxval(checked_abs(point-right%cmp_Xg(uvw))),real64))
                call m%check(real(maxval(checked_abs(point-section%cmp_Xg(uvw(2:3)))),real64))
            else
                point=block%cmp_Xg(uvw)
            end if
            call m%check(real(maxval(checked_abs(point-uvw)),real64))
        end do
    end subroutine
    pure function fit_point(u,v,w,rational) result(point)
        real(rk), intent(in) :: u,v,w
        logical, intent(in) :: rational
        real(rk) :: point(3), x
        x=u
        if (rational) x=1.2_rk*u/(1+0.2_rk*u)
        point=[x+0.15_rk*v, v+0.04_rk*x, w+0.25_rk*x+0.15_rk*x*v]
    end function

    subroutine fitting(name,scale,m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        integer, parameter :: max_fit_iterations = 500
        integer :: dim,n,ny,nz,i,j,k,row
        logical :: rational
        real(rk), allocatable :: uvw(:,:), data(:,:)
        real(rk) :: u,v,w,point(3),ends(2,3)
        rational=index(name,'nurbs')>0
        dim=1
        if(index(name,'surface')>0) dim=2
        if(index(name,'volume')>0) dim=3
        n=4+2*scale
        ny=merge(n,1,dim>=2)
        nz=merge(n,1,dim==3)
        allocate(uvw(n*ny*nz,3),data(n*ny*nz,3))
        row=0
        do k=1,nz
            do j=1,ny
                do i=1,n
                    row=row+1
                    uvw(row,:)=real([i-1,j-1,k-1],rk)/(n-1)
                    data(row,:)=fit_point(uvw(row,1),uvw(row,2),uvw(row,3),rational)
                end do
            end do
        end do
        ends(1,:)=zero
        ends(2,:)=[1.0_rk,0.0_rk,0.0_rk]
        m%work=row
        m%tolerance=merge(2.0e-5_real64,1.0e-10_real64,rational)
        select case(dim)
        case(1)
            call curve%set(Xc=ends)
            call m%start()
            if(rational) then
                call curve%lsq_fit_nurbs(uvw(:,1),data,n,maxit=max_fit_iterations,tol=1.0e-11_rk)
            else
                call curve%lsq_fit_bspline(uvw(:,1),data,n)
            end if
            call m%stop()
            if(.not.curve%err%ok) error stop 'Curve fitting failed'
        case(2)
            call surface%set_tetragon(L=[1.0_rk,1.0_rk],nc=[2,2])
            call m%start()
            if(rational) then
                call surface%lsq_fit_nurbs(uvw(:,1:2),data,[n,n],maxit=max_fit_iterations,tol=1.0e-11_rk)
            else
                call surface%lsq_fit_bspline(uvw(:,1:2),data,[n,n])
            end if
            call m%stop()
            if(.not.surface%err%ok) error stop 'Surface fitting failed'
        case(3)
            call volume%set_hexahedron(L=[1.0_rk,1.0_rk,1.0_rk],nc=[2,2,2])
            call m%start()
            if(rational) then
                call volume%lsq_fit_nurbs(uvw,data,[n,n,n],maxit=max_fit_iterations,tol=1.0e-11_rk)
            else
                call volume%lsq_fit_bspline(uvw,data,[n,n,n])
            end if
            call m%stop()
            if(.not.volume%err%ok) error stop 'Volume fitting failed'
        case default
            error stop 'Invalid fitting dimension'
        end select
        do i=1,31
            u=(i-0.37_rk)/31
            v=merge((mod(11*i,31)+0.23_rk)/31,0.0_rk,dim>=2)
            w=merge((mod(17*i,31)+0.61_rk)/31,0.0_rk,dim==3)
            select case(dim)
            case(1)
                point=curve%cmp_Xg(u)
            case(2)
                point=surface%cmp_Xg([u,v])
            case(3)
                point=volume%cmp_Xg([u,v,w])
            case default
                error stop 'Invalid fitting dimension'
            end select
            call m%check(real(norm2(checked_abs(point-fit_point(u,v,w,rational))),real64))
        end do
    end subroutine

    subroutine projection(name,scale,m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: block
        integer :: id,i,n,j
        real(rk), allocatable :: query(:,:), result(:,:), expected(:,:)
        real(rk) :: uv(2), uvw(3),x,y
        real(rk) :: ends(2,3),angle
        type(nurbs_curve) :: edge
        real(rk), parameter :: parameter_tolerance = sqrt(epsilon(1.0_rk))/2
        integer, parameter :: intervals=32
        call surface%set_tetragon(L=[1.0_rk,1.0_rk],nc=[2,2])
        if(name=='project-surface') then
            m%tolerance=2*sqrt(epsilon(1.0_rk))
            ends(1,:)=[2.0_rk,0.0_rk,0.0_rk]
            ends(2,:)=[2.0_rk,0.0_rk,1.0_rk]
            call edge%set(Xc=ends)
            surface=revolve(edge,zero,up,pi/2)
        end if
        call surface%create(intervals+1,intervals+1)
        call block%set_hexahedron(L=[1.0_rk,1.0_rk,1.0_rk],nc=[2,2,2])
        n=16*scale**2
        allocate(query(3,n),result(3,n),expected(3,n))
        do i=1,n
            x=1.2_rk*(i-0.31_rk)/n-0.1_rk
            y=1.2_rk*(mod(7*i,n)+0.23_rk)/n-0.1_rk
            query(:,i)=[x,y,real(mod(i,7),rk)/5]
            expected(:,i)=max(0.0_rk,min(1.0_rk,query(:,i)))
            if(name/='locate-volume') expected(3,i)=0
            if(name=='project-surface') then
                angle=(i-0.31_rk)*pi/(2*n)
                expected(:,i)=[2*cos(angle),2*sin(angle),min(1.0_rk,max(0.0_rk,y))]
                query(:,i)=[2.2_rk*cos(angle),2.2_rk*sin(angle),y]
            end if
            if(name=='nearest-grid') expected(1:2,i)=real(nint(expected(1:2,i)*intervals),rk)/intervals
        end do
        m%work=n
        call m%start()
        do j=1,n
            select case(name)
            case('nearest-grid')
                call surface%nearest_point(query(:,j),result(:,j),uv,id)
            case('project-surface')
                call surface%nearest_point2(query(:,j),tol=parameter_tolerance,maxit=30,nearest_Xg=result(:,j),nearest_Xt=uv)
            case('locate-volume')
                call block%nearest_point2(query(:,j),tol=1.0e-12_rk,maxit=30,nearest_Xg=result(:,j),nearest_Xt=uvw)
            case default
                error stop 'Unknown projection'
            end select
        end do
        call m%stop()
        if (.not.(surface%err%ok.and.block%err%ok)) error stop 'Projection failed'
        do j=1,n
            call m%check(real(norm2(checked_abs(result(:,j)-expected(:,j))),real64))
        end do
    end subroutine

    subroutine mesh(scale,m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_surface) :: ring
        type(nurbs_volume) :: pipe
        real(rk), allocatable :: points(:,:)
        integer, allocatable :: cells(:,:)
        integer :: nu,nv,nw,i,j,k,id,expected(8),e
        real(rk) :: radial
        nu=12*scale
        nv=4*scale
        nw=3*scale
        call ring%set_ring(center=zero,radius1=1.0_rk,radius2=2.0_rk)
        pipe=extrude(ring,3*up)
        m%work=nu*nv*nw
        call m%start()
        call pipe%create(nu+1,nv+1,nw+1)
        points=pipe%get_Xg()
        cells=pipe%get_elem_Xg_vis()
        call m%stop()
        if (.not.pipe%err%ok.or.size(points,1)/=(nu+1)*(nv+1)*(nw+1)) error stop 'Invalid mesh nodes'
        if (any(shape(cells)/=[m%work,8])) error stop 'Invalid mesh dimensions'
        do k=0,nw
            do j=0,nv
                radial=1+real(j,rk)/nv
                do i=0,nu
                    id=1+i+(nu+1)*(j+(nv+1)*k)
                    call m%check(real(norm2(checked_abs(points(id,1:2)))-radial,real64))
                    call m%check(real(points(id,3)-3*real(k,rk)/nw,real64))
                    if(i==nu.or.j==nv.or.k==nw) cycle
                    e=1+i+nu*(j+nv*k)
                    expected(1:4)=id+[0,1,nu+1,nu+2]
                    expected(5:8)=expected(1:4)+(nu+1)*(nv+1)
                    if(any(cells(e,:)/=expected)) error stop 'Invalid hex connectivity'
                end do
            end do
        end do
    end subroutine

    subroutine export_geometry(name,scale,m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_curve) :: circle
        type(nurbs_volume) :: block
        character(:), allocatable :: path
        character(256) :: line
        integer :: unit,bytes,io
        logical :: marker
        if(name=='export-iges') then
            path='forcad-benchmark.igs'
            call circle%set_circle(center=zero,radius=2.0_rk)
        else
            path='forcad-benchmark.vtk'
            call block%set_hexahedron(L=[1.0_rk,1.0_rk,1.0_rk],nc=[2,2,2])
            call block%create(8*scale+1,8*scale+1,8*scale+1)
        end if
        open(newunit=unit,file=path,status='new',iostat=io)
        if(io/=0) error stop 'Cannot reserve benchmark export file in current directory'
        close(unit)
        call m%start()
        if(name=='export-iges') then
            call circle%export_iges(path)
        else
            call block%export_Xg(path,encoding='ascii')
        end if
        call m%stop()
        inquire(file=path,size=bytes)
        open(newunit=unit,file=path,status='old',action='read')
        marker=.false.
        do
            read(unit,'(a)',iostat=io) line
            if(io/=0) exit
            if(name=='export-iges') then
                if(line(73:73)=='T') marker=.true.
            else
                if(index(line,'UNSTRUCTURED_GRID')>0) marker=.true.
            end if
        end do
        close(unit,status='delete')
        if(.not.marker.or.bytes<=0) error stop 'Invalid exported file'
        m%work=bytes
    end subroutine
end module
