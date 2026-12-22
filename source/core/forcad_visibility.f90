! World-space visibility over native bilinear quads. The projection solver is
! shared with rasterization and picking, including both roots of a folded face.
module forcad_visibility
    use, intrinsic :: iso_fortran_env, only: dp=>real64,int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private

    public :: projected_quad,quad_map,cross2,quad_point,refract_ray,absorption_factor

    type,public :: visibility_quad
        real(dp) :: xyz(3,4)=0 !! World coordinates in perimeter order.
        integer :: kind=2,object=0,part=0,face=0,cell=0 !! 2 surface, 3 volume, 4 mesh
    end type

    type,public :: visibility_hit
        integer :: kind=0,object=0,part=0,face=0,cell=0 !! Kind zero indicates a miss.
        real(dp) :: distance=huge(1.0_dp),uv(2)=0
        real(dp) :: xyz(3,4)=0,normal(3)=0 !! World corners and unit normal in native winding.
        logical :: ambiguous=.false. !! A singular, tangent or conflicting boundary crossing.
    end type

    type :: bounds_node
        real(dp) :: lo(3)=0,hi(3)=0
        integer :: first=0,last=0,child=0,mask=0
    end type

    integer,parameter :: face_bytes=storage_size(visibility_quad())/8,node_bytes=storage_size(bounds_node())/8
    integer,parameter :: leaf_limit=6
    integer,parameter :: order_bytes=storage_size(0)/8
    public :: visibility_storage

    type,public :: visibility_index
        private
        type(visibility_quad),allocatable :: faces(:)
        type(bounds_node),allocatable :: nodes(:)
        integer,allocatable :: order(:)
        integer :: used=0
        real(dp) :: scale=0
    contains
        procedure :: build => build_index
        procedure :: refit => refit_index
        procedure :: take_faces
        procedure :: clear => clear_index
        procedure :: count => face_count
        procedure :: bytes => index_bytes
        procedure :: nearest => nearest_hit
        procedure :: blocked => is_blocked
    end type

    type :: projected_quad
        real(dp) :: origin(3),u(3),v(3),uv(3),a,det
    end type projected_quad

contains

    pure subroutine refract_ray(incident,normal,ratio,outgoing,fresnel,tir)
        !! Unit incident ray, either unit normal orientation and n_incident/n_transmitted.
        !! Return the reflected direction if the boundary admits no transmitted ray.
        real(dp),intent(in) :: incident(3),normal(3),ratio
        real(dp),intent(out) :: outgoing(3),fresnel
        logical,intent(out) :: tir
        real(dp) :: n(3),tangent(3),ci,ct,st,rs,rp

        outgoing=incident
        fresnel=0
        tir=.false.
        if(.not.all(ieee_is_finite([ratio,normal])))return
        if(ratio<=0.or.ratio==1)return
        if(maxval(abs(normal))<tiny(1.0_dp))return
        ci=dot_product(incident,normal)
        n=-sign(1.0_dp,ci)*normal
        ci=min(1.0_dp,abs(ci))
        tangent=incident+ci*n
        st=min(1.0_dp,norm2(tangent))
        if(ratio>1)then
            if(st>=1/ratio)then
                tir=.true.
                outgoing=incident+2*ci*n
                fresnel=1
                return
            end if
        end if
        st=min(1.0_dp,ratio*st)
        ct=sqrt((1-st)*(1+st))
        outgoing=ratio*tangent-ct*n
        ! Exact unpolarized dielectric reflectance, including grazing incidence.
        if(ci==0.or.ct==0)then
            fresnel=1
            return
        end if
        rs=(ratio*ci-ct)/(ratio*ci+ct)
        rp=(ci-ratio*ct)/(ci+ratio*ct)
        fresnel=0.5_dp*(rs*rs+rp*rp)
    end subroutine

    pure function absorption_factor(tint,distance,absorption_distance) result(factor)
        !! Beer-Lambert transmission. Tint is linear RGB after one absorption distance.
        real(dp),intent(in) :: tint(3),distance,absorption_distance
        real(dp) :: factor(3),lengths

        factor=1
        if(.not.all(ieee_is_finite([tint,distance,absorption_distance])))return
        if(distance<=0.or.absorption_distance<=0)return
        ! At this many lengths even the nearest tint below one has decayed to zero.
        lengths=distance/max(absorption_distance,distance*(epsilon(1.0_dp)/2048))
        factor=max(0.0_dp,min(1.0_dp,tint))
        where(factor>0.and.factor<1)factor=factor**lengths
    end function

    pure function quad_map(points) result(map)
        real(dp), intent(in) :: points(3,4)
        type(projected_quad) :: map

        map%origin=points(:,1)
        map%u=points(:,2)-points(:,1)
        map%v=points(:,4)-points(:,1)
        map%uv=points(:,3)-points(:,4)-map%u
        map%a=cross2(map%uv(:2),map%u(:2))
        map%det=cross2(map%u(:2),map%v(:2))
    end function quad_map

    pure real(dp) function cross2(a,b)
        real(dp),intent(in) :: a(2),b(2)
        cross2=a(1)*b(2)-a(2)*b(1)
    end function cross2

    pure subroutine quad_point(map,xy,uv,depth,hit,half_open,limit)
        real(dp),optional,intent(in) :: limit
        type(projected_quad),intent(in) :: map
        real(dp),intent(in) :: xy(2)
        real(dp),intent(out) :: uv(2),depth
        logical,intent(out) :: hit
        logical,intent(in) :: half_open
        real(dp),parameter :: tol=32*epsilon(1.0_dp)
        real(dp) :: r(2),b,c,discriminant,root,roots(2),u,v,d,h(2),jac
        integer :: i,n

        hit=.false.
        depth=-huge(1.0_dp)
        uv=0
        r=xy-map%origin(:2)
        b=cross2(r,map%uv(:2))-map%det
        c=cross2(r,map%v(:2))
        if(abs(map%a)<=tol*abs(b))then
            if(b==0)return
            roots(1)=-c/b
            n=1
        else
            discriminant=b*b-4*map%a*c
            if(discriminant< -tol*(b*b+abs(4*map%a*c)))return
            discriminant=max(0.0_dp,discriminant)
            root=-0.5_dp*(b+sign(sqrt(discriminant),b))
            if(root==0)then
                roots(1)=-b/(2*map%a)
                n=1
            else
                roots=[root/map%a,c/root]
                n=2
            end if
        end if
        do i=1,n
            u=roots(i)
            if(u< -tol.or.u>1+tol)cycle
            h=map%v(:2)+u*map%uv(:2)
            if(abs(h(1))>abs(h(2)))then
                v=(r(1)-u*map%u(1))/h(1)
            else
                if(h(2)==0)cycle
                v=(r(2)-u*map%u(2))/h(2)
            end if
            if(v< -tol.or.v>1+tol)cycle
            if(half_open.and.min(u,v,1-u,1-v)<=tol)then
                jac=cross2(map%u(:2)+v*map%uv(:2),h)
                if(u<=tol.and..not.owns_edge(-h,jac))cycle
                if(u>=1-tol.and..not.owns_edge(h,jac))cycle
                if(v<=tol.and..not.owns_edge(map%u(:2),jac))cycle
                if(v>=1-tol.and..not.owns_edge(-map%u(:2)-map%uv(:2),jac))cycle
            end if
            d=map%origin(3)+u*map%u(3)+v*(map%v(3)+u*map%uv(3))
            if(d<depth)cycle
            if(present(limit))then
                if(d>limit)cycle
            end if
            depth=d
            uv=max(0.0_dp,min(1.0_dp,[u,v]))
            hit=.true.
        end do
    end subroutine quad_point

    pure logical function owns_edge(tangent,jac)
        real(dp),intent(in) :: tangent(2),jac
        real(dp) :: delta(2)

        delta=sign(1.0_dp,jac)*tangent
        owns_edge=delta(2)>0.or.(delta(2)==0.and.delta(1)<0)
    end function owns_edge

    pure integer function face_count(self) result(n)
        class(visibility_index),intent(in) :: self
        n=0
        if(allocated(self%faces))n=size(self%faces)
    end function

    pure integer(int64) function node_capacity(n) result(nodes)
        integer(int64),intent(in) :: n
        integer(int64) :: width

        ! Balanced halves are either equal or differ by one face. At the
        ! last full level, only groups larger than the leaf limit split again.
        nodes=0
        if(n<=0)return
        width=1
        do while(n>2*leaf_limit*width)
            width=2*width
        end do
        nodes=2*(width+min(width,max(0_int64,n-leaf_limit*width)))-1
    end function

    pure integer(int64) function visibility_storage(n) result(bytes)
        !! Bytes required for n native quads, the permutation and the bounds tree.
        !! The two scratch keys per face are released before allocating the
        !! larger node array. The low 31 bits store the original face index.
        integer(int64),intent(in) :: n
        bytes=huge(bytes)
        if(n<0.or.n>=huge(0).or.n>int(z'7FFFFFFF',int64))return
        if(n>0)then
            if(huge(bytes)/n<face_bytes+order_bytes+node_bytes)return
        end if
        bytes=n*(face_bytes+order_bytes)+node_capacity(n)*node_bytes
    end function

    pure integer(int64) function index_bytes(self) result(bytes)
        !! Retained storage, including a partition awaiting a refit.
        class(visibility_index),intent(in) :: self
        bytes=0
        if(allocated(self%faces))bytes=size(self%faces,kind=int64)*face_bytes
        if(allocated(self%order))bytes=bytes+size(self%order,kind=int64)*order_bytes
        if(allocated(self%nodes))bytes=bytes+size(self%nodes,kind=int64)*node_bytes
    end function

    subroutine take_faces(self,quads)
        !! Transfer the native buffer to the caller for in-place editing.
        !! Queries miss until refit or build installs the replacement scene.
        class(visibility_index),intent(inout) :: self
        type(visibility_quad),allocatable,intent(out) :: quads(:)
        call move_alloc(self%faces,quads)
    end subroutine

    subroutine clear_index(self)
        class(visibility_index),intent(inout) :: self
        if(allocated(self%faces))deallocate(self%faces)
        if(allocated(self%nodes))deallocate(self%nodes)
        if(allocated(self%order))deallocate(self%order)
        self%used=0
        self%scale=0
    end subroutine

    pure logical function valid_face(q) result(valid)
        type(visibility_quad),intent(in) :: q
        valid=q%kind>=2.and.q%kind<=4.and.all(ieee_is_finite(q%xyz))
        if(valid)valid=maxval(abs(q%xyz))<huge(1.0_dp)/16
    end function

    subroutine build_index(self,quads,ok,allocation_status)
        !! Take ownership of a complete scene. The caller retains invalid input.
        class(visibility_index),intent(inout) :: self
        type(visibility_quad),allocatable,intent(inout) :: quads(:)
        logical,intent(out) :: ok
        integer,intent(out),optional :: allocation_status
        integer :: n,status
        logical :: valid

        call self%clear()
        ok=.false.
        if(present(allocation_status))allocation_status=0
        if(.not.allocated(quads))return
        if(lbound(quads,1)/=1)return
        if(visibility_storage(size(quads,kind=int64))==huge(0_int64))return
        n=size(quads)
        if(n>0)then
            allocate(self%order(n),stat=status)
            valid=.false.
            if(status==0)call spatial_order(quads,self%order,valid,status)
            if(valid)allocate(self%nodes(node_capacity(int(n,int64))),stat=status)
            if(.not.valid.or.status/=0)then
                if(present(allocation_status))allocation_status=status
                call self%clear()
                return
            end if
        end if
        call move_alloc(quads,self%faces)
        if(n>0)then
            self%used=1
            call split_node(self,1,1,n)
            self%scale=maxval(self%nodes(1)%hi-self%nodes(1)%lo)
        end if
        ok=.true.
    end subroutine

    subroutine enclose(node,faces,order)
        type(bounds_node),intent(inout) :: node
        type(visibility_quad),intent(in) :: faces(:)
        integer,intent(in) :: order(:)
        real(dp) :: margin(3)
        integer :: i

        node%lo=huge(1.0_dp)
        node%hi=-huge(1.0_dp)
        node%mask=0
        do i=node%first,node%last
            associate(q=>faces(order(i)))
                node%lo=min(node%lo,minval(q%xyz,dim=2))
                node%hi=max(node%hi,maxval(q%xyz,dim=2))
                node%mask=ibset(node%mask,q%kind-2)
            end associate
        end do
        ! A ray on a shared edge must enter both adjacent bounds after rounding.
        margin=16*epsilon(1.0_dp)*max(abs(node%lo),abs(node%hi))+tiny(1.0_dp)
        node%lo=node%lo-margin
        node%hi=node%hi+margin
    end subroutine

    pure integer function spread_bits(v) result(key)
        ! Interleave ten bits per coordinate to order cell centres along a Morton curve.
        integer,intent(in) :: v
        key=iand(ior(v,shiftl(v,16)),int(z'030000FF'))
        key=iand(ior(key,shiftl(key,8)),int(z'0300F00F'))
        key=iand(ior(key,shiftl(key,4)),int(z'030C30C3'))
        key=iand(ior(key,shiftl(key,2)),int(z'09249249'))
    end function

    subroutine spatial_order(faces,order,ok,status)
        type(visibility_quad),intent(in) :: faces(:)
        integer,intent(out) :: order(:),status
        logical,intent(out) :: ok
        integer(int64),allocatable :: keys(:),work(:)
        real(dp) :: lo(3),hi(3),span(3),center(3)
        integer :: i,n,xyz(3),code

        n=size(faces)
        ok=.false.
        status=0
        lo=huge(1.0_dp)
        hi=-lo
        do i=1,n
            if(.not.valid_face(faces(i)))return
            center=sum(faces(i)%xyz,dim=2)
            lo=min(lo,center)
            hi=max(hi,center)
        end do
        if(n<=leaf_limit.or.all(hi==lo))then
            do i=1,n
                order(i)=i
            end do
            ok=.true.
            return
        end if
        ! Release sorting space before allocating the larger tree. Only keys
        ! are quantized. Geometry, leaf bounds and intersections stay in real64.
        allocate(keys(n),stat=status)
        if(status==0)allocate(work(n),stat=status)
        if(status/=0)return
        span=max(hi-lo,tiny(1.0_dp))
        do i=1,n
            center=sum(faces(i)%xyz,dim=2)
            xyz=min(1023,int(((center-lo)/span)*1024))
            code=ior(ior(spread_bits(xyz(1)),shiftl(spread_bits(xyz(2)),1)),shiftl(spread_bits(xyz(3)),2))
            keys(i)=ior(shiftl(int(code,int64),32),int(i,int64))
        end do
        call radix_pass(keys,work,32)
        call radix_pass(work,keys,42)
        call radix_pass(keys,work,52)
        do i=1,n
            order(i)=int(ibits(work(i),0,31))
        end do
        ok=.true.
    end subroutine

    subroutine radix_pass(keys,sorted,bit)
        integer(int64),intent(in) :: keys(:)
        integer(int64),intent(out) :: sorted(:)
        integer,intent(in) :: bit
        integer :: i,k,offset(0:1023),next,total

        offset=0
        do i=1,size(keys)
            k=int(ibits(keys(i),bit,10))
            offset(k)=offset(k)+1
        end do
        total=0
        do k=0,1023
            next=total+offset(k)
            offset(k)=total
            total=next
        end do
        do i=1,size(keys)
            k=int(ibits(keys(i),bit,10))
            offset(k)=offset(k)+1
            sorted(offset(k))=keys(i)
        end do
    end subroutine

    pure subroutine combine_bounds(parent,left,right)
        type(bounds_node),intent(inout) :: parent
        type(bounds_node),intent(in) :: left,right

        parent%lo=min(left%lo,right%lo)
        parent%hi=max(left%hi,right%hi)
        parent%mask=ior(left%mask,right%mask)
    end subroutine

    recursive subroutine split_node(self,index,first,last)
        class(visibility_index),intent(inout) :: self
        integer,intent(in) :: index,first,last
        integer :: child,middle

        associate(node=>self%nodes(index))
            node%first=first
            node%last=last
            if(last-first<leaf_limit)then
                call enclose(node,self%faces,self%order)
                return
            end if
            child=self%used+1
            self%used=self%used+2
            node%child=child
            middle=first+(last-first+1)/2
            call split_node(self,child,first,middle-1)
            call split_node(self,child+1,middle,last)
            call combine_bounds(node,self%nodes(child),self%nodes(child+1))
        end associate
    end subroutine

    subroutine refit_index(self,quads,ok)
        !! An independent replacement must preserve face identities. After
        !! take_faces, rebuild every leaf and mask from the recycled buffer.
        class(visibility_index),intent(inout) :: self
        type(visibility_quad),allocatable,intent(inout) :: quads(:)
        logical,intent(out) :: ok
        integer :: i,j,k,child
        logical :: recycled

        ok=.false.
        if(.not.allocated(quads))return
        if(lbound(quads,1)/=1)return
        recycled=.not.allocated(self%faces)
        if(recycled)then
            if(.not.allocated(self%order))return
            if(size(quads,kind=int64)/=size(self%order))return
            do i=1,size(quads)
                if(.not.valid_face(quads(i)))return
            end do
        else
            if(size(quads,kind=int64)/=self%count())return
            do i=1,size(quads)
                associate(a=>self%faces(i),b=>quads(i))
                    if(.not.valid_face(b))return
                    if(a%kind/=b%kind.or.a%object/=b%object.or.a%part/=b%part.or.a%face/=b%face.or.a%cell/=b%cell)return
                end associate
            end do
        end if
        do i=self%used,1,-1
            associate(node=>self%nodes(i))
                child=node%child
                if(child>0)then
                    call combine_bounds(node,self%nodes(child),self%nodes(child+1))
                else if(recycled)then
                    call enclose(node,quads,self%order)
                else
                    do j=node%first,node%last
                        k=self%order(j)
                        if(any(quads(k)%xyz/=self%faces(k)%xyz))then
                            call enclose(node,quads,self%order)
                            exit
                        end if
                    end do
                end if
            end associate
        end do
        call move_alloc(quads,self%faces)
        if(self%used>0)self%scale=maxval(self%nodes(1)%hi-self%nodes(1)%lo)
        ok=.true.
    end subroutine

    pure logical function is_blocked(self,origin,ray,limit,mask,tolerance) result(blocked)
        !! Query the open segment from origin along a unit direction. No allocation.
        class(visibility_index),intent(in) :: self
        real(dp),intent(in) :: origin(3),ray(3),limit,tolerance
        integer,intent(in) :: mask
        call traverse(self,origin,ray,limit,mask,tolerance,blocked)
    end function

    pure subroutine nearest_hit(self,origin,ray,limit,mask,tolerance,hit)
        !! Return the closest positive intersection, including its native UV.
        !! Mask bits 0, 1 and 2 admit surfaces, volumes and meshes respectively.
        class(visibility_index),intent(in) :: self
        real(dp),intent(in) :: origin(3),ray(3),limit,tolerance
        integer,intent(in) :: mask
        type(visibility_hit),intent(out) :: hit
        logical :: found
        call traverse(self,origin,ray,limit,mask,tolerance,found,hit)
    end subroutine

    pure function quad_normal(xyz,uv) result(normal)
        !! Evaluate both bilinear derivatives at the hit. Scale each independently
        !! before crossing them to handle extreme model units and aspect ratios.
        real(dp),intent(in) :: xyz(3,4),uv(2)
        real(dp) :: normal(3),u(3),v(3),length

        u=(1-uv(2))*(xyz(:,2)-xyz(:,1))+uv(2)*(xyz(:,3)-xyz(:,4))
        v=(1-uv(1))*(xyz(:,4)-xyz(:,1))+uv(1)*(xyz(:,3)-xyz(:,2))
        u=u/max(tiny(1.0_dp),maxval(abs(u)))
        v=v/max(tiny(1.0_dp),maxval(abs(v)))
        normal=[u(2)*v(3)-u(3)*v(2),u(3)*v(1)-u(1)*v(3),u(1)*v(2)-u(2)*v(1)]
        length=norm2(normal)
        if(length>32*epsilon(1.0_dp))then
            normal=normal/length
        else
            normal=0
        end if
    end function

    pure subroutine record_hit(q,ray,uv,distance,roundoff,limit,hit,finish)
        type(visibility_quad),intent(in) :: q
        real(dp),intent(in) :: ray(3),uv(2),distance,roundoff,limit
        type(visibility_hit),intent(inout) :: hit
        real(dp),intent(out) :: finish
        real(dp),parameter :: tol=32*epsilon(1.0_dp)
        real(dp) :: normal(3),tie
        logical :: ambiguous

        normal=quad_normal(q%xyz,uv)
        ambiguous=abs(dot_product(normal,ray))<=tol
        tie=max(roundoff,tol*distance)
        if(hit%kind/=0.and.abs(distance-hit%distance)<=tie)then
            ! Neighboring cells can represent a single smooth crossing on their shared edge.
            ambiguous=ambiguous.or.hit%ambiguous.or.q%kind/=hit%kind.or.q%object/=hit%object.or. &
                q%part/=hit%part.or.dot_product(normal,hit%normal)<1-tol
        end if
        hit%ambiguous=ambiguous
        if(distance<hit%distance)then
            hit%kind=q%kind
            hit%distance=distance
            hit%uv=uv
            hit%object=q%object
            hit%part=q%part
            hit%face=q%face
            hit%cell=q%cell
            hit%normal=normal
            hit%xyz=q%xyz
        end if
        ! Leave room to find tied faces even in a different branch of the index.
        finish=hit%distance+min(limit-hit%distance,tie)
    end subroutine

    pure subroutine traverse(self,origin,ray,limit,mask,tolerance,blocked,hit)
        class(visibility_index),intent(in) :: self
        real(dp),intent(in) :: origin(3),ray(3),limit,tolerance
        integer,intent(in) :: mask
        logical,intent(out) :: blocked
        type(visibility_hit),optional,intent(out) :: hit
        ! Three levels more than halve the range (3/4)**3 < 1/2.
        integer :: stack(3*bit_size(0)),n,i,j,k,x,y,z,child
        real(dp) :: inverse(3),start,finish,a,b,tol,roundoff,depth,uv(2),p(3,4),scale
        logical :: found

        blocked=.false.
        if(self%used==0.or..not.allocated(self%faces).or.iand(mask,7)==0)return
        if(.not.all(ieee_is_finite(origin)).or..not.all(ieee_is_finite(ray)))return
        if(.not.ieee_is_finite(limit).or..not.ieee_is_finite(tolerance))return
        if(limit<=tolerance.or.tolerance<0)return
        z=maxloc(abs(ray),dim=1)
        if(abs(ray(z))<tiny(1.0_dp))return
        x=mod(z,3)+1
        y=mod(x,3)+1
        inverse=0
        do k=1,3
            if(abs(ray(k))>=tiny(1.0_dp))inverse(k)=1/ray(k)
        end do
        ! Local spacing protects translated scenes. Limit the scene contribution
        ! by the local face scale so a distant object cannot erase thin walls.
        roundoff=8*spacing(maxval(abs(origin)))
        if(limit<=roundoff)return
        start=max(roundoff,tolerance)
        finish=limit
        n=1
        stack(1)=1
        search: do while(n>0)
            i=stack(n)
            n=n-1
            associate(node=>self%nodes(i))
                if(iand(node%mask,mask)==0)cycle search
                a=start
                b=finish
                do k=1,3
                    if(inverse(k)>0)then
                        a=max(a,(node%lo(k)-origin(k))*inverse(k))
                        b=min(b,(node%hi(k)-origin(k))*inverse(k))
                    else if(inverse(k)<0)then
                        a=max(a,(node%hi(k)-origin(k))*inverse(k))
                        b=min(b,(node%lo(k)-origin(k))*inverse(k))
                    else if(origin(k)<node%lo(k).or.origin(k)>node%hi(k))then
                        cycle search
                    end if
                    if(a>b)cycle search
                end do
                child=node%child
                if(child/=0)then
                    k=maxloc(node%hi-node%lo,dim=1)
                    if(ray(k)>=0)then
                        stack(n+1:n+2)=[child+1,child]
                    else
                        stack(n+1:n+2)=[child,child+1]
                    end if
                    n=n+2
                    cycle search
                end if
                do j=node%first,node%last
                    associate(q=>self%faces(self%order(j)))
                        if(.not.btest(mask,q%kind-2))cycle
                        ! Shear onto the plane perpendicular to the dominant axis.
                        ! Negative ray distance lets the shared solver select the
                        ! first root beyond the surface, even on a folded quad.
                        p(3,:)=(origin(z)-q%xyz(z,:))*inverse(z)
                        p(1,:)=q%xyz(x,:)-origin(x)+ray(x)*p(3,:)
                        p(2,:)=q%xyz(y,:)-origin(y)+ray(y)*p(3,:)
                        scale=maxval(abs(p))
                        tol=tolerance+max(roundoff,32*epsilon(1.0_dp)*min(self%scale,scale))
                        if(tol>=finish)cycle
                        if(scale>1.0e60_dp.or.scale<1.0e-60_dp)then
                            if(scale<tiny(1.0_dp))cycle
                            p(:2,:)=p(:2,:)/scale
                        end if
                        call quad_point(quad_map(p),[0.0_dp,0.0_dp],uv,depth,found,.false.,-tol)
                        if(.not.found.or.-depth>=finish)cycle
                        blocked=.true.
                        if(.not.present(hit))return
                        call record_hit(q,ray,uv,-depth,roundoff,limit,hit,finish)
                    end associate
                end do
            end associate
        end do search
    end subroutine

end module forcad_visibility
