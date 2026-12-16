!> Planar sketch constraints in local coordinates. Eliminate signed coordinate
!! differences exactly, then solve only the remaining coupled dimensions.
module forcad_model_sketch
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_kinds, only: rk
    use forcad_utils, only: minimum_constraint_correction, disjoint_set_union, disjoint_set_map
    implicit none
    private
    public :: sketch_constraint, sketch_layout, sketch_report, solve_sketch, check_sketch, same_sketch

    !> A and B select a directed segment. C and D select a second one.
    !! Driver indexes the dimensions of the sketch, starting at one.
    !!
    !! - `fix` keeps A at its input coordinates. `x` and `y` each set
    !!   one coordinate of A from a length dimension.
    !! - `horizontal`, `vertical` and `coincident` align A and B.
    !! - `dx` and `dy` set signed components of B minus A. `distance`
    !!   sets a positive length. All three take a dimension.
    !! - `angle` takes an angle dimension. Supply A and B to measure
    !!   from local X, or A, B, C and D to turn from AB to CD.
    !! - `parallel`, `perpendicular` and `equal` relate AB and CD.
    !!   Equal constrains lengths and parallel allows either direction.
    type :: sketch_constraint
        character(16) :: kind=''
        integer :: a=0, b=0, c=0, d=0, driver=0
    end type

    type :: sketch_layout
        type(sketch_constraint), allocatable :: rules(:)
        logical, allocatable :: angular(:)
        logical :: closed=.false.
    end type

    type :: sketch_report
        integer :: free=0
        integer, allocatable :: redundant(:)
    end type

    real(rk), parameter :: pi=acos(-1.0_rk), tol=128*epsilon(1.0_rk)

contains

    function identify(i,rule) result(label)
        integer, intent(in) :: i
        type(sketch_constraint), intent(in) :: rule
        character(:), allocatable :: label
        character(24) :: index
        write(index,'(i0)') i
        label='Constraint '//trim(index)//' ('//trim(rule%kind)//') - '
    end function

    ! Called once at definition time and again when decoding a design.
    subroutine check_sketch(layout,n,drivers,error)
        type(sketch_layout), intent(inout) :: layout
        integer, intent(in) :: n,drivers
        character(:), allocatable, intent(out) :: error
        logical, allocatable :: used(:)
        logical :: driven,angle
        integer :: i,j,indices(4),arity

        error='Use at least two vertices or three for a closed profile.'
        if (n<2.or.(layout%closed.and.n<3)) return
        error='The sketch exceeds the supported vertex count.'
        if (n>(huge(n)-mod(huge(n),3))/3-1) return
        if (drivers>huge(n)-2*n) return
        error='Supply one or more sketch constraints.'
        if (size(layout%rules)==0) return
        error='Check the number of driving dimensions.'
        if (drivers<0.or.drivers>size(layout%rules)) return
        allocate(used(drivers),layout%angular(drivers),source=.false.)
        do i=1,size(layout%rules)
            associate(r=>layout%rules(i))
                angle=r%kind=='angle'
                driven=.false.
                select case(r%kind)
                case('fix')
                    arity=1
                case('x','y')
                    arity=1
                    driven=.true.
                case('horizontal','vertical','coincident')
                    arity=2
                case('dx','dy','distance','angle')
                    arity=2
                    if (angle.and.r%c/=0) arity=4
                    driven=.true.
                case('parallel','perpendicular','equal')
                    arity=4
                case default
                    error=identify(i,r)//'Unknown sketch constraint.'
                    return
                end select
                indices=[r%a,r%b,r%c,r%d]
                if (any(indices(:arity)<1).or.any(indices(:arity)>n).or.any(indices(arity+1:)/=0).or. &
                    (arity>=2.and.r%a==r%b).or.(arity==4.and.r%c==r%d)) then
                    error=identify(i,r)//'Check the vertex indices.'
                    return
                end if
                j=r%driver
                if (driven) then
                    if (j<1.or.j>drivers) then
                        error=identify(i,r)//'Select a driving dimension.'
                        return
                    end if
                    if (used(j).and.(layout%angular(j).neqv.angle)) then
                        error=identify(i,r)//'Use separate angle and length dimensions.'
                        return
                    end if
                    used(j)=.true.
                    layout%angular(j)=angle
                else if (j/=0) then
                    error=identify(i,r)//'This constraint does not take a dimension.'
                    return
                end if
            end associate
        end do
        error=''
        if (.not.all(used)) error='Remove unused sketch dimensions.'
    end subroutine

    logical function same_sketch(a,b) result(same)
        type(sketch_layout), intent(in) :: a,b
        integer :: i
        same=.false.
        if (a%closed.neqv.b%closed) return
        if (size(a%rules)/=size(b%rules)) return
        do i=1,size(a%rules)
            associate(x=>a%rules(i),y=>b%rules(i))
                if (x%kind/=y%kind.or.x%a/=y%a.or.x%b/=y%b.or.x%c/=y%c.or.x%d/=y%d.or.x%driver/=y%driver) return
            end associate
        end do
        same=.true.
    end function

    ! The forest records x(i) = x(parent(i)) + shift(i). Coordinate zero
    ! is the fixed origin. Path compression keeps long dimension chains cheap.
    subroutine root_of(i,parent,shift,root)
        integer, intent(in) :: i
        integer, intent(inout) :: parent(0:)
        real(rk), intent(inout) :: shift(0:)
        integer, intent(out) :: root
        integer :: next
        real(rk) :: distance
        root=i
        distance=0
        do while(parent(root)/=root)
            next=parent(root)
            shift(root)=shift(root)+shift(next)
            parent(root)=parent(next)
            distance=distance+shift(root)
            root=parent(root)
        end do
        parent(i)=root
        shift(i)=distance
    end subroutine

    subroutine solve_sketch(layout,n,x,xyz,report,error)
        type(sketch_layout), intent(in) :: layout
        integer, intent(in) :: n
        real(rk), intent(in) :: x(:)
        real(rk), allocatable, intent(out) :: xyz(:)
        type(sketch_report), intent(out) :: report
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: shift(:),values(:),seed(:),drivers(:)
        integer, allocatable :: parent(:),members(:),nonlinear(:)
        logical, allocatable :: redundant(:)
        integer :: i,k,m,a,b,root,before
        real(rk) :: scale,target

        error=''
        m=2*n
        drivers=x(m+1:)
        scale=max(maxval(abs(x(:m))),maxval(abs(drivers),mask=.not.layout%angular))
        if (scale==0) scale=1
        seed=x(:m)/scale
        where (.not.layout%angular) drivers=drivers/scale
        allocate(parent(0:m),shift(0:m),values(0:m),members(0:m))
        parent=[(i,i=0,m)]
        shift=0
        allocate(redundant(size(layout%rules)),source=.false.)
        allocate(nonlinear(size(layout%rules)))
        k=0
        report%free=m
        do i=1,size(layout%rules)
            associate(r=>layout%rules(i))
                a=2*r%a-1
                b=2*r%b-1
                target=0
                if (r%driver>0) target=drivers(r%driver)
                before=report%free
                select case(r%kind)
                case('fix')
                    call tie(0,a,seed(a))
                    call tie(0,a+1,seed(a+1))
                case('x')
                    call tie(0,a,target)
                case('y')
                    call tie(0,a+1,target)
                case('horizontal','dy')
                    call tie(a+1,b+1,target)
                case('vertical','dx')
                    call tie(a,b,target)
                case('coincident')
                    call tie(a,b,0.0_rk)
                    call tie(a+1,b+1,0.0_rk)
                case default
                    if (r%kind=='distance'.and.target<=0) then
                        error=identify(i,r)//'Use a positive length or a coincident constraint.'
                        return
                    end if
                    k=k+1
                    nonlinear(k)=i
                end select
                if (report%free<before) redundant(i)=.false.
            end associate
            if (len(error)>0) return
        end do

        ! For each unanchored component choose the translation closest to
        ! the input points. Never use the previous result as a hidden input.
        members=0
        values=0
        do i=1,m
            call root_of(i,parent,shift,root)
            if (root==0) cycle
            members(root)=members(root)+1
            values(root)=values(root)+(seed(i)-shift(i)-values(root))/members(root)
        end do
        if (k>0) then
            call solve_remaining(layout%rules,nonlinear(:k),drivers,parent,shift,values,report%free,redundant,error)
            if (len(error)/=0) return
        end if
        report%redundant=pack([(i,i=1,size(redundant))],redundant)
        seed=values(parent(1:))+shift(1:)
        error='The solved sketch exceeds the coordinate range.'
        if (scale>1) then
            if (maxval(abs(seed))>huge(scale)/scale) return
        end if
        seed=seed*scale
        if (.not.all(ieee_is_finite(seed))) return
        allocate(xyz(3*(n+merge(1,0,layout%closed))),source=0.0_rk)
        xyz(1:3*n:3)=seed(1::2)
        xyz(2:3*n:3)=seed(2::2)
        if (layout%closed) xyz(3*n+1:)=xyz(:3)
        error=''
    contains
        subroutine tie(first,last,difference)
            integer, intent(in) :: first,last
            real(rk), intent(in) :: difference
            integer :: u,v
            real(rk) :: delta
            call root_of(first,parent,shift,u)
            call root_of(last,parent,shift,v)
            delta=difference+shift(first)-shift(last)
            if (u==v) then
                if (abs(delta)>tol*max(abs(difference),abs(shift(first)),abs(shift(last)))) then
                    error=identify(i,layout%rules(i))//'Conflicting dimensions.'
                else
                    redundant(i)=.true.
                end if
                return
            end if
            report%free=report%free-1
            if (u<v) then
                parent(v)=u
                shift(v)=delta
            else
                parent(u)=v
                shift(u)=-delta
            end if
        end subroutine
    end subroutine

    ! Rows interact only if they share a free coordinate. Partition them
    ! before allocating a Jacobian, even for one long connected outline.
    subroutine solve_remaining(rules,ids,drivers,parent,shift,values,free,redundant,error)
        type(sketch_constraint), intent(in) :: rules(:)
        integer, intent(in) :: ids(:),parent(0:)
        real(rk), intent(in) :: drivers(:),shift(0:)
        real(rk), intent(inout) :: values(0:)
        integer, intent(inout) :: free
        logical, intent(inout) :: redundant(:)
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: owner(:),group(:),order(:),starts(:),forest(:),coords(:,:),unknowns(:)
        integer :: i,j,k,m,g,n,vertex(4),p

        error=''
        m=size(ids)
        forest=[(i,i=1,m)]
        allocate(coords(8,m),source=0)
        allocate(owner(0:ubound(values,1)),source=0)
        do i=1,m
            associate(r=>rules(ids(i)))
                vertex=[r%a,r%b,r%c,r%d]
            end associate
            do j=1,4
                p=2*vertex(j)
                if (p==0) exit
                coords(2*j-1:2*j,i)=parent(p-1:p)
                do k=2*j-1,2*j
                    n=coords(k,i)
                    if (n==0) cycle
                    if (owner(n)>0) call disjoint_set_union(forest,owner(n),i)
                    owner(n)=i
                end do
            end do
        end do
        call disjoint_set_map(forest,group)
        allocate(starts(maxval(group)+1),source=0)
        allocate(order(m),unknowns(size(values)-1))
        do i=1,m
            starts(group(i))=starts(group(i))+1
        end do
        do g=2,size(starts)
            starts(g)=starts(g)+starts(g-1)
        end do
        do i=m,1,-1
            g=group(i)
            order(starts(g))=i
            starts(g)=starts(g)-1
        end do
        owner=0
        do g=1,size(starts)-1
            n=0
            do i=starts(g)+1,starts(g+1)
                do j=1,8
                    k=coords(j,order(i))
                    if (k==0.or.owner(k)/=0) cycle
                    n=n+1
                    unknowns(n)=k
                    owner(k)=n
                end do
            end do
            call solve_group(rules,ids(order(starts(g)+1:starts(g+1))),drivers,parent,shift,values, &
                             owner,unknowns(:n),free,redundant,error)
            if (len(error)/=0) return
        end do
    end subroutine

    ! Damped Gauss-Newton in the independent coordinates. Reuse the Core
    ! minimum-norm QR path used for multipatch continuity corrections.
    subroutine solve_group(rules,ids,drivers,parent,shift,values,column,unknowns,free,redundant,error)
        type(sketch_constraint), intent(in) :: rules(:)
        integer, intent(in) :: ids(:),parent(0:),column(0:),unknowns(:)
        real(rk), intent(in) :: drivers(:),shift(0:)
        real(rk), intent(inout) :: values(0:)
        integer, intent(inout) :: free
        logical, intent(inout) :: redundant(:)
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: jac(:,:),rhs(:,:),step(:,:),current(:),measure(:)
        logical, allocatable :: dependent(:)
        real(rk) :: merit,factor
        integer :: m,n,i,iteration,worst,status
        logical :: valid,converged

        m=size(ids)
        n=size(unknowns)
        allocate(jac(m,n),stat=status)
        error='Insufficient memory for coupled sketch dimensions.'
        if (status/=0) return
        allocate(rhs(m,1),dependent(m),current(n),measure(m))
        error=''
        do iteration=1,64
            call equations(.true.,valid)
            if (.not.valid) then
                error=identify(ids(worst),rules(ids(worst)))//'A direction needs distinct endpoints.'
                return
            end if
            ! Compare each length to its own scale. Unrelated points can be
            ! many orders of magnitude farther away than the edge being solved.
            worst=maxloc(abs(rhs(:,1))/measure,dim=1)
            converged=abs(rhs(worst,1))<=tol*measure(worst)
            if (n==0) then
                if (.not.converged) exit
                redundant(ids)=.true.
                return
            end if
            merit=norm2(rhs)
            if (converged) rhs=0
            if (.not.minimum_constraint_correction(jac,rhs,tol,step,dependent)) then
                error='Could not resolve the sketch constraint directions.'
                return
            end if
            if (converged) then
                free=free-count(.not.dependent)
                redundant(ids)=dependent
                return
            end if
            current=values(unknowns)
            factor=1
            do i=1,20
                values(unknowns)=current+factor*step(:,1)
                call equations(.false.,valid)
                if (valid) then
                    if (norm2(rhs)<merit) exit
                end if
                factor=factor/2
            end do
            if (i>20) exit
        end do
        error=identify(ids(worst),rules(ids(worst)))//'Conflicting dimensions or no convergence from these starting points.'

    contains

        subroutine equations(linearize,ok)
            logical, intent(in) :: linearize
            logical, intent(out) :: ok
            real(rk) :: u(2),v(2),du(2),dv(2),target,lu,lv,angle,period,residual
            integer :: row,a,b,c,d

            ok=.false.
            if (linearize) jac=0
            do row=1,m
                associate(r=>rules(ids(row)))
                    a=2*r%a
                    b=2*r%b
                    c=2*r%c
                    d=2*r%d
                    target=0
                    if (r%driver>0) target=drivers(r%driver)
                    u=position(b)-position(a)
                    lu=norm2(u)
                    if (lu>0) then
                        u=u/lu
                    else if (r%kind=='distance') then
                        ! Orthogonal projection can collapse a starting edge.
                        ! Seed the distance derivative along a free direction.
                        if (parent(a-1)/=parent(b-1)) then
                            u=[1,0]
                        else
                            u=[0,1]
                        end if
                    else
                        worst=row
                        return
                    end if
                    if (c>0) then
                        v=position(d)-position(c)
                        lv=norm2(v)
                        if (lv==0) then
                            worst=row
                            return
                        end if
                        v=v/lv
                    end if
                    select case(r%kind)
                    case('distance')
                        if (linearize) measure(row)=max(lu,target)
                        residual=lu-target
                        du=u
                    case('equal')
                        if (linearize) measure(row)=max(lu,lv)
                        residual=lu-lv
                        du=u
                        dv=-v
                    case default
                        angle=atan2(u(2),u(1))
                        ! Convert an angular error into a displacement on
                        ! the shorter segment. Keep this scale during search.
                        if (linearize) then
                            measure(row)=lu
                            if (c>0) measure(row)=min(lu,lv)
                            du=[-u(2),u(1)]*(measure(row)/lu)
                        end if
                        if (c>0) then
                            angle=atan2(v(2),v(1))-angle
                            if (linearize) then
                                du=-du
                                dv=[-v(2),v(1)]*(measure(row)/lv)
                            end if
                        end if
                        period=merge(2*pi,pi,r%kind=='angle')
                        if (r%kind=='perpendicular') target=pi/2
                        residual=measure(row)*(modulo(angle-modulo(target,period)+period/2,period)-period/2)
                    end select
                    rhs(row,1)=-residual
                    if (.not.linearize) cycle
                    call add_gradient(row,a,-du)
                    call add_gradient(row,b,du)
                    if (c>0) then
                        call add_gradient(row,c,-dv)
                        call add_gradient(row,d,dv)
                    end if
                end associate
            end do
            ok=.true.
        end subroutine

        function position(index) result(point)
            integer, intent(in) :: index
            real(rk) :: point(2)
            point=values(parent(index-1:index))+shift(index-1:index)
        end function

        subroutine add_gradient(row,index,gradient)
            integer, intent(in) :: row,index
            real(rk), intent(in) :: gradient(2)
            integer :: j,k
            do j=1,2
                k=column(parent(index-2+j))
                if (k>0) jac(row,k)=jac(row,k)+gradient(j)
            end do
        end subroutine
    end subroutine

end module forcad_model_sketch
