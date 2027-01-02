module forcad_studio_interface_preview
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: topology, rk
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_evaluation, only: evaluate_patch
    use forcad_studio_core_assembly, only: multipatch_join, native_boundary_match, initialize_assembly, append_assembly_patch
    use forcad_studio_core_data, only: describe_patch, native_knot_axis
    use fordebug, only: debug
    use forcad_studio_patch, only: studio_patch_catalog
    implicit none(type,external)
    private
    public :: preview_patch_interfaces,interface_report,interface_row,interface_join,interface_review,plan_interface_joins
    integer,parameter,public :: unjoined=1,matched=2,ambiguous=3,missing=4,wrong_orientation=5,open_boundary=6,continuity_mismatch=7,unconstrained=8
    character(20),parameter,public :: interface_status(8)=[character(20):: &
        'unjoined','matched','ambiguous','missing','wrong_orientation','open','continuity_mismatch','unconstrained']

    integer,parameter :: orientation_count(3)=[1,2,8]

    type :: interface_row
        integer :: a=0,b=0,orientation=-1,status=unjoined,intent_index=0,alternative=0,next_match=0
        logical :: proposed=.false.
        type(debug),allocatable :: diagnostic
    end type
    type :: interface_report
        type(interface_row),allocatable :: rows(:)
        type(multipatch_join),allocatable :: intended(:)
        integer :: count=0,totals(size(interface_status))=0,ambiguous_sides=0
    end type

    type :: interface_review
        type(interface_report) :: report
        type(multipatch_join),allocatable :: joins(:)
        integer,allocatable :: members(:)
        integer :: kind=0,id=0,saved_count=0
        character(:),allocatable :: scope,revision,ticket,blocked
    end type
contains
    subroutine preview_patch_interfaces(catalog,kind,members,intended,check_orientation,report,error,native)
        type(studio_patch_catalog),optional,intent(in) :: catalog
        type(studio_native_patch),optional,intent(in) :: native(:)
        integer,intent(in) :: kind,members(:)
        type(multipatch_join),intent(in) :: intended(:)
        logical,intent(in) :: check_orientation(:)
        type(interface_report),intent(out) :: report
        character(:),allocatable,intent(out) :: error
        class(*),allocatable :: group,geometry
        real(rk),allocatable :: corners(:,:,:)
        integer :: m

        error='Choose distinct, available members of one patch kind.'
        if(kind<1.or.kind>3.or.size(members)<1.or.size(check_orientation)/=size(intended))return
        if(size(members)>huge(m)/(2*kind))return
        do m=1,size(members)
            if(any(members(:m-1)==members(m)))return
        end do
        if(present(native))then
            if(size(native)/=size(members))return
        else if(.not.present(catalog))then
            return
        end if

        call initialize_assembly(kind,group)
        allocate(corners(3,2**kind,size(members)))
        do m=1,size(members)
            if(present(native))then
                if(.not.allocated(native(m)%geometry))return
                if(.not.add_member(group,native(m)%geometry,kind,m,corners(:,:,m)))return
            else
                call catalog%copy_geometry(kind,members(m),geometry)
                if(.not.allocated(geometry))return
                if(.not.add_member(group,geometry,kind,m,corners(:,:,m)))return
                deallocate(geometry)
            end if
        end do
        call compare_boundaries(group,corners,kind,members,intended,check_orientation,report,error)
    end subroutine preview_patch_interfaces

    logical function add_member(group,geometry,kind,index,corners) result(added)
        class(*),intent(inout) :: group
        class(*),intent(in) :: geometry
        integer,intent(in) :: kind,index
        real(rk),intent(out) :: corners(:,:)
        type(native_knot_axis) :: knot_axes(3)
        integer :: degree(3),counts(3),member,c,d
        real(rk) :: bounds(2,3),parameter(3)
        real(rk),allocatable :: point(:)

        added=.false.
        if(.not.describe_patch(geometry,kind,degree,counts,knot_axes,bounds))return
        call append_assembly_patch(group,geometry,member)
        if(member/=index)return
        do c=0,2**kind-1
            parameter=0
            do d=1,kind
                parameter(d)=bounds(merge(2,1,btest(c,d-1)),d)
            end do
            point=evaluate_patch(geometry,parameter,[0,0,0])
            if(size(point)/=3)return
            if(.not.all(ieee_is_finite(point)))return
            corners(:,c+1)=point
        end do
        added=.true.
    end function add_member

    subroutine compare_boundaries(group,corners,kind,members,intended,check_orientation,report,error)
        class(*),intent(in) :: group
        real(rk),intent(in) :: corners(:,:,:)
        integer,intent(in) :: kind,members(:)
        type(multipatch_join),intent(in) :: intended(:)
        logical,intent(in) :: check_orientation(:)
        type(interface_report),intent(out) :: report
        character(:),allocatable,intent(inout) :: error
        type(multipatch_join) :: spec
        type(debug) :: issue
        real(rk),allocatable :: keys(:,:)
        real(rk) :: tolerance
        integer,allocatable :: indices(:,:,:),boundary(:),order(:),hits(:),head(:)
        logical,allocatable :: expected_side(:)
        integer :: sides,n,vertices,m,s,i,j,a,b,pa,pb,sa,sb,axis,orientation,variants,found,confirmed,pair_count,mappings

        report%intended=intended
        sides=2*kind
        n=sides*size(members)
        vertices=2**(kind-1)
        variants=orientation_count(kind)
        allocate(indices(vertices,sides,0:variants-1),keys(3,n))
        allocate(hits(n),head(n),source=0)
        allocate(expected_side(n),source=.false.)
        do s=1,sides
            do orientation=0,variants-1
                call orientation_flags(kind,orientation,spec)
                select case(kind)
                case(1)
                    call topology%boundary_index(2,s,.false.,boundary)
                case(2)
                    call topology%boundary_index([2,2],s,spec%reverse,boundary)
                case default
                    call topology%boundary_index([2,2,2],s,.false.,spec%swap,spec%flip,boundary)
                end select
                indices(:,s,orientation)=boundary
            end do
        end do
        do m=1,size(members)
            do s=1,sides
                keys(:,sides*(m-1)+s)=minval(corners(:,indices(:,s,0),m),dim=2)
            end do
        end do
        tolerance=8*sqrt(epsilon(1.0_rk))*max(1.0_rk,maxval(abs(corners)))
        axis=maxloc(maxval(keys,dim=2)-minval(keys,dim=2),dim=1)
        order=boundary_order(keys(axis,:))
        do i=1,n
            do j=i+1,n
                if(keys(axis,order(j))-keys(axis,order(i))>tolerance)exit
                a=min(order(i),order(j))
                b=max(order(i),order(j))
                if(any(abs(keys(:,a)-keys(:,b))>tolerance))cycle
                pa=(a-1)/sides+1
                pb=(b-1)/sides+1
                sa=mod(a-1,sides)+1
                sb=mod(b-1,sides)+1
                spec%patch_a=members(pa)
                spec%patch_b=members(pb)
                spec%side_a=sa
                spec%side_b=sb
                do orientation=0,variants-1
                    if(any(abs(corners(:,indices(:,sa,0),pa)-corners(:,indices(:,sb,orientation),pb))>tolerance))cycle
                    call orientation_flags(kind,orientation,spec)
                    if(.not.native_boundary_match(group,pa,pb,spec,issue))cycle
                    call append_row(report,interface_row(a,b,orientation,next_match=head(a)))
                    head(a)=report%count
                    hits(a)=hits(a)+1
                    hits(b)=hits(b)+1
                end do
            end do
        end do
        report%ambiguous_sides=count(hits>1)
        do j=1,report%count
            associate(row=>report%rows(j))
                if(max(hits(row%a),hits(row%b))>1)row%status=ambiguous
            end associate
        end do
        error='An expected join must name two different boundaries in the requested members.'
        do i=1,size(intended)
            associate(join=>intended(i))
                pa=findloc(members,join%patch_a,dim=1)
                pb=findloc(members,join%patch_b,dim=1)
                if(min(pa,pb)<1.or.min(join%side_a,join%side_b)<1.or.max(join%side_a,join%side_b)>sides)return
                a=(pa-1)*sides+join%side_a
                b=(pb-1)*sides+join%side_b
                if(a==b)return
                orientation=canonical_orientation(kind,join,a>b)
            end associate
            expected_side([a,b])=.true.
            found=0
            confirmed=0
            j=head(min(a,b))
            if(intended(i)%continuity<0)then
                do while(j>0)
                    if(report%rows(j)%b==max(a,b).and.report%rows(j)%intent_index==0.and.max(hits(a),hits(b))==1)exit
                    j=report%rows(j)%next_match
                end do
                if(j==0)then
                    call append_row(report,interface_row(a,b,-1,unconstrained,i))
                else
                    report%rows(j)%status=unconstrained
                    report%rows(j)%intent_index=i
                end if
                cycle
            end if
            pair_count=0
            mappings=0
            do while(j>0)
                associate(row=>report%rows(j))
                    if(row%b==max(a,b))then
                        found=j
                        pair_count=pair_count+1
                        if(.not.check_orientation(i).or.orientation==row%orientation)then
                            confirmed=j
                            mappings=mappings+1
                        end if
                    end if
                    j=row%next_match
                end associate
            end do
            if(found==0)then
                call append_row(report,interface_row(a,b,-1,missing,i))
                if(check_orientation(i))then
                    if(.not.native_boundary_match(group,pa,pb,intended(i),issue))report%rows(report%count)%diagnostic=issue
                end if
            else if(mappings==0)then
                call append_row(report,interface_row(a,b,-1,wrong_orientation,i,alternative=merge(found,0,pair_count==1)))
            else if(mappings>1)then
                call append_row(report,interface_row(a,b,-1,ambiguous,i))
            else
                if(report%rows(confirmed)%intent_index/=0)then
                    orientation=report%rows(confirmed)%orientation
                    call append_row(report,interface_row(min(a,b),max(a,b),orientation))
                    confirmed=report%count
                end if
                associate(row=>report%rows(confirmed))
                    row%intent_index=i
                    row%status=matched
                    if(intended(i)%continuity>0)then
                        spec=interface_join(kind,members,row,intended)
                        if(.not.native_boundary_match(group,pa,pb,spec,issue))then
                            row%status=continuity_mismatch
                            row%diagnostic=issue
                        end if
                    end if
                end associate
            end if
        end do
        do a=1,n
            if(hits(a)==0.and..not.expected_side(a))call append_row(report,interface_row(a,0,-1,open_boundary,0))
        end do
        do j=1,report%count
            s=report%rows(j)%status
            report%totals(s)=report%totals(s)+1
        end do
        error=''
    end subroutine

    subroutine plan_interface_joins(report,kind,members,saved_count,discover,joins,blocked)
        type(interface_report),intent(inout) :: report
        integer,intent(in) :: kind,members(:),saved_count
        type(multipatch_join),allocatable,intent(out) :: joins(:)
        character(:),allocatable,intent(out) :: blocked
        logical,intent(in) :: discover
        integer,allocatable :: row_for(:),head(:),link(:)
        integer :: i,j,k,a,b,n
        blocked=''
        if(discover)then
            if(report%ambiguous_sides>0)blocked='Specify the intended boundary pairs to resolve the ambiguous matches.'
            do j=1,report%count
                report%rows(j)%proposed=report%rows(j)%status==unjoined
            end do
        else
            n=size(report%intended)
            allocate(row_for(n),link(n),head(2*kind*size(members)),source=0)
            do j=1,report%count
                report%rows(j)%proposed=.false.
                i=report%rows(j)%intent_index
                if(i>0)row_for(i)=j
            end do
            do i=1,n
                j=row_for(i)
                a=min(report%rows(j)%a,report%rows(j)%b)
                b=max(report%rows(j)%a,report%rows(j)%b)
                k=head(a)
                do while(k>0)
                    associate(prior=>report%rows(row_for(k)))
                        if(max(prior%a,prior%b)==b)then
                            if(k>saved_count.or.i<=saved_count)blocked='Specify each intended interface only once.'
                            prior%proposed=.false.
                            exit
                        end if
                    end associate
                    k=link(k)
                end do
                link(i)=head(a)
                head(a)=i
                report%rows(j)%proposed=.true.
            end do
        end if
        n=count(report%rows(:report%count)%proposed)
        allocate(joins(n))
        n=0
        if(discover)then
            allocate(row_for(report%count))
            row_for=[(j,j=1,report%count)]
        end if
        do i=1,size(row_for)
            associate(row=>report%rows(row_for(i)))
                if(.not.row%proposed)cycle
                if(.not.any(row%status==[matched,unjoined,unconstrained]))blocked='Resolve the proposed interface issues before Apply.'
                n=n+1
                joins(n)=interface_join(kind,members,row,report%intended)
            end associate
        end do
    end subroutine

    pure function interface_join(kind,members,row,intended) result(join)
        integer,intent(in) :: kind,members(:)
        type(interface_row),intent(in) :: row
        type(multipatch_join),intent(in) :: intended(:)
        type(multipatch_join) :: join,orientation
        integer :: sides
        logical :: backwards

        sides=2*kind
        join%patch_a=members(1+(row%a-1)/sides)
        join%side_a=1+mod(row%a-1,sides)
        if(row%b==0)return
        join%patch_b=members(1+(row%b-1)/sides)
        join%side_b=1+mod(row%b-1,sides)
        backwards=.false.
        if(row%intent_index>0)then
            backwards=join%patch_a/=intended(row%intent_index)%patch_a.or.join%side_a/=intended(row%intent_index)%side_a
            join=intended(row%intent_index)
            if(join%continuity<0.or.row%orientation<0.or.canonical_orientation(kind,join,backwards)==row%orientation)return
        end if
        call orientation_flags(kind,row%orientation,orientation)
        call orientation_flags(kind,canonical_orientation(kind,orientation,backwards),join)
    end function

    pure subroutine orientation_flags(kind,code,join)
        integer,intent(in) :: kind,code
        type(multipatch_join),intent(inout) :: join
        join%reverse=kind==2.and.btest(code,0)
        join%swap=kind==3.and.btest(code,2)
        join%flip=kind==3.and.[btest(code,0),btest(code,1)]
    end subroutine

    pure integer function canonical_orientation(kind,join,backwards) result(code)
        integer,intent(in) :: kind
        type(multipatch_join),intent(in) :: join
        logical,intent(in) :: backwards
        logical :: flips(2)
        code=0
        if(kind==2.and.join%reverse)code=1
        if(kind/=3)return
        flips=join%flip.neqv.join%reverse
        if(backwards.and.join%swap)flips=flips([2,1])
        code=merge(1,0,flips(1))+merge(2,0,flips(2))+merge(4,0,join%swap)
    end function

    pure function boundary_order(keys) result(order)
        real(rk),intent(in) :: keys(:)
        integer :: order(size(keys)),i,gap,j,index
        order=[(i,i=1,size(keys))]
        gap=size(keys)/2
        do while(gap>0)
            do i=gap+1,size(keys)
                index=order(i)
                j=i
                do while(j>gap)
                    if(keys(order(j-gap))<=keys(index))exit
                    order(j)=order(j-gap)
                    j=j-gap
                end do
                order(j)=index
            end do
            gap=gap/2
        end do
    end function

    subroutine append_row(report,row)
        type(interface_report),intent(inout) :: report
        type(interface_row),intent(in) :: row
        type(interface_row),allocatable :: grown(:)
        if(.not.allocated(report%rows))allocate(report%rows(16))
        if(report%count==size(report%rows))then
            allocate(grown(2*report%count))
            grown(:report%count)=report%rows
            call move_alloc(grown,report%rows)
        end if
        report%count=report%count+1
        report%rows(report%count)=row
    end subroutine
end module forcad_studio_interface_preview
