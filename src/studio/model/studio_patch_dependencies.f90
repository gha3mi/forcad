! Affected-subgraph ordering for patch edit transactions. Geometry lives in the callers.
module studio_patch_dependencies
    implicit none(type,external)
    private
    public :: order_affected_patches
contains

    pure subroutine order_affected_patches(nodes,source,target,roots,order,complete)
        integer,intent(in) :: nodes,source(:),target(:),roots(:)
        integer,allocatable,intent(out) :: order(:)
        logical,intent(out) :: complete
        integer,allocatable :: head(:),next(:),degree(:),queue(:)
        logical,allocatable :: affected(:)
        integer :: i,edge,from,to,first,last,n_affected

        complete=.false.
        if(nodes<0.or.size(source)/=size(target))then
            allocate(order(0))
            return
        end if
        if(any(source<1).or.any(source>nodes).or.any(target<1).or.any(target>nodes).or. &
            any(roots<1).or.any(roots>nodes))then
            allocate(order(0))
            return
        end if
        if(size(roots)==0)then
            allocate(order(0))
            complete=.true.
            return
        end if
        allocate(head(nodes),degree(nodes),source=0)
        allocate(next(size(source)),queue(nodes))
        allocate(affected(nodes),source=.false.)
        do edge=size(source),1,-1
            from=source(edge)
            next(edge)=head(from)
            head(from)=edge
        end do

        ! Discover only the closure that can be affected by this edit.
        first=1
        last=0
        do i=1,size(roots)
            call discover_node(roots(i),affected,queue,last)
        end do
        do while(first<=last)
            edge=head(queue(first))
            first=first+1
            do while(edge>0)
                call discover_node(target(edge),affected,queue,last)
                edge=next(edge)
            end do
        end do
        n_affected=last

        ! Only affected parents delay a result. Independent inputs are read from
        ! the catalogue directly and never rebuilt as part of this transaction.
        do i=1,n_affected
            edge=head(queue(i))
            do while(edge>0)
                to=target(edge)
                degree(to)=degree(to)+1
                edge=next(edge)
            end do
        end do
        first=1
        last=0
        do i=1,nodes
            if(.not.affected(i).or.degree(i)/=0)cycle
            last=last+1
            queue(last)=i
        end do
        do while(first<=last)
            edge=head(queue(first))
            first=first+1
            do while(edge>0)
                to=target(edge)
                degree(to)=degree(to)-1
                if(degree(to)==0)then
                    last=last+1
                    queue(last)=to
                end if
                edge=next(edge)
            end do
        end do
        complete=last==n_affected
        if(complete)then
            order=queue(:last)
        else
            allocate(order(0))
        end if
    contains
        pure subroutine discover_node(node,seen,list,count)
            integer,intent(in) :: node
            logical,intent(inout) :: seen(:)
            integer,intent(inout) :: list(:),count
            if(seen(node))return
            seen(node)=.true.
            count=count+1
            list(count)=node
        end subroutine discover_node
    end subroutine order_affected_patches
end module studio_patch_dependencies
