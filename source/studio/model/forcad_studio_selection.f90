module forcad_studio_selection
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none(type, external)
    private

    integer, parameter, public :: selection_patch=1, selection_assembly=2, selection_control=3, selection_mesh=4
    integer, parameter, public :: selection_replace=0, selection_add=1, selection_toggle=2
    integer, parameter, public :: pick_automatic=0, pick_face=1, pick_edge=2, pick_vertex=3, pick_control_points=4
    integer, parameter, public :: pick_multipatch=5
    public :: patch_edge_boundaries, edge_total, move_unique_targets

    type, public :: selection_target_t
        integer :: category=0, id=0, rank=0
        integer :: part=0, item=0, feature=0
    contains
        procedure :: patch => target_patch
        procedure :: face => target_face
        procedure :: edge => target_edge
        procedure :: vertex => target_vertex
        procedure :: multipatch => target_group
        procedure :: control => target_control
        procedure :: shared_control => target_shared_control
        procedure :: mesh => target_mesh
        procedure :: cell => target_cell
        procedure :: is_patch => whole_patch
        procedure :: is_multipatch => whole_multipatch
        procedure :: is_mesh => whole_mesh
        procedure :: is_whole => whole_object
        procedure :: is_control => patch_control
        procedure :: is_shared_control => shared_control
        procedure :: is_cell => mesh_cell
        procedure :: is_patch_feature => patch_feature
    end type selection_target_t

    type, public :: selection_set_t
        type(selection_target_t), allocatable, private :: entries(:)
    contains
        procedure :: contains => contains_target
        procedure, private :: add_target, add_targets
        procedure, private :: replace_target, replace_targets, toggle_target, toggle_targets
        generic :: replace => replace_target, replace_targets
        generic :: toggle => toggle_target, toggle_targets
        procedure :: at => selection_at
        procedure :: items => selection_items
        procedure :: is_set => selection_is_set
        procedure :: reset => reset_selection
        procedure, private :: move_selection, release_targets
        generic :: move_to => move_selection, release_targets
        generic :: add => add_target, add_targets
        procedure :: remove => remove_target
        procedure :: clear => clear_selection
        procedure :: count => selection_count
        procedure :: matches => matches_selection
    end type selection_set_t
contains

    subroutine target_patch(self,rank,id)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: rank,id

        if(rank<1.or.rank>3.or.id<1)return
        self%category=selection_patch
        self%rank=rank
        self%id=id
    end subroutine

    subroutine target_face(self,rank,id,index)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: rank,id,index

        call set_feature(self,rank,id,index,pick_face)
    end subroutine

    subroutine target_edge(self,rank,id,index)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: rank,id,index

        call set_feature(self,rank,id,index,pick_edge)
    end subroutine

    subroutine target_vertex(self,rank,id,index)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: rank,id,index

        call set_feature(self,rank,id,index,pick_vertex)
    end subroutine

    subroutine set_feature(self,rank,id,index,feature)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: rank,id,index,feature
        type(selection_target_t) :: item

        item=selection_target_t(selection_patch,id,rank,item=index,feature=feature)
        if(.not.item%is_patch_feature())return
        call self%patch(rank,id)
        self%item=index
        self%feature=feature
    end subroutine

    subroutine target_group(self,id)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: id

        if(id<1)return
        self%category=selection_assembly
        self%id=id
    end subroutine

    subroutine target_control(self,rank,id,point)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: rank,id,point

        if(point<1)return
        call self%patch(rank,id)
        if(self%id==0)return
        self%category=selection_control
        self%item=point
    end subroutine

    subroutine target_shared_control(self,id,point)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: id,point

        if(point<1)return
        call self%multipatch(id)
        if(self%id>0)self%item=point
    end subroutine

    subroutine target_mesh(self,id)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: id

        if(id<1)return
        self%category=selection_mesh
        self%id=id
    end subroutine

    subroutine target_cell(self,id,part,cell,face)
        class(selection_target_t), intent(out) :: self
        integer, intent(in) :: id,part,cell
        integer, optional, intent(in) :: face

        if(min(id,part,cell)<1)return
        if(present(face))then
            if(face<0.or.face>6)return
        end if
        call self%mesh(id)
        self%part=part
        self%item=cell
        if(present(face))self%feature=face
    end subroutine

    ! Target shape is independent of a document. Only document%exists checks live IDs.
    elemental logical function whole_patch(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%category==selection_patch.and.self%id>0.and.self%rank>=1.and.self%rank<=3.and. &
            self%part==0.and.self%item==0.and.self%feature==0
    end function

    elemental logical function whole_multipatch(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%category==selection_assembly.and.self%id>0.and.self%rank==0.and. &
            self%part==0.and.self%item==0.and.self%feature==0
    end function

    elemental logical function whole_mesh(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%category==selection_mesh.and.self%id>0.and.self%rank==0.and. &
            self%part==0.and.self%item==0.and.self%feature==0
    end function

    elemental logical function whole_object(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%is_patch().or.self%is_multipatch().or.self%is_mesh()
    end function

    elemental logical function patch_control(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%category==selection_control.and.self%id>0.and.self%rank>=1.and.self%rank<=3.and. &
            self%part==0.and.self%item>0.and.self%feature==0
    end function

    elemental logical function shared_control(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%category==selection_assembly.and.self%id>0.and.self%rank==0.and. &
            self%part==0.and.self%item>0.and.self%feature==0
    end function

    elemental logical function mesh_cell(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=self%category==selection_mesh.and.self%id>0.and.self%rank==0.and. &
            self%part>0.and.self%item>0.and.self%feature>=0.and.self%feature<=6
    end function

    elemental logical function patch_feature(self) result(valid)
        class(selection_target_t), intent(in) :: self

        valid=.false.
        if(self%category/=selection_patch.or.self%id<1.or.self%rank<1.or.self%rank>3)return
        if(self%part/=0.or.self%item<1)return
        select case(self%feature)
        case(pick_face)
            valid=self%rank>1.and.self%item<=merge(6,1,self%rank==3)
        case(pick_edge)
            valid=self%item<=edge_total(self%rank)
        case(pick_vertex)
            valid=self%item<=2**self%rank
        case default
            return
        end select
    end function

    pure integer function edge_total(kind) result(count)
        integer, intent(in) :: kind

        count=kind*2**(kind-1)
    end function

    pure function selection_at(self,index) result(item)
        class(selection_set_t), intent(in) :: self
        integer, intent(in) :: index
        type(selection_target_t) :: item

        if(index>=1.and.index<=self%count())item=self%entries(index)
    end function

    ! Use at() for iteration. Only request a snapshot when a caller needs the array.
    pure function selection_items(self) result(items)
        class(selection_set_t), intent(in) :: self
        type(selection_target_t), allocatable :: items(:)

        allocate(items(self%count()))
        if(size(items)>0)items=self%entries
    end function

    ! An unset selection follows the workspace focus. Clearing explicitly selects nothing.
    pure logical function selection_is_set(self) result(explicit)
        class(selection_set_t), intent(in) :: self

        explicit=allocated(self%entries)
    end function

    subroutine reset_selection(self)
        class(selection_set_t), intent(inout) :: self

        if(allocated(self%entries))deallocate(self%entries)
    end subroutine

    subroutine move_selection(self,destination)
        class(selection_set_t), intent(inout) :: self
        type(selection_set_t), intent(out) :: destination

        call move_alloc(self%entries,destination%entries)
    end subroutine

    subroutine release_targets(self,items)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), allocatable, intent(out) :: items(:)

        call move_alloc(self%entries,items)
    end subroutine

    ! Internal ownership transfer for arrays produced in unique order by Studio.
    subroutine move_unique_targets(items,selection)
        type(selection_target_t), allocatable, intent(inout) :: items(:)
        type(selection_set_t), intent(out) :: selection

        call move_alloc(items,selection%entries)
    end subroutine

    subroutine add_target(self,item)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: item

        call change_selection(self,item,selection_add)
    end subroutine

    subroutine add_targets(self,items)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: items(:)

        call change_selection_batch(self,items,selection_add)
    end subroutine

    subroutine replace_target(self,item)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: item

        call change_selection(self,item,selection_replace)
    end subroutine

    subroutine replace_targets(self,items)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: items(:)

        call change_selection_batch(self,items,selection_replace)
    end subroutine

    subroutine toggle_target(self,item)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: item

        call change_selection(self,item,selection_toggle)
    end subroutine

    subroutine toggle_targets(self,items)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: items(:)

        call change_selection_batch(self,items,selection_toggle)
    end subroutine

    subroutine remove_target(self,item)
        class(selection_set_t), intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer :: i

        i=target_index(self,item)
        if(i>0)self%entries=[self%entries(:i-1),self%entries(i+1:)]
    end subroutine

    pure function patch_edge_boundaries(rank,edge) result(sides)
        integer, intent(in) :: rank,edge
        integer :: sides(2),axis,flags

        sides=0
        select case(rank)
        case(2)
            if(edge>=1.and.edge<=4)sides(1)=edge
        case(3)
            if(edge<1.or.edge>12)return
            axis=(edge+3)/4
            flags=mod(edge-1,4)
            sides=[2*mod(axis,3)+1+ibits(flags,0,1),2*mod(axis+1,3)+1+ibits(flags,1,1)]
        case default
            continue
        end select
    end function patch_edge_boundaries


    pure integer function selection_count(selection,category) result(n)
        class(selection_set_t), intent(in) :: selection
        integer, optional, intent(in) :: category

        n=0
        if(.not.allocated(selection%entries))return
        n=size(selection%entries)
        if(present(category))n=count(selection%entries%category==category)
    end function selection_count

    ! Approval and live editors require the exact ordered targets, including subfeatures.
    logical function matches_selection(self,other) result(matches)
        class(selection_set_t),intent(in) :: self
        type(selection_set_t),intent(in) :: other
        integer :: i

        matches=.false.
        if(self%count()/=other%count())return
        do i=1,self%count()
            associate(a=>self%entries(i),b=>other%entries(i))
                if(.not.same_target(a,b).or.a%feature/=b%feature)return
            end associate
        end do
        matches=.true.
    end function

    logical function contains_target(selection,target) result(found)
        class(selection_set_t), intent(in) :: selection
        type(selection_target_t), intent(in) :: target

        found=target_index(selection,target)>0
    end function contains_target

    integer function target_index(selection,target) result(index)
        class(selection_set_t), intent(in) :: selection
        type(selection_target_t), intent(in) :: target
        integer :: i

        index=0
        do i=1,selection%count()
            if(.not.same_target(selection%entries(i),target))cycle
            index=i
            return
        end do
    end function target_index

    pure logical function same_target(first,second) result(same)
        type(selection_target_t), intent(in) :: first,second

        same=first%category==second%category.and.first%id==second%id.and.first%rank==second%rank.and. &
            first%part==second%part.and.first%item==second%item.and. &
            (first%category==selection_mesh.or.first%feature==second%feature)
    end function same_target

    subroutine change_selection(selection,target,mode)
        class(selection_set_t), intent(inout) :: selection
        type(selection_target_t), intent(in) :: target
        integer, intent(in) :: mode
        integer :: index,count

        if(mode==selection_replace)then
            if(target%category==0.or.target%id<1)then
                call selection%clear()
            else
                if(selection%count()/=1)then
                    call selection%reset()
                    allocate(selection%entries(1))
                end if
                selection%entries(1)=target
            end if
            return
        end if
        if(target%category==0.or.target%id<1)return
        if(.not.allocated(selection%entries))call selection%clear()
        count=selection%count()
        index=target_index(selection,target)
        if(index==0)then
            selection%entries=[selection%entries,target]
        else if(mode==selection_toggle)then
            selection%entries=[selection%entries(:index-1),selection%entries(index+1:)]
        else if(index<count)then
            selection%entries=[selection%entries(:index-1),selection%entries(index+1:),target]
        end if
    end subroutine change_selection

    subroutine change_selection_batch(selection,targets,mode)
        class(selection_set_t), intent(inout) :: selection
        type(selection_target_t), intent(in) :: targets(:)
        integer, intent(in) :: mode
        type(selection_target_t), allocatable :: entries(:),ordered(:)
        integer, allocatable :: slots(:),previous(:),next(:)
        integer(int64), parameter :: weights(6)=[13_int64,109_int64,997_int64,2179_int64,4129_int64,8189_int64]
        integer :: old_count,capacity,i,n,count,head,tail,position,slot,feature,item_mode,before,after
        type(selection_target_t) :: target

        if(size(targets)==0)then
            if(mode==selection_replace)call selection%clear()
            return
        end if
        if(size(targets)==1)then
            call change_selection(selection,targets(1),mode)
            return
        end if
        old_count=0
        if(mode/=selection_replace)old_count=selection%count()
        capacity=old_count+size(targets)
        allocate(entries(capacity),previous(capacity),next(capacity))
        allocate(slots(shiftl(1_int64,bit_size(capacity)-leadz(capacity)+1)),source=0)
        n=0; count=0; head=0; tail=0
        do i=1,capacity
            if(i<=old_count)then
                target=selection%entries(i)
                item_mode=selection_add
            else
                target=targets(i-old_count)
                item_mode=mode
            end if
            if(target%category==0.or.target%id<1)cycle
            feature=merge(0,target%feature,target%category==selection_mesh)
            slot=1+int(modulo(sum(int([target%category,target%id,target%rank,target%part,target%item,feature],int64)*weights), &
                size(slots,kind=int64)))
            do
                position=slots(slot)
                if(position==0)exit
                if(same_target(entries(position),target))exit
                slot=1+modulo(slot,size(slots))
            end do
            if(position==0)then
                n=n+1
                position=n
                slots(slot)=position
            else if(head==position.or.previous(position)>0)then
                if(item_mode/=selection_toggle.and.tail==position)cycle
                before=previous(position)
                after=next(position)
                if(before==0)then
                    head=after
                else
                    next(before)=after
                end if
                if(after==0)then
                    tail=before
                else
                    previous(after)=before
                end if
                count=count-1
                previous(position)=0
                if(item_mode==selection_toggle)cycle
            end if
            entries(position)=target
            previous(position)=tail
            next(position)=0
            if(tail==0)then
                head=position
            else
                next(tail)=position
            end if
            tail=position
            count=count+1
        end do
        if(mode/=selection_replace.and..not.allocated(selection%entries).and.n==0)return
        allocate(ordered(count))
        position=head
        do i=1,count
            ordered(i)=entries(position)
            position=next(position)
        end do
        call move_alloc(ordered,selection%entries)
    end subroutine change_selection_batch

    subroutine clear_selection(selection)
        class(selection_set_t), intent(inout) :: selection

        call selection%reset()
        allocate(selection%entries(0))
    end subroutine clear_selection

end module forcad_studio_selection
