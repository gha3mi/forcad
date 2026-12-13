module studio_coordinate_frames
    use forcad, only: coordinate_frame
    use studio_project_stream, only: write_text,read_text,integer_units,real_units,remaining_file_units
    implicit none(type, external)
    private
    public :: frame_collection,read_frames,write_frames

    type :: named_frame
        character(:),allocatable :: name
        type(coordinate_frame) :: placement
    end type named_frame

    type :: frame_collection
        type(named_frame),allocatable :: entries(:)
        integer :: active=0
    contains
        procedure :: count=>frame_count
        procedure :: index_of, current, placement_at, matches_placement, name_at, append, equivalent
    end type frame_collection

contains
    pure integer function frame_count(self) result(n)
        class(frame_collection),intent(in) :: self
        n=0
        if(allocated(self%entries))n=size(self%entries)
    end function frame_count

    pure function name_at(self,i) result(name)
        class(frame_collection),intent(in) :: self
        integer,intent(in) :: i
        character(:),allocatable :: name
        name='World'
        if(i>0.and.i<=self%count())name=self%entries(i)%name
    end function name_at

    pure integer function index_of(self,name) result(index)
        class(frame_collection),intent(in) :: self
        character(*),intent(in) :: name
        integer :: i
        index=-1
        do i=0,self%count()
            if(trim(adjustl(name))/=self%name_at(i))cycle
            index=i
            return
        end do
    end function index_of

    pure function current(self) result(frame)
        class(frame_collection),intent(in) :: self
        type(coordinate_frame) :: frame
        frame=self%placement_at(self%active)
    end function current

    pure function placement_at(self,index) result(frame)
        class(frame_collection),intent(in) :: self
        integer,intent(in) :: index
        type(coordinate_frame) :: frame
        if(index>0.and.index<=self%count())frame=self%entries(index)%placement
    end function placement_at

    pure logical function matches_placement(self,other,index) result(matches)
        class(frame_collection),intent(in) :: self
        type(frame_collection),intent(in) :: other
        integer,intent(in) :: index
        type(coordinate_frame) :: a,b
        integer :: live_index
        matches=.false.
        if(index<0.or.index>self%count())return
        live_index=other%index_of(self%name_at(index))
        if(live_index<0)return
        a=self%placement_at(index)
        b=other%placement_at(live_index)
        matches=all(a%origin==b%origin).and.all(a%axes==b%axes)
    end function matches_placement

    logical function append(self,name,frame) result(ok)
        class(frame_collection),intent(inout) :: self
        character(*),intent(in) :: name
        type(coordinate_frame),intent(in) :: frame
        type(named_frame),allocatable :: next(:)
        integer :: n,i
        ok=.false.
        if(len_trim(adjustl(name))==0.or.self%index_of(name)>=0.or..not.frame%valid())return
        if(any([(iachar(name(i:i))<32,i=1,len_trim(name))]))return
        n=self%count()
        allocate(next(n+1))
        if(n>0)next(:n)=self%entries
        next(n+1)%name=trim(adjustl(name))
        next(n+1)%placement=frame
        call move_alloc(next,self%entries)
        self%active=n+1
        ok=.true.
    end function append

    pure logical function equivalent(self,other) result(equal)
        class(frame_collection),intent(in) :: self
        type(frame_collection),intent(in) :: other
        integer :: i
        equal=.false.
        if(self%active/=other%active.or.self%count()/=other%count())return
        do i=1,self%count()
            if(self%name_at(i)/=other%name_at(i))return
            if(any(self%entries(i)%placement%origin/=other%entries(i)%placement%origin))return
            if(any(self%entries(i)%placement%axes/=other%entries(i)%placement%axes))return
        end do
        equal=.true.
    end function equivalent

    subroutine write_frames(unit,frames,status)
        integer,intent(in) :: unit
        type(frame_collection),intent(in) :: frames
        integer,intent(out) :: status
        integer :: i
        write(unit,iostat=status)'FRAM',frames%count(),frames%active
        do i=1,frames%count()
            if(status/=0)return
            call write_text(unit,frames%entries(i)%name,status)
            if(status/=0)return
            write(unit,iostat=status)frames%entries(i)%placement
            if(status/=0)return
        end do
    end subroutine write_frames

    subroutine read_frames(unit,frames,status)
        integer,intent(in) :: unit
        type(frame_collection),intent(out) :: frames
        integer,intent(out) :: status
        integer :: n,i,active,j
        character(4) :: marker
        read(unit,iostat=status)marker,n,active
        if(status/=0)return
        status=1
        if(marker/='FRAM'.or.n<0.or.active<0.or.active>n)return
        if(n>remaining_file_units(unit)/(12*real_units+integer_units+1))return
        allocate(frames%entries(n),stat=status)
        do i=1,n
            if(status/=0)return
            associate(entry=>frames%entries(i))
                call read_text(unit,entry%name,status)
                if(status/=0)return
                if(entry%name=='World'.or.any([(iachar(entry%name(j:j))<32,j=1,len(entry%name))]))then
                    status=1
                    return
                end if
                do j=1,i-1
                    if(frames%entries(j)%name==entry%name)then
                        status=1
                        return
                    end if
                end do
                read(unit,iostat=status)entry%placement
                if(status/=0)return
                if(.not.entry%placement%valid())status=1
            end associate
        end do
        frames%active=active
    end subroutine read_frames
end module studio_coordinate_frames
