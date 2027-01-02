! Optional FCAD analysis block. The owner determines entity counts. No
! coordinates, connectivity, display buffers or session stamps are serialized.
module forcad_studio_project_fields
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk,analysis_data
    use fordebug, only: debug
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_selection, only: selection_target_t
    use forcad_studio_fields, only: field_store,initialize_analysis
    use forcad_studio_patch, only: studio_patch_catalog
    use forcad_studio_mesh, only: studio_mesh_t
    use forcad_studio_patch_groups, only: multipatch_collection
    use forcad_studio_project_stream, only: write_text,read_text,integer_units,real_units,remaining_file_units
    implicit none(type,external)
    private
    public :: write_project_fields,read_project_fields
    character(*), parameter :: signature='FCADFLD1', timed_signature='FCADFLD2', policy_signature='FCADSIM1'

    ! The temporary writer collects offsets without altering the active index.
    ! Only a successful atomic replacement can publish the new locations.
    type, public :: field_offset
        integer(int64) :: position=0, guard=0
    end type
contains

    subroutine write_project_fields(unit,doc,status,offsets)
        integer, intent(in) :: unit
        type(studio_document_t), intent(inout) :: doc
        integer, intent(out) :: status
        type(field_offset), allocatable, intent(out) :: offsets(:)
        type(debug) :: issue
        logical :: timed
        integer :: i,n
        integer, allocatable :: selected(:)

        status=0
        ! Save an inert preference only, never a connection or a pending job.
        if(doc%fields%simulation_policy/=0)then
            write(unit,iostat=status)policy_signature,doc%fields%simulation_policy
            if(status/=0)return
        end if
        if(doc%fields%count()==0)return
        n=0
        timed=.false.
        allocate(selected(doc%fields%count()))
        do i=1,doc%fields%count()
            associate(entry=>doc%fields%entries(i))
                if(entry%data%set_count()+entry%data%field_count()==0)cycle
                if(doc%field_index(entry%target)/=i)then
                    ! Hidden records (e.g. following a remesh) remain reachable
                    ! via Undo even though they are absent from this save.
                    if(entry%data%is_indexed())then
                        call entry%data%materialize(issue)
                        if(issue%has_error())then
                            status=1
                            return
                        end if
                    end if
                    cycle
                end if
                if(entry%data%step_count()>0)timed=.true.
                n=n+1
                selected(n)=i
            end associate
        end do
        if(n==0)return
        if(timed)allocate(offsets(doc%fields%count()))
        write(unit,iostat=status)merge(timed_signature,signature,timed),n
        if(status/=0)return
        do i=1,n
            associate(entry=>doc%fields%entries(selected(i)))
                write(unit,iostat=status)entry%target%category,entry%target%id,entry%target%rank
                if(status/=0)return
                call write_records(unit,entry%data,status)
                if(status/=0)return
                if(timed)call write_series(unit,entry%data,offsets(selected(i)),status)
                if(status/=0)return
            end associate
        end do
    end subroutine

    subroutine write_records(unit,data,status)
        integer, intent(in) :: unit
        type(analysis_data), intent(in) :: data
        integer, intent(out) :: status
        integer :: i,j,n,c,first,last
        real(rk) :: values(4096)
        character(:), allocatable :: label

        write(unit,iostat=status)data%set_count(),data%field_count()
        if(status/=0)return
        do i=1,data%set_count()
            call write_text(unit,data%set_name(i),status)
            if(status/=0)return
            n=data%set_size(i)
            write(unit,iostat=status)data%set_location(i),n,(data%set_member(i,j),j=1,n)
            if(status/=0)return
            if(data%set_location(i)=='side')then
                write(unit,iostat=status)(data%set_side(i,j),j=1,n)
                if(status/=0)return
            end if
        end do
        do i=1,data%field_count()
            call write_text(unit,data%field_name(i),status)
            if(status/=0)return
            label=data%field_unit(i)
            write(unit,iostat=status)data%field_location(i),data%components(i),len(label),label
            if(status/=0)return
            n=data%entity_count(data%field_location(i))
            do c=1,data%components(i)
                first=1
                do while(first<=n)
                    last=first+min(n-first,size(values)-1)
                    do j=first,last
                        values(j-first+1)=data%value(i,j,c)
                    end do
                    write(unit,iostat=status)values(:last-first+1)
                    if(status/=0.or.last==n)exit
                    first=last+1
                end do
                if(status/=0)return
            end do
        end do
    end subroutine

    ! Each series references existing field schemas by ascending ID. Its
    ! per-step stride follows directly from the owner counts and components.
    subroutine write_series(unit,data,offset,status)
        integer, intent(in) :: unit
        type(analysis_data), intent(in) :: data
        type(field_offset), intent(out) :: offset
        integer, intent(out) :: status
        type(debug) :: issue
        integer, allocatable :: ids(:)
        integer :: n,i,steps

        steps=data%step_count()
        write(unit,iostat=status)steps
        if(status/=0.or.steps==0)return
        n=0
        allocate(ids(data%field_count()))
        do i=1,data%field_count()
            if(.not.data%is_transient(i))cycle
            n=n+1
            ids(n)=i
        end do
        call system_clock(count=offset%guard)
        write(unit,iostat=status)n,ids(:n),(data%step_time(i),i=1,steps),offset%guard
        if(status/=0)return
        inquire(unit=unit,pos=offset%position,iostat=status)
        if(status/=0)return
        call data%write_steps(unit,issue)
        if(issue%has_error())then
            status=1
            return
        end if
        write(unit,iostat=status)offset%guard
        if(status/=0)return
    end subroutine

    subroutine read_project_fields(unit,path,patches,groups,meshes,fields,status)
        character(*), intent(in) :: path
        integer, intent(in) :: unit
        type(studio_patch_catalog), target, intent(in) :: patches
        type(multipatch_collection), intent(in) :: groups
        type(studio_mesh_t), allocatable, intent(in) :: meshes(:)
        type(field_store), intent(out) :: fields
        integer, intent(out) :: status
        character(len(signature)) :: header
        type(selection_target_t) :: item
        type(analysis_data) :: data
        integer :: i,n,sets,results,io

        status=1
        read(unit,iostat=io)header,n
        if(io/=0)return
        if(header==policy_signature)then
            if(n<1.or.n>2)return
            fields%simulation_policy=n
            if(remaining_file_units(unit)==0)then
                status=0
                return
            end if
            read(unit,iostat=io)header,n
            if(io/=0)return
        end if
        if(header/=signature.and.header/=timed_signature)return
        if(n<1.or.5_int64*n>remaining_file_units(unit)/integer_units)return
        do i=1,n
            read(unit,iostat=io)item%category,item%id,item%rank,sets,results
            if(io/=0)return
            if(.not.item%is_whole().or.fields%find(item,0_int64)/=0)return
            if(sets<0.or.results<0.or.max(sets,results)==0)return
            if(int(sets,int64)+results>remaining_file_units(unit)/integer_units)return
            call initialize_analysis(item,patches,groups,meshes,data)
            if(.not.data%err%ok.or.data%rank()==0)return
            call read_records(unit,data,sets,results,io)
            if(io/=0)return
            if(header==timed_signature)call read_series(unit,path,data,io)
            if(io/=0)return
            call fields%append(item,0_int64,data)
        end do
        status=0
    end subroutine

    subroutine read_series(unit,path,data,status)
        integer, intent(in) :: unit
        character(*), intent(in) :: path
        type(analysis_data), intent(inout) :: data
        integer, intent(out) :: status
        integer :: io,n,i,steps
        integer, allocatable :: ids(:)
        real(rk), allocatable :: times(:)
        integer(int64) :: width,limit,count,position,guard,trailer

        status=1
        read(unit,iostat=io)steps
        if(io/=0)return
        if(steps==0)then
            status=0
            return
        end if
        if(steps<1.or.steps>remaining_file_units(unit)/real_units)return
        read(unit,iostat=io)n
        if(io/=0)return
        if(n<1.or.n>data%field_count().or.n>remaining_file_units(unit)/integer_units)return
        allocate(ids(n),stat=io)
        if(io/=0)return
        read(unit,iostat=io)ids
        if(io/=0)return
        if(any(ids<1).or.any(ids>data%field_count()))return
        if(any(ids(2:)<=ids(:n-1)))return
        ! Check the full payload before allocating or multiplying by steps.
        limit=remaining_file_units(unit)/real_units/steps-1
        width=0
        do i=1,n
            count=int(data%entity_count(data%field_location(ids(i))),int64)*data%components(ids(i))
            if(count>limit-width)return
            width=width+count
        end do
        allocate(times(steps),stat=io)
        if(io/=0)return
        read(unit,iostat=io)times,guard
        if(io/=0)return
        inquire(unit=unit,pos=position,iostat=io)
        if(io/=0)return
        if(width*steps*real_units>=remaining_file_units(unit))return
        read(unit,pos=position+width*steps*real_units,iostat=io)trailer
        if(io/=0)return
        if(trailer/=guard)return
        call data%index_series(path,times,ids,position,guard)
        if(data%err%ok)status=0
    end subroutine

    subroutine read_records(unit,data,sets,results,status)
        integer, intent(in) :: unit,sets,results
        type(analysis_data), intent(inout) :: data
        integer, intent(out) :: status
        integer :: io,i,n,columns,length
        integer, allocatable :: ids(:),sides(:)
        real(rk), allocatable :: values(:,:)
        character(11) :: location
        character(:), allocatable :: name,label

        status=1
        do i=1,sets
            call read_text(unit,name,io)
            if(io/=0)return
            read(unit,iostat=io)location,n
            if(io/=0)return
            if(n<1.or.n>remaining_file_units(unit)/integer_units)return
            if(n>int(data%entity_count(location),int64)*merge(2*data%rank(),1,location=='side'))return
            allocate(ids(n),stat=io)
            if(io/=0)return
            read(unit,iostat=io)ids
            if(io/=0)return
            if(location=='side')then
                if(n>remaining_file_units(unit)/integer_units)return
                allocate(sides(n),stat=io)
                if(io/=0)return
                read(unit,iostat=io)sides
                if(io/=0)return
                call data%add_set(name,location,ids,sides)
                deallocate(sides)
            else
                call data%add_set(name,location,ids)
            end if
            if(.not.data%err%ok)return
            deallocate(ids)
        end do
        do i=1,results
            call read_text(unit,name,io)
            if(io/=0)return
            read(unit,iostat=io)location,columns,length
            if(io/=0)return
            if(length<0.or.length>remaining_file_units(unit))return
            allocate(character(length)::label,stat=io)
            if(io/=0)return
            if(length>0)read(unit,iostat=io)label
            if(io/=0)return
            n=data%entity_count(location)
            if(columns<1.or.n<1.or.location=='side')return
            if(int(n,int64)*columns>remaining_file_units(unit)/real_units)return
            allocate(values(n,columns),stat=io)
            if(io/=0)return
            read(unit,iostat=io)values
            if(io/=0)return
            call data%add_field(name,location,values,label)
            if(.not.data%err%ok)return
            deallocate(values,label)
        end do
        status=0
    end subroutine
end module forcad_studio_project_fields
