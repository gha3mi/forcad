submodule (forcad_studio_document) forcad_studio_document_groups
    use forcad_studio_patch_groups, only: save_multipatch, refresh_multipatch, stage_studio_join
    implicit none(type,external)

contains

    module procedure document_join
        type(multipatch_draft) :: draft
        character(:), allocatable :: error
        type(debug) :: issue
        integer :: i,id
        type(studio_document_t), pointer :: native

        native => self%storage()
        call stage_members(native,members,draft,error)
        if(len(error)>0)then
            call self%report('join',error)
            return
        end if
        draft%name=name
        if(present(connections))then
            allocate(draft%joins(size(connections)))
            do i=1,size(connections)
                call stage_studio_join(connections(i),draft%members,draft%joins(i),error)
                if(len(error)>0)then
                    call self%report('join',error)
                    return
                end if
            end do
        end if
        id=0
        call save_multipatch(native%multipatches,id,draft,error,native%patches,native%meshes,issue)
        if(len(error)==0)call group%multipatch(id)
        call self%report('join',error,issue)
    end procedure document_join

    module procedure document_validate
        type(studio_document_t), pointer :: native

        native => self%storage()
        valid=.false.
        if(.not.group%is_multipatch().or..not.self%exists(group))then
            call self%report('validate','Choose an existing multipatch.')
            return
        end if
        call refresh_multipatch(native%multipatches,group%id,.false.,native%patches)
        associate(check=>native%multipatches%groups(group%id)%validation)
            valid=check%valid
            if(valid)then
                call self%report('validate','')
            else
                call self%report('validate',check%message,check%diagnostic)
            end if
        end associate
    end procedure document_validate

    logical function has_join(self,group,index) result(found)
        class(studio_document_t), intent(in) :: self
        type(selection_target_t), intent(in) :: group
        integer, intent(in) :: index

        found=.false.
        if(.not.group%is_multipatch().or..not.self%exists(group))return
        associate(draft=>self%multipatches%groups(group%id)%definition)
            if(allocated(draft%joins))found=index>=1.and.index<=size(draft%joins)
        end associate
    end function has_join

    module procedure document_continuity
        type(studio_document_t), pointer :: native

        native => self%storage()
        order=-1
        if(present(geometric))geometric=.false.
        if(.not.has_join(native,group,index))then
            call self%report('continuity','Choose an existing multipatch connection.')
            return
        end if
        associate(c=>native%multipatches%groups(group%id)%definition%joins(index))
            order=c%continuity
            if(present(geometric))geometric=c%geometric
        end associate
        call self%report('continuity','')
    end procedure document_continuity

    module procedure document_disconnect
        type(multipatch_draft) :: draft
        character(:), allocatable :: error
        type(debug) :: issue
        integer :: id,n
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(.not.has_join(native,group,index))then
            call self%report('disconnect','Choose an existing multipatch connection.')
            return
        end if
        id=group%id
        associate(current=>native%multipatches%groups(id)%definition)
            draft%name=current%name
            draft%kind=current%kind
            draft%members=current%members
            n=size(current%joins)
            allocate(draft%joins(n-1))
            if(index>1)draft%joins(:index-1)=current%joins(:index-1)
            if(index<n)draft%joins(index:)=current%joins(index+1:)
        end associate
        call save_multipatch(native%multipatches,id,draft,error,native%patches,native%meshes,issue)
        call self%report('disconnect',error,issue)
    end procedure document_disconnect

    module procedure document_member_count
        type(studio_document_t), pointer :: native

        native=>self%storage()
        n=0
        if(.not.group%is_multipatch().or..not.self%exists(group))then
            call self%report('member_count','Choose an existing multipatch.')
            return
        end if
        associate(draft=>native%multipatches%groups(group%id)%definition)
            if(allocated(draft%members))n=size(draft%members)
        end associate
        call self%report('member_count','')
    end procedure document_member_count

    module procedure document_member
        type(studio_document_t), pointer :: native
        integer :: n

        n=self%member_count(group)
        if(self%err%has_error())return
        if(index<1.or.index>n)then
            call self%report('member','Choose an existing member position.')
            return
        end if
        native=>self%storage()
        associate(draft=>native%multipatches%groups(group%id)%definition)
            call item%patch(draft%kind,draft%members(index))
        end associate
    end procedure document_member

    module procedure document_connection_count
        type(studio_document_t), pointer :: native

        native=>self%storage()
        n=0
        if(.not.group%is_multipatch().or..not.self%exists(group))then
            call self%report('connection_count','Choose an existing multipatch.')
            return
        end if
        associate(draft=>native%multipatches%groups(group%id)%definition)
            if(allocated(draft%joins))n=size(draft%joins)
        end associate
        call self%report('connection_count','')
    end procedure document_connection_count

    ! Core connections refer to positions in the ordered member list. Studio
    ! stores project IDs so that reordering a list cannot redirect a join.
    module procedure document_connection
        type(studio_document_t), pointer :: native
        integer :: a,b,i

        if(present(checked))checked=.false.
        if(present(valid))valid=.false.
        native=>self%storage()
        if(.not.has_join(native,group,index))then
            call self%report('connection','Choose an existing multipatch connection.')
            return
        end if
        associate(entry=>native%multipatches%groups(group%id))
            associate(spec=>entry%definition%joins(index),members=>entry%definition%members)
                a=findloc(members,spec%patch_a,dim=1)
                b=findloc(members,spec%patch_b,dim=1)
                if(min(a,b)==0)then
                    call self%report('connection','A connection references a missing member.')
                    return
                end if
                if(allocated(spec%reparameterization))then
                    call value%define(a,spec%side_a,b,spec%side_b,spec%continuity,spec%reverse,spec%swap,spec%flip, &
                        spec%geometric,real(spec%reparameterization,rk))
                else
                    call value%define(a,spec%side_a,b,spec%side_b,spec%continuity,spec%reverse,spec%swap,spec%flip,spec%geometric)
                end if
                call self%report('connection','')
                if(.not.(present(checked).or.present(valid)))return
                if(.not.allocated(entry%revisions).or..not.allocated(entry%validation%joins))return
                if(size(entry%revisions)/=size(members).or.size(entry%validation%joins)<index)return
                do i=1,size(members)
                    if(entry%revisions(i)/=native%patches%patch_revision(entry%definition%kind,members(i)))return
                end do
                associate(check=>entry%validation%joins(index))
                    if(present(checked))checked=check%recorded.or.allocated(check%diagnostic)
                    if(present(valid))valid=check%valid
                end associate
            end associate
        end associate
    end procedure document_connection

    module procedure document_set_members
        type(studio_document_t), pointer :: native
        type(multipatch_draft) :: draft
        type(debug) :: issue
        character(:),allocatable :: error
        integer :: i,id

        native=>self%storage()
        if(.not.group%is_multipatch().or..not.self%exists(group))then
            call self%report('set_members','Choose an existing multipatch.')
            return
        end if
        id=group%id
        associate(current=>native%multipatches%groups(id)%definition)
            call stage_members(native,members,draft,error)
            if(len(error)>0)then
                call self%report('set_members',error)
                return
            end if
            if(draft%kind/=current%kind)then
                call self%report('set_members','Use members of the original dimension.')
                return
            end if
            if(size(draft%members)==size(current%members))then
                if(all(draft%members==current%members))then
                    call self%report('set_members','')
                    return
                end if
            end if
            draft%name=current%name
            if(allocated(current%joins))then
                do i=1,size(current%joins)
                    associate(join=>current%joins(i))
                        if(.not.any(draft%members==join%patch_a).or..not.any(draft%members==join%patch_b))then
                            call self%report('set_members','Disconnect the affected interface before removing its member.')
                            return
                        end if
                    end associate
                end do
                draft%joins=current%joins
            end if
        end associate
        call save_multipatch(native%multipatches,id,draft,error,native%patches,native%meshes,issue)
        call self%report('set_members',error,issue)
    end procedure document_set_members

    subroutine stage_members(native,members,draft,error)
        type(studio_document_t), intent(in) :: native
        type(selection_set_t), intent(in) :: members
        type(multipatch_draft), intent(out) :: draft
        character(:), allocatable, intent(out) :: error
        integer :: n,i

        n=members%count()
        error='Select at least two patches of the same dimension.'
        if(n<2)return
        error='Select existing whole patches of the same dimension.'
        allocate(draft%members(n))
        do i=1,n
            associate(item=>members%at(i))
                if(i==1)draft%kind=item%rank
                if(.not.item%is_patch().or.item%rank/=draft%kind.or..not.native%exists(item))return
                draft%members(i)=item%id
            end associate
        end do
        error=''
    end subroutine stage_members

    module procedure document_add_connection
        call change_connection(self,group,value)
    end procedure document_add_connection

    module procedure document_set_connection
        call change_connection(self,group,value,index)
    end procedure document_set_connection

    subroutine change_connection(self,group,value,index)
        use forcad_core, only: connection_t => connection
        use forcad_studio_multipatch, only: multipatch_join,same_join
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: group
        type(connection_t), intent(in) :: value
        integer, optional, intent(in) :: index
        type(studio_document_t), pointer :: native
        type(multipatch_draft) :: draft
        type(multipatch_join) :: join
        type(debug) :: issue
        character(:),allocatable :: error,operation
        integer :: n,id

        operation='add_connection'
        if(present(index))operation='set_connection'
        n=self%connection_count(group)
        if(self%err%has_error())return
        if(present(index))then
            if(index<1.or.index>n)then
                call self%report(operation,'Choose an existing multipatch connection.')
                return
            end if
        end if
        native=>self%storage()
        id=group%id
        associate(current=>native%multipatches%groups(id)%definition)
            call stage_studio_join(value,current%members,join,error)
            if(len(error)>0)then
                call self%report(operation,error)
                return
            end if
            if(present(index))then
                if(same_join(current%joins(index),join))then
                    call self%report(operation,'')
                    return
                end if
            end if
            draft%name=current%name
            draft%kind=current%kind
            draft%members=current%members
            allocate(draft%joins(n+merge(0,1,present(index))))
            if(n>0)draft%joins(:n)=current%joins
            if(present(index))then
                draft%joins(index)=join
            else
                draft%joins(n+1)=join
            end if
        end associate
        call save_multipatch(native%multipatches,id,draft,error,native%patches,native%meshes,issue)
        call self%report(operation,error,issue)
    end subroutine change_connection

end submodule forcad_studio_document_groups
