! Bridge the scene catalog to the native ForCAD multipatch containers.
module forcad_studio_multipatch
    use fordebug, only: debug,debug_error
    use forcad_studio_core_evaluation, only: studio_native_problem
    use forcad_studio_core_assembly, only: multipatch_join, multipatch_side_label, initialize_assembly, append_assembly_patch, &
        append_assembly_join, inspect_native_assembly
    use forcad_studio_patch, only: studio_native_patch, studio_patch_catalog
    implicit none(type, external)
    private

    public :: multipatch_draft, multipatch_join, multipatch_result, multipatch_join_result
    public :: inspect_multipatch, multipatch_side_label,same_join

    type :: multipatch_draft
        character(:), allocatable :: name
        integer :: kind=0
        integer, allocatable :: members(:)
        type(multipatch_join), allocatable :: joins(:)
    end type multipatch_draft

    type :: multipatch_join_result
        logical :: recorded=.false., valid=.false.
        type(debug), allocatable :: diagnostic
        character(:), allocatable :: message
    end type multipatch_join_result

    type :: multipatch_result
        logical :: valid=.false., rational=.false.
        integer :: kind=0, patches=0, connections=0, controls=0, shared_controls=0, checked_joins=0
        integer, allocatable :: members(:)
        type(debug) :: diagnostic
        character(:), allocatable :: message
        type(multipatch_join_result), allocatable :: joins(:)
    end type multipatch_result

contains

    pure logical function same_join(a,b) result(same)
        type(multipatch_join), intent(in) :: a,b

        same=.false.
        if(any([a%patch_a,a%side_a,a%patch_b,a%side_b,a%continuity]/= &
            [b%patch_a,b%side_a,b%patch_b,b%side_b,b%continuity]))return
        if(any([a%reverse,a%swap,a%flip,a%geometric].neqv.[b%reverse,b%swap,b%flip,b%geometric]))return
        if(a%geometric.and.a%continuity>0)then
            if(.not.allocated(a%reparameterization).or..not.allocated(b%reparameterization))return
            if(size(a%reparameterization)/=size(b%reparameterization))return
            if(any(a%reparameterization/=b%reparameterization))return
        end if
        same=.true.
    end function same_join

    subroutine inspect_multipatch(draft,result,native,patches,catalog,patch_ids,recheck,previous_rational)
        logical, optional, intent(in) :: recheck(:),previous_rational
        type(multipatch_draft), intent(in) :: draft
        type(multipatch_result), intent(out) :: result
        class(*), allocatable, intent(out), optional :: native
        type(studio_native_patch), optional, intent(in) :: patches(:)
        integer, optional, intent(in) :: patch_ids(:)
        type(studio_patch_catalog), intent(in), optional :: catalog
        class(*), allocatable :: group,geometry
        integer :: member,variant,id,i,a,b,join_count,override
        type(debug) :: issue
        logical :: partial,verify
        integer, allocatable :: selected(:)

        join_count=0
        if(allocated(draft%joins))join_count=size(draft%joins)
        partial=present(recheck).and.present(previous_rational)
        if(partial)partial=size(recheck)==join_count
        allocate(result%joins(join_count))
        do i=1,join_count
            result%joins(i)%message='Check the group members first.'
        end do
        call initialize_assembly(draft%kind,group)
        if(.not.allocated(group))then
            call reject(2057,'The assembly dimension is invalid.','Choose curves, surfaces or volumes.')
            return
        end if
        if(allocated(draft%members))then
            if(size(draft%members)<2)then
                call insufficient_members()
                return
            end if
        else
            call insufficient_members()
            return
        end if

        do member=1,size(draft%members)
            variant=draft%members(member)
            if(any(draft%members(:member-1)==variant))then
                call reject(2059,'A group cannot contain the same patch twice.','Select each member only once.')
                return
            end if
            override=0
            if(present(patches))then
                override=variant
                if(present(patch_ids))override=findloc(patch_ids,variant,dim=1)
            end if
            if(override/=0)then
                if(override<1.or.override>size(patches))then
                    call missing_member()
                    return
                end if
                if(.not.allocated(patches(override)%geometry))then
                    call missing_member()
                    return
                end if
                call append_assembly_patch(group,patches(override)%geometry,id)
            else
                if(.not.present(catalog))then
                    call missing_member()
                    return
                end if
                call catalog%copy_geometry(draft%kind,variant,geometry)
                if(.not.allocated(geometry))then
                    call missing_member()
                    return
                end if
                call append_assembly_patch(group,geometry,id)
            end if
            if(id/=member)then
                if(studio_native_problem(group,result%diagnostic))then
                    result%message=trim(result%diagnostic%get_message())
                else
                    call reject(2099,'A patch does not match the assembly dimension.','Select members of one dimension.')
                end if
                return
            end if
            result%patches=id
        end do

        do i=1,join_count
            associate(spec=>draft%joins(i),check=>result%joins(i))
                a=findloc(draft%members,spec%patch_a,dim=1)
                b=findloc(draft%members,spec%patch_b,dim=1)
                if(min(a,b)==0)then
                    call issue%set(code=2069,category='workspace',location='inspect_multipatch',severity=debug_error, &
                        message='Both sides must reference members of this group.',suggestion='Choose two sides from the current members.')
                else
                    verify=.true.
                    if(partial)verify=recheck(i)
                    if(verify)result%checked_joins=result%checked_joins+1
                    call append_assembly_join(group,draft%kind,spec,a,b,check%recorded,check%valid,issue,verify)
                    if(check%recorded)result%connections=result%connections+1
                end if
                if(.not.check%valid)then
                    check%message=trim(issue%get_message())
                    check%diagnostic=issue
                    if(result%diagnostic%ok)result%diagnostic=issue
                    cycle
                end if
                check%message='Continuity verified.'
                if(spec%continuity<0)check%message='Registered without continuity constraints.'
            end associate
        end do

        if(.not.all(result%joins%valid))then
            result%message=trim(result%diagnostic%get_message())
            return
        end if
        if(partial)selected=pack([(i,i=1,join_count)],recheck)
        call inspect_native_assembly(group,result%valid,result%rational,result%controls,result%shared_controls, &
            result%diagnostic,selected,previous_rational)
        if(.not.result%valid)then
            result%message=trim(result%diagnostic%get_message())
            return
        end if
        result%kind=draft%kind
        result%members=draft%members
        result%message='Multipatch validated.'
        if(join_count==0)result%message='Members validated. No interfaces defined.'
        if(present(native))call move_alloc(group,native)
    contains
        subroutine reject(code,message,suggestion)
            integer,intent(in) :: code
            character(*),intent(in) :: message,suggestion
            call result%diagnostic%set(code=code,category='workspace',location='inspect_multipatch', &
                message=message,suggestion=suggestion,severity=debug_error)
            result%message=message
        end subroutine reject

        subroutine insufficient_members()
            call reject(2058,'Select at least two patches of the same dimension.','Add another member to this group.')
        end subroutine insufficient_members

        subroutine missing_member()
            call reject(2068,'A member is missing from the project.','Select existing patches and check the member list.')
        end subroutine missing_member
    end subroutine inspect_multipatch

end module forcad_studio_multipatch
