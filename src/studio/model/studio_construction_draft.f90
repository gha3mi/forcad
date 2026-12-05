module studio_construction_draft
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_utils, only: disjoint_set_union,disjoint_set_map
    use studio_forcad, only: rk,studio_native_patch,native_patch_kind,sample_patch_geometry,multipatch_join
    use studio_interface_preview, only: interface_report,preview_patch_interfaces,interface_join, &
        matched,unjoined,ambiguous,missing,wrong_orientation,continuity_mismatch,unconstrained
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private
    public :: construction_draft,draft_outline,prepare_draft,prepare_single_draft

    type :: draft_outline
        real(rk),allocatable :: points(:,:)
        integer :: counts(3)=1,status(6)=0
    end type

    type :: construction_draft
        type(studio_native_patch),allocatable :: patches(:)
        type(draft_outline),allocatable :: outlines(:)
        character(96),allocatable :: names(:)
        type(multipatch_join),allocatable :: joins(:)
        type(interface_report) :: interfaces
        character(:),allocatable :: assembly,ticket,summary
        real(rk) :: lower(3),upper(3)
        integer(int64) :: stamp=0
        integer :: kind=0, extension_group=0
        type(multipatch_join) :: extension_join
        logical :: ready=.false.
    end type

contains
    subroutine prepare_single_draft(d,patch,name,group,join,error)
        type(construction_draft),allocatable,intent(out) :: d
        type(studio_native_patch),intent(inout) :: patch
        character(*),intent(in) :: name
        integer,intent(in) :: group
        type(multipatch_join),intent(in) :: join
        character(:),allocatable,intent(out) :: error
        allocate(d)
        allocate(d%patches(1))
        call move_alloc(patch%geometry,d%patches(1)%geometry)
        d%names=[name]
        d%assembly=''
        d%extension_group=group
        d%extension_join=join
        call prepare_draft(d,[multipatch_join::],[logical::],error)
        if(len(error)>0)then
            deallocate(d)
            return
        end if
        d%summary=trim(name)
        if(group>0)then
            d%outlines(1)%status(join%side_b)=matched
            d%summary=d%summary//' · join to patch '//integer_text(join%patch_a)//', face '//integer_text(join%side_a)
        end if
    end subroutine

    subroutine prepare_draft(d,expected,oriented,error)
        type(construction_draft),intent(inout) :: d
        type(multipatch_join),intent(in) :: expected(:)
        logical,intent(in) :: oriented(:)
        character(:),allocatable,intent(out) :: error
        type(multipatch_join),allocatable :: joins(:)
        real(rk),allocatable :: xyz(:,:),controls(:,:)
        integer :: n,i,rank,ndim,sides,j,a,b,sa,sb,njoin,tag
        integer,allocatable :: parent(:),component(:),members(:)
        n=size(d%patches)
        parent=[(i,i=1,n)]
        d%lower=huge(1.0_rk)
        d%upper=-huge(1.0_rk)
        allocate(d%outlines(n))
        d%kind=native_patch_kind(d%patches(1)%geometry)
        do i=1,n
            rank=native_patch_kind(d%patches(i)%geometry)
            error='An assembly needs at least two outputs of the same dimension.'
            if(len(d%assembly)>0.and.(rank/=d%kind.or.n<2))return
            associate(outline=>d%outlines(i))
                outline%counts(:rank)=9
                error='ForCAD could not sample '//trim(d%names(i))//' for the construction preview.'
                if(.not.sample_patch_geometry(d%patches(i)%geometry,outline%counts,xyz,controls))return
                ndim=size(xyz,2)
                if(ndim<1.or.ndim>3.or.size(xyz,1)/=product(outline%counts))return
                if(.not.all(ieee_is_finite(xyz)))return
                allocate(outline%points(3,size(xyz,1)),source=0.0_rk)
                outline%points(:ndim,:)=transpose(xyz)
                d%lower=min(d%lower,minval(outline%points,dim=2))
                d%upper=max(d%upper,maxval(outline%points,dim=2))
            end associate
        end do
        error=''
        d%ready=.true.
        d%summary=integer_text(n)//' construction outputs'
        if(len(d%assembly)==0)return
        sides=2*d%kind
        members=[(i,i=1,n)]
        call preview_patch_interfaces(kind=d%kind,members=members,intended=expected,check_orientation=oriented, &
            report=d%interfaces,error=error,native=d%patches)
        if(len(error)>0)return
        allocate(joins(d%interfaces%count))
        njoin=0
        do j=1,d%interfaces%count
            associate(row=>d%interfaces%rows(j))
                if(row%b<=0)cycle
                a=(row%a-1)/sides+1
                b=(row%b-1)/sides+1
                sa=mod(row%a-1,sides)+1
                sb=mod(row%b-1,sides)+1
                tag=row%status
                if(tag==unjoined.and.size(expected)>0)cycle
                if(any(tag==[matched,unconstrained]).and.any(d%outlines(a)%status(sa)==[matched,unconstrained]))then
                    error='Each expected interface must be specified once.'
                    return
                end if
                d%outlines(a)%status(sa)=max(tag,d%outlines(a)%status(sa))
                d%outlines(b)%status(sb)=max(tag,d%outlines(b)%status(sb))
                if(.not.any(tag==[matched,unjoined,unconstrained]))cycle
                call disjoint_set_union(parent,a,b)
                njoin=njoin+1
                joins(njoin)=interface_join(d%kind,members,row,expected)
            end associate
        end do
        d%joins=joins(:njoin)
        call disjoint_set_map(parent,component)
        d%ready=maxval(component)==1.and.njoin>0.and.all(d%interfaces%totals([ambiguous,missing,wrong_orientation,continuity_mismatch])==0)
        d%summary=d%assembly//' · '//d%summary//', '//integer_text(njoin)//' proposed joins, '// &
            integer_text(d%interfaces%ambiguous_sides)//' ambiguous sides, '//integer_text(d%interfaces%totals(missing))//' missing joins.'
        if(d%interfaces%totals(continuity_mismatch)>0)d%summary=d%summary//' Continuity mismatches: '//integer_text(d%interfaces%totals(continuity_mismatch))//'.'
        if(maxval(component)>1)d%summary=d%summary//' Disconnected components: '//integer_text(maxval(component))//'.'
        if(.not.d%ready)d%summary=d%summary//' Revise the patches or intended interfaces before Apply.'
    end subroutine
end module studio_construction_draft
