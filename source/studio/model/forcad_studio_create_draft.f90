module forcad_studio_create_draft
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: curve_t => curve, surface_t => surface, volume_t => volume, pattern_t => pattern, topology, rk
    use forcad_studio_patch_groups, only: multipatch_collection
    use forcad_studio_selection, only: selection_target_t
    use forcad_studio_core_transforms, only: studio_native_patch, native_patch_kind
    use forcad_studio_core_data, only: sample_patch_geometry
    use forcad_studio_core_assembly, only: multipatch_join
    use forcad_studio_interface_preview, only: interface_report,preview_patch_interfaces,plan_interface_joins, &
        matched,unjoined,missing,continuity_mismatch,unconstrained
    use forcad_studio_labels, only: integer_text
    implicit none(type,external)
    private
    integer,parameter,public :: outline_resolution=9
    public :: construction_draft,draft_outline,prepare_draft,prepare_single_draft

    public :: section_preview_spec,section_preview

    type :: section_preview_spec
        real(rk),allocatable :: stations(:)
        logical :: sweep=.false.
    end type

    type, public :: boundary_result
        integer :: mode=0,side_sources(6)=0,side_axes(2,6)=0
        integer,allocatable :: corner_ids(:)
        real(rk),allocatable :: trim_points(:,:,:)
    end type

    type, extends(boundary_result) :: draft_outline
        real(rk),allocatable :: points(:,:)
        real(rk),allocatable :: sections(:,:,:)
        logical :: sweep=.false.
        integer :: counts(3)=1,status(6)=0
    end type

    type :: pattern_publication
        character(:),allocatable :: parameter
        type(pattern_t) :: request
        integer(int64) :: document_revision=0
        type(multipatch_collection) :: groups
        type(selection_target_t),allocatable :: added(:)
        integer,allocatable :: patch_ids(:,:),resolutions(:,:)
        character(:),allocatable :: names(:)
        integer :: source_count=0
        real(rk) :: step(3)=0,step_angle=0
    end type

    type :: construction_draft
        type(pattern_publication),allocatable :: pattern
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
    function section_preview(op,n,parameters) result(spec)
        character(*),intent(in) :: op
        integer,intent(in) :: n
        real(rk),optional,intent(in) :: parameters(:)
        type(section_preview_spec) :: spec
        integer :: i
        select case(op)
        case('sweep')
            spec%sweep=.true.
            spec%stations=[0.0_rk,0.5_rk,1.0_rk]
        case('loft')
            if(present(parameters))then
                spec%stations=parameters
            else if(n>=2)then
                spec%stations=[(real(i-1,rk)/real(n-1,rk),i=1,n)]
            end if
        case default
            return
        end select
    end function

    subroutine sample_sections(patch,outline,spec)
        type(studio_native_patch),intent(in) :: patch
        type(draft_outline),intent(inout) :: outline
        type(section_preview_spec),intent(in) :: spec
        type(curve_t) :: curve
        type(surface_t) :: surface
        real(rk),allocatable :: knots(:),points(:,:),controls(:,:)
        real(rk) :: t,bounds(2)
        integer :: i,counts(3),rank
        logical :: ok
        if(.not.allocated(spec%stations))return
        rank=count(outline%counts>1)
        counts=outline%counts
        counts(rank)=1
        select type(g=>patch%geometry)
        type is(surface_t)
            knots=g%knots(2)
            bounds=knots([g%degree(2)+1,g%control_count(2)+1])
        type is(volume_t)
            knots=g%knots(3)
            bounds=knots([g%degree(3)+1,g%control_count(3)+1])
        class default
            return
        end select
        outline%sweep=spec%sweep
        allocate(outline%sections(3,product(counts),size(spec%stations)),source=0.0_rk)
        do i=1,size(spec%stations)
            t=spec%stations(i)
            if(spec%sweep)t=(1.0_rk-t)*bounds(1)+t*bounds(2)
            select type(g=>patch%geometry)
            type is(surface_t)
                curve=g%slice(2,t)
                ok=sample_patch_geometry(curve,counts,points,controls)
            type is(volume_t)
                surface=g%slice(3,t)
                ok=sample_patch_geometry(surface,counts,points,controls)
            class default
                ok=.false.
            end select
            if(.not.ok)then
                deallocate(outline%sections)
                return
            end if
            outline%sections(:size(points,2),:,i)=transpose(points)
        end do
    end subroutine

    subroutine prepare_single_draft(d,patch,name,group,join,error,spec)
        type(section_preview_spec),optional,intent(in) :: spec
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
        if(present(spec))call sample_sections(d%patches(1),d%outlines(1),spec)
        d%summary=trim(name)
        if(group>0)then
            d%outlines(1)%status(join%side_b)=matched
            d%summary=d%summary//' · join to patch '//integer_text(join%patch_a)//', face '//integer_text(join%side_a)
        end if
    end subroutine

    subroutine prepare_draft(d,expected,oriented,error,specs)
        type(section_preview_spec),optional,intent(in) :: specs(:)
        type(construction_draft),intent(inout) :: d
        type(multipatch_join),intent(in) :: expected(:)
        logical,intent(in) :: oriented(:)
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: blocked
        real(rk),allocatable :: xyz(:,:),controls(:,:)
        integer :: n,i,rank,ndim,sides,j,a,b,sa,sb,tag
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
                outline%counts(:rank)=outline_resolution
                error='ForCAD could not sample '//trim(d%names(i))//' for the construction preview.'
                if(.not.sample_patch_geometry(d%patches(i)%geometry,outline%counts,xyz,controls))return
                ndim=size(xyz,2)
                if(ndim<1.or.ndim>3.or.size(xyz,1)/=product(outline%counts))return
                if(.not.all(ieee_is_finite(xyz)))return
                allocate(outline%points(3,size(xyz,1)),source=0.0_rk)
                outline%points(:ndim,:)=transpose(xyz)
                if(present(specs))call sample_sections(d%patches(i),outline,specs(i))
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
        call plan_interface_joins(d%interfaces,d%kind,members,0,size(expected)==0,d%joins,blocked)
        do j=1,d%interfaces%count
            associate(row=>d%interfaces%rows(j))
                if(row%b<=0)cycle
                if(size(expected)>0.and..not.row%proposed)cycle
                a=(row%a-1)/sides+1
                b=(row%b-1)/sides+1
                sa=mod(row%a-1,sides)+1
                sb=mod(row%b-1,sides)+1
                tag=row%status
                d%outlines(a)%status(sa)=max(tag,d%outlines(a)%status(sa))
                d%outlines(b)%status(sb)=max(tag,d%outlines(b)%status(sb))
                if(.not.any(tag==[matched,unjoined,unconstrained]))cycle
                call topology%disjoint_set_union(parent,a,b)
            end associate
        end do
        call topology%disjoint_set_map(parent,component)
        d%ready=maxval(component)==1.and.size(d%joins)>0.and.len(blocked)==0
        d%summary=d%assembly//' · '//d%summary//', '//integer_text(size(d%joins))//' proposed joins, '// &
            integer_text(d%interfaces%ambiguous_sides)//' sides with multiple geometric matches, '//integer_text(d%interfaces%totals(missing))//' missing joins.'
        if(d%interfaces%totals(continuity_mismatch)>0)d%summary=d%summary//' Continuity mismatches: '//integer_text(d%interfaces%totals(continuity_mismatch))//'.'
        if(maxval(component)>1)d%summary=d%summary//' Disconnected components: '//integer_text(maxval(component))//'.'
        if(len(blocked)>0)d%summary=d%summary//' '//blocked
        if(.not.d%ready)d%summary=d%summary//' Revise the patches or intended interfaces before Apply.'
    end subroutine
end module forcad_studio_create_draft
