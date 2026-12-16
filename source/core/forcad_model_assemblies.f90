!> Connected design results. Member identities are graph handles. The
!! local patch numbers of a connection index the ordered member list.
module forcad_model_assemblies
    use, intrinsic :: iso_fortran_env, only: int64
    use fordebug, only: debug
    use forcad_kinds, only: rk
    use forcad_utils, only: disjoint_set_union, disjoint_set_map
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forcad_multipatch, only: multipatch_connection, interface_sampling, valid_connection_metadata, structured_mesh_fits, &
        solve_control_correction, apply_control_correction
    use forcad_multipatch_curve, only: nurbs_multipatch_curve
    use forcad_multipatch_surface, only: nurbs_multipatch_surface
    use forcad_multipatch_volume, only: nurbs_multipatch_volume, structured_mesh_part, join_structured_mesh
    implicit none
    private
    public :: connected_group, connected_mesh, same_joins, write_joins, read_joins, fits_stream

    type :: connected_group
        integer :: definition_id=0
        integer, allocatable :: members(:)
        type(nurbs_multipatch_curve), allocatable :: curves
        type(nurbs_multipatch_surface), allocatable :: surfaces
        type(nurbs_multipatch_volume), allocatable :: volumes
    contains
        procedure :: connect
        procedure :: edit_control
        procedure :: sample
    end type

    type :: connected_mesh
        real(rk), allocatable :: points(:,:)
        integer, allocatable :: cells(:,:), counts(:,:)
    end type

contains

    ! Validate each interface with the native connect method. Test physical
    ! continuity once on the complete group, including nested trace spaces.
    subroutine connect(self,joins,error)
        class(connected_group), intent(inout) :: self
        type(multipatch_connection), intent(in) :: joins(:)
        character(:), allocatable, intent(out) :: error
        character(5), parameter :: sides(6)=[character(5) :: 'u_min','u_max','v_min','v_max','w_min','w_max']
        character(5), parameter :: ends(2)=[character(5) :: 'left','right']
        integer, allocatable :: parent(:),component(:)
        logical, allocatable :: used(:,:)
        real(rk), allocatable :: jet(:),transition(:,:,:,:),projective(:,:,:)
        real(rk), allocatable :: edge(:,:,:),factor(:,:)
        integer :: i,n,d,a,b,sa,sb,order
        logical :: reverse,geometric,ok
        character(24) :: label

        n=size(self%members)
        d=1
        if (allocated(self%surfaces)) d=2
        if (allocated(self%volumes)) d=3
        parent=[(i,i=1,n)]
        allocate(used(2*d,n),source=.false.)
        do i=1,size(joins)
            associate(c=>joins(i))
                write(label,'(i0)') i
                error='Invalid orientation or continuity at join '//trim(label)//'.'
                if (.not.valid_connection_metadata(c,n,d)) return
                if (d<3.and.(c%is_swapped().or.any(c%is_flipped([1,2])))) return
                a=c%get_patch_a()
                b=c%get_patch_b()
                sa=c%get_side_a()
                sb=c%get_side_b()
                order=c%get_continuity()
                if (order<0.or.(a==b.and.sa==sb)) return
                if (used(sa,a).or.used(sb,b)) then
                    error='Boundary already connected at join '//trim(label)//'.'
                    return
                end if
                used(sa,a)=.true.
                used(sb,b)=.true.
                call disjoint_set_union(parent,a,b)
                reverse=c%is_reversed()
                geometric=c%is_geometric()
                if (geometric) then
                    jet=c%get_reparameterization()
                    if (size(jet)==0) deallocate(jet)
                    if (c%has_transition_jet()) transition=c%get_transition_jet()
                    if (c%has_projective_jet()) projective=c%get_projective_jet()
                end if
                error='Incompatible trace spaces or continuity order at join '//trim(label)//'.'
                select case(d)
                case(1)
                    call self%curves%connect(a,ends(sa),b,ends(sb),order,reverse,geometric,jet)
                    if (.not.self%curves%err%ok) return
                case(2)
                    if (allocated(transition)) edge=transition(:,1,:,:)
                    if (allocated(projective)) factor=projective(:,1,:)
                    call self%surfaces%connect(a,sides(sa),b,sides(sb),order,reverse,geometric,jet,edge,factor)
                    if (allocated(edge)) deallocate(edge)
                    if (allocated(factor)) deallocate(factor)
                    if (.not.self%surfaces%err%ok) return
                case default
                    call self%volumes%connect(a,sides(sa),b,sides(sb),order,reverse,c%is_swapped(),c%is_flipped([1,2]), &
                        geometric,jet,transition,projective)
                    if (.not.self%volumes%err%ok) return
                end select
                if (allocated(jet)) deallocate(jet)
                if (allocated(transition)) deallocate(transition)
                if (allocated(projective)) deallocate(projective)
            end associate
        end do
        call disjoint_set_map(parent,component)
        error='Connect every member of the assembly.'
        if (any(component/=component(1))) return
        ok=.false.
        if (allocated(self%curves)) ok=self%curves%is_valid()
        if (allocated(self%surfaces)) ok=self%surfaces%is_valid()
        if (allocated(self%volumes)) ok=self%volumes%is_valid()
        error='The oriented boundaries do not meet the requested continuity.'
        if (ok) error=''
    end subroutine

    ! Reassemble from exact controls, without mutating the driving patches.
    ! The compact map shares a single edit across every copy of a control.
    subroutine edit_control(self,member,index,values,joins,result,error)
        class(connected_group), intent(in) :: self
        integer, intent(in) :: member,index
        real(rk), intent(in) :: values(:)
        type(multipatch_connection), intent(in) :: joins(:)
        type(connected_group), intent(out) :: result
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: offsets(:),map(:),rows(:),columns(:)
        real(rk), allocatable :: work(:,:),coeff(:),delta(:,:)
        real(rk) :: origin(3),current
        logical, allocatable :: pinned(:)
        type(debug) :: status
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        integer :: i,n,selected
        logical :: affected

        error='Select an existing assembly control.'
        if (allocated(self%curves)) then
            offsets=self%curves%cmp_dof_offsets()
            map=self%curves%cmp_dof_map()
            call self%curves%cmp_dof_constraint(rows,columns,coeff,field=.true.,err=status)
            allocate(result%curves)
        else if (allocated(self%surfaces)) then
            offsets=self%surfaces%cmp_dof_offsets()
            map=self%surfaces%cmp_dof_map()
            call self%surfaces%cmp_dof_constraint(rows,columns,coeff,field=.true.,err=status)
            allocate(result%surfaces)
        else
            offsets=self%volumes%cmp_dof_offsets()
            map=self%volumes%cmp_dof_map()
            call self%volumes%cmp_dof_constraint(rows,columns,coeff,field=.true.,err=status)
            allocate(result%volumes)
        end if
        if (index<1.or.index>offsets(member+1)-offsets(member)) return
        error='Could not assemble the continuity equations for this control.'
        if (.not.status%ok.or.any(map<1)) return
        selected=map(offsets(member)+index)
        n=maxval(map)
        allocate(work(n,4),source=0.0_rk)
        allocate(pinned(n),source=.false.)
        pinned(selected)=.true.
        origin=0
        if (size(values)==1) then
            ! With the pivot at the selected point a pure weight edit has
            ! zero coordinate increment in homogeneous coordinates.
            if (allocated(self%curves)) then
                curve=self%curves%get_patch(member)
                origin=curve%get_Xc(index)
                current=curve%get_Wc(index)
            else if (allocated(self%surfaces)) then
                surface=self%surfaces%get_patch(member)
                origin=surface%get_Xc(index)
                current=surface%get_Wc(index)
            else
                volume=self%volumes%get_patch(member)
                origin=volume%get_Xc(index)
                current=volume%get_Wc(index)
            end if
            if (current==0) current=1
            if (current<1) then
                if (values(1)>huge(current)*current) then
                    error='The weight ratio exceeds the supported range.'
                    return
                end if
            end if
            work(selected,4)=values(1)/current-1
        else
            work(selected,:3)=values
        end if
        call solve_control_correction(rows,columns,coeff,map,pinned,work,delta,error)
        if (len(error)/=0) return
        result%members=self%members
        do i=1,size(self%members)
            affected=any(delta(map(offsets(i)+1:offsets(i+1)),:)/=0)
            if (allocated(self%curves)) then
                curve=self%curves%get_patch(i)
                if (affected) call correct(curve,curve%get_Xc(),curve%get_Wc())
                call result%curves%add_patch(curve)
                if (.not.result%curves%err%ok) exit
            else if (allocated(self%surfaces)) then
                surface=self%surfaces%get_patch(i)
                if (affected) call correct(surface,surface%get_Xc(),surface%get_Wc())
                call result%surfaces%add_patch(surface)
                if (.not.result%surfaces%err%ok) exit
            else
                volume=self%volumes%get_patch(i)
                if (affected) call correct(volume,volume%get_Xc(),volume%get_Wc())
                call result%volumes%add_patch(volume)
                if (.not.result%volumes%err%ok) exit
            end if
        end do
        if (i<=size(self%members)) then
            error='Could not update the connected control net.'
            return
        end if
        call result%connect(joins,error)
    contains
        subroutine correct(patch,x,w)
            class(*), intent(inout) :: patch
            real(rk), intent(in) :: x(:,:),w(:)
            real(rk), allocatable :: xyz(:,:),wc(:)
            integer :: j,id
            real(rk) :: increment(4)
            logical :: reweight
            xyz=x
            allocate(wc(size(x,1)),source=1.0_rk)
            if (size(w)>0) wc=w
            reweight=.false.
            do j=1,size(x,1)
                id=map(offsets(i)+j)
                if (all(delta(id,:)==0)) cycle
                increment=delta(id,:)
                call apply_control_correction(xyz(j,:),wc(j),increment,origin)
                if (delta(id,4)/=0) reweight=.true.
            end do
            select type(patch)
            type is(nurbs_curve)
                call patch%modify_Xc(xyz)
                if (reweight) call patch%modify_Wc(wc)
            type is(nurbs_surface)
                call patch%modify_Xc(xyz)
                if (reweight) call patch%modify_Wc(wc)
            type is(nurbs_volume)
                call patch%modify_Xc(xyz)
                if (reweight) call patch%modify_Wc(wc)
            end select
        end subroutine
    end subroutine

    ! The geometry is immutable here. Estimate and synchronize before any
    ! grids are allocated, and keep only one temporary sampled patch alive.
    subroutine sample(self,joins,by_size,x,mesh,error)
        class(connected_group), intent(in) :: self
        type(multipatch_connection), intent(in) :: joins(:)
        logical, intent(in) :: by_size
        real(rk), intent(in) :: x(:)
        type(connected_mesh), intent(out) :: mesh
        character(:), allocatable, intent(out) :: error
        type(structured_mesh_part), allocatable :: parts(:)
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        type(debug) :: status
        integer, allocatable :: requested(:,:),resolved(:,:),segments(:)
        integer :: i,d,n

        n=size(self%members)
        d=1
        if (allocated(self%surfaces)) d=2
        if (allocated(self%volumes)) d=3
        if (by_size) then
            error='Could not estimate the directional counts for this target size.'
            select case(d)
            case(1)
                call self%curves%target_samples(x(1),segments,status)
                if (status%ok) requested=reshape(segments,[1,n])
            case(2)
                call self%surfaces%target_samples(x(1),requested,status)
            case default
                call self%volumes%target_samples(x(1),requested,status)
            end select
            if (.not.status%ok) return
        else
            error='Supply one cell count per parameter direction.'
            if (size(x)/=d) return
            error='The cell count exceeds the supported index range.'
            if (any(int(x)==huge(1))) return
            requested=spread(int(x)+1,2,n)
        end if
        call interface_sampling(d,n,joins,size(joins),requested,.true.,resolved,status)
        error='Could not synchronize the oriented interface counts.'
        if (.not.status%ok) return
        error='The requested mesh exceeds the supported node range. Increase the target size or reduce the counts.'
        if (.not.structured_mesh_fits(resolved)) return
        mesh%counts=resolved-1
        allocate(parts(n))
        error='Failed to sample a member of the assembly.'
        do i=1,n
            parts(i)%samples(:d)=resolved(:,i)
            select case(d)
            case(1)
                curve=self%curves%get_patch(i)
                call curve%create(res=resolved(1,i))
                if (.not.curve%err%ok) return
                parts(i)%points=curve%get_Xg()
                parts(i)%cells=curve%get_elem_Xg_vis()
            case(2)
                surface=self%surfaces%get_patch(i)
                call surface%create(res1=resolved(1,i),res2=resolved(2,i))
                if (.not.surface%err%ok) return
                parts(i)%points=surface%get_Xg()
                parts(i)%cells=surface%get_elem_Xg_vis()
            case default
                volume=self%volumes%get_patch(i)
                call volume%create(res1=resolved(1,i),res2=resolved(2,i),res3=resolved(3,i))
                if (.not.volume%err%ok) return
                parts(i)%points=volume%get_Xg()
                parts(i)%cells=volume%get_elem_Xg_vis()
            end select
        end do
        call join_structured_mesh(d,parts,joins,mesh%points,mesh%cells,error)
    end subroutine

    ! Keep the checkpoint independent of the native connection's internal
    ! trace prolongation cache. Recompute it on the rebuilt knot spaces.
    function join_header(c) result(header)
        type(multipatch_connection), intent(in) :: c
        integer :: header(10)
        header=[c%get_patch_a(),c%get_side_a(),c%get_patch_b(),c%get_side_b(),c%get_continuity(), &
            merge(1,0,[c%is_reversed(),c%is_swapped(),c%is_flipped([1,2]),c%is_geometric()])]
    end function

    logical function same_joins(a,b) result(same)
        type(multipatch_connection), intent(in) :: a(:),b(:)
        integer :: i
        same=.false.
        if (size(a)/=size(b)) return
        do i=1,size(a)
            if (any(join_header(a(i))/=join_header(b(i)))) return
            associate(x=>a(i)%get_reparameterization(),y=>b(i)%get_reparameterization())
                if (size(x)/=size(y)) return
                if (any(x/=y)) return
            end associate
            associate(x=>a(i)%get_transition_jet(),y=>b(i)%get_transition_jet())
                if (any(shape(x)/=shape(y))) return
                if (any(x/=y)) return
            end associate
            associate(x=>a(i)%get_projective_jet(),y=>b(i)%get_projective_jet())
                if (any(shape(x)/=shape(y))) return
                if (any(x/=y)) return
            end associate
        end do
        same=.true.
    end function

    subroutine write_joins(unit,joins,status)
        integer, intent(in) :: unit
        type(multipatch_connection), intent(in) :: joins(:)
        integer, intent(out) :: status
        integer :: i
        real(rk), allocatable :: r(:),t(:,:,:,:),p(:,:,:)

        write(unit,iostat=status) size(joins)
        do i=1,size(joins)
            if (status/=0) return
            write(unit,iostat=status) join_header(joins(i))
            if (status/=0) return
            if (.not.joins(i)%is_geometric()) cycle
            ! Keep explicit arrays for native stream I/O across compilers.
            r=joins(i)%get_reparameterization()
            t=joins(i)%get_transition_jet()
            p=joins(i)%get_projective_jet()
            write(unit,iostat=status) size(r),shape(t),shape(p),r,t,p
            if (status/=0) return
        end do
    end subroutine

    logical function fits_array(unit,dims) result(ok)
        integer, intent(in) :: unit,dims(:)
        integer(int64) :: bytes
        integer :: i
        ok=all(dims==0)
        if (ok.or.any(dims<=0)) return
        bytes=storage_size(0.0_rk)/8
        do i=1,size(dims)
            if (bytes>huge(bytes)/dims(i)) return
            bytes=bytes*dims(i)
        end do
        ok=fits_stream(unit,bytes)
    end function

    subroutine read_joins(unit,joins,status)
        integer, intent(in) :: unit
        type(multipatch_connection), allocatable, intent(out) :: joins(:)
        integer, intent(out) :: status
        integer :: n,i,h(10),nr,t(4),p(3),ios
        real(rk), allocatable :: jet(:),transition(:,:,:,:),projective(:,:,:)
        status=1
        read(unit,iostat=ios) n
        if (ios/=0) return
        if (n<1.or..not.fits_stream(unit,10_int64*n*(storage_size(n)/8))) return
        allocate(joins(n))
        do i=1,n
            read(unit,iostat=ios) h
            if (ios/=0) return
            if (any(h(6:)<0).or.any(h(6:)>1)) return
            if (h(10)==1) then
                read(unit,iostat=ios) nr,t,p
                if (ios/=0) return
                if (.not.fits_array(unit,[nr]).or..not.fits_array(unit,t).or..not.fits_array(unit,p)) return
                if (nr>0) then
                    allocate(jet(nr))
                    read(unit,iostat=ios) jet
                    if (ios/=0) return
                end if
                if (t(1)>0) then
                    allocate(transition(t(1),t(2),t(3),t(4)))
                    read(unit,iostat=ios) transition
                    if (ios/=0) return
                end if
                if (p(1)>0) then
                    allocate(projective(p(1),p(2),p(3)))
                    read(unit,iostat=ios) projective
                    if (ios/=0) return
                end if
            end if
            call joins(i)%set(h(1),h(2),h(3),h(4),h(5),h(6)==1,h(7)==1,h(8:9)==1,h(10)==1,jet,transition,projective)
            if (allocated(jet)) deallocate(jet)
            if (allocated(transition)) deallocate(transition)
            if (allocated(projective)) deallocate(projective)
        end do
        status=0
    end subroutine

    logical function fits_stream(unit,n)
        integer, intent(in) :: unit
        integer(int64), intent(in) :: n
        integer(int64) :: bytes,pos
        integer :: status
        inquire(unit=unit,size=bytes,pos=pos,iostat=status)
        fits_stream=.false.
        if (status==0) fits_stream=n>=0.and.bytes-pos+1>=n
    end function

end module forcad_model_assemblies
