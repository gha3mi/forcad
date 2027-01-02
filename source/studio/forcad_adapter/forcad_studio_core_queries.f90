module forcad_studio_core_queries
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume, splines
    use fordebug, only: debug,debug_error
    implicit none(type, external)
    private

    public :: closest_point_on_patch, physical_knot_grid, sample_physical_knots

    integer, parameter :: preferred_samples=8
    integer(int64), parameter :: point_budget=60000_int64

    type :: physical_knot_grid
        real(rk), allocatable :: points(:,:) ! [coordinate, point]
        integer, allocatable :: lines(:,:)   ! Native [polyline, point on line]
        integer, allocatable :: faces(:,:)   ! For volumes, exterior faces incident to each polyline
    end type physical_knot_grid

contains

    logical function closest_point_on_patch(geometry,face,bounds,normalized,query,point,native_parameters,diagnostic,sides) result(found)
        class(*), intent(inout) :: geometry
        integer, intent(in) :: face
        integer, optional, intent(in) :: sides(2)
        real(c_double), intent(in) :: bounds(2,3),query(3)
        real(c_double), optional, intent(in) :: normalized(3)
        real(c_double), optional, intent(out) :: native_parameters(3)
        real(c_double), intent(out) :: point(3)
        type(debug), optional, intent(out) :: diagnostic
        type(surface_t) :: boundary
        type(curve_t) :: edge
        real(rk) :: parameters(3),native_point(3),target(3)
        integer :: axis,end_point,other,remaining(2),side

        found=.false.
        native_point=0.0_rk
        parameters=0.0_rk
        target=real(query,rk)
        select type(geometry)
        type is(curve_t)
            call project(geometry,[1])
        type is(surface_t)
            if(present(sides))then
                call project_edge(geometry,[1,2],sides(1))
            else
                call project(geometry,[1,2])
            end if
        type is(volume_t)
            side=face
            if(present(sides))side=sides(1)
            if(side==0)then
                call project(geometry,[1,2,3])
            else
                if(side<1.or.side>6)return
                axis=(side+1)/2
                end_point=2-mod(side,2)
                parameters(axis)=real(bounds(end_point,axis),rk)
                boundary=geometry%slice(axis,parameters(axis),wrap=.false.)
                if(boundary%err%has_error())then
                    if(present(diagnostic))diagnostic=boundary%err
                    return
                end if
                remaining=pack([1,2,3],[1,2,3]/=axis)
                if(present(sides))then
                    other=findloc(remaining,(sides(2)+1)/2,dim=1)
                    if(other==0)return
                    call project_edge(boundary,remaining,2*other-mod(sides(2),2))
                else
                    call project(boundary,remaining)
                end if
            end if
        end select
        if(.not.found)return
        point=real(native_point,c_double)
        if(present(native_parameters))native_parameters=real(parameters,c_double)
    contains
        ! Restrict literal sides and return all coordinates in parent U/V/W order.
        subroutine project_edge(surface,axes,fixed)
            type(surface_t), intent(in) :: surface
            integer, intent(in) :: axes(2),fixed
            integer :: local,parent

            if(fixed<1.or.fixed>4)return
            local=(fixed+1)/2
            parent=axes(local)
            parameters(parent)=real(bounds(2-mod(fixed,2),parent),rk)
            edge=surface%slice(local,parameters(parent),wrap=.false.)
            if(edge%err%has_error())then
                if(present(diagnostic))diagnostic=edge%err
                return
            end if
            call project(edge,[axes(3-local)])
        end subroutine project_edge

        subroutine project(patch,axes)
            class(*),intent(inout) :: patch
            integer,intent(in) :: axes(:)
            integer,parameter :: iterations=32
            real(rk),parameter :: relative_tolerance=sqrt(epsilon(1.0_rk))
            type(debug) :: status
            real(rk) :: uv(size(axes)),lower(size(axes)),upper(size(axes)),tolerance,roundoff_tolerance
            real(rk),allocatable :: curve_seed,tensor_seed(:)
            integer :: attempt,ncoord

            lower=real(bounds(1,axes),rk)
            upper=real(bounds(2,axes),rk)
            roundoff_tolerance=minval(relative_tolerance*upper-relative_tolerance*lower)
            tolerance=min(1.0e-10_rk,roundoff_tolerance)
            if(present(normalized))then
                uv=lower*(1.0_rk-real(normalized(axes),rk))+upper*real(normalized(axes),rk)
                uv=max(lower,min(upper,uv))
            end if
            select type(patch)
            type is(curve_t)
                status=patch%err
                ncoord=patch%coordinate_count()
            type is(surface_t)
                status=patch%err
                ncoord=patch%coordinate_count()
            type is(volume_t)
                status=patch%err
                ncoord=patch%coordinate_count()
            class default
                return
            end select
            if(ncoord>size(native_point).and.status%ok)then
                call status%set(code=2060,category="workspace",location="closest_point", &
                    message="The patch has more than three spatial coordinates.", &
                    suggestion="Select a patch in up to three dimensions.",severity=debug_error)
            end if
            if(status%has_error())then
                if(present(diagnostic))diagnostic=status
                return
            end if
            do attempt=1,2
                select type(patch)
                type is(curve_t)
                    if(present(normalized).or.attempt==2)curve_seed=uv(1)
                    call patch%closest_point(target,tolerance,iterations,uv(1),native_point(:ncoord),curve_seed,status)
                type is(surface_t)
                    if(present(normalized).or.attempt==2)tensor_seed=uv
                    call patch%closest_point(target,tolerance,iterations,uv,native_point(:ncoord),tensor_seed,status)
                type is(volume_t)
                    if(present(normalized).or.attempt==2)tensor_seed=uv
                    call patch%closest_point(target,tolerance,iterations,uv,native_point(:ncoord),tensor_seed,status)
                class default
                    return
                end select
                if(.not.status%has_error())then
                    parameters(axes)=uv
                    found=.true.
                    return
                end if
                if(ncoord==0.or.tolerance>=roundoff_tolerance.or.any(uv<lower).or.any(uv>upper))exit
                if(.not.all(ieee_is_finite(uv)))exit
                tolerance=roundoff_tolerance
            end do
            if(present(diagnostic))diagnostic=status
        end subroutine project
    end function closest_point_on_patch

    subroutine sample_physical_knots(native,grid)
        class(*),intent(inout) :: native
        type(physical_knot_grid),intent(out) :: grid
        real(rk),allocatable :: points(:,:)
        integer,allocatable :: lines(:,:)
        integer :: spans(3),axis,samples,ncoords
        logical :: volume

        volume=.false.
        select type(native)
        type is(curve_t)
            spans(1)=splines%active_span_count(native%knots(),native%control_count(),native%degree())
            if(spans(1)<1.or.int(spans(1),int64)>=point_budget)return
            ! Two native samples per span return exactly the distinct knot locations.
            call native%map_parameters(points,lines,res=2)
        type is(surface_t)
            do axis=1,2
                spans(axis)=splines%active_span_count(native%knots(axis),native%control_count(axis),native%degree(axis))
            end do
            samples=bounded_sampling(spans(:2))
            if(samples<2)return
            call native%map_parameters(points,lines,res=samples)
        type is(volume_t)
            volume=.true.
            do axis=1,3
                spans(axis)=splines%active_span_count(native%knots(axis),native%control_count(axis),native%degree(axis))
            end do
            samples=bounded_sampling(spans)
            if(samples<2)return
            call native%map_parameters(points,lines,res=samples)
        class default
            return
        end select
        if(.not.allocated(points).or..not.allocated(lines))return
        if(size(points,1)==0.or.size(lines,1)==0.or.size(lines,2)<2)return
        ncoords=size(points,2)
        if(ncoords<2.or.ncoords>3)return
        if(any(lines<1).or.any(lines>size(points,1)).or..not.all(ieee_is_finite(points)))return
        if(volume)then
            if(size(lines,1)/=sum(product(spans+1)/(spans+1)))return
            call volume_line_faces(spans+1,grid%faces)
        end if
        allocate(grid%points(3,size(points,1)),source=0.0_rk)
        grid%points(:ncoords,:)=transpose(points)
        call move_alloc(lines,grid%lines)
    end subroutine sample_physical_knots

    integer function bounded_sampling(spans) result(samples)
        integer,intent(in) :: spans(:)
        integer(int64) :: axis_counts(size(spans)),max_intervals,common,a,b,remainder,factor
        integer :: axis

        ! From the native polyline layout: all lines have one common subdivision
        ! per span ratio. Restrict the allocation size before asking ForCAD to sample.
        samples=0
        if(any(spans<1).or.any(int(spans,int64)>=point_budget))return
        axis_counts=int(spans,int64)+1_int64
        max_intervals=point_budget/sum(product(axis_counts)/axis_counts)-1_int64
        if(max_intervals<1_int64)return
        common=1_int64
        do axis=1,size(spans)
            a=common
            b=int(spans(axis),int64)
            do while(b/=0_int64)
                remainder=mod(a,b)
                a=b
                b=remainder
            end do
            factor=int(spans(axis),int64)/a
            if(common>max_intervals/factor)return
            common=common*factor
        end do
        samples=min(preferred_samples,1+int(max_intervals/common))
    end function bounded_sampling

    subroutine volume_line_faces(counts,faces)
        integer,intent(in) :: counts(3)
        integer,allocatable,intent(out) :: faces(:,:)
        integer :: varying,line,row,quotient,fixed,axis,at

        ! Native line families are ordered by varying axis, then by their two
        ! fixed knot indices with the lowest fixed direction varying fastest.
        allocate(faces(2,sum(product(counts)/counts)),source=0)
        row=0
        do varying=1,3
            do line=0,product(counts)/counts(varying)-1
                row=row+1
                fixed=0
                quotient=line
                do axis=1,3
                    if(axis==varying)cycle
                    fixed=fixed+1
                    at=mod(quotient,counts(axis))+1
                    if(at==1)faces(fixed,row)=2*axis-1
                    if(at==counts(axis))faces(fixed,row)=2*axis
                    quotient=quotient/counts(axis)
                end do
            end do
        end do
    end subroutine volume_line_faces
end module forcad_studio_core_queries
