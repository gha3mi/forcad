module forcad_studio_core_data
    use forcad_studio_system_memory, only: max_xyz_points
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume, grid, splines
    implicit none(type, external)
    private

    type, public :: native_knot_axis
        real(rk), allocatable :: knots(:)
    end type native_knot_axis

    public :: describe_patch, copy_native_patch, get_native_controls, sample_patch_geometry, sample_volume_slice
    public :: sample_display_grid, read_native_control_page

contains

    logical function get_native_controls(geometry,count,points,weights) result(valid)
        class(*), intent(in) :: geometry
        integer, optional, intent(in) :: count
        real(rk), allocatable, intent(out) :: points(:,:),weights(:)
        valid=.false.
        select type (geometry)
        type is(curve_t)
            points=geometry%control_points()
            weights=geometry%stored_weights()
        type is(surface_t)
            points=geometry%control_points()
            weights=geometry%stored_weights()
        type is(volume_t)
            points=geometry%control_points()
            weights=geometry%stored_weights()
        class default
            return
        end select
        if (size(points,1)==0.or.size(points,2)/=3) return
        if (present(count)) then
            if (size(points,1)/=count) return
        end if
        if (.not.all(ieee_is_finite(points))) return
        if (size(weights)==0) then
            deallocate(weights)
            allocate(weights(size(points,1)),source=1.0_rk)
        else
            if (size(weights)/=size(points,1)) return
            if (.not.splines%valid_weights(weights)) return
        end if
        valid=.true.
    end function get_native_controls

    logical function read_native_control_page(geometry,offset,points,weights) result(valid)
        class(*), intent(in) :: geometry
        integer, intent(in) :: offset
        real(rk), intent(out) :: points(:,:),weights(:)
        integer :: i,d,indices(size(weights))

        valid=.false.
        if(size(points,1)/=3.or.size(points,2)/=size(weights))return
        if(offset<0.or.offset>huge(offset)-size(weights))return
        indices=[(offset+i,i=1,size(weights))]
        select type(geometry)
        type is(curve_t)
            if(.not.geometry%err%ok.or.offset+size(weights)>geometry%control_count())return
            do d=1,3
                points(d,:)=geometry%control_points(indices,d)
            end do
            weights=geometry%weight(indices)
        type is(surface_t)
            if(.not.geometry%err%ok.or.offset+size(weights)>product(geometry%control_count()))return
            do d=1,3
                points(d,:)=geometry%control_points(indices,d)
            end do
            weights=geometry%weight(indices)
        type is(volume_t)
            if(.not.geometry%err%ok.or.offset+size(weights)>product(geometry%control_count()))return
            do d=1,3
                points(d,:)=geometry%control_points(indices,d)
            end do
            weights=geometry%weight(indices)
        class default
            return
        end select
        if(size(weights)==0)then
            valid=.true.
            return
        end if
        valid=all(ieee_is_finite(points)).and.splines%valid_weights(weights)
    end function read_native_control_page

    logical function describe_patch(geometry,dimension,degrees,control_counts,axes,bounds) result(valid)
        class(*), intent(in) :: geometry
        integer, intent(in) :: dimension
        type(native_knot_axis), intent(inout) :: axes(3)
        integer, intent(inout) :: degrees(3),control_counts(3)
        real(rk), intent(inout) :: bounds(2,3)
        integer :: direction

        valid=.false.
        select type (geometry)
        type is(curve_t)
            if (dimension/=1) return
            if (.not.geometry%is_valid()) return
            degrees(1)=geometry%degree()
            control_counts(1)=geometry%control_count()
            axes(1)%knots=geometry%knots()
        type is(surface_t)
            if (dimension/=2) return
            if (.not.geometry%is_valid()) return
            degrees(:2)=geometry%degree()
            control_counts(:2)=geometry%control_count()
            do direction=1,2
                axes(direction)%knots=geometry%knots(direction)
            end do
        type is(volume_t)
            if (dimension/=3) return
            if (.not.geometry%is_valid()) return
            degrees=geometry%degree()
            control_counts=geometry%control_count()
            do direction=1,3
                axes(direction)%knots=geometry%knots(direction)
            end do
        class default
            return
        end select

        ! Core checked the stored vectors. Their outer knots may lie outside the active interval.
        do direction=1,dimension
            associate(knots=>axes(direction)%knots)
                bounds(:,direction)=[knots(degrees(direction)+1),knots(control_counts(direction)+1)]
            end associate
        end do
        valid=.true.
    end function describe_patch

    logical function sample_patch_geometry(geometry,counts,points,controls,expected_controls,diagnostic) result(valid)
        use fordebug, only: debug
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        integer, intent(in) :: counts(3)
        real(rk), allocatable, optional, intent(out) :: points(:,:),controls(:,:)
        integer, optional, intent(in) :: expected_controls(3)

        valid=.false.
        select type (geometry)
        type is(curve_t)
            call geometry%sample(counts=counts(1))
            if (.not.geometry%err%ok) then
                if (present(diagnostic)) diagnostic=geometry%err
                return
            end if
            if (present(expected_controls)) then
                if (geometry%sample_count()/=product(counts).or.geometry%control_count()/=product(expected_controls)) return
                if (geometry%coordinate_count()/=3) return
            end if
            if (present(points)) points=geometry%samples()
            if (present(controls)) controls=geometry%control_points()
        type is(surface_t)
            call geometry%sample(counts=[counts(1), counts(2)])
            if (.not.geometry%err%ok) then
                if (present(diagnostic)) diagnostic=geometry%err
                return
            end if
            if (present(expected_controls)) then
                if (product(geometry%sample_count())/=product(counts).or.product(geometry%control_count())/=product(expected_controls)) return
                if (geometry%coordinate_count()/=3) return
            end if
            if (present(points)) points=geometry%samples()
            if (present(controls)) controls=geometry%control_points()
        type is(volume_t)
            call geometry%sample(counts=[counts(1), counts(2), counts(3)])
            if (.not.geometry%err%ok) then
                if (present(diagnostic)) diagnostic=geometry%err
                return
            end if
            if (present(expected_controls)) then
                if (product(geometry%sample_count())/=product(counts).or.product(geometry%control_count())/=product(expected_controls)) return
                if (geometry%coordinate_count()/=3) return
            end if
            if (present(points)) points=geometry%samples()
            if (present(controls)) controls=geometry%control_points()
        class default
            return
        end select
        valid=.true.
    end function sample_patch_geometry

    recursive logical function sample_display_grid(geometry,counts,bounds,side,points) result(valid)
        class(*), intent(in) :: geometry
        integer, intent(in) :: counts(3),side
        real(rk), intent(in) :: bounds(2,3)
        real(rk), allocatable, intent(out) :: points(:,:)
        type(surface_t) :: boundary
        real(rk), allocatable :: rows(:,:),parameters(:,:),first_values(:),second_values(:)
        real(rk) :: active_bounds(2,3)
        integer :: rank,normal,endpoint,first,second,width,height,point_count,coordinates,status,i,j,direction

        valid=.false.
        select type(geometry)
        type is(curve_t)
            rank=1
            active_bounds(:,1)=[geometry%knots(geometry%degree()+1),geometry%knots(geometry%control_count()+1)]
        type is(surface_t)
            rank=2
            do direction=1,rank
                active_bounds(:,direction)=[geometry%knots(direction,geometry%degree(direction)+1), &
                    geometry%knots(direction,geometry%control_count(direction)+1)]
            end do
        type is(volume_t)
            rank=3
            do direction=1,rank
                active_bounds(:,direction)=[geometry%knots(direction,geometry%degree(direction)+1), &
                    geometry%knots(direction,geometry%control_count(direction)+1)]
            end do
        class default
            return
        end select

        if(side<1.or.side>merge(6,1,rank==3))return
        if(.not.all(ieee_is_finite(bounds(:,:rank))))return
        if(any(bounds(2,:rank)<=bounds(1,:rank)))return
        if(any(bounds(1,:rank)<active_bounds(1,:rank)).or.any(bounds(2,:rank)>active_bounds(2,:rank)))return
        if(any(counts(:rank)<1))return
        normal=3
        if(rank==3)normal=(side+1)/2
        first=mod(normal,3)+1
        second=mod(normal+1,3)+1
        width=counts(first)
        height=1
        if(rank>1)height=counts(second)
        if(int(width,int64)*height>max_xyz_points)return
        point_count=width*height

        first_values=grid%linspace(bounds(1,first),bounds(2,first),width)
        if(width>1)first_values(width)=bounds(2,first)
        if(rank>1)then
            second_values=grid%linspace(bounds(1,second),bounds(2,second),height)
            if(height>1)second_values(height)=bounds(2,second)
        end if
        select type(geometry)
        type is(curve_t)
            rows=geometry%evaluate(first_values)
        type is(surface_t)
            call grid%ndgrid(first_values,second_values,parameters)
            rows=geometry%evaluate(parameters)
        type is(volume_t)
            endpoint=1+mod(side+1,2)
            boundary=geometry%slice(normal,bounds(endpoint,normal))
            if(.not.boundary%err%ok)return
            if(normal==2)then
                rows=boundary%evaluate(u=second_values,v=first_values)
            else
                rows=boundary%evaluate(u=first_values,v=second_values)
            end if
        end select

        if(.not.allocated(rows))return
        coordinates=size(rows,2)
        if(size(rows,1)/=point_count.or.coordinates<1.or.coordinates>3)return
        if(.not.all(ieee_is_finite(rows)))return
        allocate(points(3,point_count),source=0.0_rk,stat=status)
        if(status/=0)return
        if(normal==2)then
            do j=1,height
                do i=1,width
                    points(:coordinates,i+(j-1)*width)=rows(j+(i-1)*height,:)
                end do
            end do
        else
            points(:coordinates,:)=transpose(rows)
        end if
        valid=.true.
    end function sample_display_grid

    logical function sample_volume_slice(geometry,parameter,counts,points,direction) result(valid)
        class(*), intent(in) :: geometry
        real(rk), intent(in) :: parameter
        integer, intent(in) :: counts(2)
        real(rk), allocatable, intent(out) :: points(:,:)
        type(surface_t) :: slice
        integer, intent(in) :: direction

        valid=.false.
        select type (geometry)
        type is(volume_t)
            slice=geometry%slice(direction=direction,parameter=parameter,wrap=.false.)
        class default
            return
        end select
        if (.not.slice%err%ok.or..not.slice%is_valid()) return
        call slice%sample(counts=[counts(1), counts(2)])
        if (.not.slice%err%ok) return
        points=slice%samples()
        valid=.true.
    end function sample_volume_slice

    subroutine copy_native_patch(geometry,copy)
        class(*), intent(in) :: geometry
        class(*), allocatable, intent(out) :: copy
        integer :: ncoord

        select type (geometry)
        type is (curve_t)
            allocate(copy,source=geometry)
        type is (surface_t)
            allocate(copy,source=geometry)
        type is (volume_t)
            allocate(copy,source=geometry)
        class default
            return
        end select
        select type (copy)
        type is (curve_t)
            ncoord=copy%coordinate_count()
            if(ncoord>=1.and.ncoord<3.and.copy%is_valid())call copy%set_control_points(xyz_controls(copy%control_points()),spatial=.true.)
        type is (surface_t)
            ncoord=copy%coordinate_count()
            if(ncoord>=1.and.ncoord<3.and.copy%is_valid())call copy%set_control_points(xyz_controls(copy%control_points()),spatial=.true.)
        end select
    end subroutine copy_native_patch

    function xyz_controls(points) result(xyz)
        real(rk), intent(in) :: points(:,:)
        real(rk) :: xyz(size(points,1),3)

        xyz=0.0_rk
        xyz(:,:size(points,2))=points
    end function xyz_controls
end module forcad_studio_core_data
