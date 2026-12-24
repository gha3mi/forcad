module studio_forcad_patch_data
    use studio_system_memory, only: max_xyz_points
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume
    use forcad_utils, only: linspace, ndgrid, valid_weights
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
        type is(nurbs_curve)
            points=geometry%get_Xc()
            weights=geometry%get_Wc()
        type is(nurbs_surface)
            points=geometry%get_Xc()
            weights=geometry%get_Wc()
        type is(nurbs_volume)
            points=geometry%get_Xc()
            weights=geometry%get_Wc()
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
            if (.not.valid_weights(weights)) return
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
        type is(nurbs_curve)
            if(.not.geometry%err%ok.or.offset+size(weights)>geometry%get_nc())return
            do d=1,3
                points(d,:)=geometry%get_Xc(indices,d)
            end do
            weights=geometry%get_Wc(indices)
        type is(nurbs_surface)
            if(.not.geometry%err%ok.or.offset+size(weights)>product(geometry%get_nc()))return
            do d=1,3
                points(d,:)=geometry%get_Xc(indices,d)
            end do
            weights=geometry%get_Wc(indices)
        type is(nurbs_volume)
            if(.not.geometry%err%ok.or.offset+size(weights)>product(geometry%get_nc()))return
            do d=1,3
                points(d,:)=geometry%get_Xc(indices,d)
            end do
            weights=geometry%get_Wc(indices)
        class default
            return
        end select
        if(size(weights)==0)then
            valid=.true.
            return
        end if
        if(all(weights==0.0_rk))weights=1.0_rk
        valid=all(ieee_is_finite(points)).and.valid_weights(weights)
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
        type is(nurbs_curve)
            if (dimension/=1) return
            if (.not.geometry%is_valid()) return
            degrees(1)=geometry%get_degree()
            control_counts(1)=geometry%get_nc()
            axes(1)%knots=geometry%get_knot()
        type is(nurbs_surface)
            if (dimension/=2) return
            if (.not.geometry%is_valid()) return
            degrees(:2)=geometry%get_degree()
            control_counts(:2)=geometry%get_nc()
            do direction=1,2
                axes(direction)%knots=geometry%get_knot(direction)
            end do
        type is(nurbs_volume)
            if (dimension/=3) return
            if (.not.geometry%is_valid()) return
            degrees=geometry%get_degree()
            control_counts=geometry%get_nc()
            do direction=1,3
                axes(direction)%knots=geometry%get_knot(direction)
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
        type is(nurbs_curve)
            call geometry%create(res=counts(1))
            if (.not.geometry%err%ok) then
                if (present(diagnostic)) diagnostic=geometry%err
                return
            end if
            if (present(expected_controls)) then
                if (geometry%get_ng()/=product(counts).or.geometry%get_nc()/=product(expected_controls)) return
                if (size(geometry%get_Xc(1))/=3) return
            end if
            if (present(points)) points=geometry%get_Xg()
            if (present(controls)) controls=geometry%get_Xc()
        type is(nurbs_surface)
            call geometry%create(res1=counts(1),res2=counts(2))
            if (.not.geometry%err%ok) then
                if (present(diagnostic)) diagnostic=geometry%err
                return
            end if
            if (present(expected_controls)) then
                if (product(geometry%get_ng())/=product(counts).or.product(geometry%get_nc())/=product(expected_controls)) return
                if (size(geometry%get_Xc(1))/=3) return
            end if
            if (present(points)) points=geometry%get_Xg()
            if (present(controls)) controls=geometry%get_Xc()
        type is(nurbs_volume)
            call geometry%create(res1=counts(1),res2=counts(2),res3=counts(3))
            if (.not.geometry%err%ok) then
                if (present(diagnostic)) diagnostic=geometry%err
                return
            end if
            if (present(expected_controls)) then
                if (product(geometry%get_ng())/=product(counts).or.product(geometry%get_nc())/=product(expected_controls)) return
                if (size(geometry%get_Xc(1))/=3) return
            end if
            if (present(points)) points=geometry%get_Xg()
            if (present(controls)) controls=geometry%get_Xc()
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
        type(nurbs_surface) :: boundary
        real(rk), allocatable :: rows(:,:),parameters(:,:),first_values(:),second_values(:)
        real(rk) :: active_bounds(2,3)
        integer :: rank,normal,endpoint,first,second,width,height,point_count,coordinates,status,i,j,direction

        valid=.false.
        select type(geometry)
        type is(nurbs_curve)
            rank=1
            active_bounds(:,1)=[geometry%get_knot(geometry%get_degree()+1),geometry%get_knot(geometry%get_nc()+1)]
        type is(nurbs_surface)
            rank=2
            do direction=1,rank
                active_bounds(:,direction)=[geometry%get_knot(direction,geometry%get_degree(direction)+1), &
                    geometry%get_knot(direction,geometry%get_nc(direction)+1)]
            end do
        type is(nurbs_volume)
            rank=3
            do direction=1,rank
                active_bounds(:,direction)=[geometry%get_knot(direction,geometry%get_degree(direction)+1), &
                    geometry%get_knot(direction,geometry%get_nc(direction)+1)]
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

        first_values=linspace(bounds(1,first),bounds(2,first),width)
        if(width>1)first_values(width)=bounds(2,first)
        if(rank>1)then
            second_values=linspace(bounds(1,second),bounds(2,second),height)
            if(height>1)second_values(height)=bounds(2,second)
        end if
        select type(geometry)
        type is(nurbs_curve)
            rows=geometry%cmp_Xg(first_values)
        type is(nurbs_surface)
            call ndgrid(first_values,second_values,parameters)
            rows=geometry%cmp_Xg(parameters)
        type is(nurbs_volume)
            endpoint=1+mod(side+1,2)
            boundary=geometry%slice(normal,bounds(endpoint,normal))
            if(.not.boundary%err%ok)return
            if(normal==2)then
                rows=boundary%cmp_Xg(Xt1=second_values,Xt2=first_values)
            else
                rows=boundary%cmp_Xg(Xt1=first_values,Xt2=second_values)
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

    logical function sample_volume_slice(geometry,parameter,counts,points) result(valid)
        class(*), intent(in) :: geometry
        real(rk), intent(in) :: parameter
        integer, intent(in) :: counts(2)
        real(rk), allocatable, intent(out) :: points(:,:)
        type(nurbs_surface) :: slice

        valid=.false.
        select type (geometry)
        type is(nurbs_volume)
            slice=geometry%slice(dir=3,Xt=parameter)
        class default
            return
        end select
        if (.not.slice%err%ok.or..not.slice%is_valid()) return
        call slice%create(res1=counts(1),res2=counts(2))
        if (.not.slice%err%ok) return
        points=slice%get_Xg()
        valid=.true.
    end function sample_volume_slice

    subroutine copy_native_patch(geometry,copy)
        class(*), intent(in) :: geometry
        class(*), allocatable, intent(out) :: copy
        integer :: ncoord

        select type (geometry)
        type is (nurbs_curve)
            allocate(copy,source=geometry)
        type is (nurbs_surface)
            allocate(copy,source=geometry)
        type is (nurbs_volume)
            allocate(copy,source=geometry)
        class default
            return
        end select
        select type (copy)
        type is (nurbs_curve)
            ncoord=size(copy%get_Xc(1))
            if(ncoord>=1.and.ncoord<3.and.copy%is_valid())call copy%modify_Xc(xyz_controls(copy%get_Xc()),spatial=.true.)
        type is (nurbs_surface)
            ncoord=size(copy%get_Xc(1))
            if(ncoord>=1.and.ncoord<3.and.copy%is_valid())call copy%modify_Xc(xyz_controls(copy%get_Xc()),spatial=.true.)
        end select
    end subroutine copy_native_patch

    function xyz_controls(points) result(xyz)
        real(rk), intent(in) :: points(:,:)
        real(rk) :: xyz(size(points,1),3)

        xyz=0.0_rk
        xyz(:,:size(points,2))=points
    end function xyz_controls
end module studio_forcad_patch_data
