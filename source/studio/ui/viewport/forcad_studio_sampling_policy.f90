module forcad_studio_sampling_policy
    use, intrinsic :: iso_c_binding, only: dp=>c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_render, only: raster_sample_counts
    implicit none(type,external)
    private
    public :: display_sampling_error,display_sample_counts,display_point_count,refinement_point_limit

    type, public :: quality_settings_t
        real(dp) :: spacing=5.0_dp,tolerance=0.25_dp,target_fps=60.0_dp
        integer :: samples=2,render_samples=4
        logical :: adaptive=.true.,auto_fps=.false.
        integer :: refinement_mib=0
    contains
        procedure :: valid=>quality_valid
        procedure :: next_scale
    end type quality_settings_t

contains

    pure logical function quality_valid(self) result(valid)
        class(quality_settings_t),intent(in) :: self

        valid=all(ieee_is_finite([self%spacing,self%tolerance,self%target_fps]))
        if(valid)valid=self%refinement_mib>=0.and.self%spacing>0.and.self%tolerance>0.and.self%target_fps>0.and. &
            any(self%samples==raster_sample_counts).and.any(self%render_samples==raster_sample_counts)
    end function quality_valid

    ! Use only completed navigation frames. A dead band avoids toggling
    ! resolution on timing noise. Return to full detail more gradually.
    pure real(dp) function next_scale(self,scale,milliseconds,minimum_percent,previous_ms) result(next)
        class(quality_settings_t),intent(in) :: self
        real(dp),intent(in) :: scale,milliseconds
        real(dp),intent(in),optional :: minimum_percent,previous_ms
        real(dp) :: ratio,limit,prior

        next=1.0_dp
        if(.not.self%auto_fps)return
        limit=4.0_dp
        if(present(minimum_percent))limit=100.0_dp/max(1.0_dp,min(100.0_dp,minimum_percent))
        next=min(scale,limit)
        if(.not.ieee_is_finite(milliseconds).or.milliseconds<=0)return
        ratio=min(milliseconds,1000.0_dp)*0.001_dp*self%target_fps
        ! A single fast frame after a reduction is insufficient evidence
        ! to increase detail. Dampen isolated stalls before reducing it again.
        if(present(previous_ms))then
            if(ieee_is_finite(previous_ms).and.previous_ms>0.0_dp)then
                prior=min(previous_ms,1000.0_dp)*0.001_dp*self%target_fps
                if(ratio<0.80_dp)then
                    ratio=max(ratio,prior)
                    if(ratio>=0.80_dp)return
                else if(ratio>1.12_dp.and.prior<=1.12_dp)then
                    ratio=min(ratio,1.44_dp)
                end if
            end if
        end if
        if(ratio>1.12_dp)then
            next=min(limit,next*min(2.0_dp,sqrt(ratio)))
        else if(ratio<0.80_dp)then
            next=max(1.0_dp,next*max(0.90_dp,sqrt(ratio)))
        end if
    end function next_scale

    pure function display_sampling_error(points,counts,rank) result(error)
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: counts(3),rank
        real(dp) :: error(3),side_error(2)
        integer :: size_in_points,axis,face,first,second,stride(3)

        error=0.0_dp
        if(rank<1.or.rank>3.or.size(points,1)/=3.or.any(counts<1))return
        size_in_points=1
        do axis=1,3
            if(counts(axis)>size(points,2)/size_in_points)return
            size_in_points=size_in_points*counts(axis)
        end do
        if(size_in_points/=size(points,2).or.any(counts(rank+1:)/=1))return

        stride=[1,counts(1),counts(1)*counts(2)]
        select case(rank)
        case(1)
            call measure_line(points,1,counts(1),1,error(1))
        case(2)
            call measure_face(points,1,counts(:2),stride(:2),error(:2),0)
        case default
            do face=1,3
                first=mod(face,3)+1
                second=mod(face+1,3)+1
                side_error=error([first,second])
                call measure_face(points,1,counts([first,second]),stride([first,second]),side_error,1)
                if(counts(face)>1)call measure_face(points,1+(counts(face)-1)*stride(face), &
                    counts([first,second]),stride([first,second]),side_error,1)
                error([first,second])=side_error
            end do
        end select
    end function display_sampling_error

    pure subroutine measure_line(points,start,count,stride,error)
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: start,count,stride
        real(dp),intent(inout) :: error
        real(dp) :: chord(3),offset(3),direction(3),length,depth,deviation
        integer :: i

        if(count<3)return
        do i=start,start+(count-3)*stride,stride
            chord=points(:,i+2*stride)-points(:,i)
            offset=points(:,i+stride)-points(:,i)
            length=norm2(chord)
            if(.not.ieee_is_finite(length))cycle
            if(length>tiny(1.0_dp))then
                direction=chord/length
                depth=max(0.0_dp,min(length,dot_product(direction,offset)))
                offset=offset-depth*direction
            end if
            deviation=0.25_dp*norm2(offset)
            if(ieee_is_finite(deviation))error=max(error,deviation)
        end do
    end subroutine measure_line

    pure subroutine measure_face(points,start,counts,stride,error,border)
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: start,counts(2),stride(2)
        real(dp),intent(inout) :: error(2)
        integer,intent(in) :: border
        real(dp) :: tangent(3),diagonal(3),normal(3),offset(3),length,deviation
        integer :: i,j,node
        logical :: constant(3)

        ! On a volume each boundary row is also a column on a neighboring face.
        ! Measure those columns once. The axis maximum includes both faces.
        do j=border,counts(2)-1-border
            call measure_line(points,start+j*stride(2),counts(1),stride(1),error(1))
        end do
        do i=0,counts(1)-1
            call measure_line(points,start+i*stride(1),counts(2),stride(2),error(2))
        end do
        ! A constant coordinate gives zero displacement along the normal.
        ! Lines can still curve within that plane and must be measured first.
        constant=.true.
        rows: do j=0,counts(2)-1
            do i=0,counts(1)-1
                node=start+i*stride(1)+j*stride(2)
                constant=constant.and.points(:,node)==points(:,start)
                if(.not.any(constant))exit rows
            end do
        end do rows
        if(any(constant))return
        do j=0,counts(2)-2
            do i=0,counts(1)-2
                node=start+i*stride(1)+j*stride(2)
                tangent=unit_vector(points(:,node+stride(1))-points(:,node))
                diagonal=unit_vector(points(:,node+sum(stride))-points(:,node))
                normal=[tangent(2)*diagonal(3)-tangent(3)*diagonal(2), &
                    tangent(3)*diagonal(1)-tangent(1)*diagonal(3),tangent(1)*diagonal(2)-tangent(2)*diagonal(1)]
                length=norm2(normal)
                if(length<=tiny(1.0_dp))cycle
                offset=points(:,node+stride(2))-points(:,node)
                deviation=0.25_dp*abs(dot_product(offset,normal/length))
                if(ieee_is_finite(deviation))error=max(error,deviation)
            end do
        end do
    end subroutine measure_face

    pure function unit_vector(vector) result(direction)
        real(dp),intent(in) :: vector(3)
        real(dp) :: direction(3),length

        direction=0.0_dp
        length=norm2(vector)
        if(ieee_is_finite(length).and.length>tiny(1.0_dp))direction=vector/length
    end function unit_vector

    pure integer function refinement_point_limit(extent,objects,bytes) result(limit)
        use, intrinsic :: iso_fortran_env, only: int64
        integer,intent(in) :: extent(2),objects
        integer(int64),intent(in) :: bytes
        ! Every cached grid retains XYZ. Only the active batch needs scratch space.
        integer(int64),parameter :: xyz_bytes=3*(storage_size(0.0_dp)/8),work_bytes=256
        integer(int64) :: bytes_per_point
        bytes_per_point=work_bytes+xyz_bytes*max(0_int64,int(objects,int64)-1)
        limit=int(max(1_int64,min(product(int(extent,int64)),bytes/bytes_per_point,shiftr(int(huge(1),int64),2))))
    end function refinement_point_limit

    pure function display_sample_counts(base,rank,error,scale,previous,max_points,quality) result(counts)
        integer,intent(in) :: base(3),rank
        real(dp),intent(in) :: error(3),scale
        integer,intent(in),optional :: previous(3),max_points
        type(quality_settings_t),intent(in),optional :: quality
        type(quality_settings_t) :: options
        integer :: counts(3),limit,axis,candidate(3),best(3)
        real(dp) :: budget,pixels(3),threshold,worst,deviation

        counts=base
        if(rank<1.or.rank>3.or.any(base<1))return
        if(.not.ieee_is_finite(scale).or.scale<=0.0_dp)return
        options=quality_settings_t()
        if(present(quality))options=quality
        if(.not.options%adaptive)return
        ! Only the display budget and safe integer arithmetic bound a grid.
        limit=shiftr(huge(1),1)+1
        budget=real(limit,dp)
        if(present(max_points))budget=min(budget,real(max(1,max_points),dp))
        budget=max(budget,display_point_count(base,rank))
        pixels=0.0_dp
        do axis=1,rank
            if(base(axis)<2.or..not.ieee_is_finite(error(axis)))cycle
            pixels(axis)=max(0.0_dp,min(error(axis),huge(1.0_dp)/max(1.0_dp,scale)))*scale
        end do

        if(present(previous))then
            do axis=1,rank
                if(counts(axis)<2)cycle
                candidate=counts
                do while(candidate(axis)<limit.and.candidate(axis)<previous(axis))
                    if(estimated_error(pixels(axis),base(axis),candidate(axis))<(0.24_dp/0.35_dp)*options%tolerance)exit
                    candidate(axis)=min(limit,2*(candidate(axis)-1)+1)
                end do
                if(display_point_count(candidate,rank)<=budget)counts=candidate
            end do
        end if

        threshold=options%tolerance
        if(present(previous))threshold=(0.44_dp/0.35_dp)*min(threshold,huge(threshold)/2)
        do
            best=counts
            worst=threshold
            do axis=1,rank
                if(counts(axis)<2.or.counts(axis)>=limit)cycle
                deviation=estimated_error(pixels(axis),base(axis),counts(axis))
                if(deviation<=worst)cycle
                candidate=counts
                candidate(axis)=min(limit,2*(candidate(axis)-1)+1)
                if(display_point_count(candidate,rank)>budget)cycle
                worst=deviation
                best=candidate
            end do
            if(all(best==counts))exit
            counts=best
        end do
    end function display_sample_counts

    pure real(dp) function estimated_error(pixels,base,count) result(error)
        real(dp),intent(in) :: pixels
        integer,intent(in) :: base,count

        error=pixels*(real(base-1,dp)/real(max(1,count-1),dp))**2
    end function estimated_error

    pure real(dp) function display_point_count(counts,rank) result(points)
        integer,intent(in) :: counts(3),rank
        real(dp) :: u,v,w

        u=real(counts(1),dp); v=real(counts(2),dp); w=real(counts(3),dp)
        select case(rank)
        case(1); points=u
        case(2); points=u*v
        case default; points=2.0_dp*(u*v+u*w+v*w)
        end select
    end function display_point_count

end module forcad_studio_sampling_policy
