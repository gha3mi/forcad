module forcad_rgbe
    !! Decode a local Radiance RGBE panorama into linear RGB without an 8-bit display conversion.
    use, intrinsic :: iso_fortran_env, only: int8,int64,real32,real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private
    public :: read_rgbe,valid_radiance
    integer,parameter,public :: max_rgbe_axis=8192,max_rgbe_pixels=8388608
    integer,parameter :: max_header=65536,max_bytes=64*1024*1024

contains

    pure logical function valid_radiance(pixels) result(valid)
        real(real32),intent(in) :: pixels(:,:,:)
        integer :: i,j
        valid=.false.
        if(size(pixels,1)/=3.or.min(size(pixels,2),size(pixels,3))<1)return
        if(max(size(pixels,2),size(pixels,3))>max_rgbe_axis.or.size(pixels,kind=int64)>3*max_rgbe_pixels)return
        do j=1,size(pixels,3)
            do i=1,size(pixels,2)
                if(.not.all(ieee_is_finite(pixels(:,i,j))))return
                if(any(pixels(:,i,j)<0.0_real32))return
            end do
        end do
        valid=.true.
    end function

    subroutine read_rgbe(path,pixels,error)
        character(*),intent(in) :: path
        real(real32),allocatable,intent(out) :: pixels(:,:,:)
        character(:),allocatable,intent(out) :: error
        integer(int8),allocatable :: data(:)
        integer,allocatable :: row(:,:)
        integer(int64) :: bytes
        integer :: unit,stat,pos,w,h,i,j,x,y
        character(:),allocatable :: line
        logical :: header,flip_x,flip_y

        error='Cannot read the selected HDR file.'
        open(newunit=unit,file=path,access='stream',form='unformatted',status='old',action='read',iostat=stat)
        if(stat/=0)return
        inquire(unit=unit,size=bytes,iostat=stat)
        if(stat==0)then
            if(bytes<1.or.bytes>max_bytes)then
                error='Select a nonempty Radiance HDR file up to 64 MiB.'
                close(unit)
                return
            end if
            allocate(data(bytes),stat=stat)
            if(stat==0)read(unit,iostat=stat)data
        end if
        close(unit)
        if(stat/=0)return
        error='Expected a Radiance HDR file with FORMAT=32-bit_rle_rgbe.'
        pos=1
        call next_line(data,pos,line)
        if(.not.allocated(line))return
        if(line/='#?RADIANCE'.and.line/='#?RGBE')return
        header=.false.
        do
            call next_line(data,pos,line)
            if(.not.allocated(line))return
            if(len_trim(line)==0)exit
            if(index(line,'FORMAT=')/=1)cycle
            if(line/='FORMAT=32-bit_rle_rgbe')return
            header=.true.
        end do
        if(.not.header)return
        error='Expected Y then X resolution, up to 8192 per axis and 8388608 pixels.'
        call next_line(data,pos,line)
        if(.not.allocated(line))return
        call resolution(line,w,h,flip_x,flip_y)
        if(w<1.or.h<1.or.w*h>max_rgbe_pixels)return
        error='Insufficient memory for the HDR image.'
        allocate(row(4,w),stat=stat)
        if(stat/=0)return
        allocate(pixels(3,w,h),stat=stat)
        if(stat/=0)return
        do j=1,h
            if(.not.scanline(data,pos,row))then
                error='Invalid or incomplete RGBE scanline.'
                deallocate(pixels)
                return
            end if
            y=merge(h+1-j,j,flip_y)
            do i=1,w
                x=merge(w+1-i,i,flip_x)
                if(row(4,i)==0)then
                    pixels(:,x,y)=0.0_real32
                else
                    pixels(:,x,y)=real(scale(real(row(:3,i),real64)+0.5_real64,row(4,i)-136),real32)
                end if
            end do
        end do
        error=''
    end subroutine

    subroutine next_line(data,pos,line)
        integer(int8),intent(in) :: data(:)
        integer,intent(inout) :: pos
        character(:),allocatable,intent(out) :: line
        integer :: start,last,k
        start=pos
        do while(pos<=min(size(data),max_header))
            if(data(pos)==10)then
                last=pos-1
                if(last>=start)then
                    if(data(last)==13)last=last-1
                end if
                allocate(character(last-start+1)::line)
                do k=start,last
                    line(k-start+1:k-start+1)=achar(int(data(k)))
                end do
                pos=pos+1
                return
            end if
            if(data(pos)<0.or.data(pos)==0)return
            pos=pos+1
        end do
    end subroutine

    subroutine resolution(line,w,h,flip_x,flip_y)
        character(*),intent(in) :: line
        integer,intent(out) :: w,h
        logical,intent(out) :: flip_x,flip_y
        integer :: i,j,k,stat,dims(2)
        character(*),parameter :: space=' '//achar(9),axes='YX'
        w=0
        h=0
        i=1
        do k=1,2
            j=verify(line(i:),space)
            if(j==0)return
            i=i+j-1
            if(i+2>len(line))return
            if(index('+-',line(i:i))==0.or.line(i+1:i+1)/=axes(k:k))return
            if(k==1)then
                flip_y=line(i:i)=='+'
            else
                flip_x=line(i:i)=='-'
            end if
            i=i+2
            j=verify(line(i:),space)
            if(j<2)return
            i=i+j-1
            j=verify(line(i:),'0123456789')
            if(j==0)j=len(line)-i+2
            if(j<2.or.j>5)return
            read(line(i:i+j-2),*,iostat=stat)dims(k)
            if(stat/=0)return
            if(dims(k)<1.or.dims(k)>max_rgbe_axis)return
            i=i+j-1
            if(i<=len(line))then
                if(index(space,line(i:i))==0)return
            end if
        end do
        if(verify(line(i:),space)/=0)return
        h=dims(1)
        w=dims(2)
    end subroutine

    logical function scanline(data,pos,row) result(ok)
        integer(int8),intent(in) :: data(:)
        integer,intent(inout) :: pos
        integer,intent(out) :: row(:,:)
        integer :: w,i,k,n,marker(4)
        ok=.false.
        w=size(row,2)
        if(pos+3>size(data))return
        marker=iand(int(data(pos:pos+3)),255)
        if(w<8.or.any(marker(:2)/=2).or.marker(3)>=128)then
            ! Flat RGBE pixels. Reject obsolete repeat markers instead of displaying them as colors.
            if(pos+4*w-1>size(data))return
            do i=1,w
                row(:,i)=iand(int(data(pos:pos+3)),255)
                if(all(row(:3,i)==1))return
                pos=pos+4
            end do
        else
            if(marker(3)*256+marker(4)/=w)return
            pos=pos+4
            do k=1,4
                i=1
                do while(i<=w)
                    if(pos>=size(data))return
                    n=iand(int(data(pos)),255)
                    pos=pos+1
                    if(n>128)then
                        n=n-128
                        if(i+n-1>w)return
                        row(k,i:i+n-1)=iand(int(data(pos)),255)
                        pos=pos+1
                    else
                        if(n==0.or.i+n-1>w.or.pos+n-1>size(data))return
                        row(k,i:i+n-1)=iand(int(data(pos:pos+n-1)),255)
                        pos=pos+n
                    end if
                    i=i+n
                end do
            end do
        end if
        ok=.true.
    end function
end module forcad_rgbe
