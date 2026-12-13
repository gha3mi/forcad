module studio_presentation_text
    use, intrinsic :: iso_c_binding, only: c_double
    implicit none(type, external)
    private

    public :: entity_name, integer_text, number_text, compact_scalar, without_nul
    character(*), parameter, public :: studio_product_name='ForCAD Studio'
#ifdef __GFORTRAN__
    character(*), parameter, public :: studio_version = '&
        &FORCAD_RELEASE_VERSION'
#else
#define STUDIO_STRINGIFY_VALUE(x) #x
#define STUDIO_STRINGIFY(x) STUDIO_STRINGIFY_VALUE(x)
    character(*), parameter, public :: studio_version = STUDIO_STRINGIFY(FORCAD_RELEASE_VERSION)
#endif

contains

    function integer_text(value) result(text)
        integer,intent(in)::value
        character(len=:),allocatable::text
        character(len=16)::buffer
        write(buffer,'(i0)')value
        text=trim(buffer)
    end function integer_text

    function entity_name(kind) result(name)
        integer,intent(in)::kind
        character(len=:),allocatable::name
        select case(kind)
        case(1); name='Curve'
        case(3); name='Volume'
        case default; name='Surface'
        end select
    end function entity_name

    function number_text(value) result(text)
        real(c_double), intent(in) :: value
        character(:), allocatable :: text
        character(len=40) :: buffer
        real(c_double) :: decoded
        integer :: status,exponent,last

        if (value==0.0_c_double) then
            text='0'
            return
        end if
        if (abs(value)>=1.0e98_c_double.or.abs(value)<1.0e-96_c_double) then
            write(buffer,'(es30.16e3)') value
        else
            write(buffer,'(g0.12)') value
            read(buffer,*,iostat=status,decimal='point') decoded
            if (status/=0) decoded=0.0_c_double
            if (decoded/=value) write(buffer,'(g0.17)') value
        end if
        text=trim(adjustl(buffer))
        if (index(text,'.')==1) text='0'//text
        if (index(text,'-.')==1) text='-0'//text(2:)
        exponent=index(text,'E')
        last=len(text)
        if (exponent>0) last=exponent-1
        if (index(text,'.')==0) return
        do while (last>1)
            if (text(last:last)/='0') exit
            last=last-1
        end do
        if (text(last:last)=='.') last=last-1
        if (exponent>0) then
            text=text(:last)//text(exponent:)
        else
            text=text(:last)
        end if
    end function number_text

    function compact_scalar(value) result(text)
        real(c_double),intent(in) :: value
        character(:),allocatable :: text
        character(len=34)::buffer
        integer::last
        if(value==0.0_c_double)then
            text='0'
            return
        end if
        write(buffer,'(g0.7)')value
        text=trim(buffer)
        if(index(text,'E')/=0.or.index(text,'.')==0)return
        last=len(text)
        do while(last>1)
            if(text(last:last)/='0')exit
            last=last-1
        end do
        if(text(last:last)=='.')last=last-1
        text=text(:last)
    end function compact_scalar

    function without_nul(input) result(safe)
        character(*), intent(in) :: input
        character(len=len(input)) :: safe
        integer :: i

        safe=input
        do i=1,len(safe)
            if(safe(i:i)==achar(0))safe(i:i)=' '
        end do
    end function without_nul

end module studio_presentation_text
