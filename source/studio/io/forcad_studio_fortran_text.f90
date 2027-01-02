module forcad_studio_fortran_text
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk
    use forcad_studio_labels, only: integer_text
    implicit none(type,external)
    private
    public :: source_writer, integer_list, real_literal, logical_literal, quoted

    type :: source_writer
        integer :: unit=0, status=0
        integer(int64) :: bytes=0
    contains
        procedure :: line => write_line
        procedure :: complete => complete_source
        procedure :: statement => write_statement
        procedure :: integers => write_integers
        procedure :: reals => write_reals
    end type source_writer

contains

    subroutine write_line(source,text)
        class(source_writer),intent(inout) :: source
        character(*),intent(in) :: text
        integer :: io

        if(source%status/=0)return
        write(source%unit,iostat=io)text,new_line(text)
        if(io/=0)then
            source%status=io
        else
            source%bytes=source%bytes+len(text,kind=int64)+1
        end if
    end subroutine write_line

    ! A buffered write can be truncated even when both WRITE and CLOSE return
    ! success. Check the closed file against the intended stream length.
    logical function complete_source(source,path) result(complete)
        class(source_writer),intent(in) :: source
        character(*),intent(in) :: path
        integer(int64) :: written
        integer :: io

        complete=.false.
        if(source%status/=0.or.source%bytes==0)return
        inquire(file=path,size=written,iostat=io)
        if(io==0)complete=written==source%bytes
    end function complete_source

    ! Keep model data inside literals, even when a file contains a quote,
    ! a line break or a backslash interpreted by a compiler extension.
    function quoted(value) result(text)
        character(*),intent(in) :: value
        character(:),allocatable :: text
        integer :: i,first,code

        text="'"
        first=1
        do i=1,len_trim(value)
            code=ichar(value(i:i))
            if(code>=32.and.code<=126.and.code/=39.and.code/=92)cycle
            text=text//value(first:i-1)//"'//char("//integer_text(code)//")//'"
            first=i+1
        end do
        text=text//trim(value(first:))//"'"
    end function

    ! Free-form continuation also works inside character literals. Require
    ! adjacent ampersands there to preserve every character of a formula.
    subroutine write_statement(source,text)
        class(source_writer),intent(inout) :: source
        character(*),intent(in) :: text
        integer :: first,last,split
        character(:),allocatable :: indent

        first=1
        indent='        '
        do while(len(text)-first+1>116)
            last=first+115
            split=scan(text(first:last),',',back=.true.)
            if(split<50)split=scan(text(first:last),' ',back=.true.)
            if(split>=50)last=first+split-1
            call source%line(indent//text(first:last)//'&')
            first=last+1
            indent='        &'
        end do
        call source%line(indent//text(first:))
    end subroutine

    subroutine write_integers(source,target,values)
        class(source_writer),intent(inout) :: source
        character(*),intent(in) :: target
        integer,intent(in) :: values(:)
        integer,parameter :: values_per_line=8, values_per_assignment=384
        integer :: first,last,row,last_column

        do first=1,size(values),values_per_assignment
            if(source%status/=0)return
            last=min(size(values),first+values_per_assignment-1)
            call start_assignment(source,target,first,last)
            do row=first,last,values_per_line
                last_column=min(last,row+values_per_line-1)
                call finish_source_row(source,integer_list(values(row:last_column)),last_column==last)
            end do
        end do
    end subroutine write_integers

    subroutine write_reals(source,target,values)
        class(source_writer),intent(inout) :: source
        character(*),intent(in) :: target
        real(rk),intent(in) :: values(:)
        integer,parameter :: values_per_line=2, values_per_assignment=384
        character(:),allocatable :: row_text
        integer :: first,last,row,last_column,i

        do first=1,size(values),values_per_assignment
            if(source%status/=0)return
            last=min(size(values),first+values_per_assignment-1)
            call start_assignment(source,target,first,last)
            do row=first,last,values_per_line
                last_column=min(last,row+values_per_line-1)
                row_text=real_literal(values(row))
                do i=row+1,last_column
                    row_text=row_text//', '//real_literal(values(i))
                end do
                call finish_source_row(source,row_text,last_column==last)
            end do
        end do
    end subroutine write_reals

    subroutine start_assignment(source,target,first,last)
        type(source_writer),intent(inout) :: source
        character(*),intent(in) :: target
        integer,intent(in) :: first,last

        call source%line('        '//target//'('//integer_text(first)//':'//integer_text(last)//') = [ &')
    end subroutine start_assignment

    subroutine finish_source_row(source,text,last_row)
        type(source_writer),intent(inout) :: source
        character(*),intent(in) :: text
        logical,intent(in) :: last_row

        if(last_row)then
            call source%line('            '//text//' ]')
        else
            call source%line('            '//text//', &')
        end if
    end subroutine finish_source_row

    function integer_list(values) result(text)
        integer,intent(in) :: values(:)
        character(:),allocatable :: text
        integer :: i

        text=''
        do i=1,size(values)
            if(i>1)text=text//', '
            text=text//integer_text(values(i))
        end do
    end function integer_list

    function real_literal(value) result(text)
        real(rk),intent(in) :: value
        character(:),allocatable :: text
        integer,parameter :: decimal_places=precision(0.0_rk)+2
        character(24) :: format
        character(decimal_places+11) :: buffer

        if(value==0.0_rk)then
            text='0.0_rk'
            return
        end if
        if(value==1.0_rk)then
            text='1.0_rk'
            return
        end if
        write(format,'("(es",i0,".",i0,"e4)")')len(buffer),decimal_places
        write(buffer,format)value
        text=trim(adjustl(buffer))//'_rk'
    end function real_literal

    function logical_literal(value) result(text)
        logical,intent(in) :: value
        character(:),allocatable :: text

        text=trim(merge('.true. ','.false.',value))
    end function logical_literal

end module forcad_studio_fortran_text
