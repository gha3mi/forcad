module studio_assistant_markup
    implicit none(type,external)
    private
    public :: assistant_html, escape_html, append_fragment

    character,parameter :: lf=new_line('a')

contains

    function assistant_html(body) result(html)
        character(*), intent(in) :: body
        character(:), allocatable :: html,line,display,buffer
        integer :: first,i,cursor,indent,heading_end
        logical :: fenced,in_table

        allocate(character(8*len(body)+320) :: buffer)
        cursor=0
        call append_fragment(buffer,cursor,'<html><head><style>code {color:#a8e3e8;background-color:#101b26;}'// &
            'th {color:#a8e3e8;background-color:#243745;} td {background-color:#1b2b38;}'// &
            '</style></head><body>')
        first=1
        fenced=.false.
        in_table=.false.
        do i=1,len(body)+1
            if(i<=len(body))then
                if(body(i:i)/=lf)cycle
            end if
            line=body(first:i-1)
            display=trim(adjustl(line))
            if(.not.fenced.and.table_row(display))then
                if(.not.in_table)call append_fragment(buffer,cursor,'<table width="100%" cellspacing="1" cellpadding="3">')
                call append_row(buffer,cursor,display,in_table)
                in_table=.true.
                first=i+1
                cycle
            end if
            if(in_table)then
                call append_fragment(buffer,cursor,'</table>')
                in_table=.false.
            else if(first>1)then
                call append_fragment(buffer,cursor,'<br/>')
            end if
            if(index(display,'```')==1.or.index(display,'~~~')==1)then
                if(fenced)then
                    call append_fragment(buffer,cursor,'</code>')
                else
                    call append_fragment(buffer,cursor,'<code>'//escape_html(display(4:)))
                end if
                fenced=.not.fenced
            else if(fenced)then
                indent=verify(line,' ')-1
                call append_fragment(buffer,cursor,repeat('&nbsp;',max(0,indent))//escape_html(trim(display)))
            else
                heading_end=verify(display,'#')
                if(heading_end>1.and.heading_end<len(display))then
                    if(display(heading_end:heading_end)==' ')then
                        call append_fragment(buffer,cursor,'<b>')
                        call append_inline(buffer,cursor,display(heading_end+1:))
                        call append_fragment(buffer,cursor,'</b>')
                        first=i+1
                        cycle
                    end if
                end if
                if(index(display,'- ')==1.or.index(display,'* ')==1)display='• '//display(3:)
                call append_inline(buffer,cursor,trim(display))
            end if
            first=i+1
        end do
        if(fenced)call append_fragment(buffer,cursor,'</code>')
        if(in_table)call append_fragment(buffer,cursor,'</table>')
        call append_fragment(buffer,cursor,'</body></html>')
        html=buffer(:cursor)
    end function assistant_html

    logical function table_row(line)
        character(*), intent(in) :: line

        table_row=.false.
        if(len(line)<3)return
        table_row=line(1:1)=='|'.and.line(len(line):)=='|'
    end function table_row

    subroutine append_row(buffer,cursor,line,in_table)
        character(:),allocatable,intent(inout) :: buffer
        integer,intent(inout) :: cursor
        character(*),intent(in) :: line
        logical,intent(in) :: in_table
        character(2) :: tag
        integer :: first,last

        if(in_table.and.index(line,'-')/=0.and.verify(line,'-:| ')==0)return
        tag=merge('td','th',in_table)
        call append_fragment(buffer,cursor,'<tr>')
        first=2
        do while(first<=len(line))
            last=first+index(line(first:),'|')-1
            if(last<first)exit
            call append_fragment(buffer,cursor,'<'//tag//'>')
            call append_inline(buffer,cursor,trim(adjustl(line(first:last-1))))
            call append_fragment(buffer,cursor,'</'//tag//'>')
            first=last+1
        end do
        call append_fragment(buffer,cursor,'</tr>')
    end subroutine append_row

    subroutine append_inline(buffer,cursor,line)
        character(:), allocatable, intent(inout) :: buffer
        integer, intent(inout) :: cursor
        character(*), intent(in) :: line
        character(:), allocatable :: marker,ending_marker,opening,closing
        integer :: start,position,ending

        start=1
        do while(start<=len(line))
            position=scan(line(start:),'*`$'//achar(92))+start-1
            if(position<start)exit
            call append_fragment(buffer,cursor,escape_html(line(start:position-1)))
            marker=line(position:position)
            select case(marker)
            case('*')
                if(index(line(position:),'**')==1)then
                    marker='**'
                    opening='<b>'
                    closing='</b>'
                else
                    opening='<i>'
                    closing='</i>'
                end if
            case('$')
                if(index(line(position:),'$$')==1)marker='$$'
            case(achar(92))
                marker=achar(92)//'('
                if(index(line(position:),achar(92)//'[')==1)marker=achar(92)//'['
            case default
                opening='<code>'
                closing='</code>'
            end select
            ending_marker=marker
            if(marker==achar(92)//'(')ending_marker=achar(92)//')'
            if(marker==achar(92)//'[')ending_marker=achar(92)//']'
            start=position+len(marker)
            if(index(line(position:),marker)==1)then
                ending=index(line(start:),ending_marker)+start-1
                if(ending>start)then
                    if(marker(1:1)=='$'.or.marker(1:1)==achar(92))then
                        call append_math(buffer,cursor,line(start:ending-1))
                    else
                        call append_fragment(buffer,cursor,opening//escape_html(line(start:ending-1))//closing)
                    end if
                    start=ending+len(marker)
                    cycle
                end if
            end if
            call append_fragment(buffer,cursor,escape_html(line(position:position)))
            start=position+1
        end do
        if(start<=len(line))call append_fragment(buffer,cursor,escape_html(line(start:)))
    end subroutine append_inline

    subroutine append_math(buffer,cursor,formula)
        character(:),allocatable,intent(inout) :: buffer
        integer,intent(inout) :: cursor
        character(*),intent(in) :: formula
        character(3) :: tag
        character(8),parameter :: names(*)=[character(8)::'pi','times','cdot','theta','alpha','beta','gamma','delta','Delta','pm','le','ge','approx']
        character(3),parameter :: symbols(*)=[character(3)::'π','×','·','θ','α','β','γ','δ','Δ','±','≤','≥','≈']
        integer :: i,j,last,n

        call append_fragment(buffer,cursor,'<span style="color:#b4eae7">')
        i=1
        do while(i<=len(formula))
            select case(formula(i:i))
            case('^','_')
                if(i<len(formula))then
                    tag=merge('sup','sub',formula(i:i)=='^')
                    j=i+1
                    last=j
                    if(formula(j:j)=='{')then
                        last=index(formula(j:),'}')+j-2
                        j=j+1
                    else
                        do while(last<len(formula))
                            if(iand(iachar(formula(last+1:last+1)),192)/=128)exit
                            last=last+1
                        end do
                    end if
                    if(last>=j)then
                        call append_fragment(buffer,cursor,'<'//tag//'>'//escape_html(formula(j:last))//'</'//tag//'>')
                        i=last+merge(2,1,j>i+1)
                        cycle
                    end if
                end if
            case(achar(92))
                last=i
                do while(last<len(formula))
                    if(index('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ',formula(last+1:last+1))==0)exit
                    last=last+1
                end do
                n=findloc(names,formula(i+1:last),dim=1)
                if(n>0)then
                    call append_fragment(buffer,cursor,trim(symbols(n)))
                    i=last+1
                    cycle
                end if
            case default
                continue
            end select
            call append_fragment(buffer,cursor,escape_html(formula(i:i)))
            i=i+1
        end do
        call append_fragment(buffer,cursor,'</span>')
    end subroutine append_math

    function escape_html(input) result(html)
        character(*), intent(in) :: input
        character(:), allocatable :: html,buffer
        integer :: i,cursor

        allocate(character(5*len(input)) :: buffer)
        cursor=0
        do i=1,len(input)
            select case(input(i:i))
            case('&'); call append_fragment(buffer,cursor,'&amp;')
            case('<'); call append_fragment(buffer,cursor,'&lt;')
            case('>'); call append_fragment(buffer,cursor,'&gt;')
            case default; call append_fragment(buffer,cursor,input(i:i))
            end select
        end do
        html=buffer(:cursor)
    end function escape_html

    subroutine append_fragment(buffer,cursor,fragment)
        character(:), allocatable, intent(inout) :: buffer
        integer, intent(inout) :: cursor
        character(*), intent(in) :: fragment
        character(:),allocatable :: expanded
        integer :: last

        last=cursor+len(fragment)
        if(last>len(buffer))then
            allocate(character(max(last,2*len(buffer))) :: expanded)
            expanded(:cursor)=buffer(:cursor)
            call move_alloc(expanded,buffer)
        end if
        buffer(cursor+1:last)=fragment
        cursor=last
    end subroutine append_fragment

end module studio_assistant_markup
