module studio_assistant_suggestions
    use qt, only: QListWidget, QPlainTextEdit, QTextCursor, QTextCursor_KeepAnchor, QTextCursor_StartOfBlock
    use studio_multipatch_collection, only: count_multipatches
    use studio_presentation_text, only: entity_name, integer_text
    use studio_single_patch, only: single_patch_name, single_patch_count
    use studio_state, only: studio_t, studio_mesh_count
    implicit none(type, external)
    private
    public :: populate_suggestions, insert_suggestion

contains

    subroutine populate_suggestions(s,edit,list,next)
        type(studio_t), intent(in) :: s
        class(QPlainTextEdit), intent(in) :: edit
        type(QListWidget), intent(in) :: list
        integer,intent(in),optional :: next
        integer,parameter :: page_size=32
        character(:),allocatable :: token,query,name,category
        integer :: kind,id,counts(-1:3),offset,start,shown,number,status
        logical :: whole_category

        token=completion_token(edit)
        start=1
        if(present(next).and.len(token)>0.and.list%count()>0)then
            call list%takeItem(list%count()-1)
            start=next
        else
            if(list%count()>0)call list%clear()
        end if
        if(len(token)==0)return
        query=lowercase(token(2:))
        if(token(1:1)=='/')then
            call command('inspect','Inspect selection','Inspect the selection and summarize its geometry.')
            call command('measure','Measure selection','Measure the selection in the current display units.')
            call command('mesh','Generate a structured mesh','Generate a conforming structured mesh for the selection.')
            call command('refine','Refine connected patches','Refine the selected patches and preserve their interfaces.')
            call command('joins','Check interfaces','Check the selected interfaces for continuity and missing joins.')
            call command('move','Move in working frame','Move the selection along the working frame’s ')
            call command('fit','Fit selection in view','Fit the selected objects in the viewport.')
            call command('export','Export selection','Export the selection as ')
            return
        end if

        number=0
        if(len(query)>0.and.verify(query,'0123456789')==0)then
            read(query,*,iostat=status)number
            if(status/=0)number=0
        end if
        counts(-1)=count_multipatches(s%document%multipatches)
        counts(0)=studio_mesh_count(s)
        counts(1:3)=[(single_patch_count(kind,catalog=s%document%patches),kind=1,3)]
        offset=0
        shown=0
        do kind=-1,3
            select case(kind)
            case(-1)
                category='Multipatch'
            case(0)
                category='Mesh'
            case default
                category=entity_name(kind)//' patch'
            end select
            whole_category=index(lowercase(category),query)>0
            do id=max(1,start-offset),counts(kind)
                select case(kind)
                case(-1)
                    associate(group=>s%document%multipatches%groups(id)%definition)
                        name=''
                        if(allocated(group%name))name=group%name
                    end associate
                case(0)
                    name=''
                    if(allocated(s%document%meshes(id)%name))name=s%document%meshes(id)%name
                case default
                    name=single_patch_name(kind,id,catalog=s%document%patches)
                    if(len(name)==0)cycle
                end select
                if(.not.whole_category.and.id/=number)then
                    if(index(lowercase(name),query)==0)cycle
                end if
                if(shown==page_size)then
                    call list%addItem('More objects…')
                    call list%setItemData(list%count()-1,offset+id)
                    return
                end if
                call object(category//' '//integer_text(id),name)
                shown=shown+1
            end do
            offset=offset+counts(kind)
        end do
    contains
        subroutine command(key,detail,prompt)
            character(*), intent(in) :: key,detail,prompt
            if(index(key,query)/=1)return
            call list%addItem('/'//key//'   '//detail)
            call list%setItemData(list%count()-1,prompt)
        end subroutine

        subroutine object(reference,title)
            character(*), intent(in) :: reference,title
            character(:),allocatable :: label
            integer :: i

            label=title
            do i=1,len(label)
                if(iachar(label(i:i))<32.or.label(i:i)=='"')label(i:i)=' '
            end do
            if(len_trim(label)>0.and.label/=reference)then
                call list%addItem(label//' · '//reference)
                call list%setItemData(list%count()-1,'@"'//label//'" ('//reference//')')
            else
                call list%addItem(reference)
                call list%setItemData(list%count()-1,'@'//reference)
            end if
        end subroutine
    end subroutine populate_suggestions

    subroutine insert_suggestion(edit,replacement)
        class(QPlainTextEdit), intent(in) :: edit
        character(*), intent(in) :: replacement
        type(QTextCursor) :: cursor
        character(:),allocatable :: token
        integer :: i,units

        token=completion_token(edit)
        if(len(token)==0.or.len_trim(replacement)==0)return
        cursor=edit%textCursor()
        units=0
        do i=1,len(token)
            if(iand(iachar(token(i:i)),192)/=128)units=units+1
            if(iachar(token(i:i))>=240)units=units+1
        end do
        call cursor%setPosition(cursor%position()-units,QTextCursor_KeepAnchor)
        call cursor%insertText(trim(replacement)//' ')
        call edit%setTextCursor(cursor)
        call cursor%delete()
        call edit%setFocus()
    end subroutine insert_suggestion

    function completion_token(edit) result(token)
        class(QPlainTextEdit), intent(in) :: edit
        type(QTextCursor) :: cursor
        character(:),allocatable :: token,prefix
        integer :: first

        token=''
        cursor=edit%textCursor()
        if(.not.cursor%hasSelection())then
            if(cursor%movePosition(QTextCursor_StartOfBlock,QTextCursor_KeepAnchor))then
                prefix=cursor%selectedText()
                first=scan(prefix,' '//achar(9),back=.true.)+1
                if(first<=len(prefix))then
                    if(prefix(first:first)=='@'.or.(first==1.and.prefix(first:first)=='/'))token=prefix(first:)
                end if
            end if
        end if
        call cursor%delete()
    end function completion_token

    pure function lowercase(input) result(output)
        character(*),intent(in) :: input
        character(len(input)) :: output
        integer :: i
        output=input
        do i=1,len(input)
            if(input(i:i)>='A'.and.input(i:i)<='Z')output(i:i)=achar(iachar(input(i:i))+32)
        end do
    end function lowercase

end module studio_assistant_suggestions
