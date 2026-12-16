! Publish only changed Core outputs into a document's native patch catalog.
module studio_parametric
    use forcad, only: rk
    use studio_document, only: studio_document_t,document_patch_in_assembly
    use studio_dimensions, only: dimension_edit,apply_design_change,read_design_geometry,take_design_error,field_expression
    use studio_single_patch, only: studio_patch_catalog,studio_native_patch,publish_native_patches, &
        active_patch_id,set_active_patch,studio_patch_resolution
    use studio_units, only: display_length,unit_symbol
    use studio_presentation_text, only: compact_scalar,integer_text
    implicit none(type,external)
    private

    public :: create_design_patch,edit_dimension,dimension_ids,describe_dimension

contains

    subroutine create_design_patch(catalog,edit,name,error)
        type(studio_patch_catalog),intent(inout) :: catalog
        type(dimension_edit),intent(inout) :: edit
        character(*),intent(in) :: name
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: objects(1)
        integer :: kind,id,output
        character(:),allocatable :: detail

        error='The construction has changed. Check its dimensions.'
        if(.not.allocated(catalog%design).or..not.allocated(edit%fields))return
        if(edit%variant/=catalog%patch_count(edit%kind)+1)return
        associate(design=>catalog%design)
            edit%keep=design%model%definition_count()
            call apply_design_change(design,edit,.true.,error)
            if(len(error)>0)return
            output=design%model%definition_count()
            call read_design_geometry(design,output,edit%kind,objects(1),error)
            if(len(error)==0)call publish_native_patches(objects,[name],kind,id,error,operation='construction',catalog=catalog)
            if(len(error)>0)then
                call apply_design_change(design,edit,.false.,detail)
                return
            end if
            edit%outputs=[output]
            call catalog%bind_dimensions(edit)
        end associate
    end subroutine

    ! Follow only the selected definition's inputs. A shared parameter is
    ! listed once even when it drives several dimensions of the same feature.
    subroutine dimension_ids(catalog,kind,variant,ids)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: kind,variant
        integer,allocatable,intent(out) :: ids(:)
        integer,allocatable :: queue(:),parents(:),grown(:)
        integer :: i,j,n,id

        id=catalog%linked_feature(kind,variant)
        if(id==0)then
            allocate(ids(0))
            return
        end if
        allocate(queue(8))
        queue(1)=id
        i=1
        n=1
        associate(d=>catalog%design)
            do while(i<=n)
                call d%model%dependencies(d%model%name(queue(i)),inputs=parents)
                do j=1,size(parents)
                    if(any(queue(:n)==parents(j)))cycle
                    if(n==size(queue))then
                        allocate(grown(2*n))
                        grown(:n)=queue
                        call move_alloc(grown,queue)
                    end if
                    n=n+1
                    queue(n)=parents(j)
                end do
                i=i+1
            end do
            ids=pack(queue(:n),d%links(queue(:n))%kind==0)
        end associate
    end subroutine

    subroutine describe_dimension(catalog,id,display,name,formula,value,driving,detail)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: id,display
        character(:),allocatable,intent(out) :: name,formula,value,detail
        logical,intent(out) :: driving
        real(rk) :: x
        integer,allocatable :: inputs(:),users(:)
        integer :: powers(2)

        associate(d=>catalog%design)
            name=d%model%name(id)
            call d%model%get_parameter(name,x,formula,powers,driving)
            if(d%links(id)%angle)then
                value=compact_scalar(x*180/acos(-1.0_rk))//'°'
            else
                value=trim(compact_scalar(display_length(x,d%unit,display))//' '//unit_symbol(display))
            end if
            call d%model%dependencies(name,inputs,users)
            detail=''
            if(size(inputs)>0)detail='Uses '//describe(inputs)
            if(size(inputs)>0.and.size(users)>0)detail=detail//new_line('a')
            if(size(users)>0)detail=detail//'Drives '//describe(users)
        end associate
    contains
        function describe(nodes) result(text)
            integer,intent(in) :: nodes(:)
            character(:),allocatable :: text
            integer :: i
            text=''
            do i=1,size(nodes)
                if(i>1)text=text//', '
                if(i>8)then
                    text=text//'+'//integer_text(size(nodes)-i+1)//' more'
                    exit
                end if
                associate(link=>catalog%design%links(nodes(i)))
                    if(link%kind>0)then
                        text=text//catalog%patch_name(link%kind,link%variant)
                    else
                        text=text//catalog%design%model%name(nodes(i))
                    end if
                end associate
            end do
        end function
    end subroutine

    subroutine edit_dimension(document,id,expression,display,changed,error)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: id,display
        character(*),intent(in) :: expression
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        integer,allocatable :: nodes(:)
        real(rk) :: original,current
        logical :: was_literal,literal
        character(:),allocatable :: detail
        integer :: i

        changed=.false.
        error='Choose an active dimension.'
        if(.not.allocated(document%patches%design))return
        associate(d=>document%patches%design)
            if(id<1.or.id>d%model%definition_count())return
            if(d%links(id)%kind/=0)return
            error='Model units have changed. Restore the original model units before editing dimensions.'
            if(d%unit/=document%model_unit)return
            edit%parameter=d%model%name(id)
            call d%model%get_parameter(edit%parameter,original,edit%before,editable=was_literal)
            edit%after=field_expression(expression,display,d%links(id)%angle)
            error=''
            if(edit%before==edit%after)return
            call apply_design_change(d,edit,.true.,error,nodes)
            if(len(error)>0)return
            edit%outputs=pack(nodes,d%links(nodes)%kind>0)
            call d%model%get_parameter(edit%parameter,current,editable=literal)
            if(size(edit%outputs)==0.and.literal.and.was_literal.and.original==current)then
                call apply_design_change(d,edit,.false.,error)
                return
            end if
            ! A changed expression can have the same value today. Store its
            ! owning feature with the edit so Undo can still restore the rule.
            if(size(edit%outputs)==0)then
                i=id
                do while(i<d%model%definition_count())
                    i=i+1
                    if(d%links(i)%kind>0)exit
                end do
                edit%outputs=[i]
            end if
        end associate
        call publish_changes(document,edit,error)
        if(len(error)>0)then
            call apply_design_change(document%patches%design,edit,.false.,detail)
            return
        end if
        changed=.true.
    end subroutine

    subroutine publish_changes(document,edit,error)
        type(studio_document_t),intent(inout) :: document
        type(dimension_edit),intent(in) :: edit
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch),allocatable :: objects(:)
        integer :: i,j,n,kind,id,selection(3)
        integer,allocatable :: targets(:),resolutions(:,:)
        character(1),allocatable :: names(:)

        n=size(edit%outputs)
        allocate(objects(n),targets(n),resolutions(3,n),names(n))
        names=''
        associate(c=>document%patches)
            selection=[(active_patch_id(i,c),i=1,3)]
            do i=1,n
                j=edit%outputs(i)
                associate(link=>c%design%links(j))
                    kind=link%kind
                    id=link%variant
                end associate
                error='A linked patch was edited independently or removed. Undo that change first.'
                if(c%linked_feature(kind,id)/=j)return
                error='This dimension affects an assembly. Edit independent patches before joining them.'
                if(document_patch_in_assembly(document,kind,id))return
                targets(i)=id
                resolutions(:,i)=studio_patch_resolution(kind,id,c)
                call read_design_geometry(c%design,j,kind,objects(i),error)
                if(len(error)>0)return
            end do
            call publish_native_patches(objects,names,kind,id,error,resolutions=resolutions,operation='dimension', &
                catalog=c,replace_ids=targets)
            if(len(error)>0)return
            call c%bind_dimensions(edit)
            do i=1,3
                if(selection(i)>0)call set_active_patch(i,selection(i),c)
            end do
        end associate
    end subroutine
end module studio_parametric
