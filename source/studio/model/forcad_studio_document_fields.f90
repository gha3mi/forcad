submodule (forcad_studio_document) forcad_studio_document_fields
    use forcad_studio_edit_history, only: invalidate_field
    implicit none(type,external)
contains
    module procedure field_revision
        stamp=-1
        if(item%is_mesh())then
            if(self%mesh_valid(item%id))stamp=self%meshes(item%id)%content_revision
        else if(item%is_patch())then
            if(self%has_patch(item%rank,item%id))stamp=self%patches%patch_revision(item%rank,item%id)
        else if(item%is_multipatch())then
            stamp=self%multipatches%revision(item%id)
        end if
    end procedure

    module procedure field_index
        integer(int64) :: revision
        index=0
        if(.not.allocated(self%fields%entries))return
        revision=self%field_revision(item)
        if(revision>=0)index=self%fields%find(item,revision)
    end procedure

    module procedure set_revision
        integer :: i

        stamp=0
        i=self%field_index(item)
        if(i>0)stamp=self%fields%entries(i)%set_stamp
    end procedure

    module procedure field_visible
        visible=.false.
        associate(view=>self%field_view)
            if(view%mesh<1)return
            if(.not.self%mesh_valid(view%mesh))return
            if(view%mesh_revision/=self%meshes(view%mesh)%content_revision)return
            if(.not.view%target%is_mesh())then
                if(view%source_revision/=self%field_revision(view%target))return
            end if
            visible=.true.
        end associate
    end procedure

    module procedure document_analysis
        type(studio_document_t), pointer :: doc
        integer :: index
        integer(int64) :: stamp
        logical :: frame_only

        doc=>self%storage()
        stamp=doc%field_revision(item)
        if(present(revision))revision=stamp
        if(stamp<0)then
            call self%report('analysis','Choose a current mesh, patch or multipatch.')
            return
        end if
        index=doc%fields%find(item,stamp)
        if(index>0)then
            frame_only=.false.
            if(present(snapshot))frame_only=snapshot
            if(frame_only.or.present(fields))then
                call doc%fields%entries(index)%data%snapshot(data,fields)
            else
                data=doc%fields%entries(index)%data
                call data%err%reset()
            end if
        else
            if(present(fields))then
                if(size(fields)>0)then
                    call self%report('analysis','This source has no current fields.')
                    return
                end if
            end if
            call initialize_analysis(item,doc%patches,doc%multipatches,doc%meshes,data)
        end if
        self%err=data%err
        if(data%rank()==0.and.self%err%ok)call self%report('analysis','No analysis numbering is available.')
    end procedure

    module procedure document_get_set
        type(studio_document_t), pointer :: doc
        integer :: index
        doc=>self%storage()
        index=doc%field_index(item)
        if(index==0)then
            call self%report('get_set','This source has no current sets.')
            return
        end if
        associate(data=>doc%fields%entries(index)%data)
            call data%get_set(name,ids,sides)
            self%err=data%err
        end associate
    end procedure

    module procedure document_get_field
        type(studio_document_t), pointer :: doc
        integer :: index
        doc=>self%storage()
        index=doc%field_index(item)
        if(index==0)then
            call self%report('get_field','This source has no current fields.')
            return
        end if
        associate(data=>doc%fields%entries(index)%data)
            call data%get_field(name,values,step,time,interpolate)
            self%err=data%err
        end associate
    end procedure

    module procedure document_probe_field
        type(studio_document_t), pointer :: doc
        type(analysis_data), pointer :: data
        real(rk), allocatable :: selected(:,:)
        integer :: index,id,c

        doc=>self%storage()
        index=doc%field_index(item)
        if(index>0)then
            data=>doc%fields%entries(index)%data
            if(.not.present(step).and..not.present(time))then
                if(doc%timeline%ready.and.doc%timeline%index==index.and.doc%field_visible())data=>doc%timeline%frame
            end if
            id=data%field_id(name)
            if(row>=1.and.row<=data%entity_count(data%field_location(id)))then
                if(present(step).or.present(time))then
                    call data%get_field(name,selected,step,time,interpolate,row=row)
                    self%err=data%err
                    if(self%err%has_error())return
                    values=selected(1,:)
                else
                    values=[(data%value(id,row,c),c=1,data%components(id))]
                    call self%err%reset()
                end if
                return
            end if
        end if
        call self%report('probe_field','Select a current result and a valid one-based entity ID.')
    end procedure

    ! One source has one common time axis. A recording replaces that axis and
    ! its sampled columns together. Sets and unrelated fields stay in the document.
    module procedure document_set_series
        type(studio_document_t), pointer :: doc
        type(analysis_data), target :: fresh
        type(analysis_data), pointer :: current
        type(field_edit), allocatable :: edit
        type(debug) :: issue
        integer :: i,j,id
        character(:), allocatable :: name

        doc=>self%storage()
        if(revision<0.or.revision/=doc%field_revision(item))then
            call self%report('set_series','The analysis source has changed. Read the current numbering first.')
            return
        end if
        if(data%err%has_error().or.data%step_count()==0)then
            call self%report('set_series','Record at least one valid step before installing a series.',data%err)
            return
        end if
        i=doc%fields%find(item,revision)
        if(i==0)then
            call initialize_analysis(item,doc%patches,doc%multipatches,doc%meshes,fresh)
            current=>fresh
        else
            current=>doc%fields%entries(i)%data
        end if
        if(.not.current%compatible(data))then
            call self%report('set_series','The series numbering does not match the current source.')
            return
        end if
        do j=1,data%field_count()
            if(.not.data%is_transient(j))cycle
            id=current%field_id(data%field_name(j))
            if(id==0)cycle
            if(current%field_location(id)/=data%field_location(j).or.current%components(id)/=data%components(j).or. &
                current%field_unit(id)/=data%field_unit(j))then
                call self%report('set_series','Preserve the field location, components and unit or choose a new name.')
                return
            end if
        end do
        ! A supplied index may reference another project. An index moved into
        ! Undo must also survive later saves over the original file.
        if(data%is_indexed())then
            call data%materialize(issue)
            if(issue%has_error())then
                self%err=issue
                return
            end if
        end if
        if(current%is_indexed())then
            call current%materialize(issue)
            if(issue%has_error())then
                self%err=issue
                return
            end if
        end if
        do j=data%set_count(),1,-1
            name=data%set_name(j)
            call data%remove_set(name)
        end do
        do j=data%field_count(),1,-1
            if(data%is_transient(j))cycle
            name=data%field_name(j)
            call data%remove_field(name)
        end do
        if(i==0)then
            call doc%fields%append(item,revision,fresh)
            i=doc%fields%count()
        end if
        allocate(edit)
        edit%index=i
        edit%field=.true.
        edit%series=.true.
        edit%name=''
        edit%stamp=next_patch_revision()
        call data%move_to(edit%saved)
        call doc%fields%apply(edit)
        call invalidate_field(doc,i,'')
        call self%report('set_series','')
    end procedure

    module procedure document_add_set
        call edit_record(self,item,name,.false.,'add',location,ids,sides,revision=revision)
    end procedure
    module procedure document_update_set
        call edit_record(self,item,name,.false.,'update',ids=ids,sides=sides,revision=revision)
    end procedure
    module procedure document_remove_set
        call edit_record(self,item,name,.false.,'remove')
    end procedure
    module procedure document_rename_set
        call edit_record(self,item,name,.false.,'rename',new_name=new_name)
    end procedure
    module procedure document_add_scalar
        call edit_record(self,item,name,.true.,'add',location,scalar=values,unit=unit,revision=revision)
    end procedure
    module procedure document_update_scalar
        call edit_record(self,item,name,.true.,'update',scalar=values,revision=revision)
    end procedure
    module procedure document_add_components
        call edit_record(self,item,name,.true.,'add',location,values=values,unit=unit,revision=revision)
    end procedure
    module procedure document_update_components
        call edit_record(self,item,name,.true.,'update',values=values,revision=revision)
    end procedure
    module procedure document_remove_field
        call edit_record(self,item,name,.true.,'remove')
    end procedure
    module procedure document_rename_field
        call edit_record(self,item,name,.true.,'rename',new_name=new_name)
    end procedure

    ! Build a replacement first. Core validates each record once and the
    ! history then exchanges its storage with the old value.
    subroutine edit_record(self,item,name,field,action,location,ids,sides,values,unit,revision,new_name,scalar)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        character(*), intent(in) :: name,action
        logical, intent(in) :: field
        character(*), optional, intent(in) :: location,unit,new_name
        integer, optional, intent(in) :: ids(:),sides(:)
        real(rk), optional, intent(in) :: values(:,:),scalar(:)
        integer(int64), optional, intent(in) :: revision
        type(studio_document_t), pointer :: doc
        type(analysis_data), target :: fresh
        type(analysis_data), pointer :: data
        type(field_edit), allocatable :: edit
        integer(int64) :: stamp
        integer :: i,id,columns
        character(:), allocatable :: method

        method=action//'_'//trim(merge('field','set  ',field))
        doc=>self%storage()
        stamp=doc%field_revision(item)
        if(present(revision))then
            if(revision/=stamp)stamp=-1
        end if
        if(stamp<0)then
            call self%report(method,'The analysis source is invalid or has changed. Read the current numbering first.')
            return
        end if
        i=doc%fields%find(item,stamp)
        if(i==0)then
            call initialize_analysis(item,doc%patches,doc%multipatches,doc%meshes,fresh)
            if(.not.fresh%err%ok.or.fresh%rank()==0)then
                call self%report(method,'No analysis numbering is available.',fresh%err)
                return
            end if
            data=>fresh
        else
            data=>doc%fields%entries(i)%data
        end if
        if(field)then
            id=data%field_id(name)
        else
            id=data%set_id(name)
        end if
        if(action=='add'.and.id/=0)then
            call self%report(method,'This name is in use. Choose another name or update the record.')
            return
        else if(action/='add'.and.id==0)then
            call self%report(method,'Choose an existing name on the current source.')
            return
        else if(field.and.data%is_transient(id).and.action/='rename')then
            call self%report(method,'Replace the recorded field with set_series to keep all steps consistent.')
            return
        end if
        allocate(edit)
        edit%field=field
        edit%name=trim(name)
        call empty_like(data,edit%saved)
        select case(action)
        case('add')
            if(present(scalar))then
                call edit%saved%add_field(name,location,scalar,unit)
            else if(field)then
                call edit%saved%add_field(name,location,values,unit)
            else
                call edit%saved%add_set(name,location,ids,sides)
            end if
        case('update')
            if(field)then
                columns=1
                if(present(values))columns=size(values,2)
                if(columns/=data%components(id))then
                    call self%report(method,'An update must preserve the component count.')
                    return
                end if
                if(present(scalar))then
                    call edit%saved%add_field(name,data%field_location(id),scalar,data%field_unit(id))
                else
                    call edit%saved%add_field(name,data%field_location(id),values,data%field_unit(id))
                end if
            else
                call edit%saved%add_set(name,data%set_location(id),ids,sides)
            end if
        case('rename')
            if(name==new_name)then
                call self%err%reset()
                return
            end if
            if(field)then
                call data%rename_field(name,new_name)
            else
                call data%rename_set(name,new_name)
            end if
            self%err=data%err
            if(.not.self%err%ok)return
            edit%rename=edit%name
            edit%name=trim(new_name)
        case default
            ! Removal exchanges the current record with an empty slot.
        end select
        self%err=edit%saved%err
        if(.not.self%err%ok)return
        if(i==0)then
            call doc%fields%append(item,stamp,fresh)
            i=doc%fields%count()
        end if
        edit%index=i
        edit%stamp=next_patch_revision()
        if(action=='rename')then
            call doc%fields%record(edit)
        else
            call doc%fields%apply(edit)
        end if
        if(field)call invalidate_field(doc,i,name)
        call self%report(method,'')
    end subroutine
end submodule forcad_studio_document_fields
