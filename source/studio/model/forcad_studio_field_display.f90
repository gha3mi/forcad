submodule (forcad_studio_document) forcad_studio_field_display
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: multipatch_curve,multipatch_surface,multipatch_volume
    use forcad_render, only: default_raster
    implicit none(type,external)

contains

    module procedure document_set_field_view
        type(studio_document_t), pointer :: doc
        type(field_view_t) :: staged
        integer :: i,id,shift
        type(analysis_data) :: first
        logical :: ok,global,keep,series,cached

        doc=>self%storage()
        call self%err%reset()
        if(len_trim(name)==0)then
            call doc%field_view%clear()
            call doc%timeline%clear()
            return
        end if
        i=doc%field_index(item)
        if(i==0)then
            call self%report('set_field_view','Choose a current source with results.')
            return
        end if
        staged%mesh=display_mesh(doc,item,mesh)
        if(staged%mesh==0)then
            call self%report('set_field_view','Select an existing, current mesh of this source.')
            return
        end if
        staged%target=item
        staged%name=trim(name)
        staged%palette='viridis'
        if(present(palette))staged%palette=trim(palette)
        call default_raster%field_palette(staged%palette,staged%colors,ok)
        if(.not.ok)then
            call self%report('set_field_view','Choose a valid ForColormap palette.')
            return
        end if
        staged%automatic=.not.(present(lower).or.present(upper))
        if(.not.staged%automatic)then
            ok=present(lower).and.present(upper)
            if(ok)ok=ieee_is_finite(lower).and.ieee_is_finite(upper)
            if(ok)ok=lower<upper
            if(.not.ok)then
                call self%report('set_field_view','Provide two finite, increasing scale limits or omit both.')
                return
            end if
            staged%lower=lower
            staged%upper=upper
        end if
        staged%deformation=''
        if(present(deformation))staged%deformation=trim(deformation)
        if(present(scale))staged%scale=scale
        if(.not.ieee_is_finite(staged%scale))then
            call self%report('set_field_view','Choose a finite displacement scale.')
            return
        end if
        associate(data=>doc%fields%entries(i)%data)
            id=data%field_id(name)
            staged%component=merge(1,0,data%components(id)==1)
            if(present(component))staged%component=component
            if(id==0.or.staged%component<0.or.staged%component>data%components(id))then
                call self%report('set_field_view','Use a current field and an available component, or zero for magnitude.')
                return
            end if
            staged%cell=data%field_location(id)=='cell'.or.data%field_location(id)=='element'
            staged%units=data%field_unit(id)
            shift=0
            if(len(staged%deformation)>0)then
                shift=data%field_id(staged%deformation)
                if(shift==0.or.data%components(shift)>3.or. &
                    .not.any(data%field_location(shift)==[character(11)::'node','coefficient']))then
                    call self%report('set_field_view','Use one to three nodal or coefficient components for displacement.')
                    return
                end if
            end if
            keep=doc%timeline%ready.and.doc%timeline%index==i.and.doc%field_visible()
            series=data%step_count()>0
            global=.false.
            if(present(global_range))global=global_range
            if(global)then
                if(.not.data%is_transient(id).or..not.staged%automatic.or.(keep.and.doc%timeline%live))then
                    call self%report('set_field_view','Choose a recorded series without fixed limits for a global range.')
                    return
                end if
                cached=keep.and.doc%timeline%global_range.and.doc%field_view%component==staged%component
                if(cached)cached=doc%field_view%name==staged%name
                if(cached)then
                    staged%lower=doc%field_view%lower
                    staged%upper=doc%field_view%upper
                else
                    call data%series_range(id,staged%component,staged%lower,staged%upper,self%err)
                end if
                if(.not.self%err%ok)return
            end if
            if(restyle(doc,i,staged,global))return
            if(keep)then
                call prepare_display(doc,doc%timeline%frame,id,shift,staged,ok,global)
            else if(series)then
                call data%read_step(first,step=1)
                if(.not.first%err%ok)then
                    self%err=first%err
                    return
                end if
                call prepare_display(doc,first,id,shift,staged,ok,global)
            else
                call prepare_display(doc,data,id,shift,staged,ok,global)
            end if
            if(.not.ok)then
                call self%report('set_field_view','The result could not be mapped to the current mesh.')
                return
            end if
            call doc%timeline%scratch%clear()
            if(.not.keep)then
                call doc%timeline%clear()
                doc%timeline%index=i
                if(series)then
                    call first%move_to(doc%timeline%frame)
                    doc%timeline%ready=.true.
                    doc%timeline%step=1
                    doc%timeline%time=data%step_time(1)
                end if
            end if
            doc%timeline%global_range=global
        end associate
        staged%revision=next_patch_revision()
        staged%mesh_revision=doc%meshes(staged%mesh)%content_revision
        staged%source_revision=doc%fields%entries(i)%revision
        call staged%move_to(doc%field_view)
    end procedure

    module procedure document_set_time
        type(studio_document_t), pointer :: doc
        type(analysis_data) :: previous
        integer :: i,next,id,shift
        real(rk) :: t
        logical :: linear,global,ok

        doc=>self%storage()
        call self%err%reset()
        i=doc%timeline%index
        if(.not.doc%field_visible().or.i<1.or.(present(step).and.present(time)))then
            call self%report('set_time','Display a current field and specify either a step or a time.')
            return
        end if
        if(doc%field_index(doc%field_view%target)/=i)then
            call self%report('set_time','Display the field again after updating its source.')
            return
        end if
        associate(clock=>doc%timeline,data=>doc%fields%entries(i)%data,view=>doc%field_view)
            global=clock%global_range
            linear=clock%interpolate
            if(present(global_range))global=global_range
            if(present(interpolate))linear=interpolate
            if(global.and.(.not.view%automatic.or.clock%live.or..not.data%is_transient(data%field_id(view%name))))then
                call self%report('set_time','Choose a recorded series without fixed limits for a global range.')
                return
            end if
            if(clock%live)then
                ! Only the stream consumer supplies a complete pending frame.
                if(.not.clock%incoming.or..not.present(time).or.present(step))then
                    call self%report('set_time','Disconnect the live source before seeking.')
                    return
                end if
                next=clock%step+1
                t=time
            else
                next=clock%step
                t=clock%time
                if(present(step))then
                    next=step
                else if(present(time))then
                    t=time
                    next=data%step_index(t)
                end if
                if(next<1.or.next>data%step_count())then
                    call self%report('set_time','Choose a step or time inside the recorded interval.')
                    return
                end if
                if(present(step))t=data%step_time(next)
                if(clock%ready.and.next==clock%step.and.(.not.linear.or.t==clock%time).and. &
                    (linear.eqv.clock%interpolate).and.(global.eqv.clock%global_range))then
                    clock%time=t
                    return
                end if
                call data%read_step(clock%pending,time=t,interpolate=linear)
                if(.not.clock%pending%err%ok)then
                    self%err=clock%pending%err
                    call clock%pending%err%reset()
                    return
                end if
            end if
            id=data%field_id(view%name)
            shift=data%field_id(view%deformation)
            associate(stage=>clock%scratch)
                call copy_display_settings(view,stage)
                if(global.and..not.clock%global_range)then
                    call data%series_range(id,view%component,stage%lower,stage%upper,self%err)
                    if(.not.self%err%ok)return
                end if
                call prepare_display(doc,clock%pending,id,shift,stage,ok,global)
                if(.not.ok)then
                    call stage%clear()
                    call self%report('set_time','The result could not be mapped to the current mesh.')
                    return
                end if
                ! Publish both probe data and display only after a successful map.
                block
                    type(field_view_t) :: old
                    call move_alloc(view%parts,old%parts)
                    call move_alloc(stage%parts,view%parts)
                    call move_alloc(old%parts,stage%parts)
                end block
                view%lower=stage%lower
                view%upper=stage%upper
                if(shift>0.and.(clock%live.or.data%is_transient(shift)))view%revision=next_patch_revision()
            end associate
            call clock%frame%move_to(previous)
            call clock%pending%move_to(clock%frame)
            call previous%move_to(clock%pending)
            clock%ready=.true.
            clock%time=t
            clock%step=next
            clock%interpolate=linear
            clock%global_range=global
        end associate
    end procedure

    subroutine copy_display_settings(view,stage)
        type(field_view_t), intent(in) :: view
        type(field_view_t), intent(inout) :: stage

        stage%component=view%component
        stage%target=view%target
        stage%mesh=view%mesh
        stage%cell=view%cell
        stage%scale=view%scale
        stage%automatic=view%automatic
        stage%lower=view%lower
        stage%upper=view%upper
    end subroutine

    ! Remeshing changes where a spline field is displayed, not its coefficients
    ! or its playhead. Rebind only the unchanged, validated spline owner.
    module procedure resample_field
        integer :: i,id,shift,grid
        logical :: ok
        type(field_view_t) :: stage

        associate(view=>self%field_view,clock=>self%timeline)
            if(view%mesh<1.or.view%target%is_mesh())return
            if(self%field_visible())return
            if(view%source_revision/=self%field_revision(view%target))return
            i=self%field_index(view%target)
            if(i==0.or.clock%index/=i)return
            grid=display_mesh(self,view%target)
            if(grid==0)return
            call copy_display_settings(view,stage)
            stage%mesh=grid
            associate(data=>self%fields%entries(i)%data)
                id=data%field_id(view%name)
                shift=data%field_id(view%deformation)
                if(id==0.or.(shift==0.and.len(view%deformation)>0))return
                if(clock%ready)then
                    call prepare_display(self,clock%frame,id,shift,stage,ok,clock%global_range)
                else
                    call prepare_display(self,data,id,shift,stage,ok,clock%global_range)
                end if
            end associate
            if(.not.ok)return
            call clock%scratch%clear()
            call move_alloc(stage%parts,view%parts)
            view%lower=stage%lower
            view%upper=stage%upper
            view%mesh=grid
            view%mesh_revision=self%meshes(grid)%content_revision
            view%revision=next_patch_revision()
        end associate
    end procedure

    ! Recoloring needs neither spline evaluation nor new deformed bounds.
    logical function restyle(doc,index,settings,global) result(reused)
        type(studio_document_t), intent(inout) :: doc
        integer, intent(in) :: index
        type(field_view_t), intent(in) :: settings
        logical, intent(in) :: global
        integer :: p

        reused=.false.
        if(.not.doc%field_visible())return
        associate(view=>doc%field_view)
            if(view%mesh/=settings%mesh.or.doc%field_index(view%target)/=index)return
            if(view%name/=settings%name.or.view%component/=settings%component)return
            if(view%deformation/=settings%deformation.or.view%scale/=settings%scale)return
            if(.not.settings%automatic.or.global)then
                view%lower=settings%lower
                view%upper=settings%upper
            else if(.not.view%automatic.or.doc%timeline%global_range)then
                view%lower=huge(view%lower)
                view%upper=-huge(view%upper)
                do p=1,size(view%parts)
                    view%lower=min(view%lower,minval(view%parts(p)%values))
                    view%upper=max(view%upper,maxval(view%parts(p)%values))
                end do
            end if
            doc%timeline%global_range=global
            view%automatic=settings%automatic
            view%palette=settings%palette
            view%colors=settings%colors
        end associate
        reused=.true.
    end function

    integer function display_mesh(doc,item,mesh) result(id)
        type(studio_document_t), intent(in) :: doc
        type(selection_target_t), intent(in) :: item
        type(selection_target_t), optional, intent(in) :: mesh
        type(selection_target_t) :: owner
        integer :: i

        id=0
        if(present(mesh))then
            if(.not.mesh%is_mesh())return
        end if
        if(item%is_mesh())then
            if(present(mesh))then
                if(mesh%id/=item%id)return
            end if
            id=item%id
            return
        end if
        do i=doc%mesh_count(),1,-1
            if(present(mesh))then
                if(i/=mesh%id)cycle
            end if
            owner=mesh_origin(doc,i)
            if(owner%category/=item%category.or.owner%id/=item%id.or.owner%rank/=item%rank)cycle
            id=i
            return
        end do
    end function

    subroutine prepare_display(doc,data,id,shift,view,ok,global)
        type(studio_document_t), intent(in) :: doc
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id,shift
        type(field_view_t), intent(inout) :: view
        logical, intent(out) :: ok
        logical, intent(in) :: global
        integer :: p,n,m,i,c,cell_offset,node_offset,stat
        real(rk) :: xyz(3)

        ok=.false.
        if(view%automatic.and..not.global)then
            view%lower=huge(view%lower)
            view%upper=-huge(view%upper)
        end if
        cell_offset=0
        node_offset=0
        associate(grid=>doc%meshes(view%mesh))
            if(.not.allocated(view%parts))then
                allocate(view%parts(size(grid%parts)),stat=stat)
                if(stat/=0)return
            end if
            do p=1,size(grid%parts)
                associate(part=>grid%parts(p),display=>view%parts(p))
                    n=size(part%points,1)
                    m=size(part%cells,1)
                    if(.not.allocated(display%values))then
                        allocate(display%values(merge(m,n,view%cell)),stat=stat)
                        if(stat/=0)return
                    end if
                    if(shift>0.and..not.allocated(display%displacement))then
                        allocate(display%displacement(3,n),stat=stat)
                        if(stat/=0)return
                        display%displacement=0
                    end if
                    if(view%target%is_mesh())then
                        ! Reuse each joined cell's global vertex IDs. Coordinate
                        ! matching would merge coincident but separate DOFs.
                        if((.not.view%cell.or.shift>0).and..not.allocated(display%nodes))then
                            allocate(display%nodes(n),stat=stat)
                            if(stat/=0)return
                            if(allocated(grid%connected_cells))then
                                display%nodes=0
                                do c=1,size(part%cells,2)
                                    do i=1,m
                                        display%nodes(part%cells(i,c))=grid%connected_cells(cell_offset+i,c)
                                    end do
                                end do
                                if(any(display%nodes==0))return
                            else
                                do i=1,n
                                    display%nodes(i)=node_offset+i
                                end do
                            end if
                        end if
                        if(view%cell)then
                            do i=1,m
                                display%values(i)=data%value(id,cell_offset+i,view%component)
                            end do
                        else
                            do i=1,n
                                display%values(i)=data%value(id,display%nodes(i),view%component)
                            end do
                        end if
                        if(shift>0)then
                            do c=1,data%components(shift)
                                do i=1,n
                                    display%displacement(c,i)=view%scale*data%value(shift,display%nodes(i),c)
                                end do
                            end do
                        end if
                    else
                        if(.not.sample_result(doc,view%target,data,id,p,part%samples,size(display%values),display%sampled))return
                        if(view%component==0)then
                            display%values(:)=norm2(display%sampled,dim=2)
                        else
                            display%values(:)=display%sampled(:,view%component)
                        end if
                        if(shift>0)then
                            if(shift/=id)then
                                if(.not.sample_result(doc,view%target,data,shift,p,part%samples,n,display%shifts))return
                                do c=1,size(display%shifts,2)
                                    display%displacement(c,:)=view%scale*display%shifts(:,c)
                                end do
                            else
                                do c=1,size(display%sampled,2)
                                    display%displacement(c,:)=view%scale*display%sampled(:,c)
                                end do
                            end if
                        end if
                    end if
                    if(shift>0)then
                        ! Keep bounds for culling and fitting without storing another point array.
                        display%lower=huge(1.0_rk)
                        display%upper=-huge(1.0_rk)
                        do i=1,n
                            xyz=display%displacement(:,i)
                            if(.not.all(ieee_is_finite(xyz)))return
                            xyz(:size(part%points,2))=xyz(:size(part%points,2))+part%points(i,:)
                            if(.not.all(ieee_is_finite(xyz)))return
                            display%lower=min(display%lower,xyz)
                            display%upper=max(display%upper,xyz)
                        end do
                    end if
                    if(.not.all(ieee_is_finite(display%values)))return
                    if(view%automatic.and..not.global)then
                        view%lower=min(view%lower,minval(display%values))
                        view%upper=max(view%upper,maxval(display%values))
                    end if
                    cell_offset=cell_offset+m
                    node_offset=node_offset+n
                end associate
            end do
        end associate
        ok=.true.
    end subroutine

    logical function sample_result(doc,item,data,id,p,samples,n,values) result(ok)
        type(studio_document_t), intent(in) :: doc
        type(selection_target_t), intent(in) :: item
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id,p,samples(3),n
        real(rk), allocatable, intent(inout) :: values(:,:)
        integer :: stat
        logical :: centers

        ok=.false.
        if(.not.allocated(values))then
            allocate(values(n,data%components(id)),stat=stat)
            if(stat/=0)return
        end if
        centers=data%field_location(id)=='element'
        if(item%is_patch())then
            call doc%patches%sample_field(item%rank,item%id,data,id,samples,values,ok)
        else
            select type(owner=>doc%multipatches%groups(item%id)%native)
            type is(multipatch_curve)
                call owner%sample_field(data,id,samples,values,ok,p,centers)
            type is(multipatch_surface)
                call owner%sample_field(data,id,samples,values,ok,p,centers)
            type is(multipatch_volume)
                call owner%sample_field(data,id,samples,values,ok,p,centers)
            end select
        end if
    end function
end submodule forcad_studio_field_display
