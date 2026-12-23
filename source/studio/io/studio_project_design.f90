! Only live roots and their private inputs belong in the project. Display
! caches, revisions, history and deleted branches stay with the open session.
module studio_project_design
    use forcad, only: design_definition,linear_pattern,circular_pattern,pattern_step,pattern_extent
    use forcad_model_operations, only: scalar,work_frame,rectangle,circle,box,polyline,arc,cylinder,tube, &
        extrusion,revolution,translation,instance,pattern,deformation
    use studio_dimensions, only: frame_key,studio_design_t
    use studio_single_patch, only: studio_patch_catalog
    use studio_coordinate_frames, only: frame_collection
    use studio_units, only: valid_unit_id,model_units
    implicit none(type,external)
    private
    public :: write_project_design,read_project_design,valid_design_frames

contains

    ! Project parameters outlive their users, including an empty project.
    subroutine include_parameters(design,roots)
        type(studio_design_t),intent(in) :: design
        integer,allocatable,intent(inout) :: roots(:)
        integer :: i,n
        n=design%model%definition_count()
        if(n==0)return
        associate(links=>design%links(:n))
            roots=[roots,pack([(i,i=1,n)],links%independent.and.links%kind==0)]
        end associate
    end subroutine

    subroutine write_project_design(unit,catalog,bindings,status,light_roots)
        integer,intent(in) :: unit
        integer,intent(in) :: light_roots(:)
        type(studio_patch_catalog),optional,intent(in) :: catalog
        integer,allocatable,intent(out) :: bindings(:,:)
        integer,intent(out) :: status
        integer,allocatable :: roots(:),ids(:),map(:)
        integer :: i,model_unit

        model_unit=-1
        if(present(catalog))then
            call catalog%live_outputs(roots)
            if(size(light_roots)>0)roots=[roots,light_roots]
            if(allocated(catalog%design))call include_parameters(catalog%design,roots)
            if(size(roots)>0)model_unit=catalog%design%unit
        end if
        write(unit,iostat=status)model_unit
        if(status/=0.or.model_unit<0)return
        associate(d=>catalog%design)
            call d%model%write_branch(unit,roots,ids,status)
            if(status/=0)return
            write(unit,iostat=status)(d%persistent_id(ids(i)),i=1,size(ids)),&
                merge(1,0,d%links(ids)%angle)+merge(2,0,d%links(ids)%independent)+merge(4,0,d%links(ids)%number)
            if(status/=0)return
            allocate(map(d%model%definition_count()),source=0)
            map(ids)=[(i,i=1,size(ids))]
            allocate(bindings(3,maxval(d%links(roots)%variant)),source=0)
            do i=1,size(roots)
                associate(link=>d%links(roots(i)))
                    if(link%kind==0)cycle
                    bindings(link%kind,link%variant)=map(roots(i))
                end associate
            end do
        end associate
    end subroutine

    ! Validate the Studio construction vocabulary before Core evaluates it.
    ! Profile and frame references are acyclic by construction. Parameters
    ! may refer forward and are sorted and checked by Core.
    logical function supported(id,op,source,frame_id,arity,detached) result(ok)
        integer,intent(in) :: id,op,source,frame_id,arity
        logical,intent(in) :: detached
        ok=.false.
        if(detached)then
            ok=op==instance
            return
        end if
        if(source>=id.or.frame_id>=id)return
        select case(op)
        case(scalar,work_frame)
            ok=source==0.and.frame_id==0
        case(rectangle,circle,box,arc,cylinder,tube)
            ok=source==0
        case(polyline)
            ok=source==0.and.arity==6
        case(deformation)
            ok=source>0.and.(arity==7.or.arity==8)
        case(pattern)
            ok=source>0.and.frame_id==0.and.arity==8
        case(extrusion,revolution,translation,instance)
            ok=source>0.and.frame_id==0
        case default
            return
        end select
    end function

    subroutine read_project_design(unit,catalog,counts,status)
        integer,intent(in) :: unit,counts(3)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(out) :: status
        type(design_definition) :: info
        integer,allocatable :: angle(:)
        integer :: model_unit,n,i

        read(unit,iostat=status)model_unit
        if(status/=0)return
        if(model_unit==-1)return
        status=1
        if(.not.valid_unit_id(model_unit))return
        allocate(catalog%design)
        associate(d=>catalog%design)
            d%unit=model_unit
            call d%model%read_design(unit,accept=supported)
            if(.not.d%model%err%ok)return
            call d%model%set_length_unit(trim(model_units(model_unit)))
            if(.not.d%model%err%ok)return
            n=d%model%definition_count()
            if(n<1)return
            allocate(angle(n),d%saved_ids(n))
            read(unit,iostat=status)d%saved_ids,angle
            if(status/=0)return
            status=1
            if(any(angle<0.or.angle>7))return
            if(d%saved_ids(1)<1.or.d%saved_ids(n)>shiftr(huge(n),1))return
            if(any(d%saved_ids(2:)<=d%saved_ids(:n-1)))return
            allocate(d%links(n))
            allocate(d%handles(3,maxval(counts)),source=0)
            do i=1,n
                call d%model%get_definition(i,info)
                associate(link=>d%links(i))
                    if(info%op/=scalar.and.angle(i)/=0)return
                    link%angle=btest(angle(i),0)
                    link%independent=btest(angle(i),1)
                    link%number=btest(angle(i),2)
                    if(link%number.and.link%angle)return
                    link%kind=merge(-1,info%rank,info%op==work_frame)
                    link%pattern=info%op==pattern
                    link%deformation=info%op==deformation
                    if(link%pattern)then
                        if(info%source<1.or.info%source>=i)return
                        if(d%links(info%source)%kind<1.or.d%links(info%source)%kind>3)return
                        if(.not.allocated(info%pattern))return
                        if(.not.any(info%pattern%mode==[linear_pattern,circular_pattern]))return
                        if(.not.any(info%pattern%spacing==[pattern_step,pattern_extent]))return
                        if(info%pattern%copies<1.or.allocated(info%inputs(1)%text))return
                        if(info%inputs(1)%number/=info%pattern%copies)return
                        link%kind=d%links(info%source)%kind
                    end if
                    link%source=info%source
                    link%frozen=info%detached
                end associate
            end do
        end associate
        status=0
    end subroutine

    ! Copied features have private, prefixed frame definitions. A document
    ! frame must agree with the corresponding placement in the design.
    logical function valid_design_frames(catalog,frames,light_roots) result(ok)
        integer,intent(in) :: light_roots(:)
        type(studio_patch_catalog),intent(in) :: catalog
        type(frame_collection),intent(in) :: frames
        type(design_definition) :: info
        character(:),allocatable :: name
        integer :: i,j,status
        integer,allocatable :: ids(:),roots(:)

        ok=.true.
        if(.not.allocated(catalog%design))return
        ok=.false.
        associate(d=>catalog%design)
            roots=pack(d%handles,d%handles>0)
            if(size(light_roots)>0)roots=[roots,light_roots]
            call include_parameters(d,roots)
            if(size(roots)==0)return
            call d%model%branch_ids(roots,ids,status)
            if(status/=0)return
            if(size(ids)/=size(d%links))return
            do i=1,size(d%links)
                if(d%links(i)%kind/=-1)cycle
                name=d%model%name(i)
                if(index(name,'Frame ')/=1)cycle
                if(verify(name(7:),'0123456789')/=0)return
                read(name(7:),*,iostat=status)j
                if(status/=0)return
                if(j<1.or.j>frames%count())return
                if(name/=frame_key(j))return
                call d%model%get_definition(i,info)
                associate(frame=>frames%entries(j)%placement)
                    if(any(frame%origin/=info%placement%origin).or.any(frame%axes/=info%placement%axes))return
                end associate
            end do
        end associate
        ok=.true.
    end function
end module studio_project_design
