! Only live roots and their private inputs belong in the project. Display
! caches, revisions, history and deleted branches stay with the open session.
module forcad_studio_project_design
    use forcad_core, only: feature
    use forcad_studio_dimensions, only: frame_key,studio_design_t,supported_design,model_binding
    use forcad_studio_patch, only: studio_patch_catalog
    use forcad_studio_coordinate_frames, only: frame_collection
    use forcad_studio_units, only: valid_unit_id,model_units
    implicit none(type,external)
    private
    public :: write_project_design,read_project_design,valid_design_frames

contains

    ! Project parameters outlive their users, including an empty project.
    subroutine include_parameters(design,roots)
        type(studio_design_t),intent(in) :: design
        integer,allocatable,intent(inout) :: roots(:)
        integer :: i,n
        n=design%model%feature_count()
        if(n==0)return
        associate(links=>design%links(:n))
            roots=[roots,pack([(i,i=1,n)],links%independent.and.links%kind==0)]
        end associate
    end subroutine

    subroutine write_project_design(unit,catalog,bindings,status,light_roots)
        integer,intent(in) :: unit
        integer,intent(in) :: light_roots(:)
        type(studio_patch_catalog),intent(in) :: catalog
        integer,allocatable,intent(out) :: bindings(:,:)
        integer,intent(out) :: status
        integer,allocatable :: roots(:),ids(:),map(:)
        integer :: i,model_unit

        model_unit=-1
        call catalog%live_outputs(roots)
        if(size(light_roots)>0)roots=[roots,light_roots]
        if(allocated(catalog%design))call include_parameters(catalog%design,roots)
        if(size(roots)>0)model_unit=catalog%design%unit
        write(unit,iostat=status)model_unit
        if(status/=0.or.model_unit<0)return
        associate(d=>catalog%design)
            call d%model%write_branch(unit,roots,ids,status)
            if(status/=0)return
            write(unit,iostat=status)(d%persistent_id(ids(i)),i=1,size(ids)),&
                merge(1,0,d%links(ids)%angle)+merge(2,0,d%links(ids)%independent)+merge(4,0,d%links(ids)%number)
            if(status/=0)return
            allocate(map(d%model%feature_count()),source=0)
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

    subroutine read_project_design(unit,catalog,counts,status)
        integer,intent(in) :: unit,counts(3)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(out) :: status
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
            call d%model%read_design(unit,accept=supported_design)
            if(.not.d%model%err%ok)return
            call d%model%set_length_unit(trim(model_units(model_unit)))
            if(.not.d%model%err%ok)return
            n=d%model%feature_count()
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
                call model_binding(d%model,i,d%links(i),status,angle(i))
                if(status/=0)return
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
        type(feature) :: info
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
                call d%model%feature(i,info)
                associate(frame=>frames%entries(j)%placement)
                    associate(f=>info%placement())
                        if(any(frame%origin/=f%origin).or.any(frame%axes/=f%axes))return
                    end associate
                end associate
            end do
        end associate
        ok=.true.
    end function
end module forcad_studio_project_design
