module forcad_studio_interface_display
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_multipatch, only: multipatch_draft,multipatch_result,multipatch_join
    use forcad_studio_interface_preview, only: interface_report,interface_join,preview_patch_interfaces,ambiguous,unjoined,missing,wrong_orientation,continuity_mismatch
    use forcad_studio_patch, only: studio_patch_catalog
    implicit none(type,external)
    private

    integer,parameter,public :: show_continuity=1,show_issues=2
    integer,parameter,public :: free_join=1,position_join=2,tangent_join=3,first_join=4,curvature_join=5, &
        second_join=6,higher_join=7,invalid_join=8,ambiguous_join=9,unjoined_pair=10
    character(10),parameter,public :: join_labels(*)=[character(10)::'Free','C0 / G0','G1','C1','G2','C2','Higher','Invalid','Ambiguous','Unjoined']
    character(7),parameter,public :: join_colors(*)=['#becad5','#70aaff','#71e6a1','#41e5fa','#d69aff', &
        '#ffd565','#9f9bff','#ff646c','#ffab52','#f4bd86']
    integer,parameter :: palette(3,8)=reshape([74,166,193, 230,162,94, 143,144,211, 81,188,153, &
        213,128,154, 142,183,91, 98,144,215, 187,152,113],[3,8])

    type,public :: interface_path
        integer :: index=0
        real(c_double) :: bounds(4)=0
        real(c_double),allocatable :: points(:,:)
    end type

    type,public :: interface_display
        logical :: colors=.false.
        integer :: mode=0,group=0,filter=0,hover=0,selected=0,stored=0
        integer(int64) :: stamp=-1,document=-1
        integer :: totals(size(join_labels))=0
        integer,allocatable :: color_index(:),category(:)
        type(multipatch_join),allocatable :: extra(:)
        character(:),allocatable :: issue_error
    end type

    public :: prepare_interfaces,patch_color,join_category,interface_visible

contains

    pure integer function join_category(join,valid) result(tag)
        type(multipatch_join),intent(in) :: join
        logical,intent(in) :: valid

        select case(join%continuity)
        case(:-1)
            tag=free_join
        case(0)
            tag=position_join
        case(1)
            tag=merge(tangent_join,first_join,join%geometric)
        case(2)
            tag=merge(curvature_join,second_join,join%geometric)
        case default
            tag=higher_join
        end select
        if(.not.valid)tag=invalid_join
    end function

    pure logical function interface_visible(view,tag) result(visible)
        type(interface_display),intent(in) :: view
        integer,intent(in) :: tag

        visible=view%mode==show_continuity.or.(view%mode==show_issues.and.tag>=invalid_join)
        if(view%filter/=0)visible=visible.and.tag==view%filter
    end function

    subroutine prepare_interfaces(view,id,stamp,document,draft,validation,catalog)
        type(interface_display),intent(inout) :: view
        integer,intent(in) :: id
        integer(int64),intent(in) :: stamp,document
        type(multipatch_draft),intent(in) :: draft
        type(multipatch_result),intent(in) :: validation
        type(studio_patch_catalog),intent(in) :: catalog
        type(interface_report) :: report
        integer :: i,n,extra,tag
        logical,allocatable :: oriented(:)

        if(view%group==id.and.view%stamp==stamp.and.view%document==document)return
        view%group=id
        view%stamp=stamp
        view%document=document
        view%filter=0
        view%selected=0
        view%hover=0
        view%totals=0
        view%issue_error=''
        if(allocated(view%color_index))deallocate(view%color_index)
        if(allocated(view%category))deallocate(view%category)
        if(allocated(view%extra))deallocate(view%extra)
        n=0
        if(allocated(draft%joins))n=size(draft%joins)
        view%stored=n
        call color_members(draft,view%color_index)
        if(view%mode==show_issues.and.allocated(draft%members))then
            allocate(oriented(n),source=.true.)
            if(allocated(draft%joins))then
                call preview_patch_interfaces(catalog,draft%kind,draft%members,draft%joins,oriented,report,view%issue_error)
            else
                call preview_patch_interfaces(catalog,draft%kind,draft%members,[multipatch_join::],oriented,report,view%issue_error)
            end if
            if(len(view%issue_error)>0)report%count=0
        end if
        extra=0
        do i=1,report%count
            associate(row=>report%rows(i))
                if(row%intent_index==0.and.(row%status==ambiguous.or.row%status==unjoined))extra=extra+1
            end associate
        end do
        allocate(view%category(n+extra),view%extra(extra))
        do i=1,n
            tag=invalid_join
            if(allocated(validation%joins))then
                if(i<=size(validation%joins))tag=join_category(draft%joins(i),validation%joins(i)%valid)
            end if
            view%category(i)=tag
        end do
        extra=0
        do i=1,report%count
            associate(row=>report%rows(i))
                if(row%intent_index>0)then
                    select case(row%status)
                    case(missing,wrong_orientation,continuity_mismatch)
                        view%category(row%intent_index)=invalid_join
                    case(ambiguous)
                        view%category(row%intent_index)=ambiguous_join
                    case default
                        continue
                    end select
                    cycle
                end if
                if(row%status/=ambiguous.and.row%status/=unjoined)cycle
                extra=extra+1
                view%extra(extra)=interface_join(draft%kind,draft%members,row,report%intended)
                view%category(n+extra)=merge(ambiguous_join,unjoined_pair,row%status==ambiguous)
            end associate
        end do
        do i=1,n+extra
            tag=view%category(i)
            if(interface_visible(view,tag))view%totals(tag)=view%totals(tag)+1
        end do
    end subroutine

    subroutine color_members(draft,colors)
        type(multipatch_draft),intent(in) :: draft
        integer,allocatable,intent(out) :: colors(:)
        integer,allocatable :: head(:),next(:),neighbor(:)
        logical :: taken(size(palette,2))
        integer :: i,a,b,j,k,n

        if(.not.allocated(draft%members))return
        if(size(draft%members)==0)return
        n=0
        if(allocated(draft%joins))n=size(draft%joins)
        allocate(colors(maxval(draft%members)),source=0)
        allocate(head(size(colors)),source=0)
        allocate(next(n*2),neighbor(n*2))
        do i=1,n
            a=draft%joins(i)%patch_a
            b=draft%joins(i)%patch_b
            if(min(a,b)<1.or.max(a,b)>size(colors))cycle
            j=2*i-1
            next(j:j+1)=[head(a),head(b)]
            neighbor(j:j+1)=[b,a]
            head(a)=j
            head(b)=j+1
        end do
        do i=1,size(draft%members)
            a=draft%members(i)
            if(a<1)cycle
            taken=.false.
            j=head(a)
            do while(j>0)
                k=colors(neighbor(j))
                if(k>0)taken(k)=.true.
                j=next(j)
            end do
            do j=0,size(taken)-1
                k=1+mod(i+j-1,size(taken))
                if(.not.taken(k))exit
            end do
            colors(a)=k
        end do
    end subroutine

    pure function patch_color(view,id,base) result(rgb)
        type(interface_display),intent(in) :: view
        integer,intent(in) :: id,base(3)
        integer :: rgb(3),k

        rgb=base
        if(.not.view%colors.or..not.allocated(view%color_index))return
        if(id<=0.or.id>size(view%color_index))return
        k=view%color_index(id)
        if(k>0)rgb=palette(:,k)
    end function
end module forcad_studio_interface_display
