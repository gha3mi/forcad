module forcad_test_studio_interfaces
    use forunittest, only: unit_tests
    use studio_forcad, only: rk,native_patch_data,restore_native_patch_data,studio_native_patch,multipatch_join
    use studio_single_patch, only: studio_patch_catalog,publish_native_patches,commit_single_patch_knot,copy_single_patch_geometry
    use studio_interface_preview, only: preview_patch_interfaces,interface_report,unjoined,matched,missing,wrong_orientation,open_boundary,continuity_mismatch,interface_join,unconstrained
    use studio_interface_preview, only: plan_interface_joins,ambiguous
    use studio_construction_draft, only: construction_draft,prepare_draft
    implicit none
    private
    public :: run_studio_interface_tests
contains
    subroutine run_studio_interface_tests(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_patch_catalog) :: catalog
        type(interface_report) :: report
        type(multipatch_join) :: intent(1),checked
        integer :: a,b,c,i,inserted,code
        character(:),allocatable :: error

        call add_patch(1,0,0,a)
        call add_patch(1,1,0,b)
        call discover(1,[a,b])
        call check('Curve endpoints join with two exterior ends',report%totals(unjoined)==1.and.report%totals(open_boundary)==2)
        intent(1)=multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1,continuity=1)
        call preview_patch_interfaces(catalog,1,[a,b],intent,[.false.],report,error)
        if(len(error)>0)error stop error
        call check('Equal line tangents satisfy C1',report%totals(matched)==1)
        intent(1)%geometric=.true.
        intent(1)%reparameterization=[2.0_rk]
        call preview_patch_interfaces(catalog,1,[a,b],intent,[.false.],report,error)
        if(len(error)>0)error stop error
        call check('A wrong G1 jet fails despite matching endpoints',report%totals(continuity_mismatch)==1.and.report%totals(matched)==0)
        call add_patch(2,0,0,a)
        call add_patch(2,1,1,b)
        intent(1)=multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1)
        call preview_patch_interfaces(catalog,2,[a,b],intent,[.true.],report,error)
        if(len(error)>0)error stop error
        call check('Wrong edge direction is flagged',report%totals(wrong_orientation)==1)
        i=first_candidate()
        call check('Verified reversed edge is returned',report%totals(unjoined)==1.and.report%rows(i)%orientation==1)
        intent(1)%reverse=.true.
        call commit_single_patch_knot(2,2,0.5_rk,1,.false.,inserted,error,catalog=catalog,patch_id=b)
        if(len(error)>0.or.inserted/=1)error stop 'Setup nested interface'
        call preview_patch_interfaces(catalog,2,[a,b],intent,[.true.],report,error)
        if(len(error)>0)error stop error
        call check('ForCAD accepts the nested curved edge in reverse',report%totals(matched)==1)
        call add_patch(2,1,1,c,bow=0.5_rk)
        intent(1)%patch_b=c
        call preview_patch_interfaces(catalog,2,[a,c],intent,[.false.],report,error)
        if(len(error)>0)error stop error
        call check('Coincident endpoints on different curved edges fail the expected join',report%totals(missing)==1.and.report%totals(unjoined)==0)
        call add_patch(2,1,1,c)
        call discover(2,[a,b,c])
        call check('Multiple distinct partners flag their shared edge',report%ambiguous_sides>=3)
        call check_competing_edges([a,b,c])
        call add_patch(2,0,0,a,collapsed_side=2)
        call add_patch(2,1,0,b,collapsed_side=1)
        intent(1)=multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1)
        call preview_patch_interfaces(catalog,2,[a,b],intent,[.false.],report,error)
        if(len(error)>0)error stop error
        call check('A pair with two valid orientations still needs a direction', &
            any(report%rows(:report%count)%intent_index==1.and.report%rows(:report%count)%status==ambiguous))
        intent(1)%reverse=.true.
        call preview_patch_interfaces(catalog,2,[a,b],intent,[.true.],report,error)
        if(len(error)>0)error stop error
        call check('An explicit direction selects one orientation of a collapsed edge',report%totals(matched)==1)
        call add_patch(3,0,0,a)
        do code=0,7
            call add_patch(3,1,code,b)
            call discover(3,[a,b])
            i=first_candidate()
            call check('Face orientation and all ten exterior faces',report%rows(i)%orientation==code.and. &
                report%totals(unjoined)==1.and.report%totals(open_boundary)==10)
        end do
        call add_patch(3,1,5,b)
        intent(1)=multipatch_join(patch_a=b,side_a=1,patch_b=a,side_b=2,swap=.true.,flip=[.false.,.true.])
        call preview_patch_interfaces(catalog,3,[a,b],intent,[.true.],report,error)
        if(len(error)>0)error stop error
        call check('Reversed declaration uses the inverse face orientation',report%totals(matched)==1.and.report%totals(wrong_orientation)==0)
        intent(1)=multipatch_join(patch_a=b,side_a=1,patch_b=a,side_b=2,continuity=1,geometric=.true.,reparameterization=[1.0_rk])
        call preview_patch_interfaces(catalog,3,[a,b],intent,[.false.],report,error)
        if(len(error)>0)error stop error
        do i=1,report%count
            if(report%rows(i)%status==matched)exit
        end do
        if(i>report%count)error stop 'Expected a smooth face'
        checked=interface_join(3,[a,b],report%rows(i),intent)
        call check('Discovered face mapping retains the G1 transition direction',checked%patch_a==b.and.checked%patch_b==a.and. &
            checked%swap.and.all(checked%flip.eqv.[.false.,.true.]).and.checked%continuity==1.and.checked%geometric.and.all(checked%reparameterization==1.0_rk))
        call add_patch(3,4,0,c)
        intent(1)=multipatch_join(patch_a=a,side_a=2,patch_b=c,side_b=1)
        call preview_patch_interfaces(catalog,3,[a,c],intent,[.false.],report,error)
        if(len(error)>0)error stop error
        call check('Only the intended disconnected faces are missing',report%totals(missing)==1.and.report%totals(open_boundary)==10)
        intent(1)%continuity=-1
        intent(1)%swap=.true.
        call preview_patch_interfaces(catalog,3,[a,c],intent,[.true.],report,error)
        if(len(error)>0)error stop error
        do i=1,report%count
            if(report%rows(i)%status==unconstrained)exit
        end do
        if(i>report%count)error stop 'Unconstrained join missing from interface report'
        checked=interface_join(3,[a,c],report%rows(i),intent)
        call check('Separated faces preserve their unconstrained declaration',checked%continuity==-1.and.checked%swap.and. &
            report%totals(unconstrained)==1.and.report%totals(missing)==0)
    contains
        subroutine check(name,condition)
            character(*),intent(in) :: name
            logical,intent(in) :: condition
            call ut%test(ti)%check(name=name,group='studio_interfaces',res=condition,expected=.true.)
            ti=ti+1
        end subroutine
        subroutine check_competing_edges(ids)
            integer,intent(in) :: ids(3)
            type(multipatch_join) :: chosen(2)
            type(multipatch_join),allocatable :: plan(:)
            type(construction_draft) :: draft
            character(:),allocatable :: blocked
            integer :: j

            chosen(1)=multipatch_join(patch_a=ids(1),side_a=2,patch_b=ids(2),side_b=1,reverse=.true.)
            chosen(2)=multipatch_join(patch_a=ids(2),side_a=2,patch_b=ids(3),side_b=2)
            call preview_patch_interfaces(catalog,2,ids,chosen,[.false.,.true.],report,error)
            if(len(error)>0)error stop error
            call plan_interface_joins(report,2,ids,0,.false.,plan,blocked)
            call check('An explicit pair resolves competing partner edges and infers its unique mapping', &
                len(blocked)==0.and.size(plan)==2.and.report%totals(matched)==2.and.plan(1)%reverse)
            call check('Unselected ambiguous alternatives remain diagnostic only', report%totals(ambiguous)>0.and. &
                .not.any(report%rows(:report%count)%proposed.and.report%rows(:report%count)%status==ambiguous))
            allocate(draft%patches(3))
            draft%assembly='Explicit interfaces'
            draft%names=['A','B','C']
            do j=1,3
                call copy_single_patch_geometry(2,ids(j),draft%patches(j)%geometry,catalog)
            end do
            chosen(1)%patch_a=1
            chosen(1)%patch_b=2
            chosen(2)%patch_a=2
            chosen(2)%patch_b=3
            call prepare_draft(draft,chosen,[.true.,.true.],error)
            if(len(error)>0)error stop error
            call check('Connected draft applies the two chosen joins despite other geometric candidates', &
                draft%ready.and.size(draft%joins)==2.and.draft%outlines(1)%status(2)==matched)
            chosen(1)=multipatch_join(patch_a=ids(1),side_a=2,patch_b=ids(3),side_b=1,reverse=.true., &
                continuity=1,geometric=.true.,reparameterization=[2.0_rk])
            call preview_patch_interfaces(catalog,2,ids,chosen(:1),[.true.],report,error)
            if(len(error)>0)error stop error
            call plan_interface_joins(report,2,ids,0,.false.,plan,blocked)
            call check('A chosen edge still has to satisfy the requested G1 transition', &
                len(blocked)>0.and.report%totals(continuity_mismatch)==1)
        end subroutine
        subroutine discover(rank,members)
            integer,intent(in) :: rank,members(:)
            call preview_patch_interfaces(catalog,rank,members,intent(:0),[logical::],report,error)
            if(len(error)>0)error stop error
        end subroutine
        integer function first_candidate() result(index)
            do index=1,report%count
                if(report%rows(index)%status==unjoined)return
            end do
            error stop 'Preview did not find an expected candidate'
        end function
        subroutine add_patch(rank,x,orientation,id,bow,collapsed_side)
            integer,intent(in) :: rank,x,orientation
            integer,intent(out) :: id
            integer,optional,intent(in) :: collapsed_side
            real(rk),optional,intent(in) :: bow
            type(native_patch_data) :: data
            type(studio_native_patch) :: patch(1)
            real(rk) :: v,w,height
            integer :: u,j,k,n,axis,kind
            data%degree(:rank)=1
            if(rank==2)data%degree(2)=2
            data%counts=data%degree+1
            do axis=1,rank
                data%axes(axis)%knots=[spread(0.0_rk,1,data%counts(axis)),spread(1.0_rk,1,data%counts(axis))]
            end do
            allocate(data%points(product(data%counts),3))
            allocate(data%weights(product(data%counts)),source=1.0_rk)
            height=0.25_rk
            if(present(bow))height=bow
            n=0
            do k=0,data%degree(3)
                do j=0,data%degree(2)
                    v=real(j,rk)/max(1,data%degree(2))
                    w=real(k,rk)
                    if(btest(orientation,0))v=1-v
                    if(btest(orientation,1))w=1-w
                    do u=0,1
                        n=n+1
                        data%points(n,:)=[real(x+u,rk),v,w]
                        if(btest(orientation,2))data%points(n,2:3)=[w,v]
                        if(rank==2.and.j==1)then
                            data%points(n,3)=height
                            data%weights(n)=0.8_rk
                        end if
                        if(present(collapsed_side))then
                            if(u+1==collapsed_side)data%points(n,2:3)=0.0_rk
                        end if
                    end do
                end do
            end do
            call restore_native_patch_data(rank,data,patch(1)%geometry)
            call publish_native_patches(patch,['Interface fixture'],kind,id,error,record=.false.,catalog=catalog)
            if(len(error)>0)error stop error
        end subroutine
    end subroutine
end module forcad_test_studio_interfaces
