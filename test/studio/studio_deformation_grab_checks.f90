module studio_deformation_grab_checks
    use studio_forcad, only: rk
    use studio_construction, only: construct_studio_primitive
    use studio_document, only: studio_document_t
    use studio_project_file, only: reset_project_document
    use studio_edit_history, only: document_undo_result_t,undo_document_edit
    implicit none(type,external)
    private
    public :: check_curved_face_pull,check_exact_surface_grab,check_lattice_member_evaluation
contains

    subroutine require_no_error(reason)
        character(*),intent(in) :: reason
        if(len(reason)>0)error stop reason
    end subroutine require_no_error

    subroutine check_curved_face_pull()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_forcad, only: tube_shape
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,prepare_surface_grab, &
            surface_pull_frame,set_deformation_boundary_pin,preview_validated_deformation,apply_deformation_edit
        use studio_edit_history, only: document_undo_stamp
        character(:),allocatable :: error
        type(studio_document_t) :: project
        type(deformation_edit) :: edit
        type(document_undo_result_t) :: undo
        real(rk) :: anchor(3),normal(3),uv(3),point(3),parameters(3),moved(3),site(3),delta(3)
        real(rk),allocatable :: baseline(:,:),influence(:)
        real(rk),parameter :: pull=0.025_rk
        integer :: rank,id,i
        integer(int64) :: before
        logical :: changed,site_valid

        call reset_project_document(project,.false.)
        call construct_studio_primitive(tube_shape,'Curved face',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,2.0_rk,2.0_rk], &
            rank,id,error,catalog=project%patches)
        call require_no_error(error)
        call begin_deformation_edit(project,rank,[id],0,edit,error)
        call require_no_error(error)
        call set_deformation_boundary_pin(project,edit,id,3,.true.,error)
        call require_no_error(error)
        call surface_pull_frame(project,edit,1,3,anchor,normal,uv,error)
        if(len(error)==0)error stop 'A pinned curved face must not offer a pull'
        call surface_pull_frame(project,edit,1,4,anchor,normal,uv,error)
        call require_no_error(error)
        if(abs(norm2(anchor(:2))-2.0_rk)>1.0e-8_rk.or.dot_product(anchor(:2),normal(:2))<1.999_rk)then
            error stop 'The face handle must follow the actual outer cylindrical normal'
        end if

        site=[0.35_rk,1.0_rk,0.65_rk]
        call surface_pull_frame(project,edit,1,4,anchor,normal,uv,error,site=site,site_valid=site_valid)
        call require_no_error(error)
        if(.not.site_valid.or.any(uv/=site))error stop 'Pull silently changed the picked site'
        call prepare_surface_grab(project,edit,1,4,anchor,3.0_rk,point,influence,error,uv,parameters)
        call require_no_error(error)
        baseline=edit%lattice%volume%get_Xc()
        delta=pull*[0.3_rk,-0.4_rk,0.5_rk]
        call edit%lattice%move_grab(baseline,influence,delta,error)
        call require_no_error(error)
        call preview_validated_deformation(project,edit,error)
        call require_no_error(error)
        if(.not.allocated(edit%candidates(1)%geometry))error stop 'No deformation candidate was built'
        moved=evaluate_preview_volume(edit%candidates(1)%geometry,parameters, &
            'Face pull must keep the NURBS volume')
        if(norm2(moved-point-delta)>1.0e-8_rk)error stop 'The picked face did not follow the custom direction'
        do i=1,size(edit%pinned)
            if(edit%pinned(i))then
                if(any(edit%mapped(i,:)/=edit%original(i,:)))error stop 'A pinned face moved'
            end if
        end do
        before=document_undo_stamp(project)
        call apply_deformation_edit(project,edit,changed,error)
        call require_no_error(error)
        if(.not.changed)error stop 'The curved pull should commit'
        call undo_document_edit(project,undo)
        if(.not.undo%changed.or.document_undo_stamp(project)/=before)error stop 'One Undo must reverse the curved pull'
    end subroutine check_curved_face_pull

    subroutine check_lattice_member_evaluation()
        use forcad, only: nurbs_control_lattice
        character(:),allocatable :: error
        type(nurbs_control_lattice) :: lattice
        real(rk) :: points(9,3)
        real(rk),allocatable :: full(:,:),member(:,:),weights(:),response(:)
        logical :: movable(9),pinned(9)
        integer :: i

        do i=1,size(points,1)
            points(i,:)=[real(i,rk),real(mod(i,3),rk),real(mod(i,2),rk)]
        end do
        movable=[.true.,.false.,.true.,.false.,.false.,.true.,.false.,.true.,.true.]
        pinned=.false.
        pinned(6)=.true.
        call lattice%fit(points,error,movable=movable)
        call require_no_error(error)
        lattice%volume=lattice%volume%reparameterize(2,-2.0_rk,3.0_rk)
        if(.not.lattice%volume%is_valid())error stop 'Could not change the lattice domain'
        call lattice%volume%modify_Wc(1.7_rk,14)
        call lattice%grab_influence(points(8,:),10.0_rk,weights,error)
        call require_no_error(error)
        call lattice%move_grab(lattice%volume%get_Xc(),weights,[0.25_rk,0.0_rk,0.0_rk],error)
        call require_no_error(error)
        call lattice%evaluate(full,error,pinned)
        call require_no_error(error)
        call lattice%evaluate(member,error,pinned(6:8),first=6,last=8)
        call require_no_error(error)
        if(any(shape(member)/=[3,3]))error stop 'The lattice returned the wrong member shape'
        if(any(abs(member-full(6:8,:))>256.0_rk*epsilon(1.0_rk)))error stop 'Local and full lattice evaluations differ'
        if(any(member(:2,:)/=points(6:7,:)))error stop 'A pinned or inactive local row moved'
        if(abs(member(3,1)-points(8,1))<=epsilon(1.0_rk))error stop 'The active local row did not move'
        allocate(response(3))
        call lattice%grab_response(weights,6,pinned(6:8),response,error)
        call require_no_error(error)
        if(any(response(:2)/=0.0_rk).or.response(3)<=0.0_rk)error stop 'The member grip response is wrong'
        call lattice%evaluate(member,error,first=4,last=5)
        call require_no_error(error)
        if(any(shape(member)/=[2,3]))error stop 'An inactive range returned the wrong shape'
        if(any(member/=points(4:5,:)))error stop 'An inactive range moved'
        call lattice%evaluate(member,error,first=6)
        if(len(error)==0.or.allocated(member))error stop 'The evaluator accepted an incomplete range'
    end subroutine check_lattice_member_evaluation

    subroutine check_exact_surface_grab(document,kind,left,right,first)
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,prepare_surface_grab, &
            set_deformation_boundary_pin,preview_validated_deformation
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: kind,left,right,first
        character(:),allocatable :: error
        type(deformation_edit) :: edit        use studio_edit_history, only: document_undo_stamp
        type(deformation_edit) :: edit
        real(rk),parameter :: query(3)=[0.35_rk,0.55_rk,1.0_rk],delta(3)=[0.04_rk,0.03_rk,0.05_rk]
        real(rk) :: exact(3),parameter(3),achieved(3),unused(3)
        real(rk),allocatable :: baseline(:,:),influence(:)
        integer(int64) :: stamp
        integer :: i

        stamp=document_undo_stamp(document)
        call begin_deformation_edit(document,kind,[left,right],first,edit,error)
        call require_no_error(error)
        call edit%lattice%volume%modify_Wc(1.7_rk,14)
        call set_deformation_boundary_pin(document,edit,left,5,.true.,error)
        call require_no_error(error)
        call set_deformation_boundary_pin(document,edit,right,5,.true.,error)
        call require_no_error(error)
        call prepare_surface_grab(document,edit,1,6,query,1.4_rk,exact,influence,error,query,parameter)
        call require_no_error(error)
        baseline=edit%lattice%volume%get_Xc()
        call edit%lattice%move_grab(baseline,influence,delta,error)
        call require_no_error(error)
        call preview_validated_deformation(document,edit,error)
        call require_no_error(error)
        if(.not.allocated(edit%candidates(1)%geometry))error stop 'No deformation candidate was built'
        achieved=evaluate_preview_volume(edit%candidates(1)%geometry,parameter, &
            'Exact grab did not retain the native volume')
        if(maxval(abs(achieved-exact-delta))>1024.0_rk*epsilon(1.0_rk))error stop 'Exact surface grab did not follow'
        do i=1,size(edit%pinned)
            if(.not.edit%pinned(i))cycle
            if(any(edit%mapped(i,:)/=edit%original(i,:)))error stop 'Calibrated grab moved a pinned control'
        end do
        call prepare_surface_grab(document,edit,1,5,query*[1.0_rk,1.0_rk,0.0_rk],1.4_rk,unused,influence,error, &
            query*[1.0_rk,1.0_rk,0.0_rk])
        if(len(error)==0.or.allocated(influence))error stop 'Grab was allowed on a pinned face'
        if(stamp/=document_undo_stamp(document))error stop 'Exact grab should not publish its preview'
    end subroutine check_exact_surface_grab

    function evaluate_preview_volume(native,parameters,diagnostic) result(point)
        use forcad, only: nurbs_volume
        class(*),intent(in) :: native
        real(rk),intent(in) :: parameters(3)
        character(*),intent(in) :: diagnostic
        real(rk) :: point(3)

        select type(native)
        type is(nurbs_volume)
            point=native%cmp_Xg(parameters)
        class default
            error stop diagnostic
        end select
    end function evaluate_preview_volume

end module studio_deformation_grab_checks
