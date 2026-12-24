module forcad_test_facade
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume
    use forcad_utils, only: scaled_norm, jacobian_frame
    use fordebug, only: debug
    use forunittest, only: unit_tests
    implicit none
    private
    public :: run_facade_tests
    real(rk), parameter :: mid=0.5_rk, knots(6)=[0.0_rk,0.0_rk,mid,mid,1.0_rk,1.0_rk]
contains
    subroutine run_sensitivity_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: h = 1.0e-6_rk
        real(rk), allocatable :: controls(:,:), direction(:,:), weights(:), eta(:), basis(:), x(:), xp(:), xm(:)
        real(rk), allocatable :: delta(:), bar(:), bar_controls(:,:), bar_eta(:), bs(:,:), refined(:,:), cp(:,:), cm(:,:)
        real(rk), allocatable :: refined_eta(:), refined_direction(:,:)
        real(rk) :: residual
        integer :: rank_, n, a, d
        call check_translated_measure(ut,ti)
        call check_translated_integrals(ut,ti)
        call check_singular_measure(ut,ti)
        call check_frames(ut,ti)
        call check_refinement_range(ut,ti)
        do rank_ = 1, 3
            call check_iga_sensitivities(ut,ti,rank_)
            n = 2**rank_
            allocate(controls(n,rank_),direction(n,rank_),weights(n),eta(n),bar(rank_))
            do a = 1, n
                weights(a) = 1.0_rk+0.3_rk*sin(real(a,rk))
                eta(a) = cos(real(a,rk))
                do d = 1, rank_
                    controls(a,d) = real(ibits(a-1,d-1,1),rk)
                    direction(a,d) = sin(real(a+d,rk))
                end do
            end do
            bar = [(real(d,rk)/3.0_rk,d=1,rank_)]
            call evaluate(rank_,controls,weights,x,basis)
            call evaluate(rank_,controls+h*direction,weights*exp(h*eta),xp)
            call evaluate(rank_,controls-h*direction,weights*exp(-h*eta),xm)
            delta = matmul(transpose(direction),basis)
            allocate(bar_controls(n,rank_),bar_eta(n))
            do a = 1, n
                delta = delta+basis(a)*(controls(a,:)-x)*eta(a)
                bar_controls(a,:) = basis(a)*bar
                bar_eta(a) = basis(a)*dot_product(controls(a,:)-x,bar)
            end do
            residual = maxval(abs(delta-(xp-xm)/(2.0_rk*h)))
            residual = max(residual,abs(dot_product(delta,bar)-sum(direction*bar_controls)-dot_product(eta,bar_eta)))
            residual = max(residual,abs(sum(bar_eta)))
            call ut%test(ti)%check(name="Point control/log-weight finite difference, adjoint and gauge", &
                res=residual < 1.0e-8_rk,expected=.true.,group="forcad_sensitivity")
            ti = ti+1

            call evaluate(rank_,controls,weights,x,bs=bs,refined=refined)
            call evaluate(rank_,controls+h*direction,weights*exp(h*eta),xp,refined=cp)
            call evaluate(rank_,controls-h*direction,weights*exp(-h*eta),xm,refined=cm)
            refined_eta = matmul(bs,eta)
            allocate(refined_direction(size(refined,1),rank_))
            do d = 1, rank_
                refined_direction(:,d) = matmul(bs,direction(:,d)+controls(:,d)*eta)-refined(:,d)*refined_eta
            end do
            residual = maxval(abs(refined_direction-(cp-cm)/(2.0_rk*h)))
            residual = max(residual,maxval(abs(refined-matmul(bs,controls))))
            call ut%test(ti)%check(name="Scalar refinement map includes log-weight design variations", &
                res=residual < 1.0e-8_rk,expected=.true.,group="forcad_sensitivity")
            ti = ti+1
            deallocate(controls,direction,weights,eta,bar,bar_controls,bar_eta,refined_direction)
        end do
    end subroutine run_sensitivity_tests

    subroutine check_iga_sensitivities(ut,ti,rank_)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, intent(in) :: rank_
        real(rk), parameter :: h=1.0e-5_rk
        character(*), parameter :: patch(3)=[character(7) :: "Curve","Surface","Volume"]
        integer :: nloc, ncoord, ncp, a, i, d, q, model
        integer, allocatable :: ids(:)
        real(rk), allocatable :: xc(:,:), w(:), move(:,:), eta(:), dm(:,:,:), dw(:,:), point_dm(:,:), point_dw(:)
        real(rk), allocatable :: gc(:,:,:,:,:), gw(:,:,:,:), point_gc(:,:,:,:), point_gw(:,:,:)
        real(rk), allocatable :: gc_only(:,:,:,:,:), gw_only(:,:,:,:), g(:,:,:), gplus(:,:,:), gminus(:,:,:)
        real(rk), allocatable :: m(:), plus(:), minus(:)
        real(rk), allocatable :: jc(:,:,:), jw(:,:,:,:), point_jc(:,:), point_jw(:,:,:), jc_only(:,:,:), jw_only(:,:,:,:)
        real(rk), allocatable :: jplus(:,:,:), jminus(:,:,:)
        logical :: measure_ok, gradient_ok, jacobian_ok

        nloc=2**rank_
        ncp=3*nloc/2
        if (rank_==1) then
            nloc=3
            ncp=4
        end if
        ncoord=min(rank_+1,3)
        allocate(xc(ncp,ncoord),move(ncp,ncoord),eta(ncp),ids(nloc))
        do i=1,ncp
            xc(i,1)=-real(mod(i-1,3),rk)
            xc(i,2)=real(mod((i-1)/3,2),rk)
            if (rank_==1) then
                xc(i,1)=real(1-i,rk)
                xc(i,2)=0.375_rk*xc(i,1)**2
            end if
            if (rank_==2) xc(i,3)=0.25_rk*xc(i,1)*xc(i,2)
            if (rank_==3) xc(i,3)=real((i-1)/6,rk)+0.25_rk*xc(i,1)*xc(i,2)
        end do
        ! Independent local-to-global map on the second u-span.
        ids=[(2+mod(a-1,2)+3*((a-1)/2),a=1,nloc)]
        if (rank_==1) ids=[2,3,4]
        measure_ok=.true.
        gradient_ok=.true.
        jacobian_ok=.true.
        do model=1,3
            if (model==2) w=spread(1.0e90_rk,1,ncp)
            if (model==3) w=[(1.25_rk+0.25_rk*sin(real(3*i+1,rk)),i=1,ncp)]
            call sample_iga(rank_,xc,w,m,g,dm,dw,gc,gw,point_dm,point_dw,jc=jc,jw=jw)
            measure_ok=measure_ok.and.all(shape(dm)==[nloc,ncoord,nloc]).and.all(shape(dw)==[nloc,nloc])
            measure_ok=measure_ok.and.all(shape(point_dm)==[nloc,ncoord]).and.size(point_dw)==nloc
            gradient_ok=gradient_ok.and.all(shape(gc)==[nloc,ncoord,nloc,ncoord,nloc]).and.all(shape(gw)==[nloc,ncoord,nloc,nloc])
            jacobian_ok=jacobian_ok.and.all(shape(jc)==[nloc,rank_,nloc]).and.all(shape(jw)==[ncoord,rank_,nloc,nloc])
            if (.not.(measure_ok.and.gradient_ok.and.jacobian_ok)) exit
            measure_ok=maxval(abs(point_dm-dm(:,:,nloc)))<1.0e-12_rk.and.maxval(abs(point_dw-dw(:,nloc)))<1.0e-12_rk
            do q=1,nloc
                measure_ok=measure_ok.and.maxval(abs(sum(dm(:,:,q),dim=1)))<1.0e-12_rk.and.abs(sum(dw(:,q)))<1.0e-12_rk
                measure_ok=measure_ok.and.abs(sum(xc(ids,:)*dm(:,:,q))-rank_*m(q))<1.0e-12_rk
            end do
            ! Translation and common log weights leave the gradient unchanged.
            gradient_ok=gradient_ok.and.maxval(abs(sum(gc,dim=3)))<1.0e-12_rk.and.maxval(abs(sum(gw,dim=3)))<1.0e-12_rk
            ! Request each optional output alone, on the same geometry translated exactly by a large dyadic offset.
            call sample_iga(rank_,xc+2.0_rk**40,w,plus,gplus,gc=gc_only,point_gc=point_gc)
            call sample_iga(rank_,xc+2.0_rk**40,w,plus,gplus,gw=gw_only,point_gw=point_gw)
            gradient_ok=gradient_ok.and.all(shape(point_gc)==[nloc,ncoord,nloc,ncoord])
            gradient_ok=gradient_ok.and.all(shape(point_gw)==[nloc,ncoord,nloc])
            if (.not.gradient_ok) exit
            gradient_ok=maxval(abs(gc-gc_only))<1.0e-12_rk.and.maxval(abs(gw-gw_only))<1.0e-12_rk
            gradient_ok=gradient_ok.and.maxval(abs(point_gc-gc(:,:,:,:,nloc)))<1.0e-12_rk
            gradient_ok=gradient_ok.and.maxval(abs(point_gw-gw(:,:,:,nloc)))<1.0e-12_rk
            call sample_iga(rank_,xc+2.0_rk**40,w,plus,gplus,jc=jc_only,point_jc=point_jc)
            call sample_iga(rank_,xc+2.0_rk**40,w,plus,gplus,jw=jw_only,point_jw=point_jw)
            jacobian_ok=jacobian_ok.and.all(shape(point_jc)==[nloc,rank_]).and.all(shape(point_jw)==[ncoord,rank_,nloc])
            if (.not.jacobian_ok) exit
            jacobian_ok=all(abs(jc-jc_only)<1.0e-12_rk).and.all(abs(jw-jw_only)<1.0e-12_rk) &
                .and.all(abs(point_jc-jc(:,:,nloc))<1.0e-12_rk).and.all(abs(point_jw-jw(:,:,:,nloc))<1.0e-12_rk) &
                .and.all(abs(sum(jc,dim=1))<1.0e-12_rk).and.all(abs(sum(jw,dim=3))<1.0e-12_rk)
            if (.not.allocated(w)) w=spread(1.0_rk,1,ncp)
            do a=1,nloc
                do d=1,ncoord
                    move=0.0_rk
                    move(ids(a),d)=h
                    call sample_iga(rank_,xc+move,w,plus,gplus,raw_j=jplus)
                    call sample_iga(rank_,xc-move,w,minus,gminus,raw_j=jminus)
                    measure_ok=measure_ok.and.all(abs((plus-minus)/(2*h)-dm(a,d,:))<1.0e-8_rk)
                    gradient_ok=gradient_ok.and.all(abs((gplus-gminus)/(2*h)-gc(:,:,a,d,:))<1.0e-8_rk)
                    ! The same derivative row applies to every coordinate, with zero cross-coordinate blocks.
                    jplus=(jplus-jminus)/(2*h)
                    jplus(d,:,:)=jplus(d,:,:)-jc(a,:,:)
                    jacobian_ok=jacobian_ok.and.all(abs(jplus)<1.0e-8_rk)
                end do
                eta=0.0_rk
                eta(ids(a))=h
                call sample_iga(rank_,xc,w*exp(eta),plus,gplus,raw_j=jplus)
                call sample_iga(rank_,xc,w*exp(-eta),minus,gminus,raw_j=jminus)
                measure_ok=measure_ok.and.all(abs((plus-minus)/(2*h)-dw(a,:))<1.0e-8_rk)
                gradient_ok=gradient_ok.and.all(abs((gplus-gminus)/(2*h)-gw(:,:,a,:))<1.0e-8_rk)
                jacobian_ok=jacobian_ok.and.all(abs((jplus-jminus)/(2*h)-jw(:,:,a,:))<1.0e-8_rk)
            end do
        end do
        call ut%test(ti)%check(name=trim(patch(rank_))//" measure derivatives match control and log-weight perturbations", &
            res=measure_ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
        call ut%test(ti)%check(name=trim(patch(rank_))//" physical gradient derivatives match design perturbations", &
            res=gradient_ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
        call ut%test(ti)%check(name=trim(patch(rank_))//" raw Jacobian derivatives match local control and weight perturbations", &
            res=jacobian_ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
    end subroutine check_iga_sensitivities

    subroutine sample_iga(ndim,xc,w,m,grad,dm,dw,gc,gw,point_dm,point_dw,point_gc,point_gw,raw_j,jc,jw,point_jc,point_jw)
        integer, intent(in) :: ndim
        real(rk), contiguous, intent(in) :: xc(:,:)
        real(rk), contiguous, optional, intent(in) :: w(:)
        real(rk), allocatable, intent(out) :: m(:), grad(:,:,:)
        real(rk), allocatable, optional, intent(out) :: dm(:,:,:), dw(:,:), gc(:,:,:,:,:), gw(:,:,:,:)
        real(rk), allocatable, optional, intent(out) :: point_dm(:,:), point_dw(:), point_gc(:,:,:,:), point_gw(:,:,:)
        real(rk), allocatable, optional, intent(out) :: raw_j(:,:,:), jc(:,:,:), jw(:,:,:,:), point_jc(:,:), point_jw(:,:,:)
        real(rk), parameter :: u(5)=[0.0_rk,0.0_rk,0.3_rk,1.0_rk,1.0_rk], v(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk), allocatable :: basis(:,:), point_basis(:), point_grad(:,:)
        real(rk) :: point_measure
        logical :: sample_point
        sample_point=present(point_dm).or.present(point_dw).or.present(point_gc).or.present(point_gw)
        sample_point=sample_point.or.present(point_jc).or.present(point_jw)
        select case (ndim)
        case (1)
            call curve%set(knot=[0.0_rk,u,1.0_rk],degree=2,Xc=xc,Wc=w)
            call curve%ansatz_element(2,basis,grad,m,dmeasure_dXc=dm,dmeasure_dlogWc=dw,dgradient_dXc=gc, &
                dgradient_dlogWc=gw,dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
            if (sample_point) call curve%ansatz(2,3,point_basis,point_grad,point_measure,dmeasure_dXc=point_dm, &
                dmeasure_dlogWc=point_dw,dgradient_dXc=point_gc,dgradient_dlogWc=point_gw, &
                djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
            if (.not.curve%err%ok) error stop "Curve IGA sensitivity fixture failed"
        case (2)
            call surface%set(knot1=u,knot2=v,degree=[1,1],Xc=xc,Wc=w)
            call surface%ansatz_element(2,basis,grad,m,dmeasure_dXc=dm,dmeasure_dlogWc=dw,dgradient_dXc=gc, &
                dgradient_dlogWc=gw,dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
            if (sample_point) call surface%ansatz(2,4,point_basis,point_grad,point_measure,dmeasure_dXc=point_dm, &
                dmeasure_dlogWc=point_dw,dgradient_dXc=point_gc,dgradient_dlogWc=point_gw, &
                djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
            if (.not.surface%err%ok) error stop "Surface IGA sensitivity fixture failed"
        case (3)
            call volume%set(knot1=u,knot2=v,knot3=v,degree=[1,1,1],Xc=xc,Wc=w)
            call volume%ansatz_element(2,basis,grad,m,dmeasure_dXc=dm,dmeasure_dlogWc=dw,dgradient_dXc=gc, &
                dgradient_dlogWc=gw,dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
            if (sample_point) call volume%ansatz(2,8,point_basis,point_grad,point_measure,dmeasure_dXc=point_dm, &
                dmeasure_dlogWc=point_dw,dgradient_dXc=point_gc,dgradient_dlogWc=point_gw, &
                djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
            if (.not.volume%err%ok) error stop "Volume IGA sensitivity fixture failed"
        case default
            error stop "Invalid IGA sensitivity fixture rank"
        end select
    end subroutine sample_iga

    subroutine check_translated_measure(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: curve
        real(rk), parameter :: origin=2.0_rk**48, expected=0.5_rk/sqrt(3.0_rk)
        real(rk), allocatable :: r(:,:), grad(:,:,:), m(:), dw(:,:), single_r(:), single_grad(:,:), dm(:,:)
        real(rk), allocatable :: gc(:,:,:,:), gw(:,:,:), second(:), raw_j(:,:), jw(:,:,:), jc(:,:)
        real(rk), parameter :: line(2)=[0.0_rk,4.0_rk], weights(2)=[1.0_rk,2.0_rk**(-100)]
        real(rk) :: single_m, reference(2,2)
        integer :: direction, order
        logical :: ok

        ! On a unit segment, d(log w_1) changes the length density by 2u-1.
        call curve%set(Xc=reshape([origin,origin+1.0_rk],[2,1]))
        call curve%ansatz_element(1,r,grad,m,dmeasure_dlogWc=dw)
        ok=curve%err%ok.and.all(shape(dw)==[2,2])
        if (ok) ok=maxval(abs(dw-reshape([-expected,expected,expected,-expected],[2,2])))<1.0e-13_rk
        call curve%ansatz(1,2,single_r,single_grad,single_m,dmeasure_dXc=dm)
        ok=ok.and.curve%err%ok.and.all(shape(dm)==[2,1])
        if (ok) ok=maxval(abs(dm(:,1)-[-0.5_rk,0.5_rk]))<1.0e-13_rk
        call curve%set(Xc=reshape([-3.0_rk,2.0_rk],[2,1]),Wc=[3.0_rk,7.0_rk])
        call curve%ansatz_element(1,r,grad,m,dmeasure_dlogWc=dw)
        reference=dw
        call curve%set(Xc=reshape([-2.0_rk,3.0_rk],[2,1]),Wc=scale([3.0_rk,7.0_rk],400))
        call curve%ansatz_element(1,r,grad,m,dmeasure_dlogWc=dw)
        ok=ok.and.curve%err%ok.and.maxval(abs(dw-reference))<1.0e-13_rk
        call ut%test(ti)%check(name="Translated segment preserves analytic Gauss-point measure derivatives", &
            res=ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
        ! g_1=-t/L and g_2=t/L on a rational segment. A unit normal displacement of
        ! the far endpoint rotates t by n/L, while changing either weight preserves both gradients.
        call curve%set(Xc=reshape([origin,origin+4.0_rk,origin,origin],[2,2]),Wc=[3.0_rk,7.0_rk])
        call curve%ansatz(1,1,single_r,single_grad,single_m,dgradient_dXc=gc,dgradient_dlogWc=gw)
        ok=curve%err%ok.and.all(shape(gc)==[2,2,2,2]).and.all(shape(gw)==[2,2,2])
        if (ok) ok=all(abs(gc(:,2,2,2)-[-1.0_rk,1.0_rk]/16.0_rk)<1.0e-13_rk) &
            .and.all(abs(gc(:,1,2,2))<1.0e-13_rk).and.all(abs(gw)<1.0e-13_rk)
        call ut%test(ti)%check(name="Exact normal rotation and log-weight cancellation on a translated rational segment", &
            res=ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
        ok=.true.
        do direction=-1,1,2
            if (direction==1) then
                call curve%set(Xc=reshape(line,[2,1]),Wc=weights)
            else
                call curve%set(Xc=reshape(line(2:1:-1),[2,1]),Wc=weights(2:1:-1))
            end if
            do order=1,2
                if (order==1) then
                    call curve%ansatz(1,1,single_r,single_grad,single_m,dgradient_dlogWc=gw, &
                        dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
                else
                    call curve%ansatz(1,1,single_r,single_grad,single_m,d2Tgc_dXg2=second,dgradient_dlogWc=gw, &
                        dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
                end if
                if (.not.curve%err%ok) then
                    ok=.false.
                    exit
                end if
                ok=ok.and.maxval(abs(single_grad(:,1)-direction*[-0.25_rk,0.25_rk]))<1.0e-13_rk
                ok=ok.and.maxval(abs(gw))<1.0e-13_rk
                ! For a linear rational segment, J=(P2-P1)*w1*w2/W**2 and dJ/deta_a=(1-2*R_a)*J.
                ok=ok.and.all(abs(jw(1,1,:)/raw_j(1,1)-(1.0_rk-2.0_rk*single_r))<1.0e-13_rk) &
                    .and.all(abs(jc(:,1)/raw_j(1,1)-direction*[-0.25_rk,0.25_rk])<1.0e-13_rk)
            end do
            if (.not.ok) exit
        end do
        call ut%test(ti)%check(name="Rational segment gradients and log-weight derivatives survive a tiny weight", &
            res=ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
    end subroutine check_translated_measure

    subroutine check_translated_integrals(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk), parameter :: u(5)=[-2.0_rk,-2.0_rk,0.5_rk,2.0_rk,2.0_rk], v(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: xc(12,3), w(12), integral(2), elements(2), reference(2)
        real(rk), allocatable :: basis(:,:), grad(:,:,:), measure(:)
        integer :: a, ie, shift
        logical :: ok(2)

        do a=1,12
            xc(a,:)=[mod(a-1,3),mod((a-1)/3,2),(a-1)/6]
            xc(a,3)=xc(a,3)+0.25_rk*xc(a,1)*xc(a,2)
            w(a)=1.0_rk+0.125_rk*mod(5*a,7)
        end do
        ok=.true.
        do shift=0,1
            call surface%set(degree=[1,1],knot1=u,knot2=v,Xc=xc(:6,:)+shift*2.0_rk**44,Wc=w(:6))
            call volume%set(degree=[1,1,1],knot1=u,knot2=v,knot3=v,Xc=xc+shift*2.0_rk**44,Wc=w)
            call surface%cmp_area(integral(1),ngauss=[3,2])
            call volume%cmp_volume(integral(2),ngauss=[3,2,3])
            elements=0.0_rk
            do ie=1,2
                call surface%ansatz_element(ie,basis,grad,measure,ngauss=[3,2])
                elements(1)=elements(1)+sum(measure)
                call volume%ansatz_element(ie,basis,grad,measure,ngauss=[3,2,3])
                elements(2)=elements(2)+sum(measure)
            end do
            if (shift==0) reference=elements
            ok=ok.and.[surface%err%ok,volume%err%ok].and.elements>0.0_rk &
                .and.abs(integral-elements)<1.0e-12_rk.and.abs(integral-reference)<1.0e-12_rk
        end do
        call ut%test(ti)%check(name="Translated rational surface area agrees with element quadrature", &
            res=ok(1),expected=.true.,group="forcad_analysis")
        call ut%test(ti+1)%check(name="Translated rational volume agrees with element quadrature", &
            res=ok(2),expected=.true.,group="forcad_analysis")
        ti=ti+2
    end subroutine check_translated_integrals

    subroutine check_singular_measure(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        type(debug) :: err
        real(rk), allocatable :: r(:,:), grad(:,:,:), m(:), dw(:,:), dm(:,:,:), single_r(:), single_grad(:,:), single_dw(:)
        real(rk), allocatable :: gc(:,:,:,:,:), gw(:,:,:,:), single_gw(:,:,:)
        real(rk), allocatable :: jc(:,:,:), jw(:,:,:,:), point_jc(:,:), point_jw(:,:,:)
        real(rk) :: single_m, xc(12,3)
        integer :: a
        logical :: ok

        ! x=(u-1/2)^2 has a zero tangent at the middle of the three-point Gauss rule.
        call curve%set(Xc=reshape([0.25_rk,-0.25_rk,0.25_rk],[3,1]))
        call curve%ansatz(1,2,single_r,single_grad,single_m,err=err)
        ok=err%ok.and.single_m==0.0_rk
        call curve%ansatz(1,2,single_r,single_grad,single_m,err=err,djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
        ok=ok.and.err%ok.and.all(point_jc(:,1)==[-1.0_rk,0.0_rk,1.0_rk]).and.all(point_jw(1,1,:)==0.25_rk*point_jc(:,1))
        call curve%ansatz(1,2,single_r,single_grad,single_m,err=err,dmeasure_dlogWc=single_dw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.single_m==0.0_rk.and.all(single_dw==0.0_rk)
        call curve%ansatz_element(1,r,grad,m,err=err,dmeasure_dXc=dm,dmeasure_dlogWc=dw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(shape(dm)==[3,1,3]).and.all(shape(dw)==[3,3])
        ok=ok.and.all(r==0.0_rk).and.all(grad==0.0_rk).and.all(m==0.0_rk).and.all(dw==0.0_rk).and.all(dm==0.0_rk)
        call curve%ansatz_element(0,r,grad,m,err=err,dmeasure_dXc=dm,dmeasure_dlogWc=dw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.size(dm)==0.and.size(dw)==0.and.size(m)==0
        call curve%ansatz(1,2,single_r,single_grad,single_m,err=err,dgradient_dlogWc=single_gw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(single_gw==0.0_rk)
        call curve%ansatz_element(1,r,grad,m,err=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(shape(gc)==[3,1,3,1,3]).and.all(shape(gw)==[3,1,3,3])
        ok=ok.and.all(gc==0.0_rk).and.all(gw==0.0_rk).and.all(grad==0.0_rk).and.all(jc==0.0_rk).and.all(jw==0.0_rk)
        call curve%ansatz_element(0,r,grad,m,err=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.size(gc)==0.and.size(gw)==0.and.size(jc)==0.and.size(jw)==0
        ! At this stationary midpoint the compact control derivative exists; the log-weight derivative exceeds huge().
        call curve%set(knot=[0.0_rk,0.0_rk,0.0_rk,0.0625_rk,0.0625_rk,0.0625_rk],degree=2, &
            Xc=reshape([0.0_rk,huge(1.0_rk)/2,0.0_rk],[3,1]))
        call curve%ansatz(1,1,single_r,single_grad,single_m,ngauss=1,err=err,djacobian_dXc=point_jc)
        ok=ok.and.err%ok.and.all(point_jc(:,1)==[-16.0_rk,0.0_rk,16.0_rk])
        call curve%ansatz(1,1,single_r,single_grad,single_m,ngauss=1,err=err,djacobian_dlogWc=point_jw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(point_jw==0.0_rk)
        ! Extrude the same fold along v and w. The first Gauss point succeeds before the second fails.
        do a=1,12
            xc(a,:)=[0.25_rk,real(mod((a-1)/3,2),rk),real((a-1)/6,rk)]
            if (mod(a,3)==2) xc(a,1)=-0.25_rk
        end do
        call surface%set(nc=[3,2],Xc=xc(:6,:2))
        call surface%ansatz_element(1,r,grad,m,err=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.surface%err%ok.and.all(shape(gc)==[6,2,6,2,6]).and.all(shape(gw)==[6,2,6,6])
        ok=ok.and.all(gc==0.0_rk).and.all(gw==0.0_rk).and.all(grad==0.0_rk).and.all(jc==0.0_rk).and.all(jw==0.0_rk)
        call volume%set(nc=[3,2,2],Xc=xc)
        call volume%ansatz_element(1,r,grad,m,err=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.volume%err%ok.and.all(shape(gc)==[12,3,12,3,12]).and.all(shape(gw)==[12,3,12,12])
        ok=ok.and.all(gc==0.0_rk).and.all(gw==0.0_rk).and.all(grad==0.0_rk).and.all(jc==0.0_rk).and.all(jw==0.0_rk)
        call ut%test(ti)%check(name="Singular design derivatives clear results and respect caller-owned diagnostics", &
            res=ok,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
    end subroutine check_singular_measure

    subroutine check_refinement_range(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: curve
        real(rk), allocatable :: controls(:,:), weights(:), x(:), basis(:), Bs(:,:), refined(:,:)
        integer :: rank_, model, n, a, d
        logical :: correct

        correct=.true.
        do rank_=1,3
            n=2**rank_
            allocate(controls(n,rank_),weights(n))
            do model=1,2
                do a=1,n
                    weights(a)=merge(1.0e-300_rk,1.0e300_rk,mod(a,2)==1)
                    do d=1,rank_
                        controls(a,d)=1.0_rk+real(ibits(a-1,d-1,1),rk)
                    end do
                    if(model==2) then
                        weights(a)=scale(1.0_rk,merge(-500,500,mod(a,2)==1))
                        controls(a,1)=scale(1.0_rk,merge(-400,400,mod(a,2)==1))
                    end if
                end do
                call evaluate(rank_,controls,weights,x,bs=Bs,refined=refined)
                correct=correct .and. all(ieee_is_finite(refined)) .and. all(refined(1,:)==controls(1,:)) &
                    .and. maxval(abs(refined-matmul(Bs,controls)))/maxval(abs(refined))<1.0e-13_rk
                call evaluate(rank_,controls,weights,x,basis=basis,parameter=0.0_rk)
                correct=correct .and. all(x==controls(1,:)) .and. sum(basis)==1.0_rk
            end do
            controls=0.0_rk
            controls(n,:)=1.0_rk
            weights=1.0e-300_rk
            weights(n)=1.0e300_rk
            call evaluate(rank_,controls,weights,x,parameter=1.0e-200_rk)
            correct=correct .and. maxval(abs(x-merge(0.5_rk,1.0_rk,rank_==3)))<1.0e-13_rk
            deallocate(controls,weights)
        end do
        controls=reshape([1.0_rk,2.0_rk],[2,1])
        weights=[nearest(0.0_rk,1.0_rk),huge(1.0_rk)]
        call curve%set(Xc=controls,Wc=weights)
        call curve%insert_knots([0.5_rk],[1])
        correct=correct .and. .not.curve%err%ok
        call curve%err%reset()
        correct=correct .and. all(curve%get_Xc()==controls) .and. all(curve%get_Wc()==weights)
        call ut%test(ti)%check(name="Refinement maps retain representable wide-range homogeneous controls", &
            res=correct,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
    end subroutine check_refinement_range

    subroutine check_frames(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_volume) :: volume
        type(nurbs_surface) :: plane
        type(debug) :: err
        real(rk) :: jacobian(3,3), frame(3,3), q(3,3), measure, controls(8,3)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), dv(:), gw(:,:,:,:), raw_jacobian(:,:,:)
        real(rk) :: corners(4,4)
        logical :: inverted, valid, extreme_valid
        integer :: a, b, c
        valid = abs(scaled_norm([1.0e-200_rk,1.0e-200_rk])/1.0e-200_rk-sqrt(2.0_rk)) < 1.0e-12_rk
        valid = valid .and. abs(scaled_norm([1.0e200_rk,1.0e200_rk])/1.0e200_rk-sqrt(2.0_rk)) < 1.0e-12_rk
        call ut%test(ti)%check(name="Norm preserves tiny and huge finite coordinate scales", &
            res=valid,expected=.true.,group="forcad_analysis")
        ti = ti+1
        jacobian = 0.0_rk
        jacobian(1,1) = 1.0e200_rk
        jacobian(2,2) = 1.0e200_rk
        jacobian(3,3) = 1.0e-200_rk
        call jacobian_frame(jacobian,frame,measure,inverted,valid)
        valid = valid .and. all(ieee_is_finite(frame)) .and. .not. inverted
        valid = valid .and. abs(measure/1.0e200_rk-1.0_rk) < 1.0e-12_rk
        valid = valid .and. abs(frame(3,3)/1.0e200_rk-1.0_rk) < 1.0e-12_rk
        extreme_valid = valid
        jacobian = reshape([1.5e308_rk,1.5e308_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk, &
            0.0_rk,0.0_rk,1.0_rk],[3,3])
        jacobian(2,2) = 1.5_rk / jacobian(1,1)
        call jacobian_frame(jacobian,frame,measure,inverted,valid)
        valid = valid .and. extreme_valid .and. all(ieee_is_finite(frame)) .and. .not. inverted
        valid = valid .and. abs(measure-1.5_rk) < 1.0e-12_rk
        call ut%test(ti)%check(name="Physical frame avoids intermediate scale overflow", &
            res=valid,expected=.true.,group="forcad_analysis")
        ti = ti+1
        q(:,1) = [0.8045804876941677_rk,0.5899332505255669_rk,0.06803674555822226_rk]
        q(:,2) = [-0.18839099245998364_rk,0.144912376887929_rk,0.9713440363664324_rk]
        q(:,3) = [0.5631687782377127_rk,-0.7943419685179863_rk,0.22773178142106665_rk]
        jacobian(:,1) = q(:,1)
        jacobian(:,2) = q(:,1)+1.0e-9_rk*q(:,2)
        jacobian(:,3) = q(:,1)-1.0e-9_rk*q(:,3)
        do c = 0, 1
            do b = 0, 1
                do a = 0, 1
                    controls(1+a+2*b+4*c,:) = real(a,rk)*jacobian(:,1)+real(b,rk)*jacobian(:,2)+real(c,rk)*jacobian(:,3)
                end do
            end do
        end do
        call volume%set(nc=[2,2,2],Xc=controls)
        call volume%ansatz_element(1,basis,gradient,dv,ngauss=[1,1,1],err=err)
        valid = err%ok .and. all(ieee_is_finite(gradient))
        call volume%ansatz_element(1,basis,gradient,dv,ngauss=[1,1,1],strict=.true.,err=err)
        valid = valid .and. .not. err%ok .and. volume%err%ok
        call ut%test(ti)%check(name="Near-parallel inverted volume is rejected in strict mode", &
            res=valid,expected=.true.,group="forcad_analysis")
        ti = ti+1
        ! On an affine parallelogram all controls lie in the tangent plane. At its
        ! midpoint, d g_1 / d log(w_1) = g_1 / 4, independently of either axis length.
        do a=1,4
            corners(a,:)=scale(real(mod(a-1,2)*[1,3,0,0],rk),300) + scale(real(((a-1)/2)*[0,0,5,11],rk),-285)
        end do
        call plane%set(nc=[2,2],Xc=corners)
        call plane%ansatz_element(1,basis,gradient,dv,ngauss=[1,1],dgradient_dlogWc=gw,err=err)
        valid=err%ok
        if (valid) valid=all(abs(gw(1,:,1,1)/gradient(1,:,1)-0.25_rk)<1.0e-12_rk)
        ! At any parameter (u,v), the same corner gives u*v*g_1. At Gauss point 2, u*v=1/6.
        call plane%ansatz_element(1,basis,gradient,dv,ngauss=[2,2],dXg_dXt=raw_jacobian,dgradient_dlogWc=gw,err=err)
        valid=valid.and.err%ok
        if (valid) valid=all(raw_jacobian(:2,2,2)==0.0_rk) &
            .and.all(abs(gw(1,:,1,2)/gradient(1,:,2)-1.0_rk/6.0_rk)<1.0e-12_rk)
        call ut%test(ti)%check(name="Log-weight gradient on a rotated planar patch with unequal axis scales", &
            res=valid,expected=.true.,group="forcad_sensitivity")
        ti=ti+1
    end subroutine check_frames

    subroutine evaluate(rank_, controls, weights, x, basis, bs, refined, parameter)
        integer, intent(in) :: rank_
        real(rk), intent(in) :: controls(:,:), weights(:)
        real(rk), allocatable, intent(out) :: x(:)
        real(rk), allocatable, intent(out), optional :: basis(:), bs(:,:), refined(:,:)
        real(rk), intent(in), optional :: parameter
        real(rk) :: xi(3)
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        xi=[0.37_rk,0.61_rk,0.29_rk]
        if(present(parameter)) xi=parameter
        select case (rank_)
        case (1)
            call curve%set(Xc=0.0_rk*controls)
            call curve%modify_Xc(Xc=controls)
            call curve%modify_Wc(Wc=weights)
            x = curve%cmp_Xg(xi(1))
            if (present(basis)) call curve%basis(Xt=xi(1),Tgc=basis)
            if (present(refined)) then
                call curve%insert_knots([0.43_rk],[1],Bs=bs)
                refined = curve%get_Xc()
            end if
            if (.not. curve%err%ok) error stop "Sensitivity curve fixture failed"
        case (2)
            call surface%set(nc=[2,2],Xc=0.0_rk*controls)
            call surface%modify_Xc(Xc=controls)
            call surface%modify_Wc(Wc=weights)
            x = surface%cmp_Xg(xi(:2))
            if (present(basis)) call surface%basis(Xt=xi(:2),Tgc=basis)
            if (present(refined)) then
                call surface%insert_knots(dir=1,Xth=[0.43_rk],r=[1],Bs=bs)
                refined = surface%get_Xc()
            end if
            if (.not. surface%err%ok) error stop "Sensitivity surface fixture failed"
        case (3)
            call volume%set(nc=[2,2,2],Xc=0.0_rk*controls)
            call volume%modify_Xc(Xc=controls)
            call volume%modify_Wc(Wc=weights)
            x = volume%cmp_Xg(xi)
            if (present(basis)) call volume%basis(Xt=xi,Tgc=basis)
            if (present(refined)) then
                call volume%insert_knots(dir=1,Xth=[0.43_rk],r=[1],Bs=bs)
                refined = volume%get_Xc()
            end if
            if (.not. volume%err%ok) error stop "Sensitivity volume fixture failed"
        case default
            error stop "Invalid test rank"
        end select
    end subroutine evaluate

    subroutine check_transforms(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_overflow,ieee_set_flag
        use forcad, only: nurbs_multipatch_volume, parametric_model
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: edge
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid,member
        type(nurbs_multipatch_volume) :: connected
        type(parametric_model) :: design
        real(rk),parameter :: eye(3,3)=reshape([1,0,0,0,1,0,0,0,1],[3,3]),z(3)=[0,0,5]
        real(rk),allocatable :: before(:,:),samples(:,:),after(:,:),nodes(:,:),original(:,:)
        integer,allocatable :: cells(:,:),connectivity(:,:)
        character(:),allocatable :: message
        real(rk) :: matrix(3,3),nan
        integer :: i,id
        logical :: ok

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call edge%set(Xc=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk],[2,2]))
        call edge%create(res=4)
        before=edge%get_Xc()
        samples=edge%get_Xg()
        call edge%translate_Xc([1.0_rk])
        ok=edge%err%get_code()==1014.and.edge%err%get_location()=='translate_xc'
        call edge%err%reset()
        call edge%rotate_Xg(0.0_rk,nan,0.0_rk)
        ok=ok.and.edge%err%get_code()==1019.and.edge%err%get_location()=='rotate_xg'
        call edge%err%reset()
        call ut%test(ti)%check(name='Short moves and nonfinite rotations preserve controls and samples',group='forcad', &
            res=ok.and.all(before==edge%get_Xc()).and.all(samples==edge%get_Xg()),expected=.true.)
        ti=ti+1
        call edge%transform(eye,[1.0_rk,0.0_rk,0.0_rk],spatial=.true.)
        ok=edge%err%ok.and.size(edge%get_Xc(),2)==2
        call edge%transform(eye,z,spatial=.true.)
        after=edge%get_Xg()
        call ut%test(ti)%check(name='Planar moves keep XY until a spatial move needs Z',group='forcad', &
            res=ok.and.size(after,2)==3.and.all(after(:,3)==5).and.all(after(:,1)==samples(:,1)+1),expected=.true.)
        ti=ti+1
        call face%set_tetragon([1.0_rk,1.0_rk],[2,2])
        call solid%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call edge%transform(eye,center=z(:2))
        call face%transform(eye,center=z(:2),spatial=.true.)
        call solid%transform(eye,center=z(:2))
        call ut%test(ti)%check(name='All ranks share the pivot dimension diagnostic',group='forcad', &
            res=edge%err%get_code()==1015.and.face%err%get_code()==1015.and.solid%err%get_code()==1015,expected=.true.)
        ti=ti+1
        call solid%err%reset()
        matrix=eye
        matrix(1,1)=nan
        call solid%transform(matrix)
        ok=solid%err%get_code()==1016
        call solid%err%reset()
        call solid%transform(eye,translation=[nan,0.0_rk,0.0_rk])
        ok=ok.and.solid%err%get_code()==1017
        call solid%err%reset()
        call solid%transform(eye,center=[0.0_rk,nan,0.0_rk])
        call ut%test(ti)%check(name='Matrix, displacement and pivot have distinct finite value diagnostics',group='forcad', &
            res=ok.and.solid%err%get_code()==1018,expected=.true.)
        ti=ti+1
        call solid%err%reset()
        do i=1,2
            call connected%add_patch(solid,id)
            call solid%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        end do
        call connected%connect(1,'u_max',2,'u_min',0)
        call connected%create(res=[4,3,2])
        call connected%get_conforming_mesh(original,connectivity,message)
        if (len(message)>0) error stop message
        member=connected%get_patch(1)
        before=member%get_Xc()
        samples=member%get_Xg()
        matrix=eye
        matrix(1,1)=huge(1.0_rk)*0.75_rk
        call connected%transform(matrix)
        call ieee_set_flag(ieee_overflow,.false.)
        ok=connected%err%get_code()==1021.and.connected%err%get_category()=='geometry'
        call connected%err%reset()
        member=connected%get_patch(1)
        call connected%get_conforming_mesh(nodes,cells,message)
        ok=ok.and.len(message)==0
        if(ok)ok=all(shape(cells)==shape(connectivity)).and.all(shape(nodes)==shape(original))
        if(ok)ok=all(cells==connectivity).and.all(nodes==original)
        call ut%test(ti)%check(name='Overflow in the second member preserves both patches and their conforming mesh',group='forcad', &
            res=ok.and.connected%is_valid().and.all(before==member%get_Xc()).and.all(samples==member%get_Xg()),expected=.true.)
        ti=ti+1
        matrix=eye
        matrix(2,2)=0
        call connected%transform(matrix,invertible=.true.)
        ok=connected%err%get_code()==1024
        call connected%err%reset()
        matrix(2,2)=-1
        call connected%transform(matrix,z,center=[0.0_rk,1.0_rk,0.0_rk],invertible=.true.)
        member=connected%get_patch(1)
        after=member%get_Xg()
        call ut%test(ti)%check(name='A reflection with a pivot and translation succeeds after rejecting a collapsed direction', &
            group='forcad',res=ok.and.connected%is_valid().and.all(after(:,2)==2-samples(:,2)).and. &
            all(after(:,3)==samples(:,3)+5),expected=.true.)
        ti=ti+1
        call connected%get_conforming_mesh(nodes,cells,message)
        ok=len(message)==0
        if(ok)ok=all(shape(cells)==shape(connectivity)).and.all(shape(nodes)==shape(original))
        if(ok)then
            original(:,2)=2-original(:,2)
            original(:,3)=original(:,3)+5
            ok=all(cells==connectivity).and.all(nodes==original)
        end if
        call ut%test(ti)%check(name='Transformed hexes retain the same shared node IDs and exact mapped points', &
            group='forcad',res=ok,expected=.true.)
        ti=ti+1
        matrix(2,2)=0
        call solid%transform(matrix)
        after=solid%get_Xc()
        call ut%test(ti)%check(name='The general affine API still supports projection',group='forcad', &
            res=solid%err%ok.and.all(after(:,2)==0),expected=.true.)
        ti=ti+1
        call design%box('Block',2,3,4)
        call design%rotate('Spin','Block',[0,0,0],'45 deg')
        ok=design%err%get_code()==1025
        call design%err%reset()
        call design%affine('Map','Block',matrix)
        ok=ok.and.design%err%get_code()==1024
        call design%err%reset()
        call design%scale('Map','Block',[1,2,1])
        call ut%test(ti)%check(name='Parametric transforms preserve the original axis and rank failures and permit retry', &
            group='forcad',res=ok.and.design%err%ok,expected=.true.)
        ti=ti+1
    end subroutine check_transforms

    subroutine check_constructor_shapes(ut,ti)
        use forcad_utils, only: infer_knot_shape, compute_knot_vector
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_curve) :: edge
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid
        type(debug) :: issue
        real(rk),parameter :: k(4)=[0,0,1,1],open(4)=[0,1,2,3],nodes(2)=[0,1]
        real(rk) :: xyz(8,3),weights(8),sample(3)
        integer :: i,p(3),nc(3)
        logical :: ok

        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
            weights(i+1)=1.0_rk+real(i,rk)/8
        end do
        call edge%set(k,xyz(:2,:),weights(:2))
        call face%set(k,k,xyz(:4,:),weights(:4))
        call solid%set(k,k,k,xyz,weights)
        call ut%test(ti)%check(name='Knot lengths and control rows infer rational patches in all ranks',group='forcad', &
            res=edge%get_degree()==1.and.all(face%get_nc()==2).and.all(solid%get_degree()==1).and. &
            edge%is_valid().and.face%is_valid().and.solid%is_valid(),expected=.true.)
        ti=ti+1
        sample=solid%cmp_Xg([mid,mid,mid])
        call solid%set(k,k,k,xyz,weights,degree=[1,1,1,0],wrap_parameters=[.false.,.false.,.false.,.true.])
        call ut%test(ti)%check(name='Explicit axes and inferred axes evaluate identically with padded input arrays',group='forcad', &
            res=solid%err%ok.and.all(solid%cmp_Xg([mid,mid,mid])==sample),expected=.true.)
        ti=ti+1
        call face%set(open,open,xyz(:6,:))
        call infer_knot_shape(open,open,nodes,6,p,nc,ok,issue)
        call ut%test(ti)%check(name='Ambiguity is distinct from impossible dimensions',group='forcad', &
            res=face%err%get_code()==1138.and..not.ok.and.issue%get_code()==1138.and.issue%get_category()=='parameterization'.and. &
            issue%get_location()=='set'.and.issue%has_error().and.len_trim(issue%get_suggestion())>0,expected=.true.)
        ti=ti+1
        call face%err%reset()
        ok=all(face%get_nc()==2).and.all(face%get_Xc()==xyz(:4,:))
        call face%set(open,open,xyz(:6,:),degree=[0,1])
        call ut%test(ti)%check(name='Ambiguous input leaves the old patch available for a retry with degrees',group='forcad', &
            res=ok.and.face%err%ok.and.all(face%get_nc()==[3,2]),expected=.true.)
        ti=ti+1
        call solid%set(open,k,k,xyz)
        call ut%test(ti)%check(name='A unique fallback infers a non-clamped direction',group='forcad', &
            res=solid%err%ok.and.all(solid%get_degree()==1),expected=.true.)
        ti=ti+1
        call face%set(k,k,xyz(:3,:))
        call solid%set(k,k,k,xyz(:7,:),degree=[1,1,1])
        call ut%test(ti)%check(name='Infeasible inference and explicit control count mismatch have different remedies',group='forcad', &
            res=face%err%get_code()==1139.and.solid%err%get_code()==1012,expected=.true.)
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call face%set([0.0_rk,1.0_rk,mid,1.0_rk],k,xyz(:4,:))
        call solid%set(k,k,k,xyz,wrap_parameters=[.true.])
        call ut%test(ti)%check(name='Inference keeps the decreasing knot cause and checks wrapping before slicing',group='forcad', &
            res=face%err%get_code()==1104.and.solid%err%get_code()==1141,expected=.true.)
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call face%set(k,k,xyz(:4,:),degree=[1])
        call solid%set(nc=[2,2],Xc=xyz)
        call ut%test(ti)%check(name='Short degree and count arrays are rejected before indexing',group='forcad', &
            res=face%err%get_code()==1140.and.solid%err%get_code()==1009,expected=.true.)
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call edge%set(degree=-huge(1),nc=2,Xc=xyz(:2,:))
        call face%set(nc=[65537,65537],Xc=xyz)
        call solid%set(degree=[1,1,1],nc=[65536,65536,2],Xc=xyz)
        call ut%test(ti)%check(name='Invalid degrees and overflowing tensor products fail before generation',group='forcad', &
            res=edge%err%get_code()==1101.and.face%err%get_code()==1011.and.solid%err%get_code()==1011,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call edge%set(nodes,huge(1),[-1,-1])
        call face%set(nodes,nodes,[1,1],[-1],[-1,-1])
        call solid%set(nodes,nodes,nodes,[1,1,1],[-1,-1],[-1,-1],[-huge(1),-1])
        call ut%test(ti)%check(name='Breakpoint lengths, repetition overflow and invalid continuity fail safely',group='forcad', &
            res=edge%err%get_code()==1142.and.face%err%get_code()==1143.and.solid%err%get_code()==1144.and. &
            size(compute_knot_vector(nodes,huge(1),[-1,-1]))==0,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call edge%set(nodes,100000000,[-1,-1],xyz(:2,:))
        call face%set(nodes,nodes,[65535,65535],[-1,-1],[-1,-1])
        call solid%set(nodes,nodes,[0.0_rk,0.0_rk,1.0_rk],[1,1,1],[-1,-1],[-1,-1],[-1,1,-1])
        call ut%test(ti)%check(name='Check row counts, products and omitted nodes before expanding any breakpoints',group='forcad', &
            res=edge%err%get_code()==1012.and.face%err%get_code()==1011.and.solid%err%get_code()==1145,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call edge%set([0.0_rk,mid,1.0_rk],2,[0,-1,1])
        call ut%test(ti)%check(name='Interior repetitions can collapse the active interval',group='forcad', &
            res=edge%err%get_code()==1106,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call edge%set(nodes,1,[-1,-1],xyz(:2,:),weights(:2))
        call face%set(nc=[2,2],Xc=xyz(:4,:),Wc=weights(:4))
        call solid%set(degree=[1,1,1],nc=[2,2,2],Xc=xyz,Wc=weights)
        call ut%test(ti)%check(name='All generated spaces recover after rejection and retain rational weights',group='forcad', &
            res=edge%err%ok.and.face%err%ok.and.solid%err%ok.and.all(edge%get_Wc()==weights(:2)).and. &
            all(face%get_Wc()==weights(:4)).and.all(solid%cmp_Xg([mid,mid,mid])==sample),expected=.true.)
        ti=ti+1
    end subroutine check_constructor_shapes

    subroutine check_degree_edits(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: edge
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid
        type(debug) :: issue
        real(rk), allocatable :: map(:,:),point(:)
        real(rk) :: xyz(8,3),weights(8),bound,nearby
        real(rk), parameter :: xi(3)=[0.17_rk,0.42_rk,0.89_rk], tol=1.0e-11_rk
        integer :: i,accepted
        logical :: ok

        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
            weights(i+1)=1.0_rk+real(i,rk)/8
        end do
        call edge%set(Xc=xyz(:2,:))
        call face%set(nc=[2,2],Xc=xyz(:4,:),Wc=weights(:4))
        call solid%set(nc=[2,2,2],Xc=xyz,Wc=weights)
        call edge%elevate_degree(-1)
        call face%elevate_degree(1,-1)
        call solid%elevate_degree(2,-1)
        call ut%test(ti)%check(name='All ranks report the same negative degree increment', &
            res=edge%err%get_code()==1126.and.face%err%get_code()==1126.and.solid%err%get_code()==1126, &
            expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call face%refine(3,2)
        call solid%reduce_degree(0,1,tol,diagnostic=issue)
        call ut%test(ti)%check(name='Invalid axes fail before knot access', &
            res=face%err%get_code()==1121.and.issue%get_code()==1121.and.issue%get_location()=='reduce_degree', &
            expected=.true.,group='forcad')
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call edge%elevate_degree(huge(1))
        call face%refine(1,huge(1))
        call solid%refine(3,shiftr(huge(1),1)+1)
        call ut%test(ti)%check(name='Refinement checks knot and tensor sizes before allocation', &
            res=edge%err%get_code()==1123.and.face%err%get_code()==1123.and.solid%err%get_code()==1123, &
            expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        point=solid%cmp_Xg(xi)
        call solid%refine(3,3,1,Bs=map)
        ok=solid%err%ok.and.all(solid%get_nc()==[2,2,5]).and.all(solid%get_degree()==[1,1,2])
        if (ok) ok=maxval(abs(solid%cmp_Xg(xi)-point))<tol.and.maxval(abs(solid%get_Xc()-matmul(map,xyz)))<tol
        call ut%test(ti)%check(name='Rational volume refinement composes elevation and span maps', &
            res=ok,expected=.true.,group='forcad')
        ti=ti+1
        point=face%cmp_Xg(xi(:2))
        call face%refine(2,2)
        call face%refine(2,1,1)
        call ut%test(ti)%check(name='Subdivide and then elevate a rational surface without changing its shape', &
            res=face%err%ok.and.face%get_nc(2)==5.and.maxval(abs(face%cmp_Xg(xi(:2))-point))<tol,expected=.true.,group='forcad')
        ti=ti+1
        call edge%elevate_degree(1)
        call edge%reduce_degree(2,tol,accepted,bound,issue)
        call ut%test(ti)%check(name='Reduction reports the accepted prefix and a separate tolerance warning', &
            res=edge%err%ok.and.accepted==1.and.bound<=tol.and.issue%has_warning().and.issue%get_code()==1136.and. &
            edge%get_degree()==1,expected=.true.,group='forcad')
        ti=ti+1
        call edge%reduce_degree(1,0.0_rk,accepted,bound,issue)
        ok=accepted==0.and.bound==0.0_rk.and.edge%err%ok.and.issue%get_code()==1136
        call edge%reduce_degree(0,tol,accepted,bound,issue)
        call ut%test(ti)%check(name='Rejected reduction keeps the control net and clears the notice on retry', &
            res=ok.and.issue%ok.and.maxval(abs(edge%get_Xc()-xyz(:2,:)))<tol,expected=.true.,group='forcad')
        ti=ti+1
        call edge%reduce_degree(2,tol,diagnostic=issue)
        ok=issue%get_code()==1132.and.issue%has_error()
        call face%reduce_degree(1,1,-1.0_rk,diagnostic=issue)
        call ut%test(ti)%check(name='Excessive decrements and negative budgets have distinct causes', &
            res=ok.and.issue%get_code()==1133.and.issue%has_error(),expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        nearby=nearest(mid,1.0_rk)
        call edge%set(knot=[0.0_rk,0.0_rk,mid,nearby,1.0_rk,1.0_rk],Xc=xyz(:4,:),degree=1)
        call edge%refine(2,1)
        ok=edge%err%get_code()==1125
        call edge%err%reset()
        call ut%test(ti)%check(name='An unrepresentable midpoint leaves the initial degree and knots intact', &
            res=ok.and.edge%get_degree()==1.and.edge%get_nc()==4,expected=.true.,group='forcad')
        ti=ti+1
    end subroutine check_degree_edits

    subroutine check_knot_edits(ut,ti)
        use forcad_utils, only: valid_knot_vector,check_knot_vector
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        use forcad, only: extrude
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: edge,part
        type(nurbs_surface) :: face,first,last
        type(nurbs_volume) :: solid,a,b
        real(rk) :: xyz(2,3),values(6)
        type(debug) :: issue
        real(rk), allocatable :: controls(:,:),weights(:)
        logical :: changed,ok

        xyz=0.0_rk
        xyz(2,1)=1.0_rk
        values=knots
        values(3)=0.75_rk
        call check_knot_vector(values,4,1,ok,issue)
        call ut%test(ti)%check(name='The Boolean and diagnostic checks reject the same decreasing vector', &
            res=.not.ok.and..not.valid_knot_vector(values,4,1).and.issue%get_code()==1104.and. &
            issue%get_location()=='set',expected=.true.,group='forcad')
        ti=ti+1
        call issue%reset()
        values=[-1.0_rk,0.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk]
        call check_knot_vector(values(:4),2,1,ok,issue)
        call ut%test(ti)%check(name='A nonclamped vector needs a nonempty active interval', &
            res=.not.ok.and.issue%get_code()==1106,expected=.true.,group='forcad')
        ti=ti+1
        call edge%set(knot=[0.0_rk,0.0_rk,0.0_rk,1.0_rk],Xc=xyz,degree=1)
        call ut%test(ti)%check(name='The constructor reports excessive knot multiplicity', &
            res=edge%err%get_code()==1105.and.edge%err%get_category()=='parameterization',expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        call edge%set(Xc=xyz,Wc=[1.0_rk,2.0_rk])
        face=extrude(edge,[0.0_rk,1.0_rk,0.0_rk])
        solid=extrude(face,[0.0_rk,0.0_rk,1.0_rk])
        call edge%insert_knots([mid],[huge(1)])
        call ut%test(ti)%check(name='Insertion rejects a count that would overflow the final multiplicity', &
            res=edge%err%get_code()==1118.and.edge%err%get_location()=='insert_knots',expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        call edge%insert_knots([mid],[2])
        call face%insert_knots(2,[mid],[2])
        call solid%insert_knots(3,[mid],[2])
        call solid%create(res1=3,res2=3,res3=3)
        controls=solid%get_Xc()
        weights=solid%get_Wc()
        call solid%modify_knots(3,knots,changed)
        part=edge%reparameterize(1.0_rk,nearest(1.0_rk,1.0_rk))
        call ut%test(ti)%check(name='A collapsed mapped knot span has a distinct range diagnostic', &
            res=part%err%get_code()==1116.and.part%err%get_location()=='reparameterize'.and. &
            all(edge%get_knot()==knots),expected=.true.,group='forcad')
        ti=ti+1
        call ut%test(ti)%check(name='Unchanged knots preserve the sampled volume', &
            res=solid%err%ok.and..not.changed.and.size(solid%get_Xg(),1)==27,expected=.true.,group='forcad')
        ti=ti+1
        values=knots
        values(3)=0.25_rk
        call edge%modify_knots(values)
        call face%modify_knots(2,values)
        call solid%modify_knots(3,values,changed)
        ok=edge%err%get_code()==1110.and.face%err%get_code()==1110.and.solid%err%get_code()==1110
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call ut%test(ti)%check(name='Splitting a repeated group leaves all three ranks unchanged', &
            res=ok.and..not.changed.and.all(edge%get_knot()==knots).and.all(face%get_knot(2)==knots).and. &
            all(solid%get_knot(3)==knots).and.size(solid%get_Xg(),1)==27,expected=.true.,group='forcad')
        ti=ti+1
        values(4)=0.25_rk
        call edge%modify_knots(values)
        call face%modify_knots(2,values)
        call solid%modify_knots(3,values,changed)
        call ut%test(ti)%check(name='Retry moves the entire group and preserves rational controls', &
            res=changed.and.all(edge%get_knot()==values).and.all(face%get_knot(2)==values).and.all(solid%get_knot(3)==values).and. &
            all(solid%get_Xc()==controls).and.all(solid%get_Wc()==weights).and.size(solid%get_Xg())==0, &
            expected=.true.,group='forcad')
        ti=ti+1
        a=solid%reverse(3)
        values(3:4)=0.75_rk
        call ut%test(ti)%check(name='Reversal maps the moved knot group in the selected direction', &
            res=a%err%ok.and.all(a%get_knot(3)==values),expected=.true.,group='forcad')
        ti=ti+1
        values(1)=-1.0_rk
        call edge%modify_knots(values)
        values(1)=ieee_value(0.0_rk,ieee_quiet_nan)
        call face%modify_knots(2,values)
        call solid%modify_knots(4,values)
        call ut%test(ti)%check(name='Knot edits distinguish a moved endpoint, a nonfinite knot and an invalid direction', &
            res=edge%err%get_code()==1109.and.face%err%get_code()==1103.and.solid%err%get_code()==1121, &
            expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call face%split(1,0.0_rk,first,last)
        call solid%split(3,1.0_rk,a,b)
        call ut%test(ti)%check(name='Endpoint splits return the same cause on both outputs', &
            res=first%err%get_code()==1113.and.last%err%get_code()==1113.and.a%err%get_code()==1113.and. &
            b%err%get_code()==1113.and.b%err%get_location()=='split',expected=.true.,group='forcad')
        ti=ti+1
        part=edge%restrict(-mid,mid)
        first=face%reparameterize(1,1.0_rk,0.0_rk)
        b=solid%restrict(3,values(1),mid)
        call ut%test(ti)%check(name='Invalid intervals retain the public operation and an actionable cause', &
            res=part%err%get_code()==1115.and.first%err%get_code()==1114.and.first%err%get_location()=='reparameterize'.and. &
            b%err%get_code()==1114.and.b%err%get_category()=='parameterization'.and.len_trim(b%err%get_suggestion())>0, &
            expected=.true.,group='forcad')
        ti=ti+1
    end subroutine check_knot_edits

    subroutine check_control_edits(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
        use forcad, only: extrude
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: edge
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid
        real(rk) :: xyz(2,3),weights(8),nan,inf
        real(rk), allocatable :: samples(:,:),bad(:,:)
        logical :: ok,changed

        xyz=0.0_rk
        xyz(2,1)=1.0_rk
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        inf=ieee_value(0.0_rk,ieee_positive_inf)
        call edge%set(Xc=xyz)
        face=extrude(edge,[0.0_rk,1.0_rk,0.0_rk])
        solid=extrude(face,[0.0_rk,0.0_rk,1.0_rk])
        call edge%create(res=3)
        call face%create(res1=3,res2=3)
        call solid%create(res1=3,res2=3,res3=3)
        samples=solid%get_Xg()
        weights=1.0_rk
        call edge%modify_Wc(1.0_rk,1)
        call face%modify_Wc(weights(:4))
        call solid%modify_Xc(solid%get_Xc())
        call solid%modify_Xc(solid%get_Xc(2,1),2,1)
        call solid%modify_Wc(weights,changed=changed)
        call ut%test(ti)%check(name='Identical edits retain implicit weights and physical samples', &
            res=.not.changed.and.size(edge%get_Wc())==0.and.size(edge%get_Xg(),1)==3.and.size(face%get_Xg(),1)==9.and. &
            size(solid%get_Xg(),1)==27,expected=.true.,group='forcad')
        ti=ti+1

        call edge%modify_Wc(nan,0)
        call face%modify_Wc(1.0_rk,5)
        call solid%modify_Wc(1.0_rk,-1)
        call check_issue('Invalid indices take precedence over values',1001,'modify_wc')
        call edge%modify_Wc(weights(:0))
        call face%modify_Wc(weights)
        call solid%modify_Wc(weights(:7))
        call check_issue('A mismatched vector has a distinct weight count diagnostic',1002,'modify_wc')
        call edge%modify_Xc(1.0_rk,0,1)
        call face%modify_Xc(1.0_rk,5,1)
        call solid%modify_Xc(1.0_rk,9,1)
        call check_issue('A missing control point has its own diagnostic',1004,'modify_xc')
        call edge%modify_Xc(1.0_rk,1,0)
        call face%modify_Xc(1.0_rk,1,4)
        call solid%modify_Xc(1.0_rk,1,4)
        call check_issue('A missing coordinate direction has its own diagnostic',1005,'modify_xc')
        call edge%modify_Xc(xyz(:1,:))
        call face%modify_Xc(xyz)
        call solid%modify_Xc(xyz)
        call check_issue('Coordinate replacements must match the control net',1008,'modify_xc')
        weights(8)=nan
        call edge%modify_Wc(inf,1)
        call face%modify_Wc(-1.0_rk,1)
        call solid%modify_Wc(weights)
        call check_issue('Scalar and bulk edits reject invalid weights across ranks',1003,'modify_wc')
        call edge%modify_Xc(nan,1,1)
        call face%modify_Xc(inf,1,1)
        bad=solid%get_Xc()
        bad(8,3)=nan
        call solid%modify_Xc(bad)
        call check_issue('Scalar and bulk edits reject invalid coordinates across ranks',1007,'modify_xc')
        ok=size(solid%get_Xg(),1)==27.and.size(edge%get_Xg(),1)==3.and.size(face%get_Xg(),1)==9
        if(ok)ok=all(solid%get_Xg()==samples).and.size(edge%get_Wc())==0
        call ut%test(ti)%check(name='Rejected edits retain the sampled geometry through reset', &
            res=ok,expected=.true.,group='forcad')
        ti=ti+1

        weights=2.0_rk
        call solid%modify_Wc(weights,changed=changed)
        ok=changed.and.solid%err%ok.and..not.solid%is_rational().and.size(solid%get_Xg())==0
        call solid%create()
        call solid%modify_Wc(weights)
        call solid%modify_Wc(2.0_rk,8)
        ok=ok.and.size(solid%get_Xg(),1)==27.and.all(solid%get_Wc()==weights)
        call solid%modify_Wc(nearest(2.0_rk,1.0_rk),8)
        ok=ok.and.solid%is_rational().and.size(solid%get_Xg())==0
        call solid%modify_Wc(2.0_rk,8)
        ok=ok.and..not.solid%is_rational()
        weights(1)=nearest(2.0_rk,1.0_rk)
        call solid%modify_Wc(weights)
        ok=ok.and.solid%is_rational()
        call solid%modify_Wc(2.0_rk,1)
        call ut%test(ti)%check(name='Exact weight classification survives edits at both ends of a stored vector', &
            res=ok.and..not.solid%is_rational().and.solid%is_valid(),expected=.true.,group='forcad')
        ti=ti+1
        call solid%create()
        weights=2.0_rk
        weights(2)=3.0_rk
        weights(7)=nan
        call solid%modify_Wc(weights,changed=changed)
        ok=.not.changed.and.solid%err%get_code()==1003
        call solid%err%reset()
        call ut%test(ti)%check(name='Invalid entries inside a changed range leave all weights and samples intact', &
            res=ok.and.all(solid%get_Wc()==2.0_rk).and.size(solid%get_Xg(),1)==27,expected=.true.,group='forcad')
        ti=ti+1
        call edge%set(Xc=xyz(:0,:))
        call ut%test(ti)%check(name='Empty coordinates are rejected before replacing the curve', &
            res=edge%err%get_code()==1006.and.edge%err%get_location()=='set',expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        xyz(2,1)=inf
        call edge%set(Xc=xyz)
        call ut%test(ti)%check(name='A nonfinite coordinate has the same cause during construction and editing', &
            res=edge%err%get_code()==1007.and.edge%err%get_location()=='set',expected=.true.,group='forcad')
        ti=ti+1
        call edge%err%reset()
        xyz(2,1)=1.0_rk
        call edge%set(Xc=xyz,Wc=[1.0_rk,0.0_rk])
        call ut%test(ti)%check(name='Construction and edits report the same weight cause at their own location', &
            res=edge%err%get_code()==1003.and.edge%err%get_location()=='set',expected=.true.,group='forcad')
        ti=ti+1

    contains
        subroutine check_issue(label,code,location)
            character(*), intent(in) :: label,location
            integer, intent(in) :: code
            type(debug) :: issues(3)
            integer :: i

            issues=[edge%err,face%err,solid%err]
            ok=.true.
            do i=1,3
                associate(issue=>issues(i))
                    ok=ok.and.issue%has_error().and.issue%get_code()==code.and.issue%get_category()=='geometry'.and. &
                        issue%get_location()==location.and.len_trim(issue%get_suggestion())>0.and. &
                        issue%get_message()==issues(1)%get_message().and.issue%get_suggestion()==issues(1)%get_suggestion()
                end associate
            end do
            call ut%test(ti)%check(name=label,res=ok,expected=.true.,group='forcad')
            ti=ti+1
            call edge%err%reset()
            call face%err%reset()
            call solid%err%reset()
        end subroutine check_issue
    end subroutine check_control_edits

    subroutine run_facade_tests(ut,ti)
        use forcad, only: extrude, nurbs_multipatch_volume
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: edge
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid, stored
        type(nurbs_multipatch_volume) :: model
        real(rk) :: endpoints(2,3)
        integer :: id
        real(rk) :: measure

        endpoints(1,:) = [1.0_rk, 2.0_rk, 3.0_rk]
        endpoints(2,:) = [3.0_rk, 2.0_rk, 3.0_rk]
        call edge%set(Xc=endpoints)
        face = extrude(edge, [0.0_rk, 4.0_rk, 0.0_rk])
        solid = extrude(face, [0.0_rk, 0.0_rk, 6.0_rk])
        call model%add_patch(solid, id=id)
        if (.not. model%err%ok) error stop 'Could not register the extruded volume'
        call ut%test(ti)%check(name="Register a constructed volume through the public API", res=id, expected=1)
        ti = ti + 1
        stored = model%get_patch(id)
        call ut%test(ti)%check(name="Evaluate the stored solid", res=stored%cmp_Xg([0.5_rk,0.25_rk,0.5_rk]), &
            expected=[2.0_rk,3.0_rk,6.0_rk], tol=100*epsilon(1.0_rk))
        ti = ti + 1
        call stored%cmp_volume(measure)
        call ut%test(ti)%check(name="Measure the constructed solid", res=measure, expected=48.0_rk, &
            tol=500*epsilon(1.0_rk))
        ti = ti + 1
        call run_sensitivity_tests(ut,ti)
        call run_trace_tests(ut,ti)
        call check_control_edits(ut,ti)
        call check_knot_edits(ut,ti)
        call check_constructor_shapes(ut,ti)
        call check_transforms(ut,ti)
        call check_degree_edits(ut,ti)
    end subroutine run_facade_tests

    pure logical function agrees(actual, reference)
        real(rk), intent(in) :: actual(:), reference(:)
        agrees=size(actual)==size(reference)
        if (agrees) agrees=all(abs(actual-reference)<=2.0e-12_rk*max(1.0_rk,abs(reference)))
    end function

    subroutine run_trace_tests(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_curve) :: curve
        real(rk), parameter :: controls(4,1)=reshape([1.0_rk,3.0_rk,10.0_rk,16.0_rk],[4,1])
        real(rk), parameter :: weights(4)=[1.0_rk,2.0_rk,5.0_rk,1.0_rk]
        real(rk), allocatable :: x(:,:), basis(:), grad(:), hess(:), active(:,:)
        integer, allocatable :: first(:)
        real(rk) :: hi
        integer :: ndim
        logical :: ok

        call curve%set(knot=knots,degree=1,Xc=controls,Wc=weights)
        x=curve%cmp_Xg([0.0_rk,mid,1.0_rk,-1.0_rk],side=-1)
        ok=all(shape(x)==[4,1])
        if (ok) ok=agrees(x(:,1),[1.0_rk,3.0_rk,16.0_rk,0.0_rk])
        ok=ok .and. agrees(curve%cmp_Xg(1.0_rk,side=1),[16.0_rk])
        ok=ok .and. agrees(curve%cmp_Xg(mid,side=0),curve%cmp_Xg(mid)) .and. agrees(curve%cmp_Xg(mid,side=1),[10.0_rk])
        ok=ok .and. agrees(curve%cmp_Xg(mid,order=1,side=-1),[2.0_rk]) .and. agrees(curve%cmp_Xg(mid,order=1,side=1),[2.4_rk])
        call curve%derivative2(mid,hess,grad,basis,elem=[2,3,2,0],side=-1)
        ok=ok .and. agrees(basis,[1.0_rk,0.0_rk,1.0_rk,0.0_rk]) .and. agrees(grad,basis) .and. agrees(hess,-2.0_rk*basis)
        call curve%derivative_order_active([mid,1.0_rk],2,first,active,side=1)
        ok=ok .and. size(first)==2 .and. all(shape(active)==[2,2])
        if (size(first)==2 .and. all(shape(active)==[2,2])) then
          ok=ok .and. all(first==3) .and. agrees(active(:,1),[-1.28_rk,1.28_rk])
        end if
        call curve%set(knot=knots,degree=1,Xc=controls,Wc=weights,wrap_parameters=.true.)
        x=curve%cmp_Xg([-1.0_rk,0.0_rk,1.0_rk,2.0_rk],order=1,side=-1)
        ok=ok .and. all(shape(x)==[4,1])
        if (all(shape(x)==[4,1])) ok=ok .and. all(abs(x(:,1)-60.0_rk)<1.0e-12_rk)
        ok=ok .and. agrees(curve%cmp_Xg(1.0_rk,order=1,side=1),[8.0_rk])
        call curve%basis(0.0_rk,basis,side=-1)
        ok=ok .and. agrees(basis,[0.0_rk,0.0_rk,0.0_rk,1.0_rk]) .and. size(curve%cmp_Xg(mid,side=2))==0
        call curve%derivative(mid,grad,basis,side=-2)
        ok=ok .and. size(grad)==0 .and. size(basis)==0 .and. .not.curve%err%ok
        call ut%test(ti)%check(name="Rational curve traces, selected basis jets, endpoints and wrapped seams", &
            res=ok,expected=.true.,group="forcad_traces")
        ti=ti+1

        call curve%err%reset()
        hi=nearest(mid,1.0_rk)
        call curve%set(knot=[0.0_rk,0.0_rk,mid,mid,hi,hi,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,2.0_rk,4.0_rk,8.0_rk,16.0_rk],[6,1]))
        ok=agrees(curve%cmp_Xg(hi,side=-1),[4.0_rk]) .and. agrees(curve%cmp_Xg(mid,side=1),[2.0_rk])
        ok=ok .and. agrees(curve%cmp_Xg(hi,order=1,side=-1),[2.0_rk/(hi-mid)])
        call curve%basis(hi,basis,side=-1)
        ok=ok .and. agrees(basis,[0.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk])
        call curve%set(knot=[0.0_rk,0.0_rk,0.0_rk,mid,mid,1.0_rk,1.0_rk,1.0_rk],degree=2, &
            Xc=reshape([1.0_rk,3.0_rk,4.0_rk,10.0_rk,20.0_rk],[5,1]))
        ok=ok .and. agrees(curve%cmp_Xg(mid,side=-1),[4.0_rk]) .and. agrees(curve%cmp_Xg(mid,side=1),[4.0_rk])
        ok=ok .and. agrees(curve%cmp_Xg(mid,order=1,side=-1),[4.0_rk]) .and. agrees(curve%cmp_Xg(mid,order=1,side=1),[24.0_rk])
        call ut%test(ti)%check(name="Exact adjacent-float span and continuous quadratic with a derivative jump", &
            res=ok,expected=.true.,group="forcad_traces")
        ti=ti+1
        do ndim=2,3
            call check_crossing(ut,ti,ndim)
        end do
    end subroutine

    subroutine check_crossing(ut,ti,ndim)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, intent(in) :: ndim
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk) :: xc(4**ndim,1), wc(4**ndim), ctrl(4), weight(4), point(ndim), coords(3,ndim)
        real(rk) :: value(ndim), slope(ndim), one_basis(ndim), ref(2**ndim), full(4**ndim)
        real(rk), allocatable :: x(:), rows(:,:), dense(:,:), local(:), selected(:), grad(:,:), hess(:,:), grid_grad(:,:,:)
        integer :: order(ndim), side(ndim), first(ndim), expected_first(ndim), corner, d, i, j, node, index_, ids(3)
        integer :: unit_order(ndim)
        logical :: ok

        ! Each rational factor spans two independent linear Bezier segments.
        xc=1.0_rk
        wc=1.0_rk
        do d=1,ndim
            ctrl=real([0,d,d+3,2*d+3],rk)
            weight=real([1,2,1,d+1],rk)
            do i=1,size(wc)
                j=1+mod((i-1)/4**(d-1),4)
                xc(i,1)=xc(i,1)*ctrl(j)
                wc(i)=wc(i)*weight(j)
            end do
        end do
        order=1
        if (ndim==2) then
            call surface%set(knot1=knots,knot2=knots,degree=order,Xc=xc,Wc=wc,wrap_parameters=[.false.,.true.])
        else
            call volume%set(knot1=knots,knot2=knots,knot3=knots,degree=order,Xc=xc,Wc=wc,wrap_parameters=[.false.,.false.,.true.])
        end if
        point=mid
        coords=mid
        coords(3,ndim)=1.0_rk
        ok=.true.
        do corner=0,2**ndim-1
            do d=1,ndim
                side(d)=merge(1,-1,btest(corner,d-1))
                expected_first(d)=merge(3,1,side(d)>0)
                value(d)=merge(d+3,d,side(d)>0)
                one_basis(d)=merge(2*(d+1),1,side(d)>0)
                slope(d)=real(d,rk)*one_basis(d)
            end do
            full=0.0_rk
            do i=1,size(ref)
                node=1
                ref(i)=1.0_rk
                do d=1,ndim
                    j=ibits(i-1,d-1,1)
                    node=node+(expected_first(d)-1+j)*4**(d-1)
                    ref(i)=ref(i)*real(2*j-1,rk)*one_basis(d)
                end do
                full(node)=ref(i)
            end do
            ! The discontinuous corner is a control point of the selected Bezier patch.
            index_=1+sum([(merge(2,1,side(d)>0)*4**(d-1),d=1,ndim)])
            ids=[index_,1,index_]
            if (ndim==2) then
                x=surface%cmp_Xg(point,order=order,side=side)
                rows=surface%cmp_Xg(coords(::2,:),side=side)
                call surface%derivative_order_active(point,order,first,local,side=side)
                call surface%derivative_order(order,dense,Xt1=[mid],Xt2=[mid],side=side)
                call surface%derivative2(point,hess,grad,selected,elem=ids,side=side)
            else
                x=volume%cmp_Xg(point,order=order,side=side)
                rows=volume%cmp_Xg(coords(::2,:),side=side)
                call volume%derivative_order_active(point,order,first,local,side=side)
                call volume%derivative_order(order,dense,Xt1=[mid],Xt2=[mid],Xt3=[mid],side=side)
                call volume%derivative2(point,hess,grad,selected,elem=ids,side=side)
            end if
            ok=ok .and. agrees(x,[product(slope)]) .and. all(first==expected_first) .and. agrees(local,ref)
            ok=ok .and. all(shape(dense)==[1,size(full)]) .and. all(shape(rows)==[2,1])
            if (all(shape(dense)==[1,size(full)])) ok=ok .and. agrees(dense(1,:),full)
            if (all(shape(rows)==[2,1])) ok=ok .and. agrees(rows(:,1), &
                [product(value),product(value(:ndim-1))*merge(0,2*ndim+3,side(ndim)>0)])
            ok=ok .and. agrees(selected,[1.0_rk,0.0_rk,1.0_rk]) .and. all(shape(grad)==[3,ndim])
            if (all(shape(grad)==[3,ndim])) ok=ok .and. agrees(grad(1,:),-real(side,rk)*one_basis)
            ok=ok .and. all(shape(hess)==[3*ndim,ndim])
            if (all(shape(hess)==[3*ndim,ndim])) then
              ok=ok .and. abs(hess(1,2)-side(1)*side(2)*one_basis(1)*one_basis(2))<1.0e-12_rk
            end if
        end do
        ! A zero selector retains the ordinary right trace in the other directions.
        side=0
        side(1)=-1
        index_=2+sum([(2*4**(d-1),d=2,ndim)])
        slope=-2*[(d+1,d=1,ndim)]
        slope(1)=1.0_rk
        if (ndim==2) then
            call surface%derivative(Xt1=[mid],Xt2=[mid],dTgc=grid_grad,Tgc=dense,side=side)
        else
            call volume%derivative(Xt1=[mid],Xt2=[mid],Xt3=[mid],dTgc=grid_grad,Tgc=dense,side=side)
        end if
        ok=ok .and. all(shape(dense)==[1,size(full)]) .and. all(shape(grid_grad)==[1,size(full),ndim])
        if (all(shape(dense)==[1,size(full)])) ok=ok .and. dense(1,index_)==1.0_rk .and. sum(dense)==1.0_rk
        if (all(shape(grid_grad)==[1,size(full),ndim])) ok=ok .and. agrees(grid_grad(1,index_,:),slope)
        unit_order=0
        if (ndim==2) then
            x=surface%cmp_Xg(point,side=[1])
            call surface%derivative_order_active(point,unit_order,first,local,side=[0,2])
            ok=ok .and. .not.surface%err%ok
        else
            x=volume%cmp_Xg(point,side=[1,-1])
            call volume%derivative_order_active(point,unit_order,first,local,side=[0,0,2])
            ok=ok .and. .not.volume%err%ok
        end if
        ok=ok .and. size(x)==0 .and. size(local)==0 .and. all(first==0)
        call ut%test(ti)%check(name="Rational tensor traces at every orthant: geometry, active and selected jets", &
            res=ok,expected=.true.,group="forcad_traces")
        ti=ti+1
    end subroutine

end module forcad_test_facade
