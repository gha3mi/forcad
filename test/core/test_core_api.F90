module test_core_api
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: diagnostic, rk, curve_t => curve, surface_t => surface, volume_t => volume, algebra, integration
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    integer, parameter, public :: api_checks = 99
    character(*), parameter :: geometry(3) = [character(7) :: 'Curve', 'Surface', 'Volume']
    public :: run_api_tests

#ifdef REAL32
    integer, parameter :: required_digits = 6
#elif REALXDP
    integer, parameter :: required_digits = 18
#elif REAL128
    integer, parameter :: required_digits = 33
#else
    integer, parameter :: required_digits = 15
#endif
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
            call ut%test(ti)%check(name=trim(geometry(rank_))//" point sensitivity, adjoint and gauge", &
                res=residual < 1.0e-8_rk,expected=.true.,group="core_api")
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
            call ut%test(ti)%check(name=trim(geometry(rank_))//" refinement includes log-weight variations", &
                res=residual < 1.0e-8_rk,expected=.true.,group="core_api")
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
        call ut%test(ti)%check(name=trim(patch(rank_))//" measure derivatives for controls and log weights", &
            res=measure_ok,expected=.true.,group="core_api")
        ti=ti+1
        call ut%test(ti)%check(name=trim(patch(rank_))//" physical gradient derivatives match design perturbations", &
            res=gradient_ok,expected=.true.,group="core_api")
        ti=ti+1
        call ut%test(ti)%check(name=trim(patch(rank_))//" raw Jacobian derivatives for local controls and weights", &
            res=jacobian_ok,expected=.true.,group="core_api")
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
        type(curve_t) :: curve
        type(surface_t) :: surface
        type(volume_t) :: volume
        real(rk), allocatable :: basis(:,:), point_basis(:), point_grad(:,:)
        real(rk) :: point_measure
        logical :: sample_point
        sample_point=present(point_dm).or.present(point_dw).or.present(point_gc).or.present(point_gw)
        sample_point=sample_point.or.present(point_jc).or.present(point_jw)
        select case (ndim)
        case (1)
            call curve%define(knots_u=[0.0_rk,u,1.0_rk],degree=2,points=xc,weights=w)
            call curve%ansatz_element(2,basis,grad,m,dmeasure_dXc=dm,dmeasure_dlogWc=dw,dgradient_dXc=gc, &
                dgradient_dlogWc=gw,dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
            if (sample_point) call curve%ansatz(2,3,point_basis,point_grad,point_measure,dmeasure_dXc=point_dm, &
                dmeasure_dlogWc=point_dw,dgradient_dXc=point_gc,dgradient_dlogWc=point_gw, &
                djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
            if (.not.curve%err%ok) error stop "Curve IGA sensitivity fixture failed"
        case (2)
            call surface%define(knots_u=u,knots_v=v,degree=[1,1],points=xc,weights=w)
            call surface%ansatz_element(2,basis,grad,m,dmeasure_dXc=dm,dmeasure_dlogWc=dw,dgradient_dXc=gc, &
                dgradient_dlogWc=gw,dXg_dXt=raw_j,djacobian_dXc=jc,djacobian_dlogWc=jw)
            if (sample_point) call surface%ansatz(2,4,point_basis,point_grad,point_measure,dmeasure_dXc=point_dm, &
                dmeasure_dlogWc=point_dw,dgradient_dXc=point_gc,dgradient_dlogWc=point_gw, &
                djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
            if (.not.surface%err%ok) error stop "Surface IGA sensitivity fixture failed"
        case (3)
            call volume%define(knots_u=u,knots_v=v,knots_w=v,degree=[1,1,1],points=xc,weights=w)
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
        type(curve_t) :: curve
        real(rk), parameter :: origin=2.0_rk**48, expected=0.5_rk/sqrt(3.0_rk)
        real(rk), allocatable :: r(:,:), grad(:,:,:), m(:), dw(:,:), single_r(:), single_grad(:,:), dm(:,:)
        real(rk), allocatable :: gc(:,:,:,:), gw(:,:,:), second(:), raw_j(:,:), jw(:,:,:), jc(:,:)
        real(rk), parameter :: line(2)=[0.0_rk,4.0_rk], weights(2)=[1.0_rk,2.0_rk**(-100)]
        real(rk) :: single_m, reference(2,2)
        integer :: direction, order
        logical :: ok

        ! On a unit segment, d(log w_1) changes the length density by 2u-1.
        call curve%define(points=reshape([origin,origin+1.0_rk],[2,1]))
        call curve%ansatz_element(1,r,grad,m,dmeasure_dlogWc=dw)
        ok=curve%err%ok.and.all(shape(dw)==[2,2])
        if (ok) ok=maxval(abs(dw-reshape([-expected,expected,expected,-expected],[2,2])))<1.0e-13_rk
        call curve%ansatz(1,2,single_r,single_grad,single_m,dmeasure_dXc=dm)
        ok=ok.and.curve%err%ok.and.all(shape(dm)==[2,1])
        if (ok) ok=maxval(abs(dm(:,1)-[-0.5_rk,0.5_rk]))<1.0e-13_rk
        call curve%define(points=reshape([-3.0_rk,2.0_rk],[2,1]),weights=[3.0_rk,7.0_rk])
        call curve%ansatz_element(1,r,grad,m,dmeasure_dlogWc=dw)
        reference=dw
        call curve%define(points=reshape([-2.0_rk,3.0_rk],[2,1]),weights=scale([3.0_rk,7.0_rk],400))
        call curve%ansatz_element(1,r,grad,m,dmeasure_dlogWc=dw)
        ok=ok.and.curve%err%ok.and.maxval(abs(dw-reference))<1.0e-13_rk
        call ut%test(ti)%check(name="Translated segment retains Gauss-point measure derivatives", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1
        ! g_1=-t/L and g_2=t/L on a rational segment. A unit normal displacement of
        ! the far endpoint rotates t by n/L, while changing either weight preserves both gradients.
        call curve%define(points=reshape([origin,origin+4.0_rk,origin,origin],[2,2]),weights=[3.0_rk,7.0_rk])
        call curve%ansatz(1,1,single_r,single_grad,single_m,dgradient_dXc=gc,dgradient_dlogWc=gw)
        ok=curve%err%ok.and.all(shape(gc)==[2,2,2,2]).and.all(shape(gw)==[2,2,2])
        if (ok) ok=all(abs(gc(:,2,2,2)-[-1.0_rk,1.0_rk]/16.0_rk)<1.0e-13_rk) &
            .and.all(abs(gc(:,1,2,2))<1.0e-13_rk).and.all(abs(gw)<1.0e-13_rk)
        call ut%test(ti)%check(name="Translated segment normal rotation and log-weight cancellation", &
            msg="A normal displacement rotates the tangent, but log-weight changes must leave both gradients unchanged.", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1
        ok=.true.
        do direction=-1,1,2
            if (direction==1) then
                call curve%define(points=reshape(line,[2,1]),weights=weights)
            else
                call curve%define(points=reshape(line(2:1:-1),[2,1]),weights=weights(2:1:-1))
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
        call ut%test(ti)%check(name="Tiny weight preserves gradients and log-weight derivatives", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1
    end subroutine check_translated_measure

    subroutine check_translated_integrals(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: surface
        type(volume_t) :: volume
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
            call surface%define(degree=[1,1],knots_u=u,knots_v=v,points=xc(:6,:)+shift*2.0_rk**44,weights=w(:6))
            call volume%define(degree=[1,1,1],knots_u=u,knots_v=v,knots_w=v,points=xc+shift*2.0_rk**44,weights=w)
            call surface%area(integral(1),quadrature_order=[3,2])
            call volume%volume(integral(2),quadrature_order=[3,2,3])
            elements=0.0_rk
            do ie=1,2
                call surface%ansatz_element(ie,basis,grad,measure,quadrature_order=[3,2])
                elements(1)=elements(1)+sum(measure)
                call volume%ansatz_element(ie,basis,grad,measure,quadrature_order=[3,2,3])
                elements(2)=elements(2)+sum(measure)
            end do
            if (shift==0) reference=elements
            ok=ok.and.[surface%err%ok,volume%err%ok].and.elements>0.0_rk &
                .and.abs(integral-elements)<1.0e-12_rk.and.abs(integral-reference)<1.0e-12_rk
        end do
        call ut%test(ti)%check(name="Translated rational surface area agrees with element quadrature", &
            res=ok(1),expected=.true.,group="core_api")
        call ut%test(ti+1)%check(name="Translated rational volume agrees with element quadrature", &
            res=ok(2),expected=.true.,group="core_api")
        ti=ti+2
    end subroutine check_translated_integrals

    subroutine check_singular_measure(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        type(surface_t) :: surface
        type(volume_t) :: volume
        type(diagnostic) :: err
        real(rk), allocatable :: r(:,:), grad(:,:,:), m(:), dw(:,:), dm(:,:,:), single_r(:), single_grad(:,:), single_dw(:)
        real(rk), allocatable :: gc(:,:,:,:,:), gw(:,:,:,:), single_gw(:,:,:)
        real(rk), allocatable :: jc(:,:,:), jw(:,:,:,:), point_jc(:,:), point_jw(:,:,:)
        real(rk) :: single_m, xc(12,3)
        integer :: a
        logical :: ok

        ! x=(u-1/2)^2 has a zero tangent at the middle of the three-point Gauss rule.
        call curve%define(points=reshape([0.25_rk,-0.25_rk,0.25_rk],[3,1]))
        call curve%ansatz(1,2,single_r,single_grad,single_m,diagnostic=err)
        ok=err%ok.and.single_m==0.0_rk
        call curve%ansatz(1,2,single_r,single_grad,single_m,diagnostic=err,djacobian_dXc=point_jc,djacobian_dlogWc=point_jw)
        ok=ok.and.err%ok.and.all(point_jc(:,1)==[-1.0_rk,0.0_rk,1.0_rk]).and.all(point_jw(1,1,:)==0.25_rk*point_jc(:,1))
        call curve%ansatz(1,2,single_r,single_grad,single_m,diagnostic=err,dmeasure_dlogWc=single_dw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.single_m==0.0_rk.and.all(single_dw==0.0_rk)
        call curve%ansatz_element(1,r,grad,m,diagnostic=err,dmeasure_dXc=dm,dmeasure_dlogWc=dw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(shape(dm)==[3,1,3]).and.all(shape(dw)==[3,3])
        ok=ok.and.all(r==0.0_rk).and.all(grad==0.0_rk).and.all(m==0.0_rk).and.all(dw==0.0_rk).and.all(dm==0.0_rk)
        call curve%ansatz_element(0,r,grad,m,diagnostic=err,dmeasure_dXc=dm,dmeasure_dlogWc=dw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.size(dm)==0.and.size(dw)==0.and.size(m)==0
        call curve%ansatz(1,2,single_r,single_grad,single_m,diagnostic=err,dgradient_dlogWc=single_gw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(single_gw==0.0_rk)
        call curve%ansatz_element(1,r,grad,m,diagnostic=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(shape(gc)==[3,1,3,1,3]).and.all(shape(gw)==[3,1,3,3])
        ok=ok.and.all(gc==0.0_rk).and.all(gw==0.0_rk).and.all(grad==0.0_rk).and.all(jc==0.0_rk).and.all(jw==0.0_rk)
        call curve%ansatz_element(0,r,grad,m,diagnostic=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.size(gc)==0.and.size(gw)==0.and.size(jc)==0.and.size(jw)==0
        ! At this stationary midpoint the compact control derivative exists; the log-weight derivative exceeds huge().
        call curve%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,0.0625_rk,0.0625_rk,0.0625_rk],degree=2, &
            points=reshape([0.0_rk,huge(1.0_rk)/2,0.0_rk],[3,1]))
        call curve%ansatz(1,1,single_r,single_grad,single_m,quadrature_order=1,diagnostic=err,djacobian_dXc=point_jc)
        ok=ok.and.err%ok.and.all(point_jc(:,1)==[-16.0_rk,0.0_rk,16.0_rk])
        call curve%ansatz(1,1,single_r,single_grad,single_m,quadrature_order=1,diagnostic=err,djacobian_dlogWc=point_jw)
        ok=ok.and..not.err%ok.and.curve%err%ok.and.all(point_jw==0.0_rk)
        ! Extrude the same fold along v and w. The first Gauss point succeeds before the second fails.
        do a=1,12
            xc(a,:)=[0.25_rk,real(mod((a-1)/3,2),rk),real((a-1)/6,rk)]
            if (mod(a,3)==2) xc(a,1)=-0.25_rk
        end do
        call surface%define(counts=[3,2],points=xc(:6,:2))
        call surface%ansatz_element(1,r,grad,m,diagnostic=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.surface%err%ok.and.all(shape(gc)==[6,2,6,2,6]).and.all(shape(gw)==[6,2,6,6])
        ok=ok.and.all(gc==0.0_rk).and.all(gw==0.0_rk).and.all(grad==0.0_rk).and.all(jc==0.0_rk).and.all(jw==0.0_rk)
        call volume%define(counts=[3,2,2],points=xc)
        call volume%ansatz_element(1,r,grad,m,diagnostic=err,dgradient_dXc=gc,dgradient_dlogWc=gw, &
            djacobian_dXc=jc,djacobian_dlogWc=jw)
        ok=ok.and..not.err%ok.and.volume%err%ok.and.all(shape(gc)==[12,3,12,3,12]).and.all(shape(gw)==[12,3,12,12])
        ok=ok.and.all(gc==0.0_rk).and.all(gw==0.0_rk).and.all(grad==0.0_rk).and.all(jc==0.0_rk).and.all(jw==0.0_rk)
        call ut%test(ti)%check(name="Singular derivatives clear output and report to the caller", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1
    end subroutine check_singular_measure

    subroutine check_refinement_range(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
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
        call curve%define(points=controls,weights=weights)
        call curve%insert_knots([0.5_rk],[1])
        correct=correct .and. .not.curve%err%ok
        call curve%err%reset()
        correct=correct .and. all(curve%control_points()==controls) .and. all(curve%stored_weights()==weights)
        call ut%test(ti)%check(name="Refinement preserves wide-range homogeneous controls", &
            res=correct,expected=.true.,group="core_api")
        ti=ti+1
    end subroutine check_refinement_range

    subroutine check_frames(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume_t) :: volume
        type(surface_t) :: plane
        type(diagnostic) :: err
        real(rk) :: jacobian(3,3), frame(3,3), q(3,3), measure, controls(8,3)
        real(rk), allocatable :: basis(:,:), gradient(:,:,:), dv(:), gw(:,:,:,:), raw_jacobian(:,:,:)
        real(rk) :: corners(4,4)
        logical :: inverted, valid, extreme_valid
        integer :: a, b, c
        valid = abs(algebra%scaled_norm([1.0e-200_rk,1.0e-200_rk])/1.0e-200_rk-sqrt(2.0_rk)) < 1.0e-12_rk
        valid = valid .and. abs(algebra%scaled_norm([1.0e200_rk,1.0e200_rk])/1.0e200_rk-sqrt(2.0_rk)) < 1.0e-12_rk
        call ut%test(ti)%check(name="Norm preserves tiny and huge finite coordinate scales", &
            res=valid,expected=.true.,group="core_api")
        ti = ti+1
        jacobian = 0.0_rk
        jacobian(1,1) = 1.0e200_rk
        jacobian(2,2) = 1.0e200_rk
        jacobian(3,3) = 1.0e-200_rk
        call integration%jacobian_frame(jacobian,frame,measure,inverted,valid)
        valid = valid .and. all(ieee_is_finite(frame)) .and. .not. inverted
        valid = valid .and. abs(measure/1.0e200_rk-1.0_rk) < 1.0e-12_rk
        valid = valid .and. abs(frame(3,3)/1.0e200_rk-1.0_rk) < 1.0e-12_rk
        extreme_valid = valid
        jacobian = reshape([1.5e308_rk,1.5e308_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk, &
            0.0_rk,0.0_rk,1.0_rk],[3,3])
        jacobian(2,2) = 1.5_rk / jacobian(1,1)
        call integration%jacobian_frame(jacobian,frame,measure,inverted,valid)
        valid = valid .and. extreme_valid .and. all(ieee_is_finite(frame)) .and. .not. inverted
        valid = valid .and. abs(measure-1.5_rk) < 1.0e-12_rk
        call ut%test(ti)%check(name="Physical frame avoids intermediate scale overflow", &
            res=valid,expected=.true.,group="core_api")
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
        call volume%define(counts=[2,2,2],points=controls)
        call volume%ansatz_element(1,basis,gradient,dv,quadrature_order=[1,1,1],diagnostic=err)
        valid = err%ok .and. all(ieee_is_finite(gradient))
        call volume%ansatz_element(1,basis,gradient,dv,quadrature_order=[1,1,1],strict=.true.,diagnostic=err)
        valid = valid .and. .not. err%ok .and. volume%err%ok
        call ut%test(ti)%check(name="Near-parallel inverted volume is rejected in strict mode", &
            res=valid,expected=.true.,group="core_api")
        ti = ti+1
        ! On an affine parallelogram all controls lie in the tangent plane. At its
        ! midpoint, d g_1 / d log(w_1) = g_1 / 4, independently of either axis length.
        do a=1,4
            corners(a,:)=scale(real(mod(a-1,2)*[1,3,0,0],rk),300) + scale(real(((a-1)/2)*[0,0,5,11],rk),-285)
        end do
        call plane%define(counts=[2,2],points=corners)
        call plane%ansatz_element(1,basis,gradient,dv,quadrature_order=[1,1],dgradient_dlogWc=gw,diagnostic=err)
        valid=err%ok
        if (valid) valid=all(abs(gw(1,:,1,1)/gradient(1,:,1)-0.25_rk)<1.0e-12_rk)
        ! At any parameter (u,v), the same corner gives u*v*g_1. At Gauss point 2, u*v=1/6.
        call plane%ansatz_element(1,basis,gradient,dv,quadrature_order=[2,2],dXg_dXt=raw_jacobian,dgradient_dlogWc=gw, &
            diagnostic=err)
        valid=valid.and.err%ok
        if (valid) valid=all(raw_jacobian(:2,2,2)==0.0_rk) &
            .and.all(abs(gw(1,:,1,2)/gradient(1,:,2)-1.0_rk/6.0_rk)<1.0e-12_rk)
        call ut%test(ti)%check(name="Log-weight gradient on a tilted plane with unequal scales", &
            res=valid,expected=.true.,group="core_api")
        ti=ti+1
    end subroutine check_frames

    subroutine evaluate(rank_, controls, weights, x, basis, bs, refined, parameter)
        integer, intent(in) :: rank_
        real(rk), intent(in) :: controls(:,:), weights(:)
        real(rk), allocatable, intent(out) :: x(:)
        real(rk), allocatable, intent(out), optional :: basis(:), bs(:,:), refined(:,:)
        real(rk), intent(in), optional :: parameter
        real(rk) :: xi(3)
        type(curve_t) :: curve
        type(surface_t) :: surface
        type(volume_t) :: volume
        xi=[0.37_rk,0.61_rk,0.29_rk]
        if(present(parameter)) xi=parameter
        select case (rank_)
        case (1)
            call curve%define(points=0.0_rk*controls)
            call curve%set_control_points(points=controls)
            call curve%set_weights(weights=weights)
            x = curve%evaluate(xi(1))
            if (present(basis)) call curve%basis(parameters=xi(1),Tgc=basis)
            if (present(refined)) then
                call curve%insert_knots([0.43_rk],[1],scalar_map=bs)
                refined = curve%control_points()
            end if
            if (.not. curve%err%ok) error stop "Sensitivity curve fixture failed"
        case (2)
            call surface%define(counts=[2,2],points=0.0_rk*controls)
            call surface%set_control_points(points=controls)
            call surface%set_weights(weights=weights)
            x = surface%evaluate(xi(:2))
            if (present(basis)) call surface%basis(parameters=xi(:2),Tgc=basis)
            if (present(refined)) then
                call surface%insert_knots(direction=1,knots=[0.43_rk],multiplicity=[1],scalar_map=bs)
                refined = surface%control_points()
            end if
            if (.not. surface%err%ok) error stop "Sensitivity surface fixture failed"
        case (3)
            call volume%define(counts=[2,2,2],points=0.0_rk*controls)
            call volume%set_control_points(points=controls)
            call volume%set_weights(weights=weights)
            x = volume%evaluate(xi)
            if (present(basis)) call volume%basis(parameters=xi,Tgc=basis)
            if (present(refined)) then
                call volume%insert_knots(direction=1,knots=[0.43_rk],multiplicity=[1],scalar_map=bs)
                refined = volume%control_points()
            end if
            if (.not. volume%err%ok) error stop "Sensitivity volume fixture failed"
        case default
            error stop "Invalid test rank"
        end select
    end subroutine evaluate

    subroutine check_transforms(ut,ti)
        use forcad_core, only: mesh_t => mesh
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_overflow,ieee_set_flag
        use forcad_core, only: multipatch_volume, model_t => model
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(volume_t) :: solid,member
        type(multipatch_volume) :: connected
        type(model_t) :: design
        real(rk),parameter :: eye(3,3)=reshape([1,0,0,0,1,0,0,0,1],[3,3]),z(3)=[0,0,5]
        real(rk),allocatable :: before(:,:),samples(:,:),after(:,:)
        real(rk) :: matrix(3,3),nan
        integer :: i,id
        logical :: ok,accepted
        type(mesh_t) :: snapshot,baseline

        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        call edge%define(points=reshape([0.0_rk,1.0_rk,2.0_rk,3.0_rk],[2,2]))
        call edge%sample(counts=4)
        before=edge%control_points()
        samples=edge%samples()
        call edge%transform(offset=[1.0_rk])
        ok=edge%err%get_code()==1014.and.edge%err%get_location()=='transform'
        call edge%err%reset()
        call edge%transform(angles=[0.0_rk, nan, 0.0_rk] * (acos(-1.0_rk)/180.0_rk))
        ok=ok.and.edge%err%get_code()==1019.and.edge%err%get_location()=='transform'
        call edge%err%reset()
        call ut%test(ti)%check(name='Short moves and nonfinite rotations leave controls and samples',group='core_api', &
            msg="Reject insufficient translations and nonfinite rotations before changing controls or cached samples.", &
            res=ok.and.all(before==edge%control_points()).and.all(samples==edge%samples()),expected=.true.)
        ti=ti+1
        call edge%transform(eye,[1.0_rk,0.0_rk,0.0_rk],spatial=.true.)
        ok=edge%err%ok.and.size(edge%control_points(),2)==2
        call edge%transform(eye,z,spatial=.true.)
        after=edge%samples()
        call ut%test(ti)%check(name='Planar moves keep XY until a spatial move needs Z',group='core_api', &
            res=ok.and.size(after,2)==3.and.all(after(:,3)==5).and.all(after(:,1)==samples(:,1)+1),expected=.true.)
        ti=ti+1
        call face%rectangle([1.0_rk,1.0_rk],[2,2])
        call solid%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call edge%transform(eye,pivot=z(:2))
        call face%transform(eye,pivot=z(:2),spatial=.true.)
        call solid%transform(eye,pivot=z(:2))
        call ut%test(ti)%check(name='All ranks share the pivot dimension diagnostic',group='core_api', &
            res=edge%err%get_code()==1015.and.face%err%get_code()==1015.and.solid%err%get_code()==1015,expected=.true.)
        ti=ti+1
        call solid%err%reset()
        matrix=eye
        matrix(1,1)=nan
        call solid%transform(matrix)
        ok=solid%err%get_code()==1016
        call solid%err%reset()
        call solid%transform(eye,offset=[nan,0.0_rk,0.0_rk])
        ok=ok.and.solid%err%get_code()==1017
        call solid%err%reset()
        call solid%transform(eye,pivot=[0.0_rk,nan,0.0_rk])
        call ut%test(ti)%check(name='Distinct nonfinite matrix, shift and pivot diagnostics',group='core_api', &
            res=ok.and.solid%err%get_code()==1018,expected=.true.)
        ti=ti+1
        call solid%err%reset()
        do i=1,2
            call connected%add_patch(solid,id)
            call solid%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
        end do
        call connected%connect(1,'u_max',2,'u_min',0)
        call connected%sample(counts=[4,3,2])
        call baseline%from_samples(connected,accepted)
        call ut%test(ti)%check(name="Connected samples produce a valid mesh", group="core_api", &
            res=accepted, expected=.true.)
        ti = ti + 1
        if (.not. accepted) return
        member=connected%patch(1)
        before=member%control_points()
        samples=member%samples()
        matrix=eye
        matrix(1,1)=huge(1.0_rk)*0.75_rk
        call connected%transform(matrix)
        call ieee_set_flag(ieee_overflow,.false.)
        ok=connected%err%get_code()==1021.and.connected%err%get_category()=='geometry'
        call connected%err%reset()
        member=connected%patch(1)
        call snapshot%from_samples(connected,accepted)
        ok=ok.and.accepted
        if(ok)ok=all(shape(snapshot%cells)==shape(baseline%cells)).and.all(shape(snapshot%points)==shape(baseline%points))
        if(ok)ok=all(snapshot%cells==baseline%cells).and.all(snapshot%points==baseline%points)
        call ut%test(ti)%check(name='Overflow on patch two preserves both patches and shared mesh',group='core_api', &
            res=ok.and.connected%is_valid().and.all(before==member%control_points()).and.all(samples==member%samples()), &
            expected=.true.)
        ti=ti+1
        matrix=eye
        matrix(2,2)=0
        call connected%transform(matrix,invertible=.true.)
        ok=connected%err%get_code()==1024
        call connected%err%reset()
        matrix(2,2)=-1
        call connected%transform(matrix,z,pivot=[0.0_rk,1.0_rk,0.0_rk],invertible=.true.)
        member=connected%patch(1)
        after=member%samples()
        call ut%test(ti)%check(name='Pivoted reflection and translation after a singular map', &
            group='core_api',res=ok.and.connected%is_valid().and.all(after(:,2)==2-samples(:,2)).and. &
            all(after(:,3)==samples(:,3)+5),expected=.true.)
        ti=ti+1
        call snapshot%from_samples(connected,accepted)
        ok=accepted
        if(ok)ok=all(shape(snapshot%cells)==shape(baseline%cells)).and.all(shape(snapshot%points)==shape(baseline%points))
        if(ok)then
            baseline%points(:,2)=2-baseline%points(:,2)
            baseline%points(:,3)=baseline%points(:,3)+5
            ok=all(snapshot%cells==baseline%cells).and.all(snapshot%points==baseline%points)
        end if
        call ut%test(ti)%check(name='Mapped hexes preserve shared IDs and exact coordinates', &
            group='core_api',res=ok,expected=.true.)
        ti=ti+1
        matrix(2,2)=0
        call solid%transform(matrix)
        after=solid%control_points()
        call ut%test(ti)%check(name='The general affine API still supports projection',group='core_api', &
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
        call ut%test(ti)%check(name='Parametric transforms report axis and rank errors before retry', &
            group='core_api',res=ok.and.design%err%ok,expected=.true.)
        ti=ti+1
    end subroutine check_transforms

    subroutine check_constructor_shapes(ut,ti)
        use forcad_core, only: splines
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(volume_t) :: solid
        type(diagnostic) :: issue
        real(rk),parameter :: k(4)=[0,0,1,1],open(4)=[0,1,2,3],nodes(2)=[0,1]
        real(rk) :: xyz(8,3),weights(8),sample(3)
        integer :: i,p(3),nc(3)
        logical :: ok

        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
            weights(i+1)=1.0_rk+real(i,rk)/8
        end do
        call edge%define(k,xyz(:2,:),weights(:2))
        call face%define(k,k,xyz(:4,:),weights(:4))
        call solid%define(k,k,k,xyz,weights)
        call ut%test(ti)%check(name=' mixed traces use boundary weights and normal derivatives',group='core_api', &
            res=edge%degree()==1.and.all(face%control_count()==2).and.all(solid%degree()==1).and. &
            edge%is_valid().and.face%is_valid().and.solid%is_valid(),expected=.true.)
        ti=ti+1
        sample=solid%evaluate([mid,mid,mid])
        call solid%define(k,k,k,xyz,weights,degree=[1,1,1,0],wrap_parameters=[.false.,.false.,.false.,.true.])
        call ut%test(ti)%check(name='Padded inputs agree for explicit and inferred axes',group='core_api', &
            res=solid%err%ok.and.all(solid%evaluate([mid,mid,mid])==sample),expected=.true.)
        ti=ti+1
        call face%define(open,open,xyz(:6,:))
        call splines%infer_knot_shape(open,open,nodes,6,p,nc,ok,issue)
        call ut%test(ti)%check(name='Ambiguity is distinct from impossible dimensions',group='core_api', &
            res=face%err%get_code()==1138.and..not.ok.and.issue%get_code()==1138.and.issue%get_category()=='parameterization'.and. &
            issue%get_location()=='define'.and.issue%has_error().and.len_trim(issue%get_suggestion())>0,expected=.true.)
        ti=ti+1
        call face%err%reset()
        ok=all(face%control_count()==2).and.all(face%control_points()==xyz(:4,:))
        call face%define(open,open,xyz(:6,:),degree=[0,1])
        call ut%test(ti)%check(name='Ambiguous input preserves the patch for an explicit degree retry',group='core_api', &
            res=ok.and.face%err%ok.and.all(face%control_count()==[3,2]),expected=.true.)
        ti=ti+1
        call solid%define(open,k,k,xyz)
        call ut%test(ti)%check(name='A unique fallback infers a non-clamped direction',group='core_api', &
            res=solid%err%ok.and.all(solid%degree()==1),expected=.true.)
        ti=ti+1
        call face%define(k,k,xyz(:3,:))
        call solid%define(k,k,k,xyz(:7,:),degree=[1,1,1])
        call ut%test(ti)%check(name='Inference and control count errors suggest distinct fixes',group='core_api', &
            res=face%err%get_code()==1139.and.solid%err%get_code()==1012,expected=.true.)
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call face%define([0.0_rk,1.0_rk,mid,1.0_rk],k,xyz(:4,:))
        call solid%define(k,k,k,xyz,wrap_parameters=[.true.])
        call ut%test(ti)%check(name='Inference checks knot order and wrapping before slicing',group='core_api', &
            res=face%err%get_code()==1104.and.solid%err%get_code()==1141,expected=.true.)
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call face%define(k,k,xyz(:4,:),degree=[1])
        call solid%define(counts=[2,2],points=xyz)
        call ut%test(ti)%check(name='Short degree and count arrays are rejected before indexing',group='core_api', &
            res=face%err%get_code()==1140.and.solid%err%get_code()==1009,expected=.true.)
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call edge%define(degree=-huge(1),counts=2,points=xyz(:2,:))
        call face%define(counts=[65537,65537],points=xyz)
        call solid%define(degree=[1,1,1],counts=[65536,65536,2],points=xyz)
        call ut%test(ti)%check(name='Generation rejects invalid degrees and tensor size overflow',group='core_api', &
            res=edge%err%get_code()==1101.and.face%err%get_code()==1011.and.solid%err%get_code()==1011,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call edge%define(nodes,huge(1),[-1,-1])
        call face%define(nodes,nodes,[1,1],[-1],[-1,-1])
        call solid%define(nodes,nodes,nodes,[1,1,1],[-1,-1],[-1,-1],[-huge(1),-1])
        call ut%test(ti)%check(name='Invalid break lengths, repetition overflow and continuity',group='core_api', &
            res=edge%err%get_code()==1142.and.face%err%get_code()==1143.and.solid%err%get_code()==1144.and. &
            size(splines%knot_vector(nodes,huge(1),[-1,-1]))==0,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call edge%define(nodes,100000000,[-1,-1],xyz(:2,:))
        call face%define(nodes,nodes,[65535,65535],[-1,-1],[-1,-1])
        call solid%define(nodes,nodes,[0.0_rk,0.0_rk,1.0_rk],[1,1,1],[-1,-1],[-1,-1],[-1,1,-1])
        call ut%test(ti)%check(name='Check rows, products and missing nodes before expanding breaks',group='core_api', &
            res=edge%err%get_code()==1012.and.face%err%get_code()==1011.and.solid%err%get_code()==1145,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call edge%define([0.0_rk,mid,1.0_rk],2,[0,-1,1])
        call ut%test(ti)%check(name='Interior repetitions can collapse the active interval',group='core_api', &
            res=edge%err%get_code()==1106,expected=.true.)
        ti=ti+1
        call edge%err%reset()
        call edge%define(nodes,1,[-1,-1],xyz(:2,:),weights(:2))
        call face%define(counts=[2,2],points=xyz(:4,:),weights=weights(:4))
        call solid%define(degree=[1,1,1],counts=[2,2,2],points=xyz,weights=weights)
        call ut%test(ti)%check(name='Generated spaces retain rational weights after retry',group='core_api', &
            res=edge%err%ok.and.face%err%ok.and.solid%err%ok.and.all(edge%stored_weights()==weights(:2)).and. &
            all(face%stored_weights()==weights(:4)).and.all(solid%evaluate([mid,mid,mid])==sample),expected=.true.)
        ti=ti+1
    end subroutine check_constructor_shapes

    subroutine check_degree_edits(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(volume_t) :: solid
        type(diagnostic) :: issue
        real(rk), allocatable :: map(:,:),point(:)
        real(rk) :: xyz(8,3),weights(8),bound,nearby
        real(rk), parameter :: xi(3)=[0.17_rk,0.42_rk,0.89_rk], tol=1.0e-11_rk
        integer :: i,accepted
        logical :: ok

        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
            weights(i+1)=1.0_rk+real(i,rk)/8
        end do
        call edge%define(points=xyz(:2,:))
        call face%define(counts=[2,2],points=xyz(:4,:),weights=weights(:4))
        call solid%define(counts=[2,2,2],points=xyz,weights=weights)
        call edge%elevate_degree(-1)
        call face%elevate_degree(1,-1)
        call solid%elevate_degree(2,-1)
        call ut%test(ti)%check(name='All ranks report the same negative degree increment', &
            res=edge%err%get_code()==1126.and.face%err%get_code()==1126.and.solid%err%get_code()==1126, &
            expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call face%refine(3,2)
        call solid%reduce_degree(0,1,tol,diagnostic=issue)
        call ut%test(ti)%check(name='Invalid axes fail before knot access', &
            res=face%err%get_code()==1121.and.issue%get_code()==1121.and.issue%get_location()=='reduce_degree', &
            expected=.true.,group='core_api')
        ti=ti+1
        call face%err%reset()
        call solid%err%reset()
        call edge%elevate_degree(huge(1))
        call face%refine(1,huge(1))
        call solid%refine(3,shiftr(huge(1),1)+1)
        call ut%test(ti)%check(name='Refinement checks knot and tensor sizes before allocation', &
            res=edge%err%get_code()==1123.and.face%err%get_code()==1123.and.solid%err%get_code()==1123, &
            expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        point=solid%evaluate(xi)
        call solid%refine(3,3,1,scalar_map=map)
        ok=solid%err%ok.and.all(solid%control_count()==[2,2,5]).and.all(solid%degree()==[1,1,2])
        if (ok) ok=maxval(abs(solid%evaluate(xi)-point))<tol.and.maxval(abs(solid%control_points()-matmul(map,xyz)))<tol
        call ut%test(ti)%check(name='Rational volume refinement composes elevation and span maps', &
            res=ok,expected=.true.,group='core_api')
        ti=ti+1
        point=face%evaluate(xi(:2))
        call face%refine(2,2)
        call face%refine(2,1,1)
        call ut%test(ti)%check(name='Subdivision and elevation preserve rational surface shape', &
            res=face%err%ok.and.face%control_count(2)==5.and.maxval(abs(face%evaluate(xi(:2))-point))<tol,expected=.true., &
            group='core_api')
        ti=ti+1
        call edge%elevate_degree(1)
        call edge%reduce_degree(2,tol,accepted,bound,issue)
        call ut%test(ti)%check(name='Reduction reports accepted prefix and tolerance separately', &
            res=edge%err%ok.and.accepted==1.and.bound<=tol.and.issue%has_warning().and.issue%get_code()==1136.and. &
            edge%degree()==1,expected=.true.,group='core_api')
        ti=ti+1
        call edge%reduce_degree(1,0.0_rk,accepted,bound,issue)
        ok=accepted==0.and.bound==0.0_rk.and.edge%err%ok.and.issue%get_code()==1136
        call edge%reduce_degree(0,tol,accepted,bound,issue)
        call ut%test(ti)%check(name='Failed reduction preserves the net and retry clears the notice', &
            res=ok.and.issue%ok.and.maxval(abs(edge%control_points()-xyz(:2,:)))<tol,expected=.true.,group='core_api')
        ti=ti+1
        call edge%reduce_degree(2,tol,diagnostic=issue)
        ok=issue%get_code()==1132.and.issue%has_error()
        call face%reduce_degree(1,1,-1.0_rk,diagnostic=issue)
        call ut%test(ti)%check(name='Excessive decrements and negative budgets have distinct causes', &
            res=ok.and.issue%get_code()==1133.and.issue%has_error(),expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        nearby=nearest(mid,1.0_rk)
        call edge%define(knots_u=[0.0_rk,0.0_rk,mid,nearby,1.0_rk,1.0_rk],points=xyz(:4,:),degree=1)
        call edge%refine(2,1)
        ok=edge%err%get_code()==1125
        call edge%err%reset()
        call ut%test(ti)%check(name='Unrepresentable midpoint preserves initial degree and knots', &
            res=ok.and.edge%degree()==1.and.edge%control_count()==4,expected=.true.,group='core_api')
        ti=ti+1
    end subroutine check_degree_edits

    subroutine check_knot_edits(ut,ti)
        use forcad_core, only: splines
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: edge,part
        type(surface_t) :: face,first,last
        type(volume_t) :: solid,a,b
        real(rk) :: xyz(2,3),values(6)
        type(diagnostic) :: issue
        real(rk), allocatable :: controls(:,:),weights(:)
        logical :: changed,ok

        xyz=0.0_rk
        xyz(2,1)=1.0_rk
        values=knots
        values(3)=0.75_rk
        call splines%check_knot_vector(values,4,1,ok,issue)
        call ut%test(ti)%check(name='Boolean and diagnostic checks both reject decreasing knots', &
            res=.not.ok.and..not.splines%valid_knot_vector(values,4,1).and.issue%get_code()==1104.and. &
            issue%get_location()=='define',expected=.true.,group='core_api')
        ti=ti+1
        call issue%reset()
        values=[-1.0_rk,0.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk]
        call splines%check_knot_vector(values(:4),2,1,ok,issue)
        call ut%test(ti)%check(name='A nonclamped vector needs a nonempty active interval', &
            res=.not.ok.and.issue%get_code()==1106,expected=.true.,group='core_api')
        ti=ti+1
        call edge%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,1.0_rk],points=xyz,degree=1)
        call ut%test(ti)%check(name='The constructor reports excessive knot multiplicity', &
            res=edge%err%get_code()==1105.and.edge%err%get_category()=='parameterization',expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        call edge%define(points=xyz,weights=[1.0_rk,2.0_rk])
        call face%extrude(edge,[0.0_rk,1.0_rk,0.0_rk])
        call solid%extrude(face,[0.0_rk,0.0_rk,1.0_rk])
        call edge%insert_knots([mid],[huge(1)])
        call ut%test(ti)%check(name='Insertion rejects knot multiplicity overflow', &
            res=edge%err%get_code()==1118.and.edge%err%get_location()=='insert_knots',expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        call edge%insert_knots([mid],[2])
        call face%insert_knots(2,[mid],[2])
        call solid%insert_knots(3,[mid],[2])
        call solid%sample(counts=[3, 3, 3])
        controls=solid%control_points()
        weights=solid%stored_weights()
        call solid%set_knots(3,knots,changed)
        part=edge%reparameterize(1.0_rk,nearest(1.0_rk,1.0_rk))
        call ut%test(ti)%check(name='A collapsed mapped knot span has a distinct range diagnostic', &
            res=part%err%get_code()==1116.and.part%err%get_location()=='reparameterize'.and. &
            all(edge%knots()==knots),expected=.true.,group='core_api')
        ti=ti+1
        call ut%test(ti)%check(name='Unchanged knots preserve the sampled volume', &
            res=solid%err%ok.and..not.changed.and.size(solid%samples(),1)==27,expected=.true.,group='core_api')
        ti=ti+1
        values=knots
        values(3)=0.25_rk
        call edge%set_knots(values)
        call face%set_knots(2,values)
        call solid%set_knots(3,values,changed)
        ok=edge%err%get_code()==1110.and.face%err%get_code()==1110.and.solid%err%get_code()==1110
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call ut%test(ti)%check(name='Splitting a repeated group leaves all three ranks unchanged', &
            res=ok.and..not.changed.and.all(edge%knots()==knots).and.all(face%knots(2)==knots).and. &
            all(solid%knots(3)==knots).and.size(solid%samples(),1)==27,expected=.true.,group='core_api')
        ti=ti+1
        values(4)=0.25_rk
        call edge%set_knots(values)
        call face%set_knots(2,values)
        call solid%set_knots(3,values,changed)
        call ut%test(ti)%check(name='Retry moves the entire group and preserves rational controls', &
            res=changed.and.all(edge%knots()==values).and.all(face%knots(2)==values).and.all(solid%knots(3)==values).and. &
            all(solid%control_points()==controls).and.all(solid%stored_weights()==weights).and.size(solid%samples())==0, &
            expected=.true.,group='core_api')
        ti=ti+1
        a=solid%reverse(3)
        values(3:4)=0.75_rk
        call ut%test(ti)%check(name='Reversal maps the moved knot group in the selected direction', &
            res=a%err%ok.and.all(a%knots(3)==values),expected=.true.,group='core_api')
        ti=ti+1
        values(1)=-1.0_rk
        call edge%set_knots(values)
        values(1)=ieee_value(0.0_rk,ieee_quiet_nan)
        call face%set_knots(2,values)
        call solid%set_knots(4,values)
        call ut%test(ti)%check(name='Knot edits distinguish endpoint, finiteness and direction errors', &
            res=edge%err%get_code()==1109.and.face%err%get_code()==1103.and.solid%err%get_code()==1121, &
            expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        call face%err%reset()
        call solid%err%reset()
        call face%split(1,0.0_rk,first,last)
        call solid%split(3,1.0_rk,a,b)
        call ut%test(ti)%check(name='Endpoint splits return the same cause on both outputs', &
            res=first%err%get_code()==1113.and.last%err%get_code()==1113.and.a%err%get_code()==1113.and. &
            b%err%get_code()==1113.and.b%err%get_location()=='split',expected=.true.,group='core_api')
        ti=ti+1
        part=edge%restrict(-mid,mid)
        first=face%reparameterize(1,1.0_rk,0.0_rk)
        b=solid%restrict(3,values(1),mid)
        call ut%test(ti)%check(name='Invalid intervals identify the public operation and cause', &
            res=part%err%get_code()==1115.and.first%err%get_code()==1114.and.first%err%get_location()=='reparameterize'.and. &
            b%err%get_code()==1114.and.b%err%get_category()=='parameterization'.and.len_trim(b%err%get_suggestion())>0, &
            expected=.true.,group='core_api')
        ti=ti+1
    end subroutine check_knot_edits

    subroutine check_control_edits(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(volume_t) :: solid
        real(rk) :: xyz(2,3),weights(8),nan,inf
        real(rk), allocatable :: samples(:,:),bad(:,:)
        logical :: ok,changed

        xyz=0.0_rk
        xyz(2,1)=1.0_rk
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        inf=ieee_value(0.0_rk,ieee_positive_inf)
        call edge%define(points=xyz)
        call face%extrude(edge,[0.0_rk,1.0_rk,0.0_rk])
        call solid%extrude(face,[0.0_rk,0.0_rk,1.0_rk])
        call edge%sample(counts=3)
        call face%sample(counts=[3, 3])
        call solid%sample(counts=[3, 3, 3])
        samples=solid%samples()
        weights=1.0_rk
        call edge%set_weights(1.0_rk,1)
        call face%set_weights(weights(:4))
        call solid%set_control_points(solid%control_points())
        call solid%set_control_points(solid%control_points(2,1),2,1)
        call solid%set_weights(weights,changed=changed)
        call ut%test(ti)%check(name='Identical edits retain implicit weights and physical samples', &
            res=.not.changed.and.size(edge%stored_weights())==0.and.size(edge%samples(),1)==3.and.size(face%samples(),1)==9.and. &
            size(solid%samples(),1)==27,expected=.true.,group='core_api')
        ti=ti+1

        call edge%set_weights(nan,0)
        call face%set_weights(1.0_rk,5)
        call solid%set_weights(1.0_rk,-1)
        call check_issue('Invalid indices take precedence over values',1001,'set_weights')
        call edge%set_weights(weights(:0))
        call face%set_weights(weights)
        call solid%set_weights(weights(:7))
        call check_issue('A mismatched vector has a distinct weight count diagnostic',1002,'set_weights')
        call edge%set_control_points(1.0_rk,0,1)
        call face%set_control_points(1.0_rk,5,1)
        call solid%set_control_points(1.0_rk,9,1)
        call check_issue('A missing control point has its own diagnostic',1004,'set_control_points')
        call edge%set_control_points(1.0_rk,1,0)
        call face%set_control_points(1.0_rk,1,4)
        call solid%set_control_points(1.0_rk,1,4)
        call check_issue('A missing coordinate direction has its own diagnostic',1005,'set_control_points')
        call edge%set_control_points(xyz(:1,:))
        call face%set_control_points(xyz)
        call solid%set_control_points(xyz)
        call check_issue('Coordinate replacements must match the control net',1008,'set_control_points')
        weights(8)=nan
        call edge%set_weights(inf,1)
        call face%set_weights(-1.0_rk,1)
        call solid%set_weights(weights)
        call check_issue('Scalar and bulk edits reject invalid weights across ranks',1003,'set_weights')
        call edge%set_control_points(nan,1,1)
        call face%set_control_points(inf,1,1)
        bad=solid%control_points()
        bad(8,3)=nan
        call solid%set_control_points(bad)
        call check_issue('Scalar and bulk edits reject invalid coordinates across ranks',1007,'set_control_points')
        ok=size(solid%samples(),1)==27.and.size(edge%samples(),1)==3.and.size(face%samples(),1)==9
        if(ok)ok=all(solid%samples()==samples).and.size(edge%stored_weights())==0
        call ut%test(ti)%check(name='Rejected edits retain the sampled geometry through reset', &
            res=ok,expected=.true.,group='core_api')
        ti=ti+1

        weights=2.0_rk
        call solid%set_weights(weights,changed=changed)
        ok=changed.and.solid%err%ok.and..not.solid%is_rational().and.size(solid%samples())==0
        call solid%sample()
        call solid%set_weights(weights)
        call solid%set_weights(2.0_rk,8)
        ok=ok.and.size(solid%samples(),1)==27.and.all(solid%stored_weights()==weights)
        call solid%set_weights(nearest(2.0_rk,1.0_rk),8)
        ok=ok.and.solid%is_rational().and.size(solid%samples())==0
        call solid%set_weights(2.0_rk,8)
        ok=ok.and..not.solid%is_rational()
        weights(1)=nearest(2.0_rk,1.0_rk)
        call solid%set_weights(weights)
        ok=ok.and.solid%is_rational()
        call solid%set_weights(2.0_rk,1)
        call ut%test(ti)%check(name='Edits at both vector ends preserve exact weight classification', &
            res=ok.and..not.solid%is_rational().and.solid%is_valid(),expected=.true.,group='core_api')
        ti=ti+1
        call solid%sample()
        weights=2.0_rk
        weights(2)=3.0_rk
        weights(7)=nan
        call solid%set_weights(weights,changed=changed)
        ok=.not.changed.and.solid%err%get_code()==1003
        call solid%err%reset()
        call ut%test(ti)%check(name='Invalid interior edits preserve every weight and sample', &
            res=ok.and.all(solid%stored_weights()==2.0_rk).and.size(solid%samples(),1)==27,expected=.true.,group='core_api')
        ti=ti+1
        call edge%define(points=xyz(:0,:))
        call ut%test(ti)%check(name='Empty coordinates are rejected before replacing the curve', &
            res=edge%err%get_code()==1006.and.edge%err%get_location()=='define',expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        xyz(2,1)=inf
        call edge%define(points=xyz)
        call ut%test(ti)%check(name='Nonfinite coordinates share a cause in definition and edits', &
            res=edge%err%get_code()==1007.and.edge%err%get_location()=='define',expected=.true.,group='core_api')
        ti=ti+1
        call edge%err%reset()
        xyz(2,1)=1.0_rk
        call edge%define(points=xyz,weights=[1.0_rk,0.0_rk])
        call ut%test(ti)%check(name='Weight errors share a cause but identify definition or edit', &
            res=edge%err%get_code()==1003.and.edge%err%get_location()=='define',expected=.true.,group='core_api')
        ti=ti+1

    contains
        subroutine check_issue(label,code,location)
            character(*), intent(in) :: label,location
            integer, intent(in) :: code
            type(diagnostic) :: issues(3)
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
            call ut%test(ti)%check(name=label,res=ok,expected=.true.,group='core_api')
            ti=ti+1
            call edge%err%reset()
            call face%err%reset()
            call solid%err%reset()
        end subroutine check_issue
    end subroutine check_control_edits

    subroutine check_public_workflow(ut,ti)
        use forcad_core, only: frame_t => frame, transform, mesh
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(curve_t) :: profile
        type(surface_t) :: face
        type(volume_t) :: solid
        type(frame_t) :: tilted
        type(transform) :: turn,move,combined
        type(mesh) :: part
        type(diagnostic) :: issue
        real(rk) :: start(3),expected(3),origin(3)
        logical :: ok

        origin=[3,5,7]
        call tilted%define(origin,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,ok)
        call turn%set_axis_rotation(tilted%axes(:,3),acos(-1.0_rk)/2,ok)
        turn%pivot=origin
        move%offset=[0,0,5]
        call move%resolve_frame(tilted)
        combined=turn%then(move)
        start=origin+tilted%axes(:,1)
        expected=origin+tilted%axes(:,2)+5*tilted%axes(:,3)
        call ut%test(ti)%check(name='Composition preserves the local pivot and translation',group='core_api', &
            res=ok.and.maxval(abs(combined%point(start)-expected))<100*epsilon(mid),expected=.true.)
        ti=ti+1
        call profile%define(points=reshape([start,start+tilted%axes(:,1)],[2,3],order=[2,1]))
        call face%extrude(profile,tilted%axes(:,2))
        call solid%extrude(face,tilted%axes(:,3))
        call solid%transform(combined)
        call part%generate(solid,[4,3,2],ok)
        call ut%test(ti)%check(name='Typed transform reaches native hex nodes',group='core_api', &
            res=ok.and.all(shape(part%cells)==[6,8]).and.maxval(abs(part%points(1,:)-expected))<100*epsilon(mid),expected=.true.)
        ti=ti+1
        call part%generate(face,[4,3],ok)
        call ut%test(ti)%check(name='Mesh reuse replaces volume with native quads',group='core_api', &
            res=ok.and.all(shape(part%cells)==[6,4]).and.all(part%samples==[4,3,1]),expected=.true.)
        ti=ti+1
        call part%generate(profile,[3],ok)
        call profile%define(points=reshape([origin,start],[2,3],order=[2,1]))
        call part%from_samples(profile,ok,issue)
        call ut%test(ti)%check(name='New curve rejects stale samples and preserves independent mesh',group='core_api', &
            res=.not.ok.and.issue%get_code()==1506.and.all(part%points(1,:)==start),expected=.true.)
        ti=ti+1
        call profile%sample(4)
        call part%from_samples(profile,ok,issue)
        call ut%test(ti)%check(name='Sampling again replaces the mesh and clears the diagnostic',group='core_api', &
            res=ok.and.issue%ok.and.all(part%samples==[4,1,1]).and.all(part%points(1,:)==origin),expected=.true.)
        ti=ti+1
        call part%generate(profile,[0],ok,issue)
        call ut%test(ti)%check(name='Rejected mesh leaves previous line cells intact',group='core_api', &
            res=.not.ok.and..not.issue%ok.and.all(shape(part%cells)==[3,2]).and.all(part%samples==[4,1,1]),expected=.true.)
        ti=ti+1
    end subroutine check_public_workflow

    subroutine run_api_tests(ut,ti)
        use forcad_core, only: multipatch_volume
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(volume_t) :: solid, stored
        type(multipatch_volume) :: model
        real(rk) :: endpoints(2,3)
        integer :: id
        real(rk) :: measure

        call ut%test(ti)%check(name="Public real kind matches the precision selected at build time", &
            group="core_api", res=rk, expected=selected_real_kind(required_digits))
        ti = ti + 1

        endpoints(1,:) = [1.0_rk, 2.0_rk, 3.0_rk]
        endpoints(2,:) = [3.0_rk, 2.0_rk, 3.0_rk]
        call edge%define(points=endpoints)
        call face%extrude(edge, [0.0_rk, 4.0_rk, 0.0_rk])
        call solid%extrude(face, [0.0_rk, 0.0_rk, 6.0_rk])
        call model%add_patch(solid, id=id)
        call ut%test(ti)%check(name="Extruded volume registers without diagnostics", group="core_api", &
            res=model%err%ok, expected=.true.)
        ti = ti + 1
        if (.not. model%err%ok) return
        call ut%test(ti)%check(name="Register a constructed volume through the public API", res=id, expected=1, &
            group="core_api")
        ti = ti + 1
        stored = model%patch(id)
        call ut%test(ti)%check(name="Evaluate the stored solid", res=stored%evaluate([0.5_rk,0.25_rk,0.5_rk]), &
            expected=[2.0_rk,3.0_rk,6.0_rk], tol=100*epsilon(1.0_rk))
        ti = ti + 1
        call stored%volume(measure)
        call ut%test(ti)%check(name="Measure the constructed solid", res=measure, expected=48.0_rk, &
            tol=500*epsilon(1.0_rk))
        ti = ti + 1
        call check_public_workflow(ut,ti)
        call run_sensitivity_tests(ut,ti)
        call run_trace_tests(ut,ti)
        call check_control_edits(ut,ti)
        call check_knot_edits(ut,ti)
        call check_constructor_shapes(ut,ti)
        call check_transforms(ut,ti)
        call check_degree_edits(ut,ti)
    end subroutine run_api_tests

    pure logical function agrees(actual, reference)
        real(rk), intent(in) :: actual(:), reference(:)
        agrees=size(actual)==size(reference)
        if (agrees) agrees=all(abs(actual-reference)<=2.0e-12_rk*max(1.0_rk,abs(reference)))
    end function agrees

    subroutine run_trace_tests(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: curve
        real(rk), parameter :: controls(4,1)=reshape([1.0_rk,3.0_rk,10.0_rk,16.0_rk],[4,1])
        real(rk), parameter :: weights(4)=[1.0_rk,2.0_rk,5.0_rk,1.0_rk]
        real(rk), allocatable :: x(:,:), basis(:), grad(:), hess(:), active(:,:)
        integer, allocatable :: first(:)
        real(rk) :: hi
        integer :: ndim
        logical :: ok

        call curve%define(knots_u=knots,degree=1,points=controls,weights=weights)
        x=curve%evaluate([0.0_rk,mid,1.0_rk,-1.0_rk],side=-1)
        ok=all(shape(x)==[4,1])
        if (ok) ok=agrees(x(:,1),[1.0_rk,3.0_rk,16.0_rk,0.0_rk])
        ok=ok .and. agrees(curve%evaluate(1.0_rk,side=1),[16.0_rk])
        ok=ok .and. agrees(curve%evaluate(mid,side=0),curve%evaluate(mid)) .and. agrees(curve%evaluate(mid,side=1),[10.0_rk])
        ok=ok .and. agrees(curve%evaluate(mid,order=1,side=-1),[2.0_rk]) .and. agrees(curve%evaluate(mid,order=1,side=1),[2.4_rk])
        call curve%derivative2(mid,hess,grad,basis,elem=[2,3,2,0],side=-1)
        ok=ok .and. agrees(basis,[1.0_rk,0.0_rk,1.0_rk,0.0_rk]) .and. agrees(grad,basis) .and. agrees(hess,-2.0_rk*basis)
        call curve%derivative_order_active([mid,1.0_rk],2,first,active,side=1)
        ok=ok .and. size(first)==2 .and. all(shape(active)==[2,2])
        if (size(first)==2 .and. all(shape(active)==[2,2])) then
          ok=ok .and. all(first==3) .and. agrees(active(:,1),[-1.28_rk,1.28_rk])
        end if
        call curve%define(knots_u=knots,degree=1,points=controls,weights=weights,wrap_parameters=.true.)
        x=curve%evaluate([-1.0_rk,0.0_rk,1.0_rk,2.0_rk],order=1,side=-1)
        ok=ok .and. all(shape(x)==[4,1])
        if (all(shape(x)==[4,1])) ok=ok .and. all(abs(x(:,1)-60.0_rk)<1.0e-12_rk)
        ok=ok .and. agrees(curve%evaluate(1.0_rk,order=1,side=1),[8.0_rk])
        call curve%basis(0.0_rk,basis,side=-1)
        ok=ok .and. agrees(basis,[0.0_rk,0.0_rk,0.0_rk,1.0_rk]) .and. size(curve%evaluate(mid,side=2))==0
        call curve%derivative(mid,grad,basis,side=-2)
        ok=ok .and. size(grad)==0 .and. size(basis)==0 .and. .not.curve%err%ok
        call ut%test(ti)%check(name="Rational curve traces and selected jets at endpoints and seams", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1

        call curve%err%reset()
        hi=nearest(mid,1.0_rk)
        call curve%define(knots_u=[0.0_rk,0.0_rk,mid,mid,hi,hi,1.0_rk,1.0_rk],degree=1, &
            points=reshape([0.0_rk,1.0_rk,2.0_rk,4.0_rk,8.0_rk,16.0_rk],[6,1]))
        ok=agrees(curve%evaluate(hi,side=-1),[4.0_rk]) .and. agrees(curve%evaluate(mid,side=1),[2.0_rk])
        ok=ok .and. agrees(curve%evaluate(hi,order=1,side=-1),[2.0_rk/(hi-mid)])
        call curve%basis(hi,basis,side=-1)
        ok=ok .and. agrees(basis,[0.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk])
        call curve%define(knots_u=[0.0_rk,0.0_rk,0.0_rk,mid,mid,1.0_rk,1.0_rk,1.0_rk],degree=2, &
            points=reshape([1.0_rk,3.0_rk,4.0_rk,10.0_rk,20.0_rk],[5,1]))
        ok=ok .and. agrees(curve%evaluate(mid,side=-1),[4.0_rk]) .and. agrees(curve%evaluate(mid,side=1),[4.0_rk])
        ok=ok .and. agrees(curve%evaluate(mid,order=1,side=-1),[4.0_rk]) .and. agrees(curve%evaluate(mid,order=1,side=1),[24.0_rk])
        call ut%test(ti)%check(name="Adjacent-float span and continuous quadratic derivative jump", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1
        do ndim=2,3
            call check_crossing(ut,ti,ndim)
        end do
    end subroutine run_trace_tests

    subroutine check_crossing(ut,ti,ndim)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, intent(in) :: ndim
        type(surface_t) :: surface
        type(volume_t) :: volume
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
            call surface%define(knots_u=knots,knots_v=knots,degree=order,points=xc,weights=wc,wrap_parameters=[.false.,.true.])
        else
            call volume%define(knots_u=knots,knots_v=knots,knots_w=knots,degree=order,points=xc,weights=wc, &
                wrap_parameters=[.false.,.false.,.true.])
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
                x=surface%evaluate(point,order=order,side=side)
                rows=surface%evaluate(coords(::2,:),side=side)
                call surface%derivative_order_active(point,order,first,local,side=side)
                call surface%derivative_order(order,dense,u=[mid],v=[mid],side=side)
                call surface%derivative2(point,hess,grad,selected,elem=ids,side=side)
            else
                x=volume%evaluate(point,order=order,side=side)
                rows=volume%evaluate(coords(::2,:),side=side)
                call volume%derivative_order_active(point,order,first,local,side=side)
                call volume%derivative_order(order,dense,u=[mid],v=[mid],w=[mid],side=side)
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
            call surface%derivative(u=[mid],v=[mid],dTgc=grid_grad,Tgc=dense,side=side)
        else
            call volume%derivative(u=[mid],v=[mid],w=[mid],dTgc=grid_grad,Tgc=dense,side=side)
        end if
        ok=ok .and. all(shape(dense)==[1,size(full)]) .and. all(shape(grid_grad)==[1,size(full),ndim])
        if (all(shape(dense)==[1,size(full)])) ok=ok .and. dense(1,index_)==1.0_rk .and. sum(dense)==1.0_rk
        if (all(shape(grid_grad)==[1,size(full),ndim])) ok=ok .and. agrees(grid_grad(1,index_,:),slope)
        unit_order=0
        if (ndim==2) then
            x=surface%evaluate(point,side=[1])
            call surface%derivative_order_active(point,unit_order,first,local,side=[0,2])
            ok=ok .and. .not.surface%err%ok
        else
            x=volume%evaluate(point,side=[1,-1])
            call volume%derivative_order_active(point,unit_order,first,local,side=[0,0,2])
            ok=ok .and. .not.volume%err%ok
        end if
        ok=ok .and. size(x)==0 .and. size(local)==0 .and. all(first==0)
        call ut%test(ti)%check(name=trim(geometry(ndim))//" rational geometry and jets in each orthant", &
            msg="Compare geometry and both active and selected basis jets in each orthant.", &
            res=ok,expected=.true.,group="core_api")
        ti=ti+1
    end subroutine check_crossing

end module test_core_api
