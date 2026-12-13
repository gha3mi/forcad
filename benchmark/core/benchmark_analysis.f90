module benchmark_analysis
    use, intrinsic :: iso_fortran_env, only: real64
    use forcad, only: rk, nurbs_volume, nurbs_multipatch_volume, solve
    use benchmark_timing, only: measurement, checked_abs
    implicit none
    private
    public :: assembly, sensitivity, poisson
contains
    subroutine assembly(name,scale,m)
        character(*), intent(in) :: name
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(nurbs_volume), allocatable :: patch(:)
        type(nurbs_volume) :: member
        type(nurbs_multipatch_volume) :: model
        integer, allocatable :: cells(:,:), hex(:,:)
        real(rk), allocatable :: xyz(:,:), previous(:,:)
        real(rk) :: identity(3,3), uvw(3), point(3)
        integer :: i,j,k,n,id,p,s,row
        n=2*scale
        allocate(patch(n))
        identity=0
        do i=1,3
            identity(i,i)=1
        end do
        do i=1,n
            call patch(i)%set_hexahedron(L=[1.0_rk,1.0_rk,1.0_rk],nc=[2,2,2])
            call patch(i)%translate_Xc([real(i-1,rk),0.0_rk,0.0_rk])
            if(mod(i,2)==0) then
                patch(i)=patch(i)%reverse(2)
                patch(i)=patch(i)%reverse(3)
            end if
        end do
        if(name=='assembly') call m%start()
        do i=1,n
            call model%add_patch(patch(i),id=id)
            if(id/=i.or..not.model%err%ok) error stop 'Add patch failed'
            if(i>1) call model%connect(i-1,'u_max',i,'u_min',reverse=.true.,continuity=0)
            if(.not.model%err%ok) error stop 'Oriented connection failed'
        end do
        if(name=='assembly') then
            cells=model%cmp_elem(shared=.true.)
            call model%transform(identity,[2.0_rk,3.0_rk,4.0_rk])
            call m%stop()
            m%work=n
            if(.not.model%is_valid().or.model%get_nconnection()/=n-1) error stop 'Invalid assembly'
            if(any(shape(cells)/=[n,8]).or.maxval(cells)/=4*(n+1)) error stop 'Invalid global DOFs'
            do i=1,n-1
                if(any(cells(i,[2,4,6,8])/=cells(i+1,[7,5,3,1]))) error stop 'Invalid shared DOFs'
            end do
            do i=1,n
                member=model%get_patch(i)
                uvw=[0.37_rk,0.24_rk,0.62_rk]
                point=member%cmp_Xg(uvw)
                if(mod(i,2)==0) uvw(2:)=1-uvw(2:)
                call m%check(real(maxval(checked_abs(point-(uvw+[real(i+1,rk),3.0_rk,4.0_rk]))),real64))
            end do
        else
            s=4*scale+1
            m%work=n*(s-1)**3
            call m%start()
            call model%create(s,s,s)
            call m%stop()
            if(.not.model%err%ok) error stop 'Multipatch sampling failed'
            do p=1,n
                member=model%get_patch(p)
                xyz=member%get_Xg()
                hex=member%get_elem_Xg_vis()
                if(any(shape(xyz)/=[s**3,3]).or.any(shape(hex)/=[(s-1)**3,8])) error stop 'Wrong patch mesh size'
                if(p>1) then
                    do k=0,s-1
                        do j=0,s-1
                            row=1+s*((s-1-j)+s*(s-1-k))
                            call m%check(real(maxval(checked_abs(xyz(row,:)-previous(s+s*(j+s*k),:))),real64))
                        end do
                    end do
                end if
                call move_alloc(xyz,previous)
            end do
        end if
    end subroutine

    subroutine sensitivity(m)
        type(measurement), intent(inout) :: m
        integer, parameter :: face_control(2) = [15,13], rule(3) = [8,8,8]
        real(rk), parameter :: x0 = 1.5_rk, w0 = 1.25_rk, h = epsilon(1.0_rk)**0.25_rk
        type(nurbs_multipatch_volume) :: model
        type(nurbs_volume) :: patch
        integer, allocatable :: offset(:), map(:)
        integer :: p, first, last, row(2), joint
        real(rk), allocatable :: basis(:,:), grad(:,:,:), dV(:), dpoint(:,:,:), dlogw(:,:)
        real(rk), allocatable :: local_x(:,:), local_eta(:), global_x(:,:), global_eta(:)
        real(rk) :: volume(2), analytic(3,2), difference(3,2)

        call build_pair(x0, w0, model)
        call m%start()
        offset = model%cmp_dof_offsets()
        allocate(local_x(offset(3),3), local_eta(offset(3)))
        do p = 1, 2
            patch = model%get_patch(p)
            call patch%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=grad, dV=dV, ngauss=rule, &
                                      dmeasure_dXc=dpoint, dmeasure_dlogWc=dlogw, strict=.true.)
            if (.not. patch%err%ok) error stop "Volume quadrature failed"
            first = offset(p) + 1
            last = offset(p+1)
            volume(p) = sum(dV)
            local_x(first:last,:) = sum(dpoint, dim=3)
            local_eta(first:last) = sum(dlogw, dim=2)
        end do

        call model%assemble_sensitivities(local_dXc=local_x, local_dlogWc=local_eta, &
                                          dXc=global_x, dlogWc=global_eta, map=map)
        call m%stop()
        row = offset(1:2) + face_control
        if (.not. allocated(map)) error stop "Missing design variable map"
        if (size(map) /= offset(3)) error stop "Incomplete design variable map"
        joint = map(row(1))
        if (joint < 1 .or. joint /= map(row(2))) error stop "Expected one shared control"

        analytic(1:2,1) = local_x(row,1)
        analytic(1:2,2) = local_eta(row)/w0
        analytic(3,:) = [global_x(joint,1), global_eta(joint)/w0]

        difference(1:2,1) = (volumes_at(x0+h,w0) - volumes_at(x0-h,w0))/(2*h)
        difference(1:2,2) = (volumes_at(x0,w0+h) - volumes_at(x0,w0-h))/(2*h)
        difference(3,:) = sum(difference(1:2,:), dim=1)

        m%tolerance=10*h**2
        call m%check(real(maxval(checked_abs(analytic-difference)),real64))
        call m%check(real(sum(volume)-3,real64))
        call m%check(real(maxval(checked_abs(analytic(3,:))),real64))

    contains

        subroutine build_pair(x, weight, pair)
            real(rk), intent(in) :: x, weight
            type(nurbs_multipatch_volume), intent(out) :: pair
            type(nurbs_volume) :: member(2)
            integer :: i, id(2)
            do i = 1, 2
                call member(i)%set_hexahedron(L=[real(i,rk),1.0_rk,1.0_rk], nc=[3,3,3])
                if (i == 2) call member(i)%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
                call member(i)%modify_Xc(X=x, num=face_control(i), dir=1)
                call member(i)%modify_Wc(W=weight, num=face_control(i))
                if (.not. member(i)%err%ok) error stop "Could not set the face control"
                call pair%add_patch(member(i), id=id(i))
                if (.not. pair%err%ok) error stop "Could not add the volume"
            end do
            call pair%connect(id(1), 'u_max', id(2), 'u_min', continuity=0)
            if (.not. pair%err%ok .or. .not. pair%is_valid()) error stop "Invalid face connection"
        end subroutine

        function volumes_at(x, weight) result(measured)
            real(rk), intent(in) :: x, weight
            real(rk) :: measured(2)
            type(nurbs_multipatch_volume) :: trial
            type(nurbs_volume) :: member
            integer :: i
            call build_pair(x, weight, trial)
            do i = 1, 2
                member = trial%get_patch(i)
                call member%cmp_volume(measured(i), ngauss=rule, strict=.true.)
                if (.not. member%err%ok) error stop "Trial measurement failed"
            end do
        end function
    end subroutine sensitivity
    subroutine poisson(name,m)
        character(*), intent(in) :: name
        type(measurement), intent(inout) :: m
        type(nurbs_volume) :: patch(2)
        type(nurbs_multipatch_volume) :: domain
        integer, allocatable :: shared(:,:), ids(:), free(:)
        real(rk), allocatable :: stiffness(:,:), load(:,:), coeff(:), interior(:,:)
        real(rk), allocatable :: basis(:,:), grad(:,:,:), dV(:), points(:,:), controls(:,:),controls_vector(:)
        real(rk), allocatable :: uvw_l(:,:), uvw_r(:,:), dS(:)
        logical, allocatable :: fixed(:)
        real(rk), parameter :: tol = 300*epsilon(1.0_rk)
        real(rk) :: x, y, z, a, b, c, source, left(2), right(2), expected, flux_sum(2), xyz(3)
        integer :: p, i, q, n, left_id, right_id

        call patch(1)%set_hexahedron(L=[1.0_rk,1.0_rk,1.0_rk], nc=[3,3,3])
        call patch(2)%set_hexahedron(L=[2.0_rk,1.0_rk,1.0_rk], nc=[3,3,3])
        call patch(2)%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        call domain%add_patch(patch(1), id=left_id)
        call domain%add_patch(patch(2), id=right_id)
        call domain%connect(left_id, 'u_max', right_id, 'u_min', continuity=0)
        if (.not. domain%err%ok .or. .not. domain%is_valid()) error stop "Invalid face connection"

        shared = domain%cmp_elem(shared=.true.)
        n = maxval(shared)
        allocate(stiffness(n,n), load(n,1), coeff(n), source=0.0_rk)
        allocate(fixed(n), source=.false.)
        if(name=='iga-assembly') call m%start()
        do p = 1, 2
            ids = shared(p,:)
            call patch(p)%ansatz_element(ie=1, Tgc=basis, dTgc_dXg=grad, dV=dV, Xg=points)
            if (.not. patch(p)%err%ok) error stop "Element evaluation failed"
            do q = 1, size(dV)
                x = points(1,q)
                y = points(2,q)
                z = points(3,q)
                a = x*(3-x)
                b = y*(1-y)
                c = z*(1-z)
                source = 2*(b*c + a*c + a*b)
                load(ids,1) = load(ids,1) + basis(:,q)*source*dV(q)
                stiffness(ids,ids) = stiffness(ids,ids) + matmul(grad(:,:,q), transpose(grad(:,:,q)))*dV(q)
            end do
            controls = patch(p)%get_Xc()
            do i = 1, size(ids)
                x = controls(i,1)
                y = controls(i,2)
                z = controls(i,3)
                if (min(x,3-x,y,1-y,z,1-z) < tol) fixed(ids(i)) = .true.
            end do
        end do

        if(name=='iga-assembly') call m%stop()
        free = pack([(i,i=1,n)], .not. fixed)
        if (n /= 45 .or. size(free) /= 3) error stop "Unexpected global numbering"
        if(name=='iga-solve') call m%start()
        interior = solve(stiffness(free,free), load(free,:))
        if(name=='iga-solve') call m%stop()
        if (size(interior,1) /= size(free)) error stop "Solve failed"
        coeff(free) = interior(:,1)

        call domain%interface_quadrature(1, uvw_l, uvw_r, dS, ngauss=[3,3], physical=.true.)
        if (size(dS) /= 9) error stop "Expected nine face points"
        flux_sum = 0
        do q = 1, size(dS)
            left  = face_trace(patch(1), uvw_l(q,:), coeff(shared(1,:)),  1.0_rk)
            right = face_trace(patch(2), uvw_r(q,:), coeff(shared(2,:)), -1.0_rk)
            xyz = patch(1)%cmp_Xg(uvw_l(q,:))
            if (.not. all(abs(xyz - patch(2)%cmp_Xg(uvw_r(q,:))) < tol)) error stop "Face points differ"
            y = xyz(2)
            z = xyz(3)
            expected = y*(1-y)*z*(1-z)
            call m%check(real(maxval(checked_abs([left(1),right(1)] - 2*expected)),real64))
            call m%check(real(maxval(checked_abs([left(2),right(2)] - [-expected,expected])),real64))
            flux_sum = flux_sum + dS(q)*[left(2),right(2)]
        end do
        call m%check(real(maxval(checked_abs(flux_sum-[-1.0_rk,1.0_rk]/36)),real64))
        do p=1,2
            xyz=patch(p)%cmp_Xg([0.37_rk,0.43_rk,0.67_rk])
            call patch(p)%basis([0.37_rk,0.43_rk,0.67_rk],Tgc=controls_vector)
            expected=xyz(1)*(3-xyz(1))*xyz(2)*(1-xyz(2))*xyz(3)*(1-xyz(3))
            call m%check(real(dot_product(controls_vector,coeff(shared(p,:)))-expected,real64))
        end do

    contains

        function face_trace(volume, uvw, local_coeff, normal_x) result(trace)
            type(nurbs_volume), intent(inout) :: volume
            real(rk), intent(in) :: uvw(3), local_coeff(:), normal_x
            real(rk) :: trace(2)
            real(rk), allocatable :: values(:), derivative(:,:), tangent(:)
            call volume%derivative(uvw, dTgc=derivative, Tgc=values)
            tangent = volume%cmp_Xg(uvw, order=[1,0,0])
            trace(1) = dot_product(local_coeff, values)
            trace(2) = -normal_x * dot_product(local_coeff, derivative(:,1)) / tangent(1)
        end function
    end subroutine poisson
end module
