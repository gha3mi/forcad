module test_core_multipatch

    use, intrinsic :: ieee_arithmetic, only: ieee_next_after
    use forcad_core, only: diagnostic, rk, curve_t => curve, surface_t => surface, volume_t => volume, multipatch_curve, &
        multipatch_surface, multipatch_volume, topology, connection_t => connection
    use, intrinsic :: iso_fortran_env, only: int64
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: multipatch_checks = 114
    public :: run_multipatch_tests

contains

    subroutine check_connection_patch_a(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn

        call conn%define(1, 2, 3, 4, continuity=2, reverse=.true., swap=.true., flip=[.true.])

        call ut%test(ti)%check(&
            name     = "connection patch a",&
            res      = conn%patch_id_a(),&
            expected = 1,&
            msg      = "patch_a metadata was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "connection side a",&
            res      = conn%side_id_a(),&
            expected = 2,&
            msg      = "side_a metadata was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "connection patch b",&
            res      = conn%patch_id_b(),&
            expected = 3,&
            msg      = "patch_b metadata was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "connection side b",&
            res      = conn%side_id_b(),&
            expected = 4,&
            msg      = "side_b metadata was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "connection continuity",&
            res      = conn%continuity(),&
            expected = 2,&
            msg      = "continuity metadata was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "connection orientation",&
            res      = merge(1, 0, conn%is_reversed() .and. conn%is_swapped() .and. conn%is_flipped(1) .and. .not. &
                conn%is_flipped(2) .and. .not. conn%is_flipped(3)),&
            expected = 1,&
            msg      = "orientation metadata was not stored or bounded correctly",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_connection_patch_a


    subroutine check_growth_empty(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call ut%test(ti)%check(&
            name     = "growth empty",&
            res      = topology%growth_capacity(0),&
            expected = 16,&
            msg      = "empty multipatch capacity growth should start at 16",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "growth populated",&
            res      = topology%growth_capacity(17),&
            expected = 34,&
            msg      = "nonempty multipatch capacity growth should double",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "trace compatible",&
            res      = topology%compatible_trace_space([0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk], 4, 1, [10.0_rk,&
                10.0_rk, 11.0_rk, 12.0_rk, 13.0_rk, 13.0_rk], 4, 1, .false., 1.0e-12_rk),&
            expected = .true.,&
            msg      = "affine-equivalent trace knot vectors should be compatible",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "trace reverse compatible",&
            res      = topology%compatible_trace_space([0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk], 4, 1, [0.0_rk, 0.0_rk,&
                1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk], 4, 1, .true., 1.0e-12_rk),&
            expected = .true.,&
            msg      = "Reversed trace spaces must be compatible.",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_growth_empty


    subroutine check_weight_scale_compatible(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: weight_scale
        logical :: ok

        call topology%projective_weight_scale([2.0_rk, 4.0_rk, 6.0_rk], [1.0_rk, 2.0_rk, 3.0_rk], &
            1.0e-12_rk, weight_scale, ok)

        call ut%test(ti)%check(&
            name     = "weight scale compatible",&
            res      = merge(1, 0, ok .and. abs(weight_scale - 2.0_rk) <= 1.0e-12_rk),&
            expected = 1,&
            msg      = "projective weights should report the common scale",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_weight_scale_compatible


    subroutine check_weight_scale_incompatible(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: weight_scale
        logical :: ok

        call topology%projective_weight_scale([2.0_rk, 4.0_rk, 6.0_rk], [1.0_rk, 2.0_rk, 3.0_rk], &
            1.0e-12_rk, weight_scale, ok)
        call topology%projective_weight_scale([2.0_rk, 4.0_rk, 7.0_rk], [1.0_rk, 2.0_rk, 3.0_rk], &
            1.0e-12_rk, weight_scale, ok)

        call ut%test(ti)%check(&
            name     = "weight scale incompatible",&
            res      = ok,&
            expected = .false.,&
            msg      = "non-projective weights should be rejected",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_weight_scale_incompatible


    subroutine check_connection_assignment(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn, conn_copy

        call conn%define(1, 2, 3, 4, continuity=2, reverse=.true., swap=.true., flip=[.true.])
        conn_copy = conn
        call conn%define(9, 1, 10, 2, continuity=0)

        call ut%test(ti)%check(&
            name     = "connection assignment",&
            res      = merge(1, 0, conn_copy%patch_id_a() == 1 .and. conn_copy%patch_id_b() == 3 .and. &
                conn_copy%continuity() == 2 .and. conn_copy%is_reversed() .and. conn_copy%is_swapped() .and. &
                conn_copy%is_flipped(1)),&
            expected = 1,&
            msg      = "Connection assignment is incorrect.",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_connection_assignment


    subroutine check_g3_connection_metadata(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn
        real(rk), allocatable :: reparameterization(:)

        call conn%define(&
            patch_a            = 1,&
            side_a             = 2,&
            patch_b            = 2,&
            side_b             = 1,&
            continuity         = 3,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk, 0.1875_rk])
        reparameterization = conn%reparameterization()

        call ut%test(ti)%check(&
            name     = "G3 connection metadata",&
            res      = conn%is_geometric(),&
            expected = .true.,&
            msg      = "geometric continuity was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "G3 reparameterization metadata",&
            res      = reparameterization,&
            expected = [0.5_rk, -0.25_rk, 0.1875_rk],&
            tol      = 1.0e-14_rk,&
            msg      = "geometric transition jet was not stored",&
            group    = "core_multipatch")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "G3 reparameterization validity",&
            res      = conn%is_valid_reparameterization(1),&
            expected = .true.,&
            msg      = "a finite orientation-preserving G3 transition jet must be valid",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_g3_connection_metadata


    subroutine check_g3_faa_di_bruno_coefficients(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn
        real(rk), allocatable :: chain(:,:), reparameterization(:)

        call conn%define(&
            patch_a            = 1,&
            side_a             = 2,&
            patch_b            = 2,&
            side_b             = 1,&
            continuity         = 3,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk, 0.1875_rk])
        reparameterization = conn%reparameterization()

        call conn%chain_rule(1, chain)

        call ut%test(ti)%check(&
            name     = "G3 Faa di Bruno coefficients",&
            res      = [chain(0,0), chain(1,1), chain(2,1), chain(2,2), chain(3,1), chain(3,2), chain(3,3)],&
            expected = [1.0_rk, 0.5_rk, -0.25_rk, 0.25_rk, 0.1875_rk, -0.375_rk, 0.125_rk],&
            tol      = 1.0e-14_rk,&
            msg      = "arbitrary-order chain-rule coefficients are incorrect",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_g3_faa_di_bruno_coefficients


    subroutine check_c3_signed_affine_coefficients(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn
        real(rk), allocatable :: chain(:,:)

        call conn%define(1, 2, 2, 2, continuity=3, geometric=.false.)
        call conn%chain_rule(-1, chain)

        call ut%test(ti)%check(&
            name     = "C3 signed affine coefficients",&
            res      = [chain(0,0), chain(1,1), chain(2,2), chain(3,3)],&
            expected = [1.0_rk, -1.0_rk, 1.0_rk, -1.0_rk],&
            tol      = 1.0e-14_rk,&
            msg      = "C3 orientation signs are incorrect",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_c3_signed_affine_coefficients


    subroutine check_empty_transition_jet_metadata(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn
        real(rk), allocatable :: reparameterization(:)

        call conn%define(1, 2, 2, 1, continuity=0)
        reparameterization = conn%reparameterization()

        call ut%test(ti)%check(&
            name     = "empty transition jet metadata",&
            res      = size(reparameterization),&
            expected = 0,&
            msg      = "Empty transition jet metadata is incorrect.",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_empty_transition_jet_metadata


    subroutine check_negative_geometric_continuity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn

        call conn%define(1, 2, 2, 1, continuity=-1, geometric=.true.)

        call ut%test(ti)%check(&
            name     = "negative geometric continuity",&
            res      = conn%is_valid_reparameterization(1),&
            expected = .false.,&
            msg      = "A geometric transition cannot use negative continuity.",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_negative_geometric_continuity


    subroutine check_g0_empty_transition_jet(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(connection_t) :: conn

        call conn%define(1, 2, 2, 1, continuity=0, geometric=.true.)

        call ut%test(ti)%check(&
            name     = "G0 empty transition jet",&
            res      = conn%is_valid_reparameterization(1),&
            expected = .true.,&
            msg      = "G0 empty transition jet is incorrect.",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_g0_empty_transition_jet


    subroutine check_multivariate_composition_coefficients(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: transition(2,3)
        real(rk), allocatable :: coefficient(:,:,:,:)

        transition(1,:) = [2.0_rk,5.0_rk,11.0_rk]
        transition(2,:) = [3.0_rk,7.0_rk,13.0_rk]
        call topology%composition_coefficients(transition, coefficient)

        call ut%test(ti)%check(&
            name     = "multivariate composition coefficients",&
            res      = [&
                coefficient(2,1,0,0),&
                coefficient(2,0,1,0),&
                coefficient(2,1,1,0),&
                coefficient(3,1,1,0)],&
            expected = [5.0_rk,7.0_rk,12.0_rk,87.0_rk],&
            tol      = 1.0e-14_rk,&
            msg      = "Multivariate Faa di Bruno coefficients are incorrect.",&
            group    = "core_multipatch")
        ti = ti + 1

    end subroutine check_multivariate_composition_coefficients


    subroutine run_multipatch_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_connection_patch_a(ut, ti)
        call check_growth_empty(ut, ti)
        call check_weight_scale_compatible(ut, ti)
        call check_weight_scale_incompatible(ut, ti)
        call check_connection_assignment(ut, ti)
        call check_g3_connection_metadata(ut, ti)
        call check_g3_faa_di_bruno_coefficients(ut, ti)
        call check_c3_signed_affine_coefficients(ut, ti)
        call check_empty_transition_jet_metadata(ut, ti)
        call check_negative_geometric_continuity(ut, ti)
        call check_g0_empty_transition_jet(ut, ti)
        call check_multivariate_composition_coefficients(ut, ti)

        call check_control_correction(ut,ti)
        call check_mesh_sizing(ut,ti)
        call check_shared_grids(ut,ti)
        call check_sampled_assemblies(ut,ti)
        call check_connections(ut,ti)
        call run_multipatch_support_tests(ut, ti)
    end subroutine run_multipatch_tests

    subroutine check_connections(ut,ti)
        use forcad_core, only: mesh
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(volume_t) :: solid
        type(multipatch_curve) :: chain,loop
        type(mesh) :: periodic
        type(multipatch_surface) :: sheet
        type(multipatch_volume) :: body
        type(connection_t) :: join
        type(diagnostic) :: issue
        real(rk) :: xyz(8,3),ring(6,2)
        integer :: i
        logical :: ok

        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
        end do
        call edge%define(points=xyz(:2,:))
        call chain%add_patch(edge)
        call edge%define(points=xyz(:2,:)+spread([1.0_rk,0.0_rk,0.0_rk],1,2))
        call chain%add_patch(edge)
        call chain%connect(1,'left',2,'right')
        call chain%connect(1,'right',2,'left',1)
        call chain%check_connection(1,issue)
        call ut%test(ti)%check(name='An isolated gap reports its original continuity error', &
            res=issue%get_code()==1429.and.issue%get_category()=='multipatch'.and.issue%get_location()=='check_connection' &
            .and.issue%has_error().and.len_trim(issue%get_suggestion())>0.and..not.chain%is_valid(), &
            expected=.true.,group='core_multipatch')
        ti=ti+1
        call chain%check_connection(2,issue)
        ok=issue%ok
        call chain%check_interfaces(issue,selected=[2])
        call ut%test(ti)%check(name='A bad neighbor leaves a valid join independently checkable', &
            res=ok.and.issue%ok.and.chain%err%ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call chain%check_interfaces(issue)
        ok=issue%get_code()==1429
        call chain%check_connection(1,issue,atol=2.0_rk)
        call ut%test(ti)%check(name='Full and isolated checks respect the requested tolerance', &
            res=ok.and.issue%ok.and.chain%is_valid(atol=2.0_rk),expected=.true.,group='core_multipatch')
        ti=ti+1
        call chain%check_connection(0,issue)
        ok=issue%get_code()==1425
        call chain%check_interfaces(issue,selected=[3])
        ok=ok.and.issue%get_code()==1425
        call chain%check_connection(2,issue,rtol=-1.0_rk)
        call ut%test(ti)%check(name='Invalid indices and tolerances leave the assembly usable', &
            res=ok.and.issue%get_code()==1426.and.chain%err%ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        ring=reshape([1,0,-1,0,1,0,0,1,0,-1,0,1],[6,2])
        call edge%define(knots_u=real([(i,i=0,8)],rk),points=ring,degree=2)
        call loop%add_patch(edge)
        call loop%connect(1,'right',1,'left',1)
        call loop%check_connection(1,issue)
        call ut%test(ti)%check(name='Periodic self-join uses the same controls on both sides', &
            res=issue%ok.and.loop%is_valid(),expected=.true.,group='core_multipatch')
        ti=ti+1
        call loop%sample(counts=5)
        call periodic%from_samples(loop,ok,issue)
        if(ok)ok=size(periodic%points,1)==4.and.size(periodic%cells,1)==4
        if(ok)ok=periodic%cells(1,1)==periodic%cells(4,2)
        call ut%test(ti)%check(name='A periodic mesh shares the seam without a repeated endpoint', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call loop%sample(counts=2)
        call periodic%from_samples(loop,ok,issue)
        ok=.not.ok.and.issue%get_code()==1508.and.allocated(periodic%cells)
        if(ok)ok=size(periodic%cells,1)==4
        call ut%test(ti)%check(name='A collapsed periodic cell leaves the previous mesh unchanged', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call face%define(counts=[2,2],points=xyz(:4,:))
        call sheet%add_patch(face)
        call face%define(counts=[2,2],points=xyz([3,4,1,2],:)+spread([1.0_rk,0.0_rk,0.0_rk],1,4))
        call sheet%add_patch(face)
        call join%define(1,2,2,1,1,reverse=.true.)
        call sheet%check_connection(join,issue)
        ok=issue%ok.and.sheet%connection_count()==0
        call sheet%connect(1,'u+',2,'u-',1,reverse=.true.)
        call sheet%check_connection(1,issue)
        call ut%test(ti)%check(name='Reversed edge proposals and stored connections agree', &
            res=ok.and.issue%ok.and.sheet%is_valid(),expected=.true.,group='core_multipatch')
        ti=ti+1
        call solid%define(counts=[2,2,2],points=xyz)
        call body%add_patch(solid)
        xyz(:,1)=xyz(:,1)+1
        xyz(:,2:3)=xyz(:,[3,2])
        call solid%define(counts=[2,2,2],points=xyz)
        call body%add_patch(solid)
        call join%define(1,2,2,1,1)
        call body%check_connection(join,issue)
        ok=issue%get_code()==1429
        call join%define(1,2,2,1,1,swap=.true.)
        call body%check_connection(join,issue)
        ok=ok.and.issue%ok.and.body%connection_count()==0
        call body%connect(1,'u+',2,'u-',1,swap=.true.)
        call body%check_connection(1,issue)
        call ut%test(ti)%check(name='A swapped face succeeds after rejection of the wrong orientation', &
            res=ok.and.issue%ok.and.body%is_valid(),expected=.true.,group='core_multipatch')
        ti=ti+1
        call join%define(1,2,2,1,2)
        call body%check_connection(join,issue)
        ok=issue%get_code()==1419
        call join%define(1,2,3,1)
        call body%check_connection(join,issue)
        call ut%test(ti)%check(name='Bad normal order and unknown member do not change stored joins', &
            res=ok.and.issue%get_code()==1417.and.body%connection_count()==1.and.body%is_valid(), &
            expected=.true.,group='core_multipatch')
        ti=ti+1
    end subroutine check_connections

    subroutine check_sampled_assemblies(ut,ti)
        use forcad_core, only: mesh
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(curve_t) :: edge
        type(surface_t) :: face
        type(multipatch_curve) :: chain
        type(multipatch_surface) :: sheets
        type(mesh) :: joined
        type(diagnostic) :: issue
        real(rk) :: xyz(4,3)
        logical :: ok

        xyz=0
        xyz(:,1)=[0,2,0,2]
        xyz(:,2)=[0,0,4,4]
        call edge%define(points=xyz(:2,:))
        call chain%add_patch(edge)
        call edge%define(points=xyz([2,4],:))
        call chain%add_patch(edge)
        call chain%connect(1,'right',2,'left',0)
        call chain%sample(counts=[3,4])
        call joined%from_samples(chain,ok,issue)
        if(ok)ok=all(shape(joined%points)==[6,3]).and.all(shape(joined%cells)==[5,2])
        if(ok)ok=joined%cells(2,2)==joined%cells(3,1)
        call ut%test(ti)%check(name='Sampled curve assemblies share their connected endpoints', &
            res=ok.and.issue%ok,expected=.true.,group='core_multipatch')
        ti=ti+1

        call face%define(counts=[2,2],points=xyz)
        call sheets%add_patch(face)
        xyz(:,1)=xyz(:,1)+2
        call face%define(counts=[2,2],points=xyz([3,4,1,2],:))
        call sheets%add_patch(face)
        call sheets%connect(1,'u+',2,'u-',0,reverse=.true.)
        call joined%from_samples(sheets,ok,issue)
        ok=.not.ok.and.issue%get_code()==1506.and.allocated(joined%cells)
        if(ok)ok=size(joined%cells,1)==5
        call ut%test(ti)%check(name='An unsampled assembly keeps the previous mesh', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call sheets%sample(counts=reshape([3,5,5,5],[2,2]))
        call joined%from_samples(sheets,ok,issue)
        if(ok)ok=all(shape(joined%points)==[35,3]).and.all(shape(joined%cells)==[24,4])
        if(ok)ok=all(joined%cells(9:21:4,1)==[15,12,9,6])
        call ut%test(ti)%check(name='Sampled sheet assemblies share reversed seam nodes', &
            res=ok.and.issue%ok,expected=.true.,group='core_multipatch')
        ti=ti+1
    end subroutine check_sampled_assemblies

    subroutine check_shared_grids(ut,ti)
        use forcad_core, only: mesh
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(mesh) :: parts(2),joined
        type(connection_t) :: joins(1)
        type(diagnostic) :: issue
        character(:),allocatable :: error
        real(rk),parameter :: origin=2.0_rk**40
        integer :: i,j,k,node,nu
        logical :: ok,valid

        do i=1,2
            parts(i)%samples=[i+2,1,1]
            allocate(parts(i)%points(i+2,1),parts(i)%cells(i+1,2))
            parts(i)%cells(:,1)=[(j,j=1,i+1)]
            parts(i)%cells(:,2)=parts(i)%cells(:,1)+1
        end do
        parts(1)%points(:,1)=origin+[0,1,2]
        parts(2)%points(:,1)=origin+[5,4,3,2]
        call joins(1)%define(1,2,2,2,continuity=-1)
        call topology%check_joins(reshape([3,4],[1,2]),joins,error,issue)
        call joined%join(parts,joins,ok)
        valid=ok.and.issue%ok.and.len(error)==0
        if(valid)valid=all(shape(joined%points)==[6,3]).and.all(shape(joined%cells)==[5,2])
        if(valid)valid=all(joined%points(:,2:)==0).and.joined%cells(2,2)==joined%cells(5,2)
        call ut%test(ti)%check(name='Native X line parts share only the connected endpoint', &
            res=valid,expected=.true.,group='core_multipatch')
        ti=ti+1
        ! This gap is exactly 128 ULP at the translated endpoint. Its size must
        ! not be hidden by a tolerance proportional to the whole world position.
        parts(2)%points(4,1)=origin+2.03125_rk
        call joined%join(parts,joins,ok,issue)
        valid=.not.ok.and.issue%get_code()==1511
        if(valid)valid=.not.topology%matches_connectivity(parts,joins,joined%cells)
        call ut%test(ti)%check(name='A translated gap fails without changing the last joined mesh', &
            res=valid.and.size(joined%points,1)==6,expected=.true.,group='core_multipatch')
        ti=ti+1
        parts(2)%points=reshape([origin+[5,4,3,2],0.0_rk,0.0_rk,0.0_rk,0.0_rk],[4,2])
        call joined%join(parts,joins,ok,issue)
        call ut%test(ti)%check(name='Mixed X and XY storage requires an explicit embedding', &
            res=.not.ok.and.issue%get_code()==1509,expected=.true.,group='core_multipatch')
        ti=ti+1

        do k=1,2
            call parts(k)%clear()
            nu=2*k+1
            parts(k)%samples=[nu,5,1]
            allocate(parts(k)%points(nu*5,2),parts(k)%cells((nu-1)*4,4))
            do j=0,4
                do i=0,nu-1
                    node=i+1+j*nu
                    if(k==1)then
                        parts(k)%points(node,:)=[real(i,rk),real(j,rk)]
                    else
                        parts(k)%points(node,:)=[2.0_rk+0.5_rk*j,real(4-i,rk)]
                    end if
                    if(i<nu-1.and.j<4)parts(k)%cells(1+i+j*(nu-1),:)=node+[0,1,nu,nu+1]
                end do
            end do
        end do
        call joins(1)%define(1,2,2,3,reverse=.true.)
        call topology%check_joins(reshape([3,5,5,5],[2,2]),joins,error,issue)
        call joined%join(parts,joins,ok)
        valid=ok.and.issue%ok
        if(valid)valid=all(shape(joined%points)==[35,3]).and.all(shape(joined%cells)==[24,4])
        if(valid)valid=all(joined%points(:,3)==0).and.all(joined%cells(9:12,1)==[15,12,9,6]).and.joined%cells(12,2)==3
        if(valid)valid=topology%matches_connectivity(parts,joins,joined%cells)
        call ut%test(ti)%check(name='Five reversed edge nodes retain their IDs on native XY sheets', &
            res=valid,expected=.true.,group='core_multipatch')
        ti=ti+1
        do k=1,2
            parts(k)%points=reshape([parts(k)%points(:,1),0.6_rk*parts(k)%points(:,2), &
                0.8_rk*parts(k)%points(:,2)],[size(parts(k)%points,1),3])
        end do
        call joined%join(parts,joins,ok)
        if(ok)ok=size(joined%points,1)==35.and.abs(maxval(joined%points(:,3))-3.2_rk)<epsilon(1.0_rk)
        call ut%test(ti)%check(name='Tilted XYZ sheets preserve their spatial coordinates', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call joined%join(parts,joins(:0),ok)
        if(ok)ok=size(joined%points,1)==40
        call ut%test(ti)%check(name='Without a join coincident edges keep independent IDs', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
    end subroutine check_shared_grids

    subroutine check_mesh_sizing(ut,ti)
        use forcad_core, only: mesh_conflict
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(connection_t) :: joins(2)
        type(mesh_conflict), allocatable :: conflicts(:)
        type(diagnostic) :: issue
        integer, allocatable :: counts(:,:),matched(:,:)
        integer :: request(3,2),total,initial
        logical :: ok

        request=reshape([2,3,4,5,4,7],[3,2])
        call joins(1)%define(1,2,2,1,swap=.true.,flip=[.true.,.false.])
        call topology%resolve_cells(3,2,joins,1,request,counts,issue,.false.,conflicts,total,initial,matched)
        ok=issue%ok.and.total==164.and.initial==164
        if(ok)ok=all(counts==request).and.all(matched(:,1)==[2,7,4]).and.size(conflicts)==1
        if(ok)ok=conflicts(1)%interface_id==1.and.conflicts(1)%axis_a==2.and.conflicts(1)%axis_b==3
        call ut%test(ti)%check(name='Swapped and flipped face reports conflict and keeps selection', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%resolve_cells(3,2,joins,1,request,counts,issue,conforming=.true.,synchronize=.false.)
        call ut%test(ti)%check(name='Stitching rejects unequal counts before generating nodes', &
            res=issue%get_code()==1502.and..not.allocated(counts),expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%resolve_cells(3,2,joins,1,request,counts,issue,total=total,requested_total=initial)
        ok=issue%ok.and.total==196.and.initial==164
        if(ok)ok=all(counts==matched)
        call ut%test(ti)%check(name='Mapped axes synchronize to maxima and preserve exact cell totals', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call joins(1)%define(1,2,2,1,reverse=.true.)
        call joins(2)%define(2,2,3,1)
        call topology%resolve_cells(2,3,joins,2,reshape([1,2,1,2,1,9],[2,3]),counts,issue,conflicts=conflicts)
        ok=issue%ok
        if(ok)ok=all(counts(2,:)==9).and.size(conflicts)==1
        if(ok)ok=conflicts(1)%interface_id==2
        call ut%test(ti)%check(name='Counts propagate through an initially matching reversed edge', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%resolve_cells(3,2,joins,2,request,counts,issue,conflicts=conflicts)
        call ut%test(ti)%check(name='Invalid patch references discard even earlier conflict rows', &
            res=issue%get_code()==1416.and..not.allocated(conflicts).and..not.allocated(counts), &
            expected=.true.,group='core_multipatch')
        ti=ti+1
        call joins(1)%define(1,7,2,1)
        call topology%resolve_cells(3,2,joins,1,request,counts,issue,synchronize=.false.)
        call ut%test(ti)%check(name='Side IDs are checked even without synchronization', &
            res=issue%get_code()==1416.and..not.allocated(counts),expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%resolve_cells(3,2,nconnection=1,requested=request,resolved=counts,err=issue)
        ok=issue%get_code()==1415
        call topology%resolve_cells(3,2,joins,3,request,counts,issue)
        call ut%test(ti)%check(name='Reject missing or short connection storage before indexing', &
            res=ok.and.issue%get_code()==1415,expected=.true.,group='core_multipatch')
        ti=ti+1
        request(1,1)=huge(1)
        call topology%resolve_cells(3,2,joins,0,request,counts,issue,total=total)
        call ut%test(ti)%check(name='Maximum integer cell count cannot overflow the sample count', &
            res=issue%get_code()==1501.and.total==0.and..not.allocated(counts),expected=.true.,group='core_multipatch')
        ti=ti+1
        request=reshape([1,50000,1,1,1,50000],[3,2])
        call joins(1)%define(1,2,2,1)
        call topology%resolve_cells(3,2,joins,1,request,counts,issue,synchronize=.false.,synchronized=matched,total=total)
        ok=issue%ok.and.total==100000
        call topology%resolve_cells(3,2,joins,1,request,counts,issue)
        call ut%test(ti)%check(name='Only applied cell counts must fit the index range', &
            msg="Overflow in synchronized sizing must reject synchronization but allow the original request.", &
            res=ok.and.issue%get_code()==1501.and..not.allocated(counts),expected=.true.,group='core_multipatch')
        ti=ti+1
    end subroutine check_mesh_sizing

    subroutine check_control_correction(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(diagnostic) :: issue
        real(rk) :: points(2,2),target(2,2),origin(2),weight
        real(rk), allocatable :: delta(:,:)
        character(:), allocatable :: message
        logical :: ok
        integer, parameter :: rows(2)=[1,3],cols(2)=[1,2],map(2)=[1,2]
        real(rk), parameter :: vals(2)=[1.0_rk,-1.0_rk],weights(2)=[1.0_rk,2.0_rk]

        points=reshape([1.0_rk,2.0_rk,3.0_rk,4.0_rk],[2,2])
        target=points
        target(:,1)=points(:,1)+2.0_rk
        call topology%control_correction(rows,cols,vals,map,points,weights,target,[2.0_rk,2.0_rk], &
            [.true.,.false.],delta,origin,message)
        ok=len(message)==0.and.allocated(delta)
        if (ok) then
            weight=weights(2)
            call topology%apply_control_correction(points(:,2),weight,delta(2,:),origin)
            ok=maxval(abs(points(:,2)-[4.0_rk,5.0_rk]))<100*epsilon(1.0_rk).and.abs(weight-4.0_rk)<100*epsilon(1.0_rk)
        end if
        call ut%test(ti)%check(name='Pinned 2D edit adjusts the dependent control and weight', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%control_correction(rows,cols,vals,map,points,weights,target,weights, &
            [.true.,.true.],delta,origin,message,diagnostic=issue)
        ok=issue%get_code()==1412.and.message==issue%get_message().and..not.allocated(delta)
        call ut%test(ti)%check(name='Incompatible pinned controls return no correction', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%control_correction(rows,cols,vals,map,points,weights,target,weights, &
            [.true.,.false.],delta,origin,message,max_work_bytes=0_int64,diagnostic=issue)
        ok=issue%get_code()==1411.and.message==issue%get_message().and..not.allocated(delta)
        call ut%test(ti)%check(name='Control correction respects the caller workspace budget', &
            res=ok,expected=.true.,group='core_multipatch')
        ti=ti+1
        call topology%control_correction(rows,cols,vals,map,points,weights,target,[0.0_rk,2.0_rk], &
            [.true.,.false.],delta,origin,message,diagnostic=issue)
        call ut%test(ti)%check(name='Shared and single controls report the same weight error', &
            res=issue%get_code()==1003.and.message==issue%get_message().and..not.allocated(delta), &
            expected=.true.,group='core_multipatch')
        ti=ti+1
    end subroutine check_control_correction

    subroutine run_multipatch_support_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), parameter :: name(3) = ["Curve  ", "Surface", "Volume "]
        character(72), parameter :: nested(0:6)=[character(72) :: &
            "Nested edges reproduce rational fields on both fine spans", &
            "Nested edges detect a gap despite matching endpoints", &
            "Nested surface edges reject incompatible interior weights", &
            "A one-ULP mismatch in a retained knot rejects nested coupling", &
            "Nested edges allow insertion at an existing interior knot", &
            "Nested surface control and weight gradients match differences", &
            "Conflicting coarse edge controls prevent design assembly"]
        character(72), parameter :: faces(0:7)=[character(72) :: &
            "Nested rational faces reproduce fields in all eight orientations", &
            "Nested volume faces accept refinement along just one tangent", &
            "Nested volume faces reject incompatible interior weights", &
            "Crossed face refinements reject direct coarse-to-fine coupling", &
            "Nested volume faces detect a geometry defect inside the face", &
            "Polynomial and rational nested volume faces admit a common trace", &
            "Shifting a retained face knot by one ULP rejects nested coupling", &
            "Nested volume control and weight gradients match differences"]
        integer, parameter :: power = 3*maxexponent(1.0_rk)/4, distance = maxexponent(1.0_rk)/2
        integer, parameter :: least = minexponent(1.0_rk)-digits(1.0_rk)
        integer :: dim, side, order, sign, ea, eb
        logical :: ok

        call ut%test(ti)%check(name="Second derivatives of a cubic across a one-ULP span", &
            res=narrow_cubic_derivative(),expected=.true.,group="core_multipatch")
        ti = ti + 1
        do dim=2,3
            ok=.true.
            do side=0,merge(2,15,dim==2),merge(2,1,dim==2)
                if (.not.paired_rule(dim,side,.false.)) ok=.false.
                if (.not.paired_rule(dim,side,.true.)) ok=.false.
            end do
            call ut%test(ti)%check(name=trim(name(dim))//" paired quadrature integrates every oriented knot cell", &
                res=ok,expected=.true.,group="core_multipatch")
            ti=ti+1
        end do
        call ut%test(ti)%check(name="Translated knot domains round paired midpoints independently", &
            res=translated_midpoints(),expected=.true.,group="core_multipatch")
        ti=ti+1
        call ut%test(ti)%check(name="Paired quadrature measures a quarter circle and quarter cylinder", &
            res=paired_quarter_circle(),expected=.true.,group="core_multipatch")
        ti=ti+1
        call ut%test(ti)%check(name="Paired quadrature rejects bad requests and unrepresentable nodes", &
            res=invalid_paired_rules(),expected=.true.,group="core_multipatch")
        ti=ti+1
        call knot_interface_tests(ut, ti)
        do order=0,ubound(nested,1)
            ok=.true.
            do side=0,7
                if (.not.nested_surface_edge(btest(side,0),btest(side,1),btest(side,2),order)) ok=.false.
            end do
            call ut%test(ti)%check(name=trim(nested(order)),res=ok,expected=.true.,group="core_multipatch")
            ti=ti+1
        end do
        do order=0,ubound(faces,1)
            ok=.true.
            do side=0,31
                if (.not.nested_volume_face(side,order)) ok=.false.
            end do
            call ut%test(ti)%check(name=trim(faces(order)),res=ok,expected=.true.,group="core_multipatch")
            ti=ti+1
        end do
        ok=.true.
        do order=0,2
            if (.not.nested_volume_chain(order)) ok=.false.
        end do
        call ut%test(ti)%check(name="Nested volume gradients agree along a chain and both cube paths", &
            res=ok,expected=.true.,group="core_multipatch")
        ti=ti+1
        call ut%test(ti)%check(name="Subnormal weights retain one-ULP motion in nested gradients", &
            res=scaled_nested_gradient(),expected=.true.,group="core_multipatch")
        ti=ti+1
        call ut%test(ti)%check(name="Curve G1 transition keeps finite endpoint coefficients", &
            res=scaled_curve_jet(), expected=.true., group="core_multipatch")
        ti = ti + 1
        call ut%test(ti)%check(name="Unclamped endpoint preserves the sum of half subnormal weights", &
            res=unclamped_denominator(), expected=.true., group="core_multipatch")
        ti = ti + 1
        call ut%test(ti)%check(name="Projective edge scale preserves ordinary-field collocation", &
            res=projective_edge(), expected=.true., group="core_multipatch")
        ti = ti + 1
        call ut%test(ti)%check(name="Shared C0 weights within roundoff leave no solver equation", &
            res=rounded_shared_edge(),expected=.true.,group="core_multipatch")
        ti = ti + 1
        do dim = 2, 3
            ok = .true.
            do side = 1, 2
                do order = 1, 2
                    if (.not. affine_interface(dim, side, order, .false.)) ok = .false.
                    if (.not. affine_interface(dim, side, order, .true.)) ok = .false.
                end do
            end do
            call ut%test(ti)%check(name=trim(name(dim))//" oriented C1 rows span the actual endpoint support", &
                res=ok, expected=.true., group="core_multipatch")
            ti = ti + 1
        end do
        do dim = 1, 3
            call ut%test(ti)%check(name=trim(name(dim))//" design gradients match simultaneous finite differences", &
                res=matching_design_gradient(dim),expected=.true.,group="core_multipatch")
            ti = ti + 1
            call ut%test(ti)%check(name=trim(name(dim))//" active elements and C1 rows share solver IDs", &
                res=active_interface(dim),expected=.true.,group="core_multipatch")
            ti = ti + 1
            ok = .true.
            do sign = -1, 1, 2
                if (.not. rational_interface(dim,power*sign,-power*sign,0,.true.)) ok = .false.
                if (dim>1) then
                    if (.not. rational_interface(dim,power*sign,-power*sign,0,.false.)) ok = .false.
                end if
                if (.not. rational_interface(dim,power*sign,power*sign,distance*sign,.true.)) ok = .false.
                if (.not. rational_interface(dim,power*sign,power*sign,distance*sign,.false.)) ok = .false.
            end do
            if (.not. rational_interface(dim,least/2,least/2-least,0,.true.)) ok = .false.
            if (.not. rational_interface(dim,least,least,0,.true.)) ok = .false.
            call ut%test(ti)%check(name=trim(name(dim))//" rational interface shape and rows across weight scales", &
                res=ok, expected=.true., group="core_multipatch")
            ti = ti + 1
            ok = .true.
            do side=1,2
                ea = merge(0,2,side==1)
                eb = 2-ea
                if (.not. rational_interface(dim,ea,eb,0,.true.,side)) ok = .false.
                if (.not. rational_interface(dim,ea,eb,0,.true.,side,continuity=1)) ok = .false.
                if (dim>1) then
                    if (.not. rational_interface(dim,ea,eb,0,.false.,side)) ok = .false.
                end if
            end do
            call ut%test(ti)%check(name=trim(name(dim))//" mixed traces use boundary weights and normal derivatives", &
                res=ok, expected=.true., group="core_multipatch")
            ti = ti + 1
        end do
    end subroutine run_multipatch_support_tests

    ! The common trace is (2s,t,s+t). Its edge speed is sqrt(5) and its face area density is 3.
    logical function paired_rule(ndim,orientation,back) result(ok)
        integer, intent(in) :: ndim,orientation
        logical, intent(in) :: back
        type(multipatch_surface) :: edges
        type(multipatch_volume) :: faces
        type(surface_t) :: sa,sb
        type(volume_t) :: va,vb
        type(diagnostic) :: err
        real(rk), parameter :: unit(4)=[0,0,1,1],normal(4)=4*unit-3,s(4)=4*unit+2,t(4)=4*unit-2
        real(rk), parameter :: u(4)=2*unit+11,v(4)=6*unit-8
        real(rk) :: cp_a(2**ndim,3),cp_b(2**ndim,3),corner(3),ab(2),break_b(2),breaks(5,2)
        real(rk), allocatable :: a(:,:),b(:,:),tmp(:,:),w(:),x(:),y(:)
        real(rk) :: jac,expected
        integer :: i,j,mode,q,ng(ndim-1),nq,degree(2)
        logical :: flip(2),swap,inverse(2),reverse
        logical, allocatable :: cell(:)

        ok=.false.
        swap=ndim==3.and.btest(orientation,0)
        flip=[btest(orientation,1),btest(orientation,2)]
        inverse=flip
        if (swap) inverse=flip([2,1])
        do i=1,2**ndim
            corner=[(real(ibits(i-1,j-1,1),rk),j=1,3)]
            cp_a(i,:)=[2*corner(2),corner(3),sum(corner)-1]
            ab=corner(:2)
            where (flip) ab=1-ab
            if (swap) ab=ab([2,1])
            if (ndim==2) ab(2)=0
            cp_b(i,:)=[2*ab(1),ab(2),sum(ab)+corner(ndim)]
        end do
        if (ndim==2) then
            call sa%define(normal,s,cp_a,degree=[1,1])
            call sb%define(u,normal+6,cp_b,degree=[1,1])
            call sa%insert_knots(2,[3.0_rk,4.0_rk],[2,1])
            call sb%insert_knots(1,[11.75_rk,12.0_rk],[1,1])
            call edges%add_patch(sa)
            call edges%add_patch(sb)
            if (back) then
                call edges%connect(2,"v_min",1,"u_max",continuity=-1,reverse=flip(1))
            else
                call edges%connect(1,"u_max",2,"v_min",continuity=-1,reverse=flip(1))
            end if
            if (.not.edges%err%ok) return
        else
            call va%define(normal,s,t,cp_a,degree=[1,1,1])
            call vb%define(u,v,normal+6,cp_b,degree=[1,1,1])
            call va%insert_knots(2,[3.0_rk,4.0_rk],[2,1])
            call va%insert_knots(3,[0.0_rk,1.0_rk],[1,1])
            call vb%insert_knots(1,[11.75_rk,12.0_rk],[1,1])
            call vb%insert_knots(2,[-5.0_rk,-4.25_rk],[1,1])
            call faces%add_patch(va)
            call faces%add_patch(vb)
            reverse=btest(orientation,3)
            if (back) then
                call faces%connect(2,"w_min",1,"u_max",continuity=-1,swap=swap,flip=inverse.neqv.reverse,reverse=reverse)
            else
                call faces%connect(1,"u_max",2,"w_min",continuity=-1,swap=swap,flip=flip.neqv.reverse,reverse=reverse)
            end if
            if (.not.faces%err%ok) return
        end if

        break_b=[0.375_rk,0.625_rk]
        where (flip) break_b=1-break_b
        if (swap) break_b=break_b([2,1])
        breaks(:,1)=[0.0_rk,0.25_rk,min(0.5_rk,break_b(1)),max(0.5_rk,break_b(1)),1.0_rk]
        breaks(:,2)=[0.0_rk,min(0.5_rk,break_b(2)),max(0.5_rk,break_b(2)),0.75_rk,1.0_rk]
        do mode=0,1
            ng=2
            if (ndim==2) then
                if (mode==0) then
                    call edges%interface_quadrature(1,a,b,w,err=err)
                    jac=merge(2,4,back)
                else
                    ng(1)=3
                    call edges%interface_quadrature(1,a,b,w,ng,physical=.true.,err=err)
                    jac=sqrt(5.0_rk)
                end if
            else
                if (mode==0) then
                    call faces%interface_quadrature(1,a,b,w,err=err)
                    jac=merge(12,16,back)
                else
                    ng(1)=3
                    call faces%interface_quadrature(1,a,b,w,ng,physical=.true.,err=err)
                    jac=3
                end if
            end if
            nq=product(4*ng)
            if (.not.err%ok.or.size(w)/=nq.or.any(shape(a)/=[nq,ndim]).or.any(shape(b)/=[nq,ndim])) return
            if (any(w<=0.0_rk)) return
            if (back) then
                call move_alloc(a,tmp)
                call move_alloc(b,a)
                call move_alloc(tmp,b)
            end if
            if (any(a(:,1)/=1.0_rk).or.any(b(:,ndim)/=3.0_rk)) return
            x=(a(:,2)-2)/4
            y=0*x
            if (ndim==3) y=(a(:,ndim)+2)/4
            do q=1,nq
                ab=[x(q),y(q)]
                if (swap) ab=ab([2,1])
                where (flip) ab=1-ab
                if (abs(b(q,1)-(11+2*ab(1)))>2.0e-14_rk) return
                if (ndim==3.and.abs(b(q,2)-(-8+6*ab(2)))>2.0e-14_rk) return
            end do
            ! Use the highest exact Gauss moment on each native axis of the integration side.
            degree=3
            if (mode==1) degree(merge(2,1,back.and.swap))=5
            do j=1,merge(4,1,ndim==3)
                do i=1,4
                    cell=x>breaks(i,1).and.x<breaks(i+1,1)
                    expected=moment(breaks(i,1),breaks(i+1,1),degree(1))
                    if (ndim==3) then
                        cell=cell.and.y>breaks(j,2).and.y<breaks(j+1,2)
                        expected=expected*moment(breaks(j,2),breaks(j+1,2),degree(2))
                    end if
                    if (count(cell)/=product(ng)) return
                    if (abs(sum(w*(1+x**degree(1))*(1+y**degree(2)),mask=cell)-jac*expected)>2.0e-13_rk*jac) return
                end do
            end do
        end do
        ok=.true.
    contains
        pure real(rk) function moment(lo,hi,p)
            real(rk), intent(in) :: lo,hi
            integer, intent(in) :: p
            moment=hi-lo+(hi**(p+1)-lo**(p+1))/(p+1)
        end function moment
    end function paired_rule

    logical function translated_midpoints() result(ok)
        real(rk), parameter :: origin=2.0_rk**52,unit(4)=[0,0,1,1]
        real(rk), parameter :: net(6,2)=reshape([0,1,0,1,0,1,0,0,1,1,2,2],[6,2])
        real(rk), allocatable :: xa(:,:),xb(:,:),w(:)
        type(surface_t) :: a,b
        type(multipatch_surface) :: mp
        type(diagnostic) :: err
        call a%define(unit,origin+[0,0,9,32,32],net,degree=[1,1])
        call b%define(unit,[0.0_rk,0.0_rk,17.5_rk,128.0_rk,128.0_rk],net,degree=[1,1])
        call mp%add_patch(a)
        call mp%add_patch(b)
        call mp%connect(1,"u_max",2,"u_min",continuity=-1)
        call mp%interface_quadrature(1,xa,xb,w,[1],err=err)
        ok=err%ok.and.size(w)==3
        if (.not.ok) return
        ! The middle cell on A spans exact offsets 4.375 to 9, even though 4.375 rounds to 4.
        ok=all(xa(:,2)-origin==[2,7,20]).and.all(xb(:,2)==[8.75_rk,26.75_rk,82.0_rk]).and. &
            all(w==[4.375_rk,4.625_rk,23.0_rk])
    end function translated_midpoints

    logical function paired_quarter_circle() result(ok)
        type(surface_t) :: a,b
        type(volume_t) :: va,vb
        type(multipatch_surface) :: edges
        type(multipatch_volume) :: faces
        type(diagnostic) :: err
        real(rk), parameter :: unit(4)=[0,0,1,1],quadratic(6)=[0,0,0,1,1,1]
        real(rk), parameter :: arc(2,3)=reshape([1,0,1,1,0,1],[2,3]),length=acos(-1.0_rk)/2
        real(rk) :: net(12,3),weights(12)
        real(rk), allocatable :: xa(:,:),xb(:,:),w(:)
        real(rk) :: cube(8,3)
        integer, parameter :: powers(3)=[-1040,-600,600]
        integer :: i,j,k
        do i=1,12
            j=1+mod((i-1)/2,3)
            k=mod(i-1,2)
            net(i,:)=[(1+k)*arc(:,j),real((i-1)/6,rk)]
            weights(i)=merge(sqrt(0.5_rk),1.0_rk,j==2)
        end do
        call a%define(unit,quadratic,net(:6,:),weights=weights(:6),degree=[1,2])
        call va%define(unit,quadratic,unit,net,weights=weights,degree=[1,2,1])
        net(:,:2)=0.5_rk*net(:,:2)
        call b%define(unit,quadratic,net(:6,:),weights=8*weights(:6),degree=[1,2])
        call vb%define(unit,quadratic,unit,net,weights=8*weights,degree=[1,2,1])
        call a%insert_knots(2,[0.25_rk],[1])
        call va%insert_knots(2,[0.25_rk],[1])
        call b%elevate_degree(2,1)
        call b%insert_knots(2,[0.625_rk],[1])
        call vb%insert_knots(2,[0.625_rk],[1])
        call edges%add_patch(a)
        call edges%add_patch(b)
        call faces%add_patch(va)
        call faces%add_patch(vb)
        call edges%connect(1,"u_min",2,"u_max",continuity=-1)
        call faces%connect(1,"u_min",2,"u_max",continuity=-1)
        call edges%interface_quadrature(1,xa,xb,w,[10],physical=.true.,err=err)
        ok=err%ok.and.size(w)==30.and.abs(sum(w)-length)<2.0e-13_rk
        call edges%interface_quadrature(1,xa,xb,w,err=err)
        ok=ok.and.err%ok.and.size(w)==12
        call faces%interface_quadrature(1,xa,xb,w,[10,2],physical=.true.,err=err)
        ok=ok.and.err%ok.and.size(w)==60.and.abs(sum(w)-length)<2.0e-13_rk
        ! Normalized unit square on a native domain whose area exceeds or underflows binary64.
        do i=1,8
            cube(i,:)=[(real(ibits(i-1,j-1,1),rk),j=1,3)]
        end do
        do i=1,size(powers)
            if (.not. check_scaled_quadrature(cube,powers(i))) ok=.false.

        end do
    end function paired_quarter_circle

    logical function invalid_paired_rules() result(ok)
        type(surface_t) :: a,b
        type(multipatch_surface) :: mp,collapsed,long_edge
        type(diagnostic) :: err
        real(rk), parameter :: unit(4)=[0,0,1,1]
        real(rk), allocatable :: x(:,:),y(:,:),w(:)
        real(rk) :: net(4,2),amplitude
        integer :: i
        call a%rectangle([1.0_rk,1.0_rk],[2,2])
        b=a
        call a%insert_knots(2,[0.5_rk],[1])
        call b%insert_knots(2,[nearest(0.5_rk,1.0_rk)],[1])
        call mp%add_patch(a)
        call mp%add_patch(b)
        call mp%connect(1,"u_max",2,"u_min",continuity=-1)
        ok=mp%err%ok
        if (.not.ok) return
        do i=1,4
            select case (i)
            case (1)
                call mp%interface_quadrature(2,x,y,w,err=err)
            case (2)
                call mp%interface_quadrature(1,x,y,w,[0],err=err)
            case (3)
                call mp%interface_quadrature(1,x,y,w,[2,2],err=err)
            case default
                call mp%interface_quadrature(1,x,y,w,[1],err=err)
            end select
            ok=ok.and..not.err%ok.and.size(x)==0.and.size(y)==0.and.size(w)==0
        end do
        call a%define(unit,unit,reshape([0,1,0,1,0,0,0,0],[4,2])*1.0_rk,degree=[1,1])
        call collapsed%add_patch(a)
        call collapsed%add_patch(a)
        call collapsed%connect(1,"u_min",2,"u_min",continuity=-1)
        call collapsed%interface_quadrature(1,x,y,w,err=err)
        ok=ok.and.err%ok.and.abs(sum(w)-1)<2.0e-14_rk
        call collapsed%interface_quadrature(1,x,y,w,physical=.true.,err=err)
        ok=ok.and..not.err%ok.and.size(x)==0.and.size(y)==0.and.size(w)==0
        ! Edge length 2**1024. Each half is representable, a one-node physical weight is not.
        amplitude=scale(1.0_rk,1023)
        net(:,1)=[-amplitude,-amplitude,amplitude,amplitude]
        net(:,2)=[0,1,0,1]
        call a%define(unit,unit,net,degree=[1,1])
        call long_edge%add_patch(a)
        call long_edge%add_patch(a)
        call long_edge%connect(1,"u_min",2,"u_min",continuity=-1)
        call long_edge%interface_quadrature(1,x,y,w,[1],physical=.true.,err=err)
        ok=ok.and..not.err%ok.and.size(x)==0.and.size(y)==0.and.size(w)==0
        call long_edge%interface_quadrature(1,x,y,w,[2],physical=.true.,err=err)
        ok=ok.and.err%ok.and.size(w)==2.and.all(abs(w/amplitude-1)<2.0e-14_rk)
    end function invalid_paired_rules

    logical function nested_surface_edge(reverse,fine_first,polynomial,scenario) result(ok)
        logical, intent(in) :: reverse,fine_first,polynomial
        integer, intent(in) :: scenario
        real(rk), parameter :: unit(4)=[0,0,1,1],bezier(6)=[0,0,0,1,1,1],tol=2.0e-13_rk
        ! Quadratic de Casteljau subdivision at 1/4, in homogeneous coordinates.
        real(rk) :: transfer(5,3),rational(5,3),weights(3),wf(5),fine_knots(8)
        real(rk) :: xc(6,2),xf(10,2),t,s
        real(rk), allocatable :: bc(:),bf(:),val(:)
        integer, allocatable :: row(:),col(:),map(:)
        integer :: i,j,mode,coarse_ids(3),fine_ids(5)
        type(surface_t) :: coarse,fine
        type(multipatch_surface) :: mp
        type(diagnostic) :: err

        transfer=reshape([16,12,9,0,0, 0,4,6,12,0, 0,0,1,4,16],[5,3])/16.0_rk
        if (reverse) transfer=transfer(5:1:-1,:)
        s=merge(5,3,reverse)
        fine_knots=[2.0_rk,2.0_rk,2.0_rk,s,s,6.0_rk,6.0_rk,6.0_rk]
        weights=[1,3,2]
        if (polynomial) weights=1
        wf=matmul(transfer,weights)
        do i=1,3
            rational(:,i)=transfer(:,i)*weights(i)/wf
        end do
        xc(2::2,1)=[1.0_rk,1.75_rk,1.0_rk]
        xc(2::2,2)=[0.0_rk,0.5_rk,1.0_rk]
        xc(1::2,:)=xc(2::2,:)
        xc(1::2,1)=xc(1::2,1)-1
        xf(:5,:)=matmul(rational,xc(2::2,:))
        xf(6:,:)=xf(:5,:)
        xf(6:,1)=xf(6:,1)+1
        if (scenario==1) xf(3,1)=xf(3,1)+0.125_rk
        if (scenario==2) wf(3)=1.125_rk*wf(3)
        call coarse%define(unit,bezier,xc,weights=weights([1,1,2,2,3,3]),degree=[1,2])
        if (scenario==3) call coarse%insert_knots(2,[nearest(0.25_rk,1.0_rk)],[1])
        if (scenario==4) call coarse%insert_knots(2,[0.25_rk],[1])
        call fine%define(fine_knots,unit,xf,weights=[8*wf,16*wf],degree=[2,1])
        call mp%add_patch(coarse)
        call mp%add_patch(fine)
        if (fine_first) then
            call mp%connect(2,"v_min",1,"u_max",0,reverse=reverse)
        else
            call mp%connect(1,"u_max",2,"v_min",0,reverse=reverse)
        end if
        if (scenario==3) then
            ok=.not.mp%err%ok.and.mp%connection_count()==0
            return
        end if
        ok=mp%err%ok.and.mp%connection_count()==1
        if (.not.ok) return
        ok=mp%is_valid().eqv.(scenario/=1.and.scenario/=2)
        if (scenario==6.and.ok) then
            ! Two quadratic masters have coincident geometry and independent middle controls.
            call mp%add_patch(coarse)
            call mp%connect(3,"u_max",2,"v_min",0,reverse=reverse)
            ok=mp%is_valid().and.mp%connection_count()==2
            call mp%assemble_sensitivities(local_dlogWc=spread(1.0_rk,1,22),dlogWc=val,err=err,map=map)
            ok=ok.and..not.err%ok.and.size(map)==0.and.size(val)==0
            return
        end if
        if (scenario==2) then
            call mp%dof_constraint(row,col,val,field=.true.,err=err)
            ok=ok.and..not.err%ok.and.size(row)==1.and.size(val)==0
        end if
        if (scenario==5.and.ok) then
            call fine%basis(parameters=[3.375_rk,0.375_rk],Tgc=bf)
            ok=nested_point_gradient(mp,[2,4,6],transfer,xc,weights([1,1,2,2,3,3]),xf,[8*wf,16*wf],bf)
        end if
        if (.not.ok.or.scenario/=0) return

        map=mp%dof_map(active_only=.true.)
        if (size(map)/=16) then
            ok=.false.
            return
        end if
        ok=all(map==[(i,i=1,16)])
        coarse_ids=[2,4,6]
        fine_ids=[7,8,9,10,11]
        do mode=1,3
            if (mode==1) then
                call mp%dof_constraint(row,col,val,err=err)
                ok=ok.and.transfer_rows(row,col,val,coarse_ids,fine_ids,8*transfer,16)
            else
                call mp%dof_constraint(row,col,val,field=.true.,active_only=mode==3,err=err)
                ok=ok.and.transfer_rows(row,col,val,coarse_ids,fine_ids,rational,16)
            end if
            ok=ok.and.err%ok
        end do
        do j=1,7,2
            t=j/8.0_rk
            call coarse%basis(parameters=[1.0_rk,t],Tgc=bc)
            call fine%basis(parameters=[2+4*merge(1-t,t,reverse),0.0_rk],Tgc=bf)
            ok=ok.and.maxval(abs(matmul(bf(:5),rational)-bc(coarse_ids)))<tol
        end do
    end function nested_surface_edge

    ! Check each fine-control equation independently of row order, sign and equilibration.
    logical function transfer_rows(row,col,val,coarse,fine,transfer,n) result(ok)
        integer, intent(in) :: row(:),col(:),coarse(:),fine(:),n
        real(rk), intent(in) :: val(:),transfer(:,:)
        real(rk) :: actual(n)
        logical :: seen(size(fine))
        integer :: i,j,k
        ok=.false.
        if (size(row)/=size(fine)+1.or.any(col<1).or.any(col>n)) return
        if (row(1)/=1.or.row(size(row))/=size(col)+1.or.size(val)/=size(col).or.any(row(2:)<=row(:size(fine)))) return
        seen=.false.
        do i=1,size(fine)
            actual=0
            do j=row(i),row(i+1)-1
                actual(col(j))=actual(col(j))+val(j)
            end do
            k=maxloc(abs(actual(fine)),dim=1)
            if (actual(fine(k))==0) return
            seen(k)=.true.
            actual=actual/actual(fine(k))
            actual(fine(k))=actual(fine(k))-1
            actual(coarse)=actual(coarse)+transfer(k,:)
            if (.not.(maxval(abs(actual))<2.0e-13_rk)) return
        end do
        ok=all(seen)
    end function transfer_rows

    logical function nested_volume_face(orientation,scenario) result(ok)
        integer, intent(in) :: orientation,scenario
        real(rk), parameter :: normal(6)=[-1,0,0,1,1,2],unit(4)=[0,0,1,1],bezier(6)=[0,0,0,1,1,1]
        ! Single knot insertion into the linear and quadratic Bernstein bases at 1/4 and 3/4.
        real(rk), parameter :: linear(3,2)=reshape([4,3,0,0,1,4],[3,2])/4.0_rk
        real(rk) :: quad(4,3),xc(24,3),wc(24),weights(6),uv(2),mapped(2),x,y
        real(rk), allocatable :: ku(:),kv(:),transfer(:,:),rational(:,:),wf(:),xf(:,:),bc(:),bf(:),val(:)
        integer, allocatable :: row(:),col(:),map(:),fine_ids(:),storage_elem(:,:),solver_elem(:,:)
        integer :: coarse_ids(6),nf(2),degree(2),ij(2),n,i,j,k,lo,hi
        logical :: flip(2),inverse_flip(2),swap,fine_first,one_axis,reverse
        type(volume_t) :: coarse,fine
        type(multipatch_volume) :: mp
        type(diagnostic) :: err

        swap=btest(orientation,0)
        flip=[btest(orientation,1),btest(orientation,2)]
        fine_first=btest(orientation,3)
        reverse=btest(orientation,4)
        one_axis=scenario==1.or.scenario==3.or.(scenario==7.and.reverse)
        nf=[3,4]
        degree=[1,2]
        ku=[0.0_rk,0.0_rk,0.25_rk,1.0_rk,1.0_rk]
        kv=[0.0_rk,0.0_rk,0.0_rk,0.75_rk,1.0_rk,1.0_rk,1.0_rk]
        quad=reshape([4,1,0,0, 0,3,1,0, 0,0,3,4],[4,3])/4.0_rk
        if (one_axis) then
            nf(2)=3
            kv=bezier
            quad=0
            do i=1,3
                quad(i,i)=1
            end do
        end if
        inverse_flip=flip
        if (swap) then
            nf=nf(2:1:-1)
            degree=degree(2:1:-1)
            call move_alloc(ku,val)
            call move_alloc(kv,ku)
            call move_alloc(val,kv)
            inverse_flip=flip(2:1:-1)
        end if
        if (flip(1)) ku=1-ku(size(ku):1:-1)
        if (flip(2)) kv=1-kv(size(kv):1:-1)
        n=product(nf)
        allocate(transfer(n,6),rational(n,6),xf(2*n,3))
        weights=[1,3,2,4,5,2]
        if (scenario==5) weights=1
        do j=1,6
            x=mod(j-1,2)
            y=((j-1)/2)/2.0_rk
            lo=4*j-3
            hi=4*j
            coarse_ids(j)=hi-1
            xc(lo:hi,1)=[-1,0,1,2]+x*y/4
            xc(lo:hi,2)=x
            xc(lo:hi,3)=y
            wc(lo:hi)=weights(j)
            do i=1,n
                ij=[mod(i-1,nf(1)),(i-1)/nf(1)]+1
                where (flip) ij=nf+1-ij
                if (swap) ij=ij(2:1:-1)
                transfer(i,j)=linear(ij(1),1+mod(j-1,2))*quad(ij(2),1+(j-1)/2)
            end do
        end do
        wf=matmul(transfer,weights)
        do j=1,6
            rational(:,j)=transfer(:,j)*weights(j)/wf
        end do
        xf(:n,:)=matmul(rational,xc(coarse_ids,:))
        xf(n+1:,:)=xf(:n,:)
        xf(n+1:,1)=xf(n+1:,1)+1
        if (scenario==2) wf(nf(1)+2)=wf(nf(1)+2)*1.125_rk
        if (scenario==4) xf(nf(1)+2,1)=xf(nf(1)+2,1)+0.125_rk
        call coarse%define(normal,unit,bezier,xc,weights=wc,degree=[1,1,2])
        if (scenario==3) call coarse%insert_knots(3,[0.5_rk],[1])
        if (scenario==6) call coarse%insert_knots(2,[nearest(0.25_rk,1.0_rk)],[1])
        call fine%define(ku,kv,unit,xf,weights=[8*wf,16*wf],degree=[degree,1])
        call mp%add_patch(coarse)
        call mp%add_patch(fine)
        if (fine_first) then
            call mp%connect(2,"w_min",1,"u_max",swap=swap,flip=inverse_flip.neqv.reverse,reverse=reverse)
        else
            call mp%connect(1,"u_max",2,"w_min",swap=swap,flip=flip.neqv.reverse,reverse=reverse)
        end if
        if (scenario==3.or.scenario==6) then
            ok=.not.mp%err%ok.and.mp%connection_count()==0
            return
        end if
        ok=mp%err%ok.and.mp%connection_count()==1
        if (.not.ok) return
        ok=mp%is_valid().eqv.(scenario/=2.and.scenario/=4)
        if (scenario==2) then
            call mp%dof_constraint(row,col,val,field=.true.,err=err)
            ok=ok.and..not.err%ok.and.size(row)==1.and.size(val)==0
        end if
        if (.not.ok.or.scenario==2.or.scenario==4) return
        if (scenario==7) then
            call fine%basis(parameters=[0.375_rk,0.6875_rk,0.375_rk],Tgc=bf)
            ok=nested_point_gradient(mp,coarse_ids,transfer,xc,wc,xf,[8*wf,16*wf],bf)
            return
        end if
        fine_ids=[(24+i,i=1,n)]
        map=mp%dof_map(active_only=.true.)
        if (size(map)/=24+2*n) then
            ok=.false.
            return
        end if
        ok=all(map(coarse_ids)==[(2*i,i=1,6)]).and.all(map(fine_ids)==fine_ids-12)
        if (.not.ok) return
        storage_elem=mp%elements()
        solver_elem=mp%elements(active_only=.true.)
        ok=all(reshape(solver_elem,[size(solver_elem)])==map(reshape(storage_elem,[size(storage_elem)])))
        call mp%dof_constraint(row,col,val,err=err)
        ok=ok.and.err%ok.and.transfer_rows(row,col,val,coarse_ids,fine_ids,8*transfer,size(map))
        call mp%dof_constraint(row,col,val,active_only=.true.,err=err)
        ok=ok.and.err%ok.and.transfer_rows(row,col,val,map(coarse_ids),map(fine_ids),rational,maxval(map))
        do k=0,3
            uv=[merge(0.625_rk,0.125_rk,btest(k,0)),merge(0.875_rk,0.375_rk,btest(k,1))]
            mapped=uv
            if (swap) mapped=uv(2:1:-1)
            where (flip) mapped=1-mapped
            call coarse%basis(parameters=[1.0_rk,uv],Tgc=bc)
            call fine%basis(parameters=[mapped,0.0_rk],Tgc=bf)
            ok=ok.and.maxval(abs(matmul(bf(:n),rational)-bc(coarse_ids)))<2.0e-13_rk
        end do
    end function nested_volume_face

    ! Differentiate half the squared distance to a point inside the fine patch.
    ! Rebuild its boundary independently by subdivision in homogeneous coordinates.
    logical function nested_point_gradient(mp,coarse_ids,t,xc,wc,xf,wf,basis) result(ok)
        class(*), intent(in) :: mp
        integer, intent(in) :: coarse_ids(:)
        real(rk), intent(in) :: t(:,:),xc(:,:),wc(:),xf(:,:),wf(:),basis(:)
        real(rk), parameter :: h=1.0e-5_rk
        real(rk) :: point(size(xf,2)),bx(size(wc)+size(wf),size(xf,2)),bw(size(bx,1))
        real(rk) :: expected,plus,minus
        real(rk), allocatable :: gx(:,:),gw(:)
        integer, allocatable :: map(:),map_only(:),independent(:),active(:)
        integer :: nc,n,nd,i,j,k,id,mode
        type(diagnostic) :: err

        nc=size(wc)
        n=size(t,1)
        nd=size(xf,2)
        point=matmul(basis,xf)
        bx=0
        bx(nc+1:,:)=spread(basis,2,nd)*spread(point,1,size(wf))
        bw=0
        bw(nc+1:)=basis*(matmul(xf,point)-dot_product(point,point))
        independent=[coarse_ids,(nc+i,i=n+1,size(wf))]
        ok=.false.
        do mode=1,2
            ! Mode 2 freezes the point basis. Only the changing fine control positions
            ! can then contribute to derivatives with respect to coarse log weights.
            select type(mp)
            type is(multipatch_surface)
                if (mode==1) then
                    active=mp%dof_map(active_only=.true.)
                    call mp%assemble_sensitivities(map=map_only,err=err)
                    if (.not.err%ok) return
                    call mp%assemble_sensitivities(bx,bw,gx,gw,err,map)
                else
                    call mp%assemble_sensitivities(local_dXc=bx,dlogWc=gw,err=err)
                end if
            type is(multipatch_volume)
                if (mode==1) then
                    active=mp%dof_map(active_only=.true.)
                    call mp%assemble_sensitivities(map=map_only,err=err)
                    if (.not.err%ok) return
                    call mp%assemble_sensitivities(bx,bw,gx,gw,err,map)
                else
                    call mp%assemble_sensitivities(local_dXc=bx,dlogWc=gw,err=err)
                end if
            end select
            if (.not.err%ok) return
            if (size(map)/=size(bw).or.size(map_only)/=size(bw)) return
            if (any(map/=map_only).or.size(gw)/=maxval(map).or.any(shape(gx)/=[size(gw),nd])) return
            if (size(gw)/=count(active>0)-n.or.any(map/=0.and.active==0)) return
            if (any(map(independent)<=0).or.abs(sum(gw))>2.0e-12_rk.or.maxval(abs(gw))<1.0e-7_rk) return
            do i=1,n
                id=0
                if (count(t(i,:)>0)==1) id=map(coarse_ids(maxloc(t(i,:),dim=1)))
                if (map(nc+i)/=id) return
            end do
            do i=1,size(independent)
                j=independent(i)
                do k=0,merge(nd,0,mode==1)
                    expected=gw(map(j))
                    if (k>0) expected=gx(map(j),k)
                    plus=objective(h,j,k)
                    minus=objective(-h,j,k)
                    if (.not.(abs(expected-(plus-minus)/(2*h))<2.0e-8_rk)) return
                end do
            end do
        end do
        ok=.true.
    contains
        real(rk) function objective(step,j,component) result(value)
            real(rk), intent(in) :: step
            integer, intent(in) :: j,component
            real(rk) :: x(size(bx,1),nd),w(size(bw)),b(size(wf)),den(n),p(nd)
            integer :: d
            w=[wc,wf]
            x(:nc,:)=xc
            x(nc+1:,:)=xf
            if (component==0) then
                w(j)=w(j)*exp(step)
            else
                x(j,component)=x(j,component)+step
            end if
            den=matmul(t,w(coarse_ids))
            w(nc+1:nc+n)=wf(:n)*den/matmul(t,wc(coarse_ids))
            do d=1,nd
                x(nc+1:nc+n,d)=matmul(t,w(coarse_ids)*x(coarse_ids,d))/den
            end do
            b=basis
            if (mode==1) b=b*w(nc+1:)/wf
            p=matmul(b,x(nc+1:,:))/sum(b)
            value=0.5_rk*dot_product(p,p)
        end function objective
    end function nested_point_gradient

    logical function nested_volume_chain(order) result(ok)
        integer, intent(in) :: order
        real(rk), parameter :: h=1.0e-5_rk
        type(volume_t) :: patch
        type(multipatch_volume) :: mp
        type(diagnostic) :: err
        real(rk) :: x(8,3),w(8),bx(48,3),bw(48),z(2),weight(2),value(2),deriv
        real(rk), allocatable :: gx(:,:),gw(:)
        integer, allocatable :: map(:)
        integer :: i,j,d,side,component,sign,id,n

        ! Cubes meet along a vertical edge. The two paths from 1 to 3 refine
        ! this edge first at 1/2 (via cube 2) or first at 1/4 (via cube 4).
        do side=1,merge(3,4,order==0)
            do i=1,8
                x(i,:)=[(ibits(i-1,d-1,1),d=1,3)]
                w(i)=(1+2*x(i,3))*4**(side-1)
            end do
            if (side==2.or.side==3) x(:,1)=x(:,1)+1
            if (side>=3) x(:,2)=x(:,2)+1
            call patch%define(counts=[2,2,2],points=x,weights=w)
            if (side==2.or.side==3) call patch%insert_knots(3,[0.5_rk],[1])
            if (side>=3) call patch%insert_knots(3,[0.25_rk],[1])
            call mp%add_patch(patch)
        end do
        call mp%connect(2,"v_max",3,"v_min",0)
        if (order==1) call mp%connect(4,"u_max",3,"u_min",0)
        call mp%connect(1,"u_max",2,"u_min",0)
        call mp%connect(2,"u_min",1,"u_max",0)
        if (order>0) call mp%connect(1,"v_max",4,"v_min",0)
        if (order==2) call mp%connect(3,"u_min",4,"u_max",0)
        ok=.false.
        if (.not.mp%is_valid().or.mp%connection_count()/=merge(3,5,order==0)) return
        ! J = z + log(w) at the quarter-knot fine control on the shared edge.
        bx=0
        bw=0
        bx(25,3)=1
        bw(25)=1
        n=merge(36,48,order==0)
        call mp%assemble_sensitivities(bx(:n,:),bw(:n),gx,gw,err,map)
        if (.not.err%ok) return
        if (map(25)/=0.or.min(map(4),map(8))<=0.or.map(4)==map(8)) return
        do j=1,2
            id=map(4*j)
            do component=0,1
                do sign=1,2
                    z=[0,1]
                    weight=[1,3]
                    if (component==0) weight(j)=weight(j)*exp((2*sign-3)*h)
                    if (component==1) z(j)=z(j)+(2*sign-3)*h
                    weight=weight*[0.75_rk,0.25_rk]
                    value(sign)=dot_product(weight,z)/sum(weight)+log(16*sum(weight))
                end do
                deriv=merge(gw(id),gx(id,3),component==0)
                if (.not.(abs(deriv-(value(2)-value(1))/(2*h))<2.0e-8_rk)) return
            end do
        end do
        ok=abs(sum(gw)-1)<1.0e-12_rk.and.abs(sum(gx(:,3))-1)<1.0e-12_rk
    end function nested_volume_chain

    logical function scaled_nested_gradient() result(ok)
        integer, parameter :: weak=minexponent(1.0_rk)-10, load=maxexponent(1.0_rk)/2
        type(surface_t) :: patch
        type(multipatch_surface) :: mp
        type(diagnostic) :: err
        real(rk) :: x(4,2),w(4),bx(10,2)
        real(rk), allocatable :: gw(:)
        integer, allocatable :: map(:)

        x(:,1)=[0.0_rk,1.0_rk,0.0_rk,1.0_rk+epsilon(1.0_rk)]
        x(:,2)=[0,0,1,1]
        w(:2)=1
        w(3:)=scale(1.0_rk,weak)
        call patch%define(counts=[2,2],points=x,weights=w)
        call mp%add_patch(patch)
        call patch%insert_knots(2,[0.5_rk],[1])
        call mp%add_patch(patch)
        call mp%connect(1,"u_max",2,"u_max",0)
        bx=0
        bx(8,1)=scale(1.0_rk,load)
        call mp%assemble_sensitivities(local_dXc=bx,dlogWc=gw,err=err,map=map)
        ok=err%ok
        if (ok) ok=all(map([2,4])>0)
        if (ok) ok=all(gw(map([2,4]))==scale([-1.0_rk,1.0_rk]*epsilon(1.0_rk),weak+load))
    end function scaled_nested_gradient

    logical function matching_design_gradient(dim) result(ok)
        integer, intent(in) :: dim
        real(rk), parameter :: h=1.0e-5_rk
        integer :: ids(3**dim,2), n, ng, i, side, ijk(3), d, mode
        real(rk) :: base(3**dim,3,2), w(3**dim,2), u,v,t,plus,minus,analytic
        real(rk) :: dx(5*3**(dim-1),3), eta(5*3**(dim-1))
        real(rk), allocatable :: gx(:,:),gw(:)
        type(diagnostic) :: err

        ! Two quadratic Bezier patches. Index seam pairs from geometry independently of the library map.
        n=size(ids,1)
        ng=size(eta)
        do side=1,2
            do i=1,n
                ijk=[(mod((i-1)/3**(d-1),3),d=1,3)]
                if (side==2 .and. dim==2) ijk(2)=2-ijk(2)
                if (side==2 .and. dim==3) ijk(2:3)=[ijk(3),2-ijk(2)]
                u=side-1+0.5_rk*ijk(1)
                v=0.5_rk*ijk(2)
                t=0.5_rk*ijk(3)
                base(i,:,side)=[u+0.125_rk*v*v, v+0.25_rk*u*u, t+0.125_rk*(u*v+v*v+u*u)]
                w(i,side)=(1+u/2+v/4+t/8)*4**(side-1)
                ids(i,side)=i
                if (side==2) then
                    ids(i,side)=n+2*((i-1)/3)+ijk(1)
                    if (ijk(1)==0) ids(i,side)=3+3*ijk(2)+9*ijk(3)
                end if
            end do
        end do
        ok=.true.
        dx=0
        eta=0
        plus=objective(0.0_rk)
        if (.not.ok) return
        ok=all(shape(gx)==[ng,3]).and.size(gw)==ng
        if (.not.ok) return
        ok=abs(sum(gw))<2.0e-12_rk ! A common multiplicative weight gauge changes neither integral.
        do mode=1,4
            dx=0
            eta=0
            do i=1,ng
                if ((i<=n.and.mod(i,3)==0).neqv.(mode<=2)) cycle
                if (mod(mode,2)==1) dx(i,:)=[(sin(real(i+3*d,rk)),d=1,3)]
                if (mod(mode,2)==0) eta(i)=cos(real(i,rk))
            end do
            plus=objective(h)
            minus=objective(-h)
            analytic=sum(gx*dx)+dot_product(gw,eta)
            ok=ok.and.abs(analytic)>1.0e-7_rk.and.abs(analytic-(plus-minus)/(2*h))<2.0e-8_rk
        end do
    contains
        real(rk) function objective(step) result(total)
            real(rk), intent(in) :: step
            type(curve_t) :: c
            type(surface_t) :: s
            type(volume_t) :: vol
            type(multipatch_curve) :: mc
            type(multipatch_surface) :: ms
            type(multipatch_volume) :: mv
            real(rk) :: xc(n,3),wc(n),bar_x(2*n,3),bar_w(2*n),integral
            real(rk), allocatable :: basis(:,:),grad(:,:,:),measure(:),dm(:,:,:),dw(:,:)
            integer :: j,lo,hi
            integer, allocatable :: map(:)
            ! Differentiate the same discrete integral in both paths, including perturbed weights.
            integer, parameter :: order(3) = [5, 5, 5]

            ! Different patch factors make both sides of the moving interface observable.
            total=0
            do j=1,2
                xc=base(:,:,j)+step*dx(ids(:,j),:)
                wc=w(:,j)*exp(step*eta(ids(:,j)))
                select case(dim)
                case(1)
                    call c%define(points=xc,weights=wc)
                    call mc%add_patch(c)
                    call c%length(integral, quadrature_order=order(1))
                    if (step==0) call c%ansatz_element(1,basis,grad,measure,quadrature_order=order(1), &
                        dmeasure_dXc=dm,dmeasure_dlogWc=dw)
                case(2)
                    call s%define(counts=[3,3],points=xc,weights=wc)
                    call ms%add_patch(s)
                    call s%area(integral, quadrature_order=order(:2))
                    if (step==0) call s%ansatz_element(1,basis,grad,measure,quadrature_order=order(:2), &
                        dmeasure_dXc=dm,dmeasure_dlogWc=dw)
                case default
                    call vol%define(counts=[3,3,3],points=xc,weights=wc)
                    call mv%add_patch(vol)
                    call vol%volume(integral, quadrature_order=order)
                    if (step==0) call vol%ansatz_element(1,basis,grad,measure,quadrature_order=order, &
                        dmeasure_dXc=dm,dmeasure_dlogWc=dw)
                end select
                total=total+j*integral
                if (step/=0) cycle
                lo=(j-1)*n+1
                hi=j*n
                bar_x(lo:hi,:)=j*sum(dm,dim=3)
                bar_w(lo:hi)=j*sum(dw,dim=2)
            end do
            select case(dim)
            case(1)
                call mc%connect(1,"right",2,"left",0)
                ok=ok.and.mc%is_valid()
                if (step==0) then
                    call mc%assemble_sensitivities(local_dXc=bar_x,dXc=gx,err=err)
                    ok=ok.and.err%ok
                    call mc%assemble_sensitivities(local_dlogWc=bar_w,dlogWc=gw,err=err,map=map)
                end if
            case(2)
                call ms%connect(1,"u+",2,"u-",0,reverse=.true.)
                ok=ok.and.ms%is_valid()
                if (step==0) call ms%assemble_sensitivities(bar_x,bar_w,gx,gw,err,map)
            case default
                call mv%connect(1,"u+",2,"u-",0,swap=.true.,flip=[.true.,.false.])
                ok=ok.and.mv%is_valid()
                if (step==0) call mv%assemble_sensitivities(bar_x,bar_w,gx,gw,err,map)
            end select
            if (step==0) then
                ok=ok.and.err%ok.and.size(map)==2*n
                if (ok) ok=all(map==reshape(ids,[2*n]))
            end if
        end function objective
    end function matching_design_gradient

    logical function active_interface(dim) result(ok)
        integer, intent(in) :: dim
        real(rk), parameter :: k(6)=[-1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,2.0_rk]
        real(rk) :: xa(4**dim,dim), xb(4**dim,dim), expected_row(3*2**(dim-1))
        real(rk), allocatable :: val(:)
        integer :: nodes(2**dim), paired(2**(dim-1)), expected(2*4**dim), n,m,i,d,j
        integer, allocatable :: map(:),elem(:,:),row(:),col(:)
        type(curve_t) :: ca,cb
        type(surface_t) :: sa,sb
        type(volume_t) :: va,vb
        type(multipatch_curve) :: mc
        type(multipatch_surface) :: ms
        type(multipatch_volume) :: mv
        type(diagnostic) :: err

        ! The only element on each patch uses controls 2 and 3 in every direction.
        n=size(xa,1)
        m=size(nodes)
        do i=1,n
            xa(i,:)=[(real(mod((i-1)/4**(d-1),4)/2,rk),d=1,dim)]
        end do
        xb=xa
        xb(:,1)=1+xa(:,1)
        do i=1,m
            nodes(i)=1+sum([((1+ibits(i-1,d,1))*4**d,d=0,dim-1)])
        end do
        select case(dim)
        case(1)
            paired=1
            call ca%define(k,xa,degree=1)
            call cb%define(k,xb,degree=1)
            call mc%add_patch(ca)
            call mc%add_patch(cb)
            call mc%connect(1,"right",2,"left",1)
            map=mc%dof_map(active_only=.true.)
            elem=mc%elements(active_only=.true.)
            call mc%dof_constraint(row,col,val,active_only=.true.,err=err)
        case(2)
            paired=[2,1]
            xb(:,2)=1-xa(:,2)
            call sa%define(k,k,xa,degree=[1,1])
            call sb%define(k,k,xb,degree=[1,1])
            call ms%add_patch(sa)
            call ms%add_patch(sb)
            call ms%connect(1,"u+",2,"u-",1,reverse=.true.)
            map=ms%dof_map(active_only=.true.)
            elem=ms%elements(active_only=.true.)
            call ms%dof_constraint(row,col,val,active_only=.true.,err=err)
        case default
            paired=[1,3,2,4]
            xb(:,2:3)=xa(:,[3,2])
            call va%define(k,k,k,xa,degree=[1,1,1])
            call vb%define(k,k,k,xb,degree=[1,1,1])
            call mv%add_patch(va)
            call mv%add_patch(vb)
            call mv%connect(1,"u+",2,"u-",1,swap=.true.)
            map=mv%dof_map(active_only=.true.)
            elem=mv%elements(active_only=.true.)
            call mv%dof_constraint(row,col,val,active_only=.true.,err=err)
        end select
        expected=0
        expected(nodes)=[(i,i=1,m)]
        expected(n+nodes(1::2))=2*paired
        expected(n+nodes(2::2))=[(m+j,j=1,m/2)]
        ok=err%ok.and.size(map)==2*n.and.all(shape(elem)==[2,m]).and.size(row)==m/2+1 &
            .and.size(col)==3*m/2.and.size(val)==size(col)
        if (.not.ok) return
        ok=all(map==expected).and.all(elem(1,:)==expected(nodes)).and.all(elem(2,:)==expected(n+nodes))
        ok=ok.and.all(row==[(1+3*j,j=0,m/2)]).and.all(col>=1).and.all(col<=3*m/2)
        if (.not.ok) return
        ! C0 cancels identically. Each surviving normal derivative is a centered second difference.
        do j=1,m/2
            expected_row=0
            expected_row([2*j-1,2*j,m+paired(j)])=[-0.5_rk,1.0_rk,-0.5_rk]
            do i=row(j),row(j+1)-1
                expected_row(col(i))=expected_row(col(i))-val(i)
            end do
            ok=ok.and.all(expected_row==0)
        end do
    end function active_interface

    logical function rounded_shared_edge() result(ok)
        type(surface_t) :: a,b
        type(multipatch_surface) :: mp
        type(diagnostic) :: err
        integer, allocatable :: row(:),col(:)
        real(rk), allocatable :: val(:)
        real(rk) :: x(4,2)
        integer :: mode

        x(:,1)=[0,1,0,1]
        x(:,2)=[0,0,1,1]
        call a%define(counts=[2,2],points=x)
        x(:,1)=1+x(:,1)
        x(:,2)=1-x(:,2)
        call b%define(counts=[2,2],points=x,weights=[nearest(1.0_rk,-1.0_rk),2.0_rk,nearest(1.0_rk,1.0_rk),3.0_rk])
        ok=.true.
        do mode=1,2
            call mp%clear()
            call mp%add_patch(a)
            call mp%add_patch(b)
            if (mode==1) then
                call mp%connect(1,"u+",2,"u-",0,reverse=.true.)
            else
                call mp%connect(1,"u+",2,"u-",0,reverse=.true.,geometric=.true.,projective_jet=reshape([1.0_rk],[1,1]))
            end if
            call mp%dof_constraint(row,col,val,active_only=.true.,err=err)
            ok=ok.and.mp%is_valid().and.err%ok.and.size(row)==1.and.size(col)==0.and.size(val)==0
            if (ok) ok=row(1)==1
        end do
    end function rounded_shared_edge

    logical function narrow_cubic_derivative() result(ok)
        use forcad_core, only: splines
        real(rk), parameter :: t=0.5_rk,s=nearest(t,1.0_rk)
        real(rk), parameter :: knot(13)=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.125_rk,0.25_rk,t,s,0.75_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk) :: values(4,1),der(4,0:2),lo(0:2,4),hi(0:2,4)
        integer :: first
        call splines%bernstein_pair(knot,knot,3,7,.false.,0.5_rk,values,der,ok)
        if (.not.ok) return
        ! The second derivative is linear. Its midpoint equals the mean of the interior endpoint traces.
        call splines%active_derivatives(t,knot,9,3,2,first,lo,side=1)
        call splines%active_derivatives(s,knot,9,3,2,first,hi,side=-1)
        ok=all(abs(der(:,2)-(lo(2,:)+hi(2,:))/2)<128*epsilon(t)*maxval(abs(hi)))
    end function narrow_cubic_derivative

    subroutine knot_interface_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: k(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], h=scale(1.0_rk,maxexponent(1.0_rk)-1)
        real(rk), parameter :: mid=0.5_rk, step=spacing(mid), split(6)=[k(:2),mid,mid+step,k(3:)]
        real(rk), parameter :: wide(5)=[-h,-h,-h/2,h,h], outside(4)=[-h,0.0_rk,tiny(mid),tiny(mid)]
        real(rk), parameter :: jump(6)=[k(:2),mid,mid,k(3:)], t=mid+step
        real(rk), parameter :: delta=epsilon(mid)
        real(rk), parameter :: xa=0.1_rk, xb=-xa, ma=nearest(xa,1.0_rk), mb=nearest(xb,1.0_rk)
        real(rk), parameter :: quad(12)=[0.0_rk,k(:2),mid,mid,mid,t,t,t,k(3:),1.0_rk]

        real(rk) :: tiny_cells(12)
        real(rk), parameter :: large_cells(12)=h*[-1.0_rk,-1.0_rk,-1.0_rk,-0.5_rk,-0.5_rk,-0.5_rk, &
            0.5_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]

        tiny_cells=ieee_next_after(0.0_rk,1.0_rk)*[0,0,0,1,1,1,2,2,2,3,3,3]
        call check_pair("Affine trace domains", k, 2*k+1, .true.)
        call check_pair("Different active endpoint multiplicity", k, [k(:2),mid,1.0_rk], .false.)
        call check_pair("Exact internal repeat versus one-ULP span", jump, split, .false.)
        call check_pair("One-ULP shift of a discontinuous trace", jump, [k(:2),t,t,k(3:)], .false.)
        ! The cross product (1+delta)*(1-delta) differs from one by delta**2.
        call check_pair("Discontinuous break with a sub-roundoff affine residual", &
            [k(:2),1+delta,1+delta,2*k(3:)], [k(:2),k(3:),2*(1-delta)*k(3:)], .false.)
        call check_pair("Exact midpoint jump on translated two-ULP domains", &
            [xa,xa,ma,ma,nearest(ma,1.0_rk),nearest(ma,1.0_rk)], &
            [xb,xb,mb,mb,nearest(mb,1.0_rk),nearest(mb,1.0_rk)], .true.)
        call check_pair("Discontinuous trace after affine rescaling", jump, 4*jump-3, .true.)
        call check_pair("Narrow span after affine scaling", split, 2*split, .true.)
        call check_pair("Different widths of a narrow basis support", split, [k(:2),mid,mid+sqrt(epsilon(mid))/4,k(3:)], .false.)
        call check_pair("Translated one-ULP span", split, [k(:2),mid+step,mid+2*step,k(3:)], .false.)
        call check_pair("Ordinary internal break within tolerance", [k(:2),mid,k(3:)], [k(:2),mid+step,k(3:)], .true.)
        call check_pair("Affine domains with overflowing width", wide, [k(:2),0.25_rk,k(3:)], .true.)
        call check_pair("Unequal breaks on overflowing domains", wide, [-h,-h,h/2,h,h], .false.)
        call check_pair("Affine exterior knots beyond normalized range", outside, outside/2, .true.)
        call check_pair("Unequal exterior knots beyond normalized range", outside, [-h/2,outside(2:)], .false.)
        call check_pair("One-ULP quadratic jet reproduces the complete trace", quad, quad, .true., quadratic_jet=.true.)
        call check_pair("Quadratic jet on subnormal one-ULP cells",tiny_cells,tiny_cells,.true.,quadratic_jet=.true.)
        call check_pair("Quadratic jet on an overflowing domain",large_cells,large_cells,.true.,quadratic_jet=.true.)
        call check_pair("One-ULP quadratic jet detects an interior gap", quad, quad, .false., quadratic_jet=.true.)
    contains
        subroutine check_pair(label, a, b, matches, quadratic_jet)
            character(*), intent(in) :: label
            real(rk), intent(in) :: a(:), b(:)
            logical, intent(in) :: matches
            logical, intent(in), optional :: quadratic_jet
            integer :: dim,p
            logical :: ok
            ok = .true.
            p = 1
            if (present(quadratic_jet)) p = merge(2,1,quadratic_jet)
            do dim=2,3
                if (.not. knot_interface(dim,a,b,.false.,matches,p)) ok = .false.
                if (.not. knot_interface(dim,a,-b(size(b):1:-1),.true.,matches,p)) ok = .false.
            end do
            call ut%test(ti)%check(name=label,res=ok,expected=.true.,group="core_multipatch")
            ti = ti+1
        end subroutine check_pair
    end subroutine knot_interface_tests

    logical function knot_interface(dim, a, b, reversed, matches, p) result(ok)
        integer, intent(in) :: dim,p
        real(rk), intent(in), contiguous :: a(:), b(:)
        logical, intent(in) :: reversed, matches
        real(rk), parameter :: unit(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        type(surface_t) :: sa,sb
        type(volume_t) :: va,vb
        type(multipatch_surface) :: ms
        type(multipatch_volume) :: mv
        type(diagnostic) :: err
        real(rk) :: xa(2*(size(a)-p-1)*(dim-1),dim), xb(size(xa,1),dim)
        real(rk), allocatable :: val(:),edge_jet(:,:),face_jet(:,:,:)
        integer, allocatable :: map(:),row(:),col(:)
        integer :: i,j,k,n,ia,ib,face(size(xa,1)/2),nconnection,field
        logical :: valid,connected

        ! Patches meet along u. Volume B exchanges the two tangents.
        n = size(a)-p-1
        do k=1,dim-1
            do j=1,n
                ia = j+n*(k-1)
                ib = k+(dim-1)*(merge(n-j+1,j,reversed)-1)
                face(ia) = size(xa,1)+2*ib-1
                do i=1,2
                    xa(2*ia-2+i,1:2) = [i-1,j-1]
                    if (dim==3) xa(2*ia-2+i,3) = k-1
                    xb(2*ib-2+i,:) = xa(2*ia-2+i,:)
                    xb(2*ib-2+i,1) = i
                end do
            end do
        end do
        if (p==2) then
            ! This quadratic Bernstein bubble differs by one at the one-ULP span's mathematical midpoint.
            ib = face(5)-size(xa,1)
            if (.not.matches) xb(ib,2) = xb(ib,2)+2
            allocate(edge_jet(1,1),face_jet(1,1,1),source=1.0_rk)
        end if
        if (dim==2) then
            call sa%define(unit,a,xa,degree=[1,p])
            call sb%define(unit,b,xb,degree=[1,p])
            call ms%add_patch(sa)
            call ms%add_patch(sb)
            call ms%connect(1,"u_max",2,"u_min",reverse=reversed,geometric=p==2,projective_jet=edge_jet)
            connected=ms%err%ok
            valid=ms%is_valid()
            nconnection=ms%connection_count()
            map=ms%dof_map()
            call ms%dof_constraint(row,col,val,field=.true.)
        else
            call va%define(unit,a,unit,xa,degree=[1,p,1])
            call vb%define(unit,unit,b,xb,degree=[1,1,p])
            call mv%add_patch(va)
            call mv%add_patch(vb)
            call mv%connect(1,"u_max",2,"u_min",swap=.true.,flip=[.false.,reversed],geometric=p==2,projective_jet=face_jet)
            connected=mv%err%ok
            valid=mv%is_valid()
            nconnection=mv%connection_count()
            map=mv%dof_map()
            call mv%dof_constraint(row,col,val,field=.true.)
        end if
        if (p==2) then
            ok = connected .and. nconnection==1 .and. (valid.eqv.matches)
            do field=0,1
                if (dim==2) then
                    call ms%dof_constraint(row,col,val,field=field==1,err=err)
                else
                    call mv%dof_constraint(row,col,val,field=field==1,err=err)
                end if
                if (.not.err%ok .or. .not.quadratic_rows(row,col,val,face,n,dim,field==1)) ok = .false.
            end do
            return
        end if
        ok = (connected.eqv.matches) .and. (valid.eqv.matches) .and. nconnection==merge(1,0,matches)
        if (size(map)/=2*size(xa,1) .or. .not.ok) then
            ok = .false.
        else if (matches) then
            ok = all(map(2:size(xa,1):2)==map(face)) .and. maxval(map)==3*size(face)
            ok = ok .and. size(row)==size(face)+1 .and. size(col)==2*size(face) .and. size(val)==size(col)
            if (ok) ok = all(row==[(2*i-1,i=1,size(row))]) .and. all(col(1::2)==[(2*i,i=1,size(face))]) .and. &
                all(col(2::2)==face) .and. all(val(1::2)==1) .and. all(val(2::2)==-1)
        else
            ok = all(map==[(i,i=1,size(map))]) .and. size(row)==1 .and. size(col)==0 .and. size(val)==0
            if (ok) ok = row(1)==1
        end if
    end function knot_interface

    ! Direct Bernstein oracle for three quadratic pieces, optionally tensored with a linear direction.
    logical function quadratic_rows(row,col,val,face,n,dim,field) result(ok)
        integer, intent(in) :: row(:),col(:),face(:),n,dim
        real(rk), intent(in) :: val(:)
        logical, intent(in) :: field
        real(rk) :: expected(4*size(face)), actual(size(expected)), t,v,b(3),w
        integer :: r, piece, j, k, i, id
        ok = .false.
        if (size(row)/=9*(dim-1)+1 .or. size(col)/=size(val)) return
        do r=0,size(row)-2
            t=(real(mod(r,3),rk)+0.5_rk)/3
            b=[(1-t)**2,2*t*(1-t),t**2]
            piece=r/(3*(dim-1))
            v=(real(mod(r/3,dim-1),rk)+0.5_rk)/(dim-1)
            expected=0
            do k=1,dim-1
                w=1
                if (dim==3) w=merge(1-v,v,k==1)
                do j=1,3
                    id=(k-1)*n+3*piece+j
                    expected(2*id)=w*b(j)
                    expected(face(id))=-w*b(j)
                end do
            end do
            if (field) expected=expected/maxval(abs(expected))
            actual=0
            do i=row(r+1),row(r+2)-1
                if (col(i)<1 .or. col(i)>size(actual)) return
                actual(col(i))=actual(col(i))+val(i)
            end do
            if (.not.all(abs(actual-expected)<=32*epsilon(t))) return
        end do
        ok=.true.
    end function quadratic_rows

    logical function unclamped_denominator() result(ok)
        real(rk), parameter :: knots(6)=[-2.0_rk,-1.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk]
        real(rk) :: u
        type(curve_t) :: a,b
        type(multipatch_curve) :: mp
        type(diagnostic) :: err
        real(rk), allocatable :: val(:)
        integer, allocatable :: row(:), col(:)

        u=ieee_next_after(0.0_rk,1.0_rk)
        ! The two active controls have weights u on both sides and coordinates 0 and 2.
        call a%define(knots_u=knots,degree=2,points=reshape([0.0_rk,0.0_rk,2.0_rk],[3,1]),weights=[1.0_rk,u,u])
        call b%define(knots_u=knots,degree=2,points=reshape([0.0_rk,2.0_rk,3.0_rk],[3,1]),weights=[u,u,1.0_rk])
        call mp%add_patch(a)
        call mp%add_patch(b)
        call mp%connect(1,"right",2,"left",0)
        call mp%dof_constraint(row,col,val,field=.true.,err=err)
        ok = mp%is_valid() .and. err%ok .and. size(val)==4 .and. size(col)==4
        if (ok) ok = all(col==[2,3,4,5]) .and. all(val==[1,1,-1,-1])
        call mp%dof_constraint(row,col,val,active_only=.true.,err=err)
        ok=ok.and.err%ok.and.size(row)==2.and.size(col)==4.and.size(val)==4
        if (ok) ok=all(row==[1,5]).and.all(col==[2,3,4,5]).and.all(val==[1,1,-1,-1])
        call mp%assemble_sensitivities(local_dlogWc=spread(1.0_rk,1,6),dlogWc=val,err=err)
        ok=ok.and..not.err%ok.and.size(val)==0
    end function unclamped_denominator

    logical function projective_edge() result(ok)
        real(rk), parameter :: third=1.0_rk/3
        real(rk) :: u
        real(rk) :: x(4,2)
        type(surface_t) :: a,b
        type(multipatch_surface) :: mp
        type(diagnostic) :: err
        real(rk), allocatable :: val(:)
        integer, allocatable :: row(:), col(:)

        u=ieee_next_after(0.0_rk,1.0_rk)
        x(:,1) = [0,1,0,1]
        x(:,2) = [0,0,1,1]
        call a%define(counts=[2,2],points=x,weights=[2*u,u,2*u,u])
        x(:,1) = x(:,1)+1
        call b%define(counts=[2,2],points=x,weights=[1.0_rk,2.0_rk,1.0_rk,2.0_rk])
        call mp%add_patch(a)
        call mp%add_patch(b)
        call mp%connect(1,"u_max",2,"u_min",0,geometric=.true.,projective_jet=reshape([u],[1,1]))
        call mp%dof_constraint(row,col,val,err=err)
        ok = mp%is_valid() .and. .not.err%ok .and. size(row)==1 .and. size(col)==0 .and. size(val)==0
        if (ok) ok = row(1)==1
        call mp%dof_constraint(row,col,val,field=.true.,err=err)
        ok = ok .and. err%ok .and. size(row)==3 .and. size(col)==8 .and. size(val)==8
        if (ok) ok = all(row==[1,5,9]) .and. all(col==[2,4,5,7,2,4,5,7]) .and. &
            all(val==[1.0_rk,third,-1.0_rk,-third,third,1.0_rk,-third,-1.0_rk])
    end function projective_edge

    logical function rational_interface(dim, ea, eb, ex, compatible, polynomial, continuity) result(ok)
        integer, intent(in) :: dim, ea, eb, ex
        logical, intent(in) :: compatible
        integer, optional, intent(in) :: polynomial, continuity
        type(curve_t) :: ca, cb
        type(surface_t) :: sa, sb
        type(volume_t) :: va, vb
        type(multipatch_curve) :: mc
        type(multipatch_surface) :: ms
        type(multipatch_volume) :: mv
        type(diagnostic) :: field_err, raw_err
        real(rk) :: xa(2**dim,dim), xb(2**dim,dim), wa(2**dim), wb(2**dim)
        real(rk), allocatable :: val(:), raw(:)
        integer, allocatable :: row(:), col(:), rr(:), rc(:), map(:)
        integer :: i, j, n, side, c
        logical :: weights_match, valid

        ! A unit interval, square or cube and its neighbor along u.
        n = size(wa)
        do i = 1, n
            do j = 1, dim
                xa(i,j) = ibits(i-1,j-1,1)
            end do
            wa(i) = scale(real(1+(i-1)/2,rk)*merge(2,1,mod(i,2)==1),ea)
            wb(i) = scale(real(1+(i-1)/2,rk)*merge(1,2,mod(i,2)==1),eb)
        end do
        side = 0
        if (present(polynomial)) side = polynomial
        c = 0
        if (present(continuity)) c = continuity
        ! Constant stored weights use the polynomial basis. The neighbor has a
        ! constant boundary gauge with a different weight one normal layer away.
        if (side/=0) then
            wa(2::2) = scale(1.0_rk,ea)
            wb(1::2) = scale(1.0_rk,eb)
            if (side==1) wa = 7
            if (side==2) wb = 7
        end if
        xb = xa
        xb(:,1) = 1+xb(:,1)
        xa(:,1) = scale(xa(:,1),ex)
        xb(:,1) = scale(xb(:,1),ex)
        weights_match = compatible .or. ex/=0
        if (.not. weights_match) then
            if (side==2) then
                wa(n) = 2*wa(n)
            else
                wb(n-1) = 2*wb(n-1)
            end if
        end if
        if (weights_match .and. .not. compatible) xb(1,1) = xb(1,1)/2
        select case(dim)
        case(1)
            call ca%define(points=xa,weights=wa)
            call cb%define(points=xb,weights=wb)
            call mc%add_patch(ca)
            call mc%add_patch(cb)
            call mc%connect(1,"right",2,"left",c)
            valid = mc%is_valid()
            map = mc%dof_map()
            call mc%dof_constraint(row,col,val,field=.true.,err=field_err)
            call mc%dof_constraint(rr,rc,raw,err=raw_err)
        case(2)
            call sa%define(counts=[2,2],points=xa,weights=wa)
            call sb%define(counts=[2,2],points=xb,weights=wb)
            call ms%add_patch(sa)
            call ms%add_patch(sb)
            call ms%connect(1,"u_max",2,"u_min",c)
            valid = ms%is_valid()
            map = ms%dof_map()
            call ms%dof_constraint(row,col,val,field=.true.,err=field_err)
            call ms%dof_constraint(rr,rc,raw,err=raw_err)
        case default
            call va%define(counts=[2,2,2],points=xa,weights=wa)
            call vb%define(counts=[2,2,2],points=xb,weights=wb)
            call mv%add_patch(va)
            call mv%add_patch(vb)
            call mv%connect(1,"u_max",2,"u_min",c)
            valid = mv%is_valid()
            map = mv%dof_map()
            call mv%dof_constraint(row,col,val,field=.true.,err=field_err)
            call mv%dof_constraint(rr,rc,raw,err=raw_err)
        end select
        if (c==1) then
            ! C0 control IDs still coincide, but the denominator has a nonmatching normal derivative.
            ok = .not.valid .and. .not.field_err%ok .and. size(row)==1 .and. size(col)==0 .and. size(val)==0 .and. size(map)==2*n
            if (ok) ok = all(map(2:n:2)==map(n+1:2*n:2)) .and. raw_err%ok .and. size(rr)==n+1 .and. size(rc)==3*n
            return
        end if
        ok = (valid.eqv.compatible) .and. (field_err%ok.eqv.weights_match) .and. size(map)==2*n
        if (.not. ok) return
        ok = all((map(2:n:2)==map(n+1:2*n:2)).eqv.weights_match)
        if (weights_match) then
            ok = ok .and. size(row)==n/2+1 .and. size(col)==n .and. size(val)==n
            if (.not. ok) return
            ok = all(row==[(i,i=1,n+1,2)]) .and. all(val(1::2)==1) .and. all(val(2::2)==-1)
            ok = ok .and. all(col(1::2)==[(i,i=2,n,2)]) .and. all(col(2::2)==[(i,i=n+1,2*n,2)])
        else
            ok = ok .and. size(row)==1 .and. size(col)==0 .and. size(val)==0
            if (ok) ok = row(1)==1
        end if
        if (weights_match .and. ea-eb<maxexponent(1.0_rk) .and. ea-eb>=minexponent(1.0_rk)-digits(1.0_rk)) then
            ok = ok .and. raw_err%ok .and. size(raw)==n .and. size(rc)==n .and. size(rr)==size(row)
            if (ok) ok = all(rr==row) .and. all(rc==col) .and. all(raw(1::2)==1) .and. all(raw(2::2)==-scale(1.0_rk,ea-eb))
        else
            ok = ok .and. .not. raw_err%ok .and. size(rr)==1 .and. size(rc)==0 .and. size(raw)==0
            if (ok) ok = rr(1)==1
        end if
    end function rational_interface

    logical function scaled_curve_jet() result(ok)
        integer, parameter :: power = maxexponent(1.0_rk)/2 + 1
        real(rk), parameter :: span = scale(1.0_rk,power), transition = scale(1.0_rk,-8)
        real(rk), parameter :: slope = scale(transition,2*power)
        type(curve_t) :: a, b
        type(multipatch_curve) :: mp
        real(rk), allocatable :: val(:)
        integer, allocatable :: row(:), col(:)

        ! The composed derivative is representable although span squared overflows.
        call a%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1,points=reshape([-1.0_rk,0.0_rk],[2,1]))
        call b%define(knots_u=[0.0_rk,0.0_rk,1/span,span,span],degree=1,points=reshape([0.0_rk,1/slope,1.0_rk],[3,1]))
        call mp%add_patch(a)
        call mp%add_patch(b)
        call mp%connect(1,"right",2,"left",1,geometric=.true.,reparameterization=[transition])
        call mp%dof_constraint(row,col,val)
        ok = mp%err%ok .and. size(row)==3 .and. size(val)==6
        if (ok) ok = all(row==[1,3,7]) .and. all(val(5:6)==[slope,-slope])
    end function scaled_curve_jet

    logical function affine_interface(dim, side, order, mixed) result(ok)
        integer, intent(in) :: dim, side, order
        logical, intent(in) :: mixed
        real(rk), parameter :: k(4) = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        type(surface_t) :: sa, sb
        type(volume_t) :: va, vb
        type(multipatch_surface) :: ms
        type(multipatch_volume) :: mv
        type(diagnostic) :: err
        real(rk) :: knots(5), x(5*2**(dim-1),dim), t, wb(3*2**(dim-1))
        real(rk), allocatable :: coef(:),design(:,:)
        integer, allocatable :: row(:), col(:)
        integer :: n, nt, i, j, field, r, lo, hi
        character(5) :: faces(2)

        nt = 2**(dim-1)
        n = 2*nt
        ! A is the unit square/cube. B has a repeated active endpoint on its last axis.
        knots = [-1.0_rk, 0.0_rk, real(side-1,rk), 1.0_rk, 2.0_rk]
        do i = 1, n
            do j = 1, dim
                x(i,j) = ibits(i-1,j-1,1)
            end do
        end do
        do i = 1, 3*nt
            t = knots(2+(i-1)/nt)
            x(n+i,1) = merge(1+t, 2-t, side==1)
            if (dim==2) then
                x(n+i,2) = 1-ibits(i-1,0,1)
            else
                x(n+i,2:3) = [ibits(i-1,1,1), ibits(i-1,0,1)]
            end if
        end do
        wb = 1
        ! On this repeated endpoint, the exterior layer enters neither the trace nor its first derivative.
        if (mixed) then
            i = merge(1,2*nt+1,side==1)
            wb(i:i+nt-1) = 4
        end if
        faces(1) = "u_max"
        if (dim==2) then
            faces(2) = merge("v_min","v_max",side==1)
            call sa%define(knots_u=k,knots_v=k,degree=[1,1],points=x(:n,:))
            call sb%define(knots_u=k,knots_v=knots,degree=[1,1],points=x(n+1:,:),weights=wb)
            call ms%add_patch(sa)
            call ms%add_patch(sb)
            call ms%connect(order,faces(order),3-order,faces(3-order),1,reverse=.true.)
            ok = ms%err%ok .and. ms%is_valid()
            call ms%assemble_sensitivities(local_dXc=x,dXc=design,err=err)
        else
            faces(2) = merge("w_min","w_max",side==1)
            call va%define(knots_u=k,knots_v=k,knots_w=k,degree=[1,1,1],points=x(:n,:))
            call vb%define(knots_u=k,knots_v=k,knots_w=knots,degree=[1,1,1],points=x(n+1:,:),weights=wb)
            call mv%add_patch(va)
            call mv%add_patch(vb)
            call mv%connect(order,faces(order),3-order,faces(3-order),1,swap=.true.)
            ok = mv%err%ok .and. mv%is_valid()
            call mv%assemble_sensitivities(local_dXc=x,dXc=design,err=err)
        end if
        ok=ok.and..not.err%ok.and.size(design)==0
        do field = 0, 1
            if (dim==2) then
                call ms%dof_constraint(row,col,coef,field=field==1,err=err)
            else
                call mv%dof_constraint(row,col,coef,field=field==1,err=err)
            end if
            if (.not. err%ok .or. size(row)/=2*nt+1 .or. size(coef)/=size(col)) then
                ok = .false.
                return
            end if
            if (row(1)/=1 .or. row(size(row))/=size(col)+1 .or. any(row(2:)<row(:size(row)-1)) .or. &
                any(col<1) .or. any(col>size(x,1))) then
                ok = .false.
                return
            end if
            do r = 1, size(row)-1
                lo = row(r)
                hi = row(r+1)-1
                ok = ok .and. hi-lo+1==merge(2,4,r<=nt) .and. sum(coef(lo:hi))==0
                ok = ok .and. all(matmul(coef(lo:hi),x(col(lo:hi),:))==0)
            end do
        end do
    end function affine_interface

    logical function check_scaled_quadrature(cube,power) result(correct)
        real(rk), intent(in) :: cube(8,3)
        integer, intent(in) :: power
        type(multipatch_volume) :: scaled
        type(volume_t) :: box
        real(rk), parameter :: unit(4)=[0,0,1,1]
        real(rk) :: axis(4)
        real(rk), allocatable :: xa(:,:), xb(:,:), w(:)
        type(diagnostic) :: err
        axis=scale(unit,power)
        call box%define(unit,axis,axis,cube,degree=[1,1,1])
        call scaled%add_patch(box)
        call scaled%add_patch(box)
        call scaled%connect(1,"u_min",2,"u_min",continuity=-1)
        call scaled%interface_quadrature(1,xa,xb,w,physical=.true.,err=err)
        correct=err%ok.and.size(w)==4.and.abs(sum(w)-1)<2.0e-13_rk
    end function check_scaled_quadrature


end module test_core_multipatch
