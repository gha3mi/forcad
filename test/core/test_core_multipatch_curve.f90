module test_core_multipatch_curve

    use forcad_core, only: diagnostic, rk, connection_t => connection, multipatch_curve, curve_t => curve
    use test_core_fixtures, only: affine_points
    use test_core_export, only: patch_files_valid, combined_files_valid
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: multipatch_curve_checks = 67
    public :: run_multipatch_curve_tests

    character(:), allocatable, private :: output_dir

contains

    subroutine check_connected_curve_dofs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1
        type(curve_t) :: c2
        type(multipatch_curve) :: mp
        type(connection_t) :: conn
        real(rk), allocatable :: val(:)
        real(rk), allocatable :: dof(:)
        real(rk) :: residual, row_res
        integer, allocatable :: map(:)
        integer, allocatable :: offsets(:)
        integer, allocatable :: rowptr(:)
        integer, allocatable :: col(:)
        integer :: id1, id2, row, j

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp%add_patch(c1, id1)
        call mp%add_patch(c2, id2)
        call mp%connect(id1, "right", id2, "left", 1)

        call ut%test(ti)%check(&
            name     = "curve npatch",&
            res      = mp%patch_count(),&
            expected = 2,&
            msg      = "curve multipatch patch count",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve nconnection",&
            res      = mp%connection_count(),&
            expected = 1,&
            msg      = "curve multipatch connection count",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "curve valid C1",&
            res      = mp%is_valid(multipatch_curve_tol),&
            expected = .true.,&
            msg      = "curve C1 connection should be valid",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        conn = mp%connection(1)

        call ut%test(ti)%check(&
            name     = "curve connection patch a",&
            res      = conn%patch_id_a(),&
            expected = 1,&
            msg      = "curve connection first patch id mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve connection patch b",&
            res      = conn%patch_id_b(),&
            expected = 2,&
            msg      = "curve connection second patch id mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve continuity metadata",&
            res      = conn%continuity(),&
            expected = 1,&
            msg      = "curve connection continuity was not preserved",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve reverse metadata",&
            res      = conn%is_reversed(),&
            expected = .false.,&
            msg      = "curve connection reverse flag mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        offsets = mp%dof_offsets()

        call ut%test(ti)%check(&
            name     = "curve offsets",&
            res      = offsets,&
            expected = [0, 2, 4],&
            msg      = "curve patch dof offsets mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        map = mp%dof_map()

        call ut%test(ti)%check(&
            name     = "curve shared map",&
            res      = map,&
            expected = [1, 2, 2, 3],&
            msg      = "curve C0+ interface dofs were not shared",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp%dof_constraint(rowptr, col, val)

        call ut%test(ti)%check(&
            name     = "curve C1 constraint count",&
            res      = size(rowptr)-1,&
            expected = 2,&
            msg      = "Curve C1 constraint count is incorrect.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        dof = [multipatch_curve_x1(:,1), multipatch_curve_x2(:,1)]
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do

        call ut%test(ti)%check(&
            name     = "curve C1 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_curve_tol,&
            msg      = "curve C1 constraints should vanish for a straight two-patch line",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_connected_curve_dofs

    subroutine check_curve_elements(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1
        type(curve_t) :: c2
        type(curve_t) :: patch
        type(multipatch_curve) :: mp
        real(rk), allocatable :: Xc(:,:)
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp%add_patch(c1, id1)
        call mp%add_patch(c2, id2)
        call mp%connect(id1, "right", id2, "left", 1)
        elem = mp%elements(shared=.true.)

        call ut%test(ti)%check(&
            name     = "curve shared elem",&
            res      = elem,&
            expected = reshape([1, 2, 2, 3], [2,2]),&
            msg      = "curve shared element connectivity mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        elem = mp%elements(shared=.false.)

        call ut%test(ti)%check(&
            name     = "curve unshared elem",&
            res      = elem,&
            expected = reshape([1, 3, 2, 4], [2,2]),&
            msg      = "curve unshared element connectivity mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        patch_id = mp%element_patch()
        local_id = mp%local_element()

        call ut%test(ti)%check(&
            name     = "curve elem patch ids",&
            res      = patch_id,&
            expected = [1, 2],&
            msg      = "curve element patch ids mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve elem local ids",&
            res      = local_id,&
            expected = [1, 1],&
            msg      = "curve local element ids mismatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        patch = mp%patch(2)
        Xc = patch%control_points()

        call ut%test(ti)%check(&
            name     = "curve get patch",&
            res      = Xc(1,:),&
            expected = [1.0_rk, 0.0_rk, 0.0_rk],&
            tol      = multipatch_curve_tol,&
            msg      = "curve patch returned wrong patch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "curve rational flag",&
            res      = mp%is_rational(),&
            expected = .false.,&
            msg      = "curve multipatch should report non-rational patches",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_elements

    subroutine check_scaled_curve_interfaces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1, c2, cr1, cr2, c2_scaled
        type(multipatch_curve) :: mp_rational, mp_scaled_domain
        real(rk) :: knot_scaled(4), wr1(2), wr2(2)
        integer :: id1, id2

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        wr1 = [1.0_rk, 2.0_rk]
        wr2 = [6.0_rk, 3.0_rk]
        call cr1%define(multipatch_curve_knot, multipatch_curve_x1, wr1)
        call cr2%define(multipatch_curve_knot, multipatch_curve_x2, wr2)
        call mp_rational%add_patch(cr1, id1)
        call mp_rational%add_patch(cr2, id2)
        call mp_rational%connect(id1, "right", id2, "left", 0)

        call ut%test(ti)%check(&
            name     = "curve rational scaled interface",&
            res      = mp_rational%is_valid(multipatch_curve_tol),&
            expected = .true.,&
            msg      = "Curve rational scaled interface is incorrect.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        knot_scaled = [0.0_rk, 0.0_rk, 2.0_rk, 2.0_rk]
        call c2_scaled%define(knot_scaled, multipatch_curve_x2)
        call mp_scaled_domain%add_patch(c1, id1)
        call mp_scaled_domain%add_patch(c2_scaled, id2)
        call mp_scaled_domain%connect(id1, "right", id2, "left", 1)

        call ut%test(ti)%check(&
            name     = "curve affine-scaled C1 domain",&
            res      = mp_scaled_domain%is_valid(multipatch_curve_tol),&
            expected = .true.,&
            msg      = "Curve affine-scaled C1 domain is incorrect.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_scaled_curve_interfaces

    subroutine make_cubic_curves(a, b, geometric, rational, mp, dof)
        type(curve_t), intent(out) :: a, b
        logical, intent(in) :: geometric, rational
        type(multipatch_curve), intent(out), optional :: mp
        real(rk), intent(out), optional :: dof(8)
        real(rk), parameter :: knots(8) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        real(rk) :: xa(4,3), xb(4,3)
        integer :: id1, id2

        xa = 0.0_rk
        xb = 0.0_rk
        xa(:,1) = [0.0_rk, 1.0_rk/3.0_rk, 2.0_rk/3.0_rk, 1.0_rk]
        if (geometric) then
            xb(:,1) = [1.0_rk, 5.0_rk/3.0_rk, 8.0_rk/3.0_rk, 4.5_rk]
        else
            xb(:,1) = [1.0_rk, 4.0_rk/3.0_rk, 5.0_rk/3.0_rk, 2.0_rk]
        end if
        if (present(dof)) dof = [xa(:,1), xb(:,1)]
        if (rational) then
            call a%define(knots, xa, [2.0_rk, 2.0_rk, 2.0_rk, 2.0_rk])
            call b%define(knots, xb, [3.0_rk, 3.0_rk, 3.0_rk, 3.0_rk])
        else
            call a%define(knots, xa)
            call b%define(knots, xb)
        end if
        if (.not. present(mp)) return
        call mp%add_patch(a, id1)
        call mp%add_patch(b, id2)
        if (geometric) then
            call mp%connect(id1, "right", id2, "left", 3, geometric=.true., &
                reparameterization=[0.5_rk, -0.25_rk, 0.1875_rk])
        else
            call mp%connect(id1, "right", id2, "left", 3)
        end if
    end subroutine make_cubic_curves

    subroutine check_cubic_continuity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        type(curve_t) :: a, b
        type(multipatch_curve) :: mp_c3
        real(rk), allocatable :: val(:)
        real(rk) :: dof(8), residual, row_res
        integer, allocatable :: rowptr(:), col(:)
        integer :: row, j

        call make_cubic_curves(a, b, geometric=.false., rational=.false., mp=mp_c3, dof=dof)

        call ut%test(ti)%check(&
            name     = "curve valid C3",&
            res      = mp_c3%is_valid(multipatch_curve_tol),&
            expected = .true.,&
            msg      = "affinely parameterized collinear cubic patches should be C3",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_c3%dof_constraint(rowptr, col, val, geometric=.false.)

        call ut%test(ti)%check(&
            name     = "curve C3 constraint count",&
            res      = size(rowptr)-1,&
            expected = 4,&
            msg      = "curve C3 should create derivative rows zero through three",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do

        call ut%test(ti)%check(&
            name     = "curve C3 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_curve_tol,&
            msg      = "curve arbitrary-order C3 constraints should vanish",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_cubic_continuity

    subroutine check_geometric_continuity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        type(curve_t) :: a, b
        type(multipatch_curve) :: mp_g3
        type(connection_t) :: conn
        real(rk), allocatable :: val(:), reparameterization(:)
        real(rk) :: dof(8), residual, row_res
        integer, allocatable :: rowptr(:), col(:)
        integer :: row, j

        call make_cubic_curves(a, b, geometric=.true., rational=.false., mp=mp_g3, dof=dof)

        call ut%test(ti)%check(&
            name     = "curve valid G3",&
            res      = mp_g3%is_valid(multipatch_curve_tol),&
            expected = .true.,&
            msg      = "nonlinearly reparameterized collinear cubic patches should be G3",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        conn = mp_g3%connection(1)

        call ut%test(ti)%check(&
            name     = "curve G3 continuity flag",&
            res      = conn%is_geometric(),&
            expected = .true.,&
            msg      = "curve geometric continuity was not preserved",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        reparameterization = conn%reparameterization()

        call ut%test(ti)%check(&
            name     = "curve G3 transition jet",&
            res      = reparameterization,&
            expected = [0.5_rk, -0.25_rk, 0.1875_rk],&
            tol      = multipatch_curve_tol,&
            msg      = "curve G3 transition derivatives were not preserved",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_g3%dof_constraint(rowptr, col, val, geometric=.true.)

        call ut%test(ti)%check(&
            name     = "curve G3 constraint count",&
            res      = size(rowptr)-1,&
            expected = 4,&
            msg      = "curve G3 should create derivative rows zero through three",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do

        call ut%test(ti)%check(&
            name     = "curve G3 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_curve_tol,&
            msg      = "curve G3 chain-rule constraints should vanish",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_g3%dof_constraint(rowptr, col, val, geometric=.false.)

        call ut%test(ti)%check(&
            name     = "curve separate C constraints",&
            res      = size(rowptr)-1,&
            expected = 0,&
            msg      = "filtering a G3 connection for C constraints must return no rows",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_geometric_continuity

    subroutine check_transition_requirements(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        type(curve_t) :: g3_a, g3_b, rg3_a, rg3_b
        type(multipatch_curve) :: mp_not_c3, mp_rg3, mp_bad_g
        integer :: id1, id2

        call make_cubic_curves(g3_a, g3_b, geometric=.true., rational=.false.)
        call mp_not_c3%add_patch(g3_a, id1)
        call mp_not_c3%add_patch(g3_b, id2)
        call mp_not_c3%connect(id1, "right", id2, "left", 3)

        call ut%test(ti)%check(&
            name     = "curve G3 is not C3",&
            res      = mp_not_c3%is_valid(multipatch_curve_tol),&
            expected = .false.,&
            msg      = "The G3 curve interface must not satisfy C3.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call make_cubic_curves(rg3_a, rg3_b, geometric=.true., rational=.true., mp=mp_rg3)

        call ut%test(ti)%check(&
            name     = "curve rational G3",&
            res      = mp_rg3%is_valid(multipatch_curve_tol),&
            expected = .true.,&
            msg      = "Curve rational G3 is incorrect.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_bad_g%add_patch(g3_a, id1)
        call mp_bad_g%add_patch(g3_b, id2)
        call mp_bad_g%connect(&
            patch_a         = id1,&
            side_a          = "right",&
            patch_b         = id2,&
            side_b          = "left",&
            continuity      = 2,&
            geometric          = .true.)

        call ut%test(ti)%check(&
            name     = "curve missing G2 jet err",&
            res      = mp_bad_g%err%ok,&
            expected = .false.,&
            msg      = "a G2 connection without a transition jet should set an error",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve missing G2 jet no connection",&
            res      = mp_bad_g%connection_count(),&
            expected = 0,&
            msg      = "an invalid G2 transition must not append a connection",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_transition_requirements

    subroutine check_curve_translate_controls(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1, c2, patch
        type(multipatch_curve) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp%add_patch(c1, id1)
        call mp%add_patch(c2, id2)
        call mp%connect(id1, "right", id2, "left", 1)
        call mp%sample(counts=3)
        call mp%transform(offset=[1.0_rk, 0.0_rk, 1.0_rk])

        patch = mp%patch(2)
        Xc = patch%control_points()
        Xg = patch%samples()

        call ut%test(ti)%check(&
            name     = "curve translated controls",&
            res      = Xc(1,:),&
            expected = [2.0_rk, 0.0_rk, 1.0_rk],&
            tol      = multipatch_curve_tol,&
            msg      = "curve controls did not move with the multipatch",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "curve translated cached samples",&
            res      = Xg(1,:),&
            expected = [2.0_rk, 0.0_rk, 1.0_rk],&
            tol      = multipatch_curve_tol,&
            msg      = "curve sample cache did not move with the controls",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_translate_controls

    subroutine check_patch_exports(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1, c2
        type(multipatch_curve) :: mp
        integer :: id1, id2
        character(:), allocatable :: prefix

        prefix = output_dir//'curve_patch'
        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp%add_patch(c1, id1)
        call mp%add_patch(c2, id2)
        call mp%connect(id1, "right", id2, "left", 1)
        call mp%sample(counts=3)

        call mp%export_controls(prefix)
        call ut%test(ti)%check(name="Both patches export control points", group="core_multipatch_curve", &
            res=patch_files_valid(prefix//'_Xc'), expected=.true.)
        ti = ti + 1

        call mp%export_samples(prefix)
        call ut%test(ti)%check(name="Both patches export samples", group="core_multipatch_curve", &
            res=patch_files_valid(prefix//'_Xg'), expected=.true.)
        ti = ti + 1

        call mp%export_mapped_parameters(prefix, res=3)
        call ut%test(ti)%check(name="Both patches export mapped parameters", group="core_multipatch_curve", &
            res=patch_files_valid(prefix//'_Xth'), expected=.true.)
        ti = ti + 1
    end subroutine check_patch_exports

    subroutine check_invalid_connections(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_tol = 1.0e-10_rk
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1, c2
        type(multipatch_curve) :: mp_discontinuous
        type(multipatch_curve) :: mp_bad_geom
        type(multipatch_curve) :: mp_bad_continuity
        integer, allocatable :: map(:)
        integer :: id1, id2

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp_discontinuous%add_patch(c1, id1)
        call mp_discontinuous%add_patch(c2, id2)
        call mp_discontinuous%connect(id1, "right", id2, "left", -1)
        map = mp_discontinuous%dof_map()

        call ut%test(ti)%check(&
            name     = "curve discontinuous map",&
            res      = maxval(map),&
            expected = 4,&
            msg      = "discontinuous curve interface should not share dofs",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_bad_geom%add_patch(c1, id1)
        call mp_bad_geom%add_patch(c2, id2)
        call mp_bad_geom%connect(id1, "right", id2, "right", 0)

        call ut%test(ti)%check(&
            name     = "curve invalid geometry",&
            res      = mp_bad_geom%is_valid(multipatch_curve_tol),&
            expected = .false.,&
            msg      = "curve multipatch should reject mismatched interface geometry",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_bad_continuity%add_patch(c1, id1)
        call mp_bad_continuity%add_patch(c2, id2)
        call mp_bad_continuity%connect(id1, "right", id2, "left", 2)

        call ut%test(ti)%check(&
            name     = "curve invalid continuity err",&
            res      = mp_bad_continuity%err%ok,&
            expected = .false.,&
            msg      = "invalid curve continuity should set multipatch error state",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve invalid continuity no connection",&
            res      = mp_bad_continuity%connection_count(),&
            expected = 0,&
            msg      = "invalid curve continuity should not append a connection",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "curve invalid continuity",&
            res      = mp_bad_continuity%is_valid(multipatch_curve_tol),&
            expected = .false.,&
            msg      = "curve multipatch should reject continuity above patch degree",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_invalid_connections

    subroutine check_error_recovery(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1, c2
        type(multipatch_curve) :: mp_bad
        integer :: id1, id2

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp_bad%add_patch(c1, id1)
        call mp_bad%connect(id1, "invalid", id1, "left", 0)

        call ut%test(ti)%check(&
            name     = "curve invalid side err",&
            res      = mp_bad%err%ok,&
            expected = .false.,&
            msg      = "invalid curve side should set multipatch error state",&
            group    = "core_multipatch_curve")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "curve invalid side no connection",&
            res      = mp_bad%connection_count(),&
            expected = 0,&
            msg      = "invalid curve side should not append a connection",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_bad%add_patch(c2, id2)

        call ut%test(ti)%check(&
            name     = "curve add blocked on err",&
            res      = id2,&
            expected = 0,&
            msg      = "add_patch must leave id zero while multipatch error state is set",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call mp_bad%err%reset()
        call mp_bad%add_patch(c2, id2)

        call ut%test(ti)%check(&
            name     = "curve add after reset",&
            res      = id2,&
            expected = 2,&
            msg      = "debug reset should allow multipatch operations again",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_error_recovery

    subroutine check_curve_rejects_invalid_patch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: invalid_patch
        type(curve_t) :: c1
        type(multipatch_curve) :: invalid_patch_mp
        integer :: id1

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call invalid_patch%define(&
            knots_u   = multipatch_curve_knot,&
            points     = multipatch_curve_x1,&
            weights     = [1.0_rk, 0.0_rk],&
            degree = 1)
        call invalid_patch_mp%add_patch(invalid_patch, id1)

        call ut%test(ti)%check(&
            name     = "curve rejects invalid patch",&
            res      = [invalid_patch_mp%patch_count(), id1],&
            expected = [0, 0],&
            msg      = "An invalid curve patch must not be appended or receive an id.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_rejects_invalid_patch

    subroutine check_curve_dynamic_storage_growth(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: invalid_patch
        type(curve_t) :: c1
        type(multipatch_curve) :: capacity_mp, invalid_patch_mp
        integer :: i, ids(18), id1

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call invalid_patch%define(&
            knots_u   = multipatch_curve_knot,&
            points     = multipatch_curve_x1,&
            weights     = [1.0_rk, 0.0_rk],&
            degree = 1)
        call invalid_patch_mp%add_patch(invalid_patch, id1)

        do i = 1, size(ids)
            call capacity_mp%add_patch(c1, ids(i))
        end do
        do i = 1, size(ids)-1
            call capacity_mp%connect(ids(i), "right", ids(i+1), "right", -1)
        end do

        call ut%test(ti)%check(&
            name     = "curve dynamic storage growth",&
            res      = [capacity_mp%patch_count(), capacity_mp%connection_count()],&
            expected = [18, 17],&
            msg      = "Curve dynamic storage growth is incorrect.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_dynamic_storage_growth

    subroutine check_curve_clear(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_curve_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: multipatch_curve_x1(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: multipatch_curve_x2(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: c1, c2
        type(multipatch_curve) :: mp, mp_copy
        integer :: id1, id2

        call c1%define(multipatch_curve_knot, multipatch_curve_x1)
        call c2%define(multipatch_curve_knot, multipatch_curve_x2)
        call mp%add_patch(c1, id1)
        call mp%add_patch(c2, id2)
        mp_copy = mp
        call mp%clear()

        call ut%test(ti)%check(&
            name     = "curve clear",&
            res      = mp%patch_count(),&
            expected = 0,&
            msg      = "curve multipatch clear failed",&
            group    = "core_multipatch_curve")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "curve multipatch assignment",&
            res      = mp_copy%patch_count(),&
            expected = 2,&
            msg      = "Curve multipatch assignment is incorrect.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_clear

    subroutine check_curve_unclamped_c0_trace(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(7) = [0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
        real(rk), parameter :: Xca(4,1) = reshape([-4.0_rk,-2.0_rk,0.0_rk,2.0_rk], [4,1])
        real(rk), parameter :: Xcb(4,1) = reshape([-1.0_rk,4.0_rk,5.0_rk,6.0_rk], [4,1])
        real(rk), parameter :: Wa(4) = [2.0_rk,2.0_rk,1.0_rk,3.0_rk]
        real(rk), parameter :: Wb(4) = [2.0_rk,2.0_rk,3.0_rk,4.0_rk]
        type(curve_t) :: ca, cb
        type(multipatch_curve) :: mp
        integer :: ida, idb

        call ca%define(&
            knots_u   = knot,&
            points     = Xca,&
            weights     = Wa,&
            degree = 2)
        call cb%define(&
            knots_u   = knot,&
            points     = Xcb,&
            weights     = Wb,&
            degree = 2)
        call mp%add_patch(ca, ida)
        call mp%add_patch(cb, idb)
        call mp%connect(ida, "right", idb, "left", 0)

        call ut%test(ti)%check(&
            name     = "curve unclamped C0 trace",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Basis-weighted curve endpoint traces must match.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_unclamped_c0_trace

    subroutine check_curve_unclamped_c0_map(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(7) = [0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
        real(rk), parameter :: Xca(4,1) = reshape([-4.0_rk,-2.0_rk,0.0_rk,2.0_rk], [4,1])
        real(rk), parameter :: Xcb(4,1) = reshape([-2.0_rk,4.0_rk,5.0_rk,6.0_rk], [4,1])
        type(curve_t) :: ca, cb
        type(multipatch_curve) :: mp
        integer, allocatable :: map(:)
        integer :: ida, idb

        call ca%define(knot, Xca, degree=2)
        call cb%define(knot, Xcb, degree=2)
        call mp%add_patch(ca, ida)
        call mp%add_patch(cb, idb)
        call mp%connect(ida, "right", idb, "left", 0)
        map = mp%dof_map()

        call ut%test(ti)%check(&
            name     = "curve unclamped C0 map",&
            res      = map,&
            expected = [1,2,3,4,5,6,7,8],&
            msg      = "An unclamped curve trace must remain a constraint.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_unclamped_c0_map

    subroutine check_curve_empty_multipatch_invalid(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(multipatch_curve) :: mp

        call ut%test(ti)%check(&
            name     = "curve empty multipatch invalid",&
            res      = mp%is_valid(),&
            expected = .false.,&
            msg      = "An empty curve multipatch is not geometry.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_empty_multipatch_invalid

    subroutine check_rejects_uninitialized_patch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve
        type(multipatch_curve) :: mp
        integer :: id

        call mp%add_patch(curve, id)

        call ut%test(ti)%check(&
            name     = "curve rejects uninitialized patch",&
            res      = id,&
            expected = 0,&
            msg      = "An uninitialized curve must not be added.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_rejects_uninitialized_patch

    subroutine check_curve_rejects_space_only_patch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(curve_t) :: curve
        type(multipatch_curve) :: mp
        integer :: id

        call curve%define(&
            breaks_u    = [0.0_rk,1.0_rk],&
            degree     = 1,&
            continuity_u = [-1,-1])
        call mp%add_patch(curve, id)

        call ut%test(ti)%check(&
            name     = "curve rejects space-only patch",&
            res      = id,&
            expected = 0,&
            msg      = "A curve spline space is not complete geometry.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_rejects_space_only_patch

    subroutine check_small_projective_csr_term(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: projective_scale = 1.0e-20_rk
        real(rk), parameter :: tol = 64.0_rk*epsilon(1.0_rk)*projective_scale
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])
        real(rk), parameter :: Xc_b(2,2) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk], [2,2])
        real(rk), parameter :: Wc_a(2) = projective_scale*[2.0_rk,1.0_rk]
        real(rk), parameter :: Wc_b(2) = [1.0_rk,2.0_rk]
        type(curve_t) :: curve_a, curve_b
        type(multipatch_curve) :: mp
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id_a, id_b
        logical :: complete

        call curve_a%define(&
            knots_u   = knot,&
            points     = Xc_a,&
            weights     = Wc_a,&
            degree = 1)
        call curve_b%define(&
            knots_u   = knot,&
            points     = Xc_b,&
            weights     = Wc_b,&
            degree = 1)
        call mp%add_patch(&
            patch = curve_a,&
            id    = id_a)
        call mp%add_patch(&
            patch = curve_b,&
            id    = id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "right",&
            patch_b    = id_b,&
            side_b     = "left",&
            continuity = 0)
        call mp%dof_constraint(&
            rowptr = rowptr,&
            col    = col,&
            val    = val)

        complete = mp%err%ok .and. mp%is_valid(1.0e-12_rk) .and. &
            size(rowptr) == 2 .and. size(col) == 2 .and. size(val) == 2
        if (complete) then
            complete = all(rowptr == [1,3]) .and. all(col == [2,3]) .and. &
                abs(val(1)-1.0_rk) <= 64.0_rk*epsilon(1.0_rk) .and. &
                abs(val(2)+projective_scale) <= tol
        end if

        call ut%test(ti)%check(&
            name     = "curve small projective CSR term",&
            res      = complete,&
            expected = .true.,&
            msg      = "A nonzero projective curve coefficient was discarded.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_small_projective_csr_term

    subroutine check_scaled_curve_seam_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-20_rk
        real(rk), parameter :: gap = 1.0e-17_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(2,1) = reshape([0.0_rk,geometry_scale], [2,1])
        real(rk), parameter :: Xc_b(2,1) = reshape([&
            geometry_scale+gap,2.0_rk*geometry_scale+gap], [2,1])
        type(curve_t) :: curve_a, curve_b
        type(multipatch_curve) :: mp
        integer :: id_a, id_b

        call curve_a%define(&
            knots_u   = knot,&
            points     = Xc_a,&
            degree = 1)
        call curve_b%define(&
            knots_u   = knot,&
            points     = Xc_b,&
            degree = 1)
        call mp%add_patch(&
            patch = curve_a,&
            id    = id_a)
        call mp%add_patch(&
            patch = curve_b,&
            id    = id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "right",&
            patch_b    = id_b,&
            side_b     = "left",&
            continuity = 0)

        call ut%test(ti)%check(&
            name     = "scaled curve seam validation",&
            res      = .not. mp%is_valid() .and. mp%is_valid(rtol=0.0_rk,atol=2.0_rk*gap),&
            expected = .true.,&
            msg      = "Default validation accepted a gap larger than the curve scale.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_scaled_curve_seam_validation

    subroutine check_curve_patch_specific_sampling(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])
        real(rk), parameter :: Xc_b(2,2) = reshape([&
            1.0_rk,5.0_rk,0.0_rk,0.0_rk], [2,2])
        type(curve_t) :: curve_a, curve_b, patch_a, patch_b
        type(multipatch_curve) :: mp
        integer :: id_a, id_b

        call curve_a%define(knot, Xc_a)
        call curve_b%define(knot, Xc_b)
        call mp%add_patch(curve_a, id_a)
        call mp%add_patch(curve_b, id_b)
        call mp%connect(id_a, "right", id_b, "left", 0)
        call mp%sample(counts=[3,7])
        patch_a = mp%patch(id_a)
        patch_b = mp%patch(id_b)

        call ut%test(ti)%check(&
            name     = "curve patch-specific sampling",&
            res      = patch_a%sample_count() == 3 .and. patch_b%sample_count() == 7,&
            expected = .true.,&
            msg      = "Curve patches did not retain independent resolutions.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_patch_specific_sampling

    subroutine check_curve_automatic_sampling(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(2,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk], [2,2])
        real(rk), parameter :: Xc_b(2,2) = reshape([&
            1.0_rk,5.0_rk,0.0_rk,0.0_rk], [2,2])
        type(curve_t) :: curve_a, curve_b, patch_a, patch_b
        type(multipatch_curve) :: mp
        integer :: id_a, id_b

        call curve_a%define(knot, Xc_a)
        call curve_b%define(knot, Xc_b)
        call mp%add_patch(curve_a, id_a)
        call mp%add_patch(curve_b, id_b)
        call mp%connect(id_a, "right", id_b, "left", 0)
        call mp%sample(&
            target_size = 1.0_rk,&
            min_res     = 2,&
            max_res     = 10)
        patch_a = mp%patch(id_a)
        patch_b = mp%patch(id_b)

        call ut%test(ti)%check(&
            name     = "curve automatic sampling",&
            res      = patch_a%sample_count() == 2 .and. patch_b%sample_count() == 5,&
            expected = .true.,&
            msg      = "Curve target size produced incorrect patch resolutions.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_automatic_sampling

    subroutine check_curve_combined_vtk_export(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: Xc_b(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        type(curve_t) :: curve_a, curve_b
        type(multipatch_curve) :: mp
        character(:), allocatable :: prefix
        integer :: id_a, id_b
        logical :: valid

        prefix = output_dir//"curve_combined"
        call curve_a%define(knot, Xc_a)
        call curve_b%define(knot, Xc_b)
        call mp%add_patch(curve_a, id_a)
        call mp%add_patch(curve_b, id_b)
        call mp%connect(id_a, "right", id_b, "left", 0)
        call mp%sample(counts=4)
        call mp%export_controls(prefix=prefix, encoding="ASCII", combined=.true.)
        valid = mp%err%ok
        call mp%export_samples(prefix=prefix, encoding="ASCII", combined=.true.)
        valid = valid .and. mp%err%ok
        call mp%export_mapped_parameters(prefix=prefix, res=3, encoding="ASCII", combined=.true.)
        valid = valid .and. mp%err%ok
        if (valid) valid = combined_files_valid(prefix)

        call ut%test(ti)%check(&
            name     = "curve combined VTK export",&
            res      = valid,&
            expected = .true.,&
            msg      = "Combined curve VTK export did not write all VTK headers.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_combined_vtk_export

    subroutine check_curve_affine_transformation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(2,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk], [2,3])
        real(rk), parameter :: Xc_b(2,3) = reshape([&
            1.0_rk,2.0_rk,0.0_rk,0.5_rk,0.0_rk,0.2_rk], [2,3])
        real(rk), parameter :: linear(3,3) = reshape([&
            1.0_rk,0.2_rk,0.0_rk,-0.1_rk,0.9_rk,0.3_rk,0.2_rk,0.0_rk,1.1_rk], [3,3])
        real(rk), parameter :: translation(3) = [0.5_rk,-0.7_rk,1.2_rk]
        real(rk), parameter :: center(3) = [0.3_rk,0.1_rk,-0.2_rk]
        type(curve_t) :: curve_a, curve_b, patch
        type(multipatch_curve) :: mp
        real(rk), allocatable :: Xc_expected(:, :), Xg_expected(:, :)
        integer :: id_a, id_b
        logical :: correct

        call curve_a%define(knot, Xc_a)
        call curve_b%define(knot, Xc_b)
        call mp%add_patch(curve_a, id_a)
        call mp%add_patch(curve_b, id_b)
        call mp%connect(id_a, "right", id_b, "left", 0)
        call mp%sample(counts = 7)
        patch = mp%patch(id_b)
        Xc_expected = affine_points(patch%control_points(), linear, translation, center)
        Xg_expected = affine_points(patch%samples(), linear, translation, center)

        call mp%transform(linear=linear, offset=translation, pivot=center)
        patch = mp%patch(id_b)
        correct = mp%err%ok .and. mp%is_valid() .and. &
            maxval(abs(patch%control_points()-Xc_expected)) <= tol .and. &
            maxval(abs(patch%samples()-Xg_expected)) <= tol

        call ut%test(ti)%check(&
            name     = "multipatch curve affine transformation",&
            res      = correct,&
            expected = .true.,&
            msg      = "Curve multipatch transform broke geometry or joins.",&
            group    = "core_multipatch_curve")
        ti = ti + 1

    end subroutine check_curve_affine_transformation

    subroutine check_composes_periodic_solver(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: p1, p2, periodic
        type(multipatch_curve) :: mp, cyclic, rational, incompatible
        type(diagnostic) :: err
        real(rk), parameter :: periodic_knots(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk) :: controls_periodic(6,2)
        real(rk) :: weights_a(2), weights_b(2), gauge, residual, row_scale
        real(rk), allocatable :: val(:), raw_val(:)
        integer, allocatable :: map(:), expected_map(:), connectivity(:,:), rowptr(:), col(:), raw_rows(:), raw_col(:)
        integer :: i, representation, row
        logical :: correct
        character(len=80) :: name

        controls_periodic(1,:) = [1.0_rk,0.0_rk]
        controls_periodic(2,:) = [0.0_rk,1.0_rk]
        controls_periodic(3,:) = [-1.0_rk,0.0_rk]
        controls_periodic(4,:) = [0.0_rk,-1.0_rk]
        controls_periodic(5,:) = controls_periodic(1,:)
        controls_periodic(6,:) = controls_periodic(2,:)
        call periodic%define(knots_u=periodic_knots,points=controls_periodic,degree=2)
        call cyclic%add_patch(periodic)
        map = cyclic%dof_map()
        expected_map = periodic%dof_map()
        correct=all(map==expected_map).and.maxval(map)==4.and.all(cyclic%dof_map(active_only=.true.)==map)
        ! Control 1 is outside the active domain but must follow its periodic copy 5.
        call cyclic%clear()
        call periodic%define(knots_u=[-1,-1,0,0,1,1,2,2,3]*0.5_rk,points=controls_periodic,degree=2)
        call cyclic%add_patch(periodic)
        call cyclic%assemble_sensitivities(local_dlogWc=[(real(i,rk),i=1,6)],dlogWc=val,map=map,err=err)
        correct=correct.and.err%ok.and.size(map)==6.and.size(val)==4
        if (correct) correct=all(map==[4,1,2,3,4,1]).and.all(val==[8,3,4,6])
        call ut%test(ti)%check(name="curve multipatch composes periodic solver and design DOFs", &
            res=correct,expected=.true., &
            msg="A one-patch container lost intrinsic cyclic equivalences.",group="core_multipatch_curve")
        ti = ti + 1

        call p1%define(points=reshape([0.0_rk,1.0_rk],[2,1]))
        call p2%define(points=reshape([1.0_rk,1.5_rk,2.0_rk],[3,1]))
        call mp%add_patch(p1)
        call mp%add_patch(p2)
        call mp%connect(1,"right",2,"left",0)
        map = mp%dof_map()
        connectivity = mp%elements(shared=.true.)
        correct = all(connectivity(1,:)==[1,2,0]).and.all(connectivity(2,:)==[2,3,4])
        call ut%test(ti)%check(name="curve mixed-degree connectivity retains shared scalar ordering", &
            res=correct,expected=.true.,msg="Mixed-degree connectivity lost zero padding or compact C0 numbering.", &
            group="core_multipatch_curve")
        ti = ti+1

        do representation = 1, 2
            gauge = 1.0e200_rk
            if (representation==2) gauge=1.0e-200_rk
            do i = 1, 1
                weights_a(2*i-1:2*i)=gauge*[1.0_rk,2.0_rk]
                weights_b(2*i-1:2*i)=gauge*[4.0_rk,6.0_rk]
            end do
            call p1%define(points=reshape([0.0_rk,1.0_rk],[2,1]),weights=weights_a)
            call p2%define(points=reshape([1.0_rk,2.0_rk],[2,1]),weights=weights_b)
            call rational%clear()
            call rational%add_patch(p1)
            call rational%add_patch(p2)
            call rational%connect(1,"right",2,"left",1)
            call rational%dof_constraint(raw_rows,raw_col,raw_val)
            call rational%dof_constraint(rowptr,col,val,field=.true.,err=err)
            correct = err%ok.and.rational%err%ok.and.size(rowptr)>1.and.all(col==raw_col)
            residual=0.0_rk
            do row=1,size(rowptr)-1
                residual=max(residual,abs(sum(val(rowptr(row):rowptr(row+1)-1))))
                row_scale=maxval(abs(val(rowptr(row):rowptr(row+1)-1)))
                correct=correct.and.abs(row_scale-1.0_rk)<1.0e-13_rk
            end do
            correct=correct.and.residual<1.0e-13_rk
            ! The two interface field coefficients share one ID even though their homogeneous weights differ.
            call rational%dof_constraint(rowptr,col,val,active_only=.true.,err=err)
            correct=correct.and.err%ok.and.size(rowptr)==2.and.size(col)==3.and.size(val)==3
            if (correct) correct=all(rowptr==[1,4]).and.all(col>=1).and.all(col<=3)
            if (correct) then
                correct=abs(sum(val,mask=col==1)+0.25_rk)<1e-13_rk.and.abs(sum(val,mask=col==2)-1)<1e-13_rk &
                    .and.abs(sum(val,mask=col==3)+0.75_rk)<1e-13_rk
            end if
            call rational%dof_constraint(rowptr,col,val,field=.false.,active_only=.true.,err=err)
            correct=correct.and..not.err%ok.and.size(rowptr)==1.and.size(col)==0.and.size(val)==0
            write(name,"(a,i0)") "curve rational rows preserve constants and weight gauge ",representation
            call ut%test(ti)%check(name=trim(name),res=correct,expected=.true., &
                msg="Ordinary-field rows rejected compatible denominators or failed scaling/constant preservation.", &
                group="core_multipatch_curve")
            ti = ti + 1
        end do

        weights_b(2) = gauge*7.0_rk
        call p2%define(points=reshape([1.0_rk,2.0_rk],[2,1]),weights=weights_b)
        call incompatible%add_patch(p1)
        call incompatible%add_patch(p2)
        call incompatible%connect(1,"right",2,"left",1)
        call incompatible%dof_constraint(rowptr,col,val,field=.true.,err=err)
        correct = .not.err%ok.and.size(rowptr)==1.and.size(col)==0.and.size(val)==0.and.incompatible%err%ok
        call rational%sample(counts=0)
        call rational%err%reset()
        call rational%dof_constraint(rowptr,col,val,field=.true.,err=err)
        correct = correct.and..not.err%ok.and.size(rowptr)==1.and.size(col)==0.and.size(val)==0.and.rational%err%ok
        call ut%test(ti)%check(name="curve field constraints reject incompatible or sticky patch data", &
            res=correct, &
            expected=.true.,msg="An incompatible rational denominator produced ordinary-field constraints.", &
            group="core_multipatch_curve")
        ti = ti + 1
    end subroutine check_composes_periodic_solver

    subroutine check_shifted_span_connectivity(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(curve_t) :: left,right
        type(multipatch_curve) :: mp
        type(diagnostic) :: err
        integer, allocatable :: raw(:,:),shared(:,:),owner(:),local(:),row(:),col(:)
        real(rk), allocatable :: val(:)
        logical :: ok

        call left%define(points=reshape([0.0_rk,0.5_rk,1.0_rk],[3,1]))
        call right%define(knots_u=[-1.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,2.0_rk],degree=1, &
            points=reshape([9.0_rk,1.0_rk,1.5_rk,1.5_rk,2.0_rk],[5,1]))
        call mp%add_patch(left)
        call mp%add_patch(right)
        call mp%connect(1,"right",2,"left",0)
        raw=mp%elements()
        shared=mp%elements(shared=.true.)
        owner=mp%element_patch()
        local=mp%local_element()
        ok=mp%is_valid().and.all(shape(raw)==[3,3]).and.all(shape(shared)==[3,3])
        ok=ok.and.size(owner)==3.and.size(local)==3
        if (ok) then
            ! The right patch's first stored control is outside both nonempty spans.
            ok=all(raw(1,:)==[1,2,3]).and.all(raw(2,:)==[5,6,0]).and.all(raw(3,:)==[7,8,0])
            ok=ok.and.all(shared(1,:)==[1,2,3]).and.all(shared(2,:)==[3,5,0]).and.all(shared(3,:)==[6,7,0])
            ok=ok.and.all(owner==[1,2,2]).and.all(local==[1,1,2])
        end if
        shared=mp%elements(active_only=.true.)
        ok=ok.and.all(mp%dof_map(active_only=.true.)==[1,2,3,0,3,4,5,6])
        ok=ok.and.all(shared(1,:)==[1,2,3]).and.all(shared(2,:)==[3,4,0]).and.all(shared(3,:)==[5,6,0])
        call mp%dof_constraint(row,col,val,field=.true.,active_only=.true.,err=err)
        ok=ok.and.err%ok.and.size(row)==1.and.size(col)==0.and.size(val)==0
        if (ok) ok=row(1)==1
        call ut%test(ti)%check(name="Joined curve elements shift active support and retain padding", &
            res=ok,expected=.true.,group="core_multipatch_curve")
        ti=ti+1
    end subroutine check_shifted_span_connectivity

    subroutine run_multipatch_curve_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory

        output_dir = export_directory

        call check_shifted_span_connectivity(ut,ti)
        call check_connected_curve_dofs(ut, ti)
        call check_curve_elements(ut, ti)
        call check_scaled_curve_interfaces(ut, ti)
        call check_cubic_continuity(ut, ti)
        call check_geometric_continuity(ut, ti)
        call check_transition_requirements(ut, ti)
        call check_curve_translate_controls(ut, ti)
        call check_patch_exports(ut, ti)
        call check_invalid_connections(ut, ti)
        call check_error_recovery(ut, ti)
        call check_curve_rejects_invalid_patch(ut, ti)
        call check_curve_dynamic_storage_growth(ut, ti)
        call check_curve_clear(ut, ti)
        call check_curve_unclamped_c0_trace(ut, ti)
        call check_curve_unclamped_c0_map(ut, ti)
        call check_curve_empty_multipatch_invalid(ut, ti)
        call check_rejects_uninitialized_patch(ut, ti)
        call check_curve_rejects_space_only_patch(ut, ti)
        call check_small_projective_csr_term(ut, ti)
        call check_scaled_curve_seam_validation(ut, ti)
        call check_curve_patch_specific_sampling(ut, ti)
        call check_curve_automatic_sampling(ut, ti)
        call check_curve_combined_vtk_export(ut, ti)
        call check_curve_affine_transformation(ut, ti)
        call check_composes_periodic_solver(ut, ti)

    end subroutine run_multipatch_curve_tests

end module test_core_multipatch_curve
