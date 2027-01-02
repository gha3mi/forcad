module test_core_multipatch_surface

    use forcad_core, only: diagnostic, rk, connection_t => connection, multipatch_surface, surface_t => surface
    use test_core_fixtures, only: affine_points
    use test_core_export, only: patch_files_valid, combined_files_valid
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: multipatch_surface_checks = 66
    public :: run_multipatch_surface_tests

    character(:), allocatable, private :: output_dir

contains

    subroutine check_connected_surface_dofs(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: s1, s2
        type(multipatch_surface) :: mp
        type(connection_t) :: conn
        integer, allocatable :: map(:)
        integer, allocatable :: offsets(:)
        integer :: id1
        integer :: id2

        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(s1, id1)
        call mp%add_patch(s2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)

        call ut%test(ti)%check(&
            name     = "surface valid C0",&
            res      = mp%is_valid(multipatch_surface_tol),&
            expected = .true.,&
            msg      = "surface C0 connection should be valid",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "surface npatch",&
            res      = mp%patch_count(),&
            expected = 2,&
            msg      = "surface multipatch patch count mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "surface nconnection",&
            res      = mp%connection_count(),&
            expected = 1,&
            msg      = "surface multipatch connection count mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        conn = mp%connection(1)

        call ut%test(ti)%check(&
            name     = "surface connection continuity",&
            res      = conn%continuity(),&
            expected = 0,&
            msg      = "surface connection continuity metadata mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "surface connection reverse",&
            res      = conn%is_reversed(),&
            expected = .false.,&
            msg      = "surface connection reverse metadata mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        offsets = mp%dof_offsets()

        call ut%test(ti)%check(&
            name     = "surface offsets",&
            res      = offsets,&
            expected = [0, 4, 8],&
            msg      = "surface patch dof offsets mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        map = mp%dof_map()

        call ut%test(ti)%check(&
            name     = "surface shared dofs",&
            res      = maxval(map),&
            expected = 6,&
            msg      = "surface interface dofs were not shared",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_connected_surface_dofs

    subroutine check_first_derivative_constraints(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk
        type(surface_t) :: s1, s2
        type(multipatch_surface) :: mp_c1
        real(rk), allocatable :: Xc(:,:), val(:), dof(:)
        real(rk) :: residual, row_res
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1, id2, row, j

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp_c1%add_patch(s1, id1)
        call mp_c1%add_patch(s2, id2)
        call mp_c1%connect(id1, "u_max", id2, "u_min", 1)
        call mp_c1%dof_constraint(rowptr, col, val)

        call ut%test(ti)%check(&
            name     = "surface C1 constraint count",&
            res      = size(rowptr)-1,&
            expected = 4,&
            msg      = "Surface C1 constraint count is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        allocate(dof(8))
        Xc = s1%control_points()
        dof(1:4) = Xc(:,1)
        Xc = s2%control_points()
        dof(5:8) = Xc(:,1)
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do

        call ut%test(ti)%check(&
            name     = "surface C1 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_surface_tol,&
            msg      = "Surface C1 constraint residual is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_first_derivative_constraints

    subroutine make_g2_surfaces(a, b, mp, rational, dof)
        type(surface_t), intent(out) :: a, b
        type(multipatch_surface), intent(out) :: mp
        logical, intent(in) :: rational
        real(rk), intent(out), optional :: dof(12)
        real(rk) :: xg2_a(6,3), xg2_b(6,3), weights_a(6), weights_b(6)
        real(rk) :: knot_open(4), knot_quadratic(6)
        integer :: id1, id2

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2) = xg2_a(:,2)
        if (present(dof)) dof = [xg2_a(:,1), xg2_b(:,1)]
        if (rational) then
            weights_a = 2.0_rk
            weights_b = 3.0_rk
            call a%define(knot_quadratic, knot_open, xg2_a, weights_a, degree=[2,1])
            call b%define(knot_quadratic, knot_open, xg2_b, weights_b, degree=[2,1])
        else
            call a%define(knot_quadratic, knot_open, xg2_a, degree=[2,1])
            call b%define(knot_quadratic, knot_open, xg2_b, degree=[2,1])
        end if
        call mp%add_patch(a, id1)
        call mp%add_patch(b, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 2, geometric=.true., reparameterization=[0.5_rk, -0.25_rk])
    end subroutine make_g2_surfaces

    subroutine check_geometric_continuity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk
        type(surface_t) :: sg2_a, sg2_b
        type(multipatch_surface) :: mp_g2
        type(connection_t) :: conn
        real(rk) :: dof(12), residual, row_res
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: row, j

        call make_g2_surfaces(sg2_a, sg2_b, mp_g2, rational=.false., dof=dof)

        call ut%test(ti)%check(&
            name     = "surface valid G2",&
            res      = mp_g2%is_valid(multipatch_surface_tol),&
            expected = .true.,&
            msg      = "nonlinearly reparameterized planar patches should be G2",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        conn = mp_g2%connection(1)

        call ut%test(ti)%check(&
            name     = "surface G2 continuity flag",&
            res      = conn%is_geometric(),&
            expected = .true.,&
            msg      = "surface geometric continuity was not preserved",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call mp_g2%dof_constraint(rowptr, col, val, geometric=.true.)

        call ut%test(ti)%check(&
            name     = "surface G2 constraint count",&
            res      = size(rowptr)-1,&
            expected = 6,&
            msg      = "surface G2 should create three rows per tangential control point",&
            group    = "core_multipatch_surface")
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
            name     = "surface G2 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_surface_tol,&
            msg      = "surface G2 chain-rule constraints should vanish",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_geometric_continuity

    subroutine check_rational_continuity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk
        type(surface_t) :: sg2_a, sg2_b, rational_a, rational_b
        type(multipatch_surface) :: mp_g2, mp_rg2, mp_not_c2
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1, id2

        call make_g2_surfaces(sg2_a, sg2_b, mp_g2, rational=.false.)
        call make_g2_surfaces(rational_a, rational_b, mp_rg2, rational=.true.)

        call ut%test(ti)%check(&
            name     = "surface rational G2",&
            res      = mp_rg2%is_valid(multipatch_surface_tol),&
            expected = .true.,&
            msg      = "Surface rational G2 is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call mp_g2%dof_constraint(rowptr, col, val, geometric=.false.)

        call ut%test(ti)%check(&
            name     = "surface separate C constraints",&
            res      = size(rowptr)-1,&
            expected = 0,&
            msg      = "filtering a G2 connection for C constraints must return no rows",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call mp_not_c2%add_patch(sg2_a, id1)
        call mp_not_c2%add_patch(sg2_b, id2)
        call mp_not_c2%connect(id1, "u_max", id2, "u_min", 2)

        call ut%test(ti)%check(&
            name     = "surface G2 is not C2",&
            res      = mp_not_c2%is_valid(multipatch_surface_tol),&
            expected = .false.,&
            msg      = "The G2 surface interface must not satisfy C2.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_rational_continuity

    subroutine check_surface_elements(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: s1, s2, patch
        type(multipatch_surface) :: mp
        real(rk), allocatable :: Xc(:,:)
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(s1, id1)
        call mp%add_patch(s2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%elements(shared=.true.)

        call ut%test(ti)%check(&
            name     = "surface elem shape",&
            res      = shape(elem),&
            expected = [2, 4],&
            msg      = "surface multipatch element shape mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        elem = mp%elements(shared=.false.)

        call ut%test(ti)%check(&
            name     = "surface unshared elem max",&
            res      = maxval(elem),&
            expected = 8,&
            msg      = "Surface unshared elem max is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        patch_id = mp%element_patch()
        local_id = mp%local_element()

        call ut%test(ti)%check(&
            name     = "surface elem patch ids",&
            res      = patch_id,&
            expected = [1, 2],&
            msg      = "surface element patch ids mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "surface elem local ids",&
            res      = local_id,&
            expected = [1, 1],&
            msg      = "surface local element ids mismatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        patch = mp%patch(2)
        Xc = patch%control_points()

        call ut%test(ti)%check(&
            name     = "surface get patch",&
            res      = Xc(1,:),&
            expected = [1.0_rk, 0.0_rk, 0.0_rk],&
            tol      = multipatch_surface_tol,&
            msg      = "surface patch returned wrong patch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "surface rational flag",&
            res      = mp%is_rational(),&
            expected = .false.,&
            msg      = "surface multipatch should report non-rational patches",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_elements

    subroutine check_constant_rational_basis(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk
        type(surface_t) :: s1
        type(surface_t) :: s2
        type(surface_t) :: sr1
        type(surface_t) :: sr2
        type(multipatch_surface) :: mp_rational
        real(rk) :: wrs1(4)
        real(rk) :: wrs2(4)
        real(rk) :: knot_open(4)
        integer, allocatable :: map(:)
        integer :: id1, id2

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        wrs1 = [1.0_rk, 2.0_rk, 4.0_rk, 3.0_rk]
        wrs2 = [10.0_rk, 5.0_rk, 15.0_rk, 7.0_rk]
        call sr1%rectangle([1.0_rk, 1.0_rk], [2, 2], wrs1)
        call sr2%rectangle([1.0_rk, 1.0_rk], [2, 2], wrs2)
        call sr2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp_rational%add_patch(sr1, id1)
        call mp_rational%add_patch(sr2, id2)
        call mp_rational%connect(id1, "u_max", id2, "u_min", 0)
        map = mp_rational%dof_map()

        call ut%test(ti)%check(&
            name     = "surface constant rational basis sharing",&
            res      = mp_rational%is_valid(multipatch_surface_tol) .and. maxval(map) == 6,&
            expected = .true.,&
            msg      = "Constant projective scaling must preserve shared trace DOFs.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_constant_rational_basis

    subroutine check_surface_translate_controls(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk
        type(surface_t) :: s1, s2, patch
        type(multipatch_surface) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(s1, id1)
        call mp%add_patch(s2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%sample(counts=[3, 3])
        call mp%transform(offset=[1.0_rk, 0.0_rk, 1.0_rk])
        patch = mp%patch(2)
        Xc = patch%control_points()
        Xg = patch%samples()

        call ut%test(ti)%check(&
            name     = "surface translated controls",&
            res      = Xc(1,:),&
            expected = [2.0_rk, 0.0_rk, 1.0_rk],&
            tol      = multipatch_surface_tol,&
            msg      = "surface controls did not move with the multipatch",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "surface translated cached samples",&
            res      = Xg(1,:),&
            expected = [2.0_rk, 0.0_rk, 1.0_rk],&
            tol      = multipatch_surface_tol,&
            msg      = "surface sample cache did not move with the controls",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_translate_controls

    subroutine check_patch_exports(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: s1, s2
        type(multipatch_surface) :: mp
        integer :: id1, id2
        character(:), allocatable :: prefix

        prefix = output_dir//'surface_patch'
        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(s1, id1)
        call mp%add_patch(s2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%sample(counts=[3, 3])

        call mp%export_controls(prefix)
        call ut%test(ti)%check(name="Both patches export control points", group="core_multipatch_surface", &
            res=patch_files_valid(prefix//'_Xc'), expected=.true.)
        ti = ti + 1

        call mp%export_samples(prefix)
        call ut%test(ti)%check(name="Both patches export samples", group="core_multipatch_surface", &
            res=patch_files_valid(prefix//'_Xg'), expected=.true.)
        ti = ti + 1

        call mp%export_mapped_parameters(prefix, res=3)
        call ut%test(ti)%check(name="Both patches export mapped parameters", group="core_multipatch_surface", &
            res=patch_files_valid(prefix//'_Xth'), expected=.true.)
        ti = ti + 1
    end subroutine check_patch_exports

    subroutine check_discontinuous_interfaces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: s1
        type(surface_t) :: s2
        type(surface_t) :: s_mismatch
        type(multipatch_surface) :: mp_discontinuous, mp_discontinuous_mismatch
        integer, allocatable :: map(:)
        integer :: id1, id2

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(s1, id1)
        call mp_discontinuous%add_patch(s2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%dof_map()

        call ut%test(ti)%check(&
            name     = "surface discontinuous map",&
            res      = maxval(map),&
            expected = 8,&
            msg      = "discontinuous surface interface should not share dofs",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call s_mismatch%rectangle([1.0_rk, 1.0_rk], [2, 3])
        call mp_discontinuous_mismatch%add_patch(s1, id1)
        call mp_discontinuous_mismatch%add_patch(s_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)

        call ut%test(ti)%check(&
            name     = "surface discontinuous mismatch err",&
            res      = mp_discontinuous_mismatch%err%ok,&
            expected = .true.,&
            msg      = "Surface discontinuous mismatch err is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        map = mp_discontinuous_mismatch%dof_map()

        call ut%test(ti)%check(&
            name     = "surface discontinuous mismatch map",&
            res      = maxval(map),&
            expected = 10,&
            msg      = "discontinuous mismatched surface interface should not share dofs",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_discontinuous_interfaces

    subroutine check_invalid_connections(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: multipatch_surface_tol = 1.0e-10_rk
        type(surface_t) :: s1, s2, s_bad
        type(multipatch_surface) :: mp_bad_geom
        type(multipatch_surface) :: mp_bad_continuity
        integer :: id1, id2

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call s_bad%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s_bad%transform(offset=[2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(s1, id1)
        call mp_bad_geom%add_patch(s_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call ut%test(ti)%check(&
            name     = "surface invalid geometry",&
            res      = mp_bad_geom%is_valid(multipatch_surface_tol),&
            expected = .false.,&
            msg      = "surface multipatch should reject mismatched interface geometry",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call mp_bad_continuity%add_patch(s1, id1)
        call mp_bad_continuity%add_patch(s2, id2)
        call mp_bad_continuity%connect(id1, "u_max", id2, "u_min", 2)

        call ut%test(ti)%check(&
            name     = "surface invalid continuity err",&
            res      = mp_bad_continuity%err%ok,&
            expected = .false.,&
            msg      = "invalid surface continuity should set multipatch error state",&
            group    = "core_multipatch_surface")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "surface invalid continuity no connection",&
            res      = mp_bad_continuity%connection_count(),&
            expected = 0,&
            msg      = "invalid surface continuity should not append a connection",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "surface invalid continuity",&
            res      = mp_bad_continuity%is_valid(multipatch_surface_tol),&
            expected = .false.,&
            msg      = "surface multipatch should reject continuity above patch degree",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_invalid_connections

    subroutine check_error_recovery(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: s1, s2
        type(multipatch_surface) :: mp_bad_side
        integer :: id1, id2

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_side%add_patch(s1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)

        call ut%test(ti)%check(&
            name     = "surface invalid side err",&
            res      = mp_bad_side%err%ok,&
            expected = .false.,&
            msg      = "invalid surface side should set multipatch error state",&
            group    = "core_multipatch_surface")
        ti = ti + 1
        call ut%test(ti)%check(&
            name     = "surface invalid side no connection",&
            res      = mp_bad_side%connection_count(),&
            expected = 0,&
            msg      = "invalid surface side should not append a connection",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call mp_bad_side%add_patch(s2, id2)

        call ut%test(ti)%check(&
            name     = "surface add blocked on err",&
            res      = id2,&
            expected = 0,&
            msg      = "Surface add blocked on err is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call mp_bad_side%err%reset()
        call mp_bad_side%add_patch(s2, id2)

        call ut%test(ti)%check(&
            name     = "surface add after reset",&
            res      = id2,&
            expected = 2,&
            msg      = "debug reset should allow surface multipatch operations again",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_error_recovery

    subroutine check_surface_rejects_invalid_patch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: invalid_patch
        type(surface_t) :: s1
        type(multipatch_surface) :: invalid_patch_mp
        integer :: id1

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call invalid_patch%err%set(&
            code       = 901,&
            severity   = 1,&
            category   = "test_forcad_multipatch_surface",&
            message    = "Intentional invalid patch state.",&
            location   = "dynamic storage test",&
            suggestion = "Used only to verify add_patch validation.")
        call invalid_patch_mp%add_patch(invalid_patch, id1)

        call ut%test(ti)%check(&
            name     = "surface rejects invalid patch",&
            res      = [invalid_patch_mp%patch_count(), id1],&
            expected = [0, 0],&
            msg      = "An invalid surface patch must not be appended or receive an id.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_rejects_invalid_patch

    subroutine check_surface_dynamic_storage_growth(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: invalid_patch
        type(surface_t) :: s1
        type(multipatch_surface) :: capacity_mp, invalid_patch_mp
        integer :: i, ids(18), id1

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call invalid_patch%err%set(&
            code       = 901,&
            severity   = 1,&
            category   = "test_forcad_multipatch_surface",&
            message    = "Intentional invalid patch state.",&
            location   = "dynamic storage test",&
            suggestion = "Used only to verify add_patch validation.")
        call invalid_patch_mp%add_patch(invalid_patch, id1)

        do i = 1, size(ids)
            call capacity_mp%add_patch(s1, ids(i))
        end do
        do i = 1, size(ids)-1
            call capacity_mp%connect(ids(i), "u_max", ids(i+1), "u_max", -1)
        end do

        call ut%test(ti)%check(&
            name     = "surface dynamic storage growth",&
            res      = [capacity_mp%patch_count(), capacity_mp%connection_count()],&
            expected = [18, 17],&
            msg      = "Surface dynamic storage growth is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_dynamic_storage_growth

    subroutine check_surface_clear(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: s1, s2
        type(multipatch_surface) :: mp, mp_copy
        integer :: id1, id2

        call s1%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call s2%rectangle([1.0_rk, 1.0_rk], [2, 2])
        call mp%add_patch(s1, id1)
        call mp%add_patch(s2, id2)
        mp_copy = mp
        call mp%clear()

        call ut%test(ti)%check(&
            name     = "surface clear",&
            res      = mp%patch_count(),&
            expected = 0,&
            msg      = "surface multipatch clear failed",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "surface multipatch assignment",&
            res      = mp_copy%patch_count(),&
            expected = 2,&
            msg      = "Surface multipatch assignment is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_clear

    subroutine check_surface_unclamped_c0_trace(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot_normal(7) = [0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
        real(rk), parameter :: knot_tangent(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xca(8,2) = reshape([&
            -4.0_rk,-2.0_rk,0.0_rk,2.0_rk,-4.0_rk,-2.0_rk,0.0_rk,2.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,2])
        real(rk), parameter :: Xcb(8,2) = reshape([&
            -1.0_rk,4.0_rk,5.0_rk,6.0_rk,-1.0_rk,4.0_rk,5.0_rk,6.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,2])
        real(rk), parameter :: Wa(8) = [2.0_rk,2.0_rk,1.0_rk,3.0_rk,2.0_rk,2.0_rk,1.0_rk,3.0_rk]
        real(rk), parameter :: Wb(8) = [2.0_rk,2.0_rk,3.0_rk,4.0_rk,2.0_rk,2.0_rk,3.0_rk,4.0_rk]
        integer, parameter :: degree(2) = [2,1]
        type(surface_t) :: sa, sb
        type(multipatch_surface) :: mp
        real(rk), allocatable :: val(:)
        real(rk) :: xb(8,2)
        integer, allocatable :: row(:), col(:), map(:)
        integer :: ida, idb
        type(diagnostic) :: err
        logical :: ok

        call sa%define(&
            knots_u  = knot_normal,&
            knots_v  = knot_tangent,&
            points     = Xca,&
            weights     = Wa,&
            degree = degree)
        call sb%define(&
            knots_u  = knot_normal,&
            knots_v  = knot_tangent,&
            points     = Xcb,&
            weights     = Wb,&
            degree = degree)
        call mp%add_patch(sa, ida)
        call mp%add_patch(sb, idb)
        call mp%connect(ida, "u_max", idb, "u_min", 0)

        call ut%test(ti)%check(&
            name     = "surface unclamped C0 trace",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Basis-weighted surface edge traces must match.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

        ! The unclamped endpoint averages two layers. Both edge coefficients have
        ! denominator two, with distinct contributing pairs (1,3) and (2,2).
        xb = Xcb
        xb(1:2,1) = [-2,2]
        xb(5:6,1) = [-1,3]
        call mp%clear()
        call sa%define(knot_normal,knot_tangent,Xca,degree=degree)
        call sb%define(knot_normal,knot_tangent,xb,weights=[1,3,2,2,2,2,3,4]*1.0_rk,degree=degree)
        call mp%add_patch(sa)
        call mp%add_patch(sb)
        call mp%connect(1,"u_max",2,"u_min",0)
        map = mp%dof_map()
        call mp%dof_constraint(row,col,val,field=.true.,err=err)
        ok = mp%is_valid(tol) .and. err%ok .and. maxval(map)==16 .and. size(row)==3 .and. size(val)==8 .and. size(col)==8
        if (ok) ok = all(row==[1,5,9]) .and. all(col==[4,3,9,10,8,7,13,14]) .and. &
            all(abs(val-[2,2,-1,-3,3,3,-3,-3]/3.0_rk)<tol)
        call ut%test(ti)%check(name="Surface effective weights on a mixed unclamped edge",res=ok, &
            expected=.true.,group="core_multipatch_surface")
        ti = ti+1

    end subroutine check_surface_unclamped_c0_trace

    subroutine check_surface_unclamped_c0_map(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot_normal(7) = [0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
        real(rk), parameter :: knot_tangent(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xca(8,2) = reshape([&
            -4.0_rk,-2.0_rk,0.0_rk,2.0_rk,-4.0_rk,-2.0_rk,0.0_rk,2.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,2])
        real(rk), parameter :: Xcb(8,2) = reshape([&
            -2.0_rk,4.0_rk,5.0_rk,6.0_rk,-2.0_rk,4.0_rk,5.0_rk,6.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [8,2])
        integer, parameter :: degree(2) = [2,1]
        type(surface_t) :: sa, sb
        type(multipatch_surface) :: mp
        integer, allocatable :: map(:)
        integer :: ida, idb

        call sa%define(knot_normal, knot_tangent, Xca, degree=degree)
        call sb%define(knot_normal, knot_tangent, Xcb, degree=degree)
        call mp%add_patch(sa, ida)
        call mp%add_patch(sb, idb)
        call mp%connect(ida, "u_max", idb, "u_min", 0)
        map = mp%dof_map()

        call ut%test(ti)%check(&
            name     = "surface unclamped C0 map",&
            res      = map,&
            expected = [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16],&
            msg      = "An unclamped surface trace must remain a constraint.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_unclamped_c0_map

    subroutine check_empty_multipatch_invalid(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(multipatch_surface) :: mp

        call ut%test(ti)%check(&
            name     = "surface empty multipatch invalid",&
            res      = mp%is_valid(),&
            expected = .false.,&
            msg      = "An empty surface multipatch is not geometry.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_empty_multipatch_invalid

    subroutine check_rejects_uninitialized_patch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface
        type(multipatch_surface) :: mp
        integer :: id

        call mp%add_patch(surface, id)

        call ut%test(ti)%check(&
            name     = "surface rejects uninitialized patch",&
            res      = id,&
            expected = 0,&
            msg      = "An uninitialized surface must not be added.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_rejects_uninitialized_patch

    subroutine check_rejects_space_only_patch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface
        type(multipatch_surface) :: mp
        integer :: id

        call surface%define(&
            breaks_u    = [0.0_rk,1.0_rk],&
            breaks_v    = [0.0_rk,1.0_rk],&
            degree      = [1,1],&
            continuity_u = [-1,-1],&
            continuity_v = [-1,-1])
        call mp%add_patch(surface, id)

        call ut%test(ti)%check(&
            name     = "surface rejects space-only patch",&
            res      = id,&
            expected = 0,&
            msg      = "A surface spline space is not complete geometry.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_rejects_space_only_patch

    subroutine make_g1_surfaces(mp)
        type(multipatch_surface), intent(out) :: mp
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        type(surface_t) :: surface_a, surface_b
        real(rk) :: Xc_a(4,3), Xc_b(4,3), transition_jet(2,2,1)
        integer :: id_a, id_b

        Xc_a = 0.0_rk
        Xc_b = 0.0_rk
        Xc_a(:,1) = [-0.2_rk,0.0_rk,0.5_rk,1.0_rk]
        Xc_a(:,2) = [-0.5_rk,0.0_rk,-0.7_rk,0.0_rk]
        Xc_b(:,1) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        Xc_b(:,2) = [0.0_rk,1.0_rk,0.0_rk,1.0_rk]
        transition_jet(:,1,1) = [0.2_rk,0.5_rk]
        transition_jet(:,2,1) = [0.5_rk,0.7_rk]
        call surface_a%define(knot, knot, Xc_a, degree=[1,1])
        call surface_b%define(knot, knot, Xc_b, degree=[1,1])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 1,&
            geometric      = .true.,&
            transition_jet = transition_jet)
    end subroutine make_g1_surfaces

    subroutine check_surface_general_g1(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: tol = 1.0e-10_rk
        type(multipatch_surface) :: mp

        call make_g1_surfaces(mp)

        call ut%test(ti)%check(&
            name     = "surface general G1",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Tangentially varying surface G1 must be valid.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_general_g1

    subroutine check_surface_general_g1_rows(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(multipatch_surface) :: mp
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)

        call make_g1_surfaces(mp)
        call mp%dof_constraint(rowptr, col, val, geometric=.true.)

        call ut%test(ti)%check(&
            name     = "surface general G1 rows",&
            res      = size(rowptr) - 1,&
            expected = 5,&
            msg      = "Surface general G1 collocation degree is incorrect.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_general_g1_rows

    subroutine check_variable_projective_constraint(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk), parameter :: knot_linear(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot_quadratic(6) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        type(surface_t) :: surface_a, surface_b
        type(multipatch_surface) :: mp
        real(rk), allocatable :: val(:)
        real(rk) :: Xc_a(6,3), Xc_b(6,3), Wc_a(6), Wc_b(6), projective_jet(2,1)
        integer, allocatable :: map(:), rowptr(:), col(:)
        integer :: id_a, id_b

        Xc_a = 0.0_rk
        Xc_b = 0.0_rk
        Xc_a(:,1) = [0.0_rk,0.0_rk,1.0_rk/3.0_rk,1.0_rk/3.0_rk,1.0_rk,1.0_rk]
        Xc_a(:,2) = [-1.0_rk,0.0_rk,-1.0_rk,0.0_rk,-1.0_rk,0.0_rk]
        Xc_b(:,1) = [0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk]
        Xc_b(:,2) = [0.0_rk,1.0_rk,0.0_rk,1.0_rk,0.0_rk,1.0_rk]
        Wc_a = [1.0_rk,1.0_rk,1.5_rk,1.5_rk,2.0_rk,2.0_rk]
        Wc_b = [1.0_rk,1.1_rk,1.0_rk,1.2_rk,1.0_rk,1.3_rk]
        projective_jet(:,1) = [1.0_rk,2.0_rk]
        call surface_a%define(knot_linear, knot_quadratic, Xc_a, Wc_a, degree=[1,2])
        call surface_b%define(knot_linear, knot_quadratic, Xc_b, Wc_b, degree=[1,2])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 0,&
            geometric      = .true.,&
            projective_jet = projective_jet)
        map = mp%dof_map()
        call mp%dof_constraint(rowptr, col, val, geometric=.true.)

        call ut%test(ti)%check(&
            name     = "surface variable projective constraint",&
            res      = surface_a%is_rational() .and. surface_b%is_rational() .and. &
                mp%is_valid(tol) .and. maxval(map) == size(map) .and. &
                size(rowptr) > 1 .and. size(col) == size(val) .and. size(val) > 0,&
            expected = .true.,&
            msg      = "Variable projective trace bases must remain sparse constraints.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_variable_projective_constraint

    subroutine check_surface_variable_projective_g1(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk), parameter :: knot(6) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: normal_weight(3) = [0.8_rk,0.9_rk,1.0_rk]
        real(rk), parameter :: normal_coordinate(3) = [-1.0_rk,-5.0_rk/9.0_rk,0.0_rk]
        real(rk), parameter :: tangent_a(3) = [0.0_rk,1.0_rk/3.0_rk,1.0_rk]
        real(rk), parameter :: tangent_b(3) = [0.0_rk,0.5_rk,1.0_rk]
        real(rk), parameter :: tangent_weight(3) = [1.0_rk,1.5_rk,2.0_rk]
        type(surface_t) :: surface_a, surface_b
        type(multipatch_surface) :: mp
        real(rk) :: Xc_a(9,3), Xc_b(9,3), Wc_a(9), Wc_b(9)
        real(rk) :: projective_jet(3,2)
        integer :: id_a, id_b, i, j, index

        Xc_a = 0.0_rk
        Xc_b = 0.0_rk
        do j = 1, 3
            do i = 1, 3
                index = i + 3*(j-1)
                Xc_a(index,1:2) = [tangent_a(j),normal_coordinate(i)]
                Xc_b(index,1:2) = [tangent_b(j),0.5_rk*real(i-1,rk)]
                Wc_a(index) = normal_weight(i)*tangent_weight(j)
                Wc_b(index) = 1.0_rk
            end do
        end do
        projective_jet(:,1) = tangent_weight
        projective_jet(:,2) = 0.2_rk*tangent_weight
        call surface_a%define(knot, knot, Xc_a, Wc_a, degree=[2,2])
        call surface_b%define(knot, knot, Xc_b, Wc_b, degree=[2,2])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(&
            patch_a            = id_a,&
            side_a             = "u_max",&
            patch_b            = id_b,&
            side_b             = "u_min",&
            continuity         = 1,&
            geometric          = .true.,&
            reparameterization = [1.0_rk],&
            projective_jet     = projective_jet)

        call ut%test(ti)%check(&
            name     = "surface variable projective G1",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Variable projective surface G1 must include product terms.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_variable_projective_g1

    subroutine check_surface_general_g2(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk), parameter :: knot(6) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        type(surface_t) :: surface_a, surface_b
        type(multipatch_surface) :: mp
        real(rk) :: Xc_a(9,3), Xc_b(9,3), derivative0(3,3), derivative1(3,3), derivative2(3,3)
        real(rk) :: transition_jet(2,2,2)
        integer :: id_a, id_b, i, j, index

        derivative0 = 0.0_rk
        derivative1 = 0.0_rk
        derivative2 = 0.0_rk
        derivative0(:,1) = [0.0_rk,0.5_rk,1.0_rk]
        derivative1(:,1) = [0.2_rk,0.25_rk,0.3_rk]
        derivative1(:,2) = [0.5_rk,0.55_rk,0.6_rk]
        derivative1(:,3) = [0.0_rk,0.25_rk,0.6_rk]
        derivative2(:,1) = [-0.1_rk,-0.075_rk,-0.05_rk]
        derivative2(:,2) = [0.3_rk,0.25_rk,0.2_rk]
        derivative2(:,3) = [0.2_rk,0.42_rk,0.56_rk]
        transition_jet(:,1,1) = [0.2_rk,0.3_rk]
        transition_jet(:,2,1) = [0.5_rk,0.6_rk]
        transition_jet(:,1,2) = [-0.1_rk,-0.05_rk]
        transition_jet(:,2,2) = [0.3_rk,0.2_rk]
        do j = 0, 2
            do i = 0, 2
                index = i + 1 + 3*j
                Xc_b(index,:) = [0.5_rk*real(j,rk),0.5_rk*real(i,rk),0.25_rk*real(i*j,rk)]
                Xc_a(index,:) = derivative0(j+1,:) - &
                    (1.0_rk - 0.5_rk*real(i,rk))*derivative1(j+1,:)
                if (i == 0) Xc_a(index,:) = Xc_a(index,:) + 0.5_rk*derivative2(j+1,:)
            end do
        end do
        call surface_a%define(knot, knot, Xc_a, degree=[2,2])
        call surface_b%define(knot, knot, Xc_b, degree=[2,2])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 2,&
            geometric      = .true.,&
            transition_jet = transition_jet)

        call ut%test(ti)%check(&
            name     = "surface general G2",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Surface G2 must include varying mixed transition terms.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_general_g2

    subroutine check_small_projective_csr_terms(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: projective_scale = 1.0e-20_rk
        real(rk), parameter :: tol = 64.0_rk*epsilon(1.0_rk)*projective_scale
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(4,3) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk], [4,3])
        real(rk), parameter :: Xc_b(4,3) = reshape([&
            1.0_rk,2.0_rk,1.0_rk,2.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk], [4,3])
        real(rk), parameter :: Wc_a(4) = &
            projective_scale*[2.0_rk,1.0_rk,3.0_rk,2.0_rk]
        real(rk), parameter :: Wc_b(4) = [1.0_rk,3.0_rk,2.0_rk,4.0_rk]
        type(surface_t) :: surface_a, surface_b
        type(multipatch_surface) :: mp
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id_a, id_b, row
        logical :: complete

        call surface_a%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc_a,&
            weights     = Wc_a,&
            degree = [1,1])
        call surface_b%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc_b,&
            weights     = Wc_b,&
            degree = [1,1])
        call mp%add_patch(&
            patch = surface_a,&
            id    = id_a)
        call mp%add_patch(&
            patch = surface_b,&
            id    = id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "u_max",&
            patch_b    = id_b,&
            side_b     = "u_min",&
            continuity = 0)
        call mp%dof_constraint(&
            rowptr = rowptr,&
            col    = col,&
            val    = val)

        complete = mp%err%ok .and. mp%is_valid(1.0e-12_rk) .and. &
            size(rowptr) == 3 .and. size(col) == 4 .and. size(val) == 4
        if (complete) then
            complete = all(rowptr == [1,3,5]) .and. &
                all(col == [2,5,4,7])
        end if
        if (complete) then
            do row = 1, 2
                complete = complete .and. &
                    abs(val(rowptr(row))-1.0_rk) <= 64.0_rk*epsilon(1.0_rk) .and. &
                    abs(val(rowptr(row)+1)+projective_scale) <= tol
            end do
        end if

        call ut%test(ti)%check(&
            name     = "surface small projective CSR terms",&
            res      = complete,&
            expected = .true.,&
            msg      = "Nonzero projective surface coefficients were discarded.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_small_projective_csr_terms

    subroutine check_scaled_surface_seam_validation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-20_rk
        real(rk), parameter :: gap = 1.0e-17_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(4,2) = reshape([&
            0.0_rk,geometry_scale,0.0_rk,geometry_scale,&
            0.0_rk,0.0_rk,geometry_scale,geometry_scale], [4,2])
        real(rk), parameter :: Xc_b(4,2) = reshape([&
            geometry_scale+gap,2.0_rk*geometry_scale+gap,&
            geometry_scale+gap,2.0_rk*geometry_scale+gap,&
            0.0_rk,0.0_rk,geometry_scale,geometry_scale], [4,2])
        type(surface_t) :: surface_a, surface_b
        type(multipatch_surface) :: mp
        integer :: id_a, id_b

        call surface_a%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc_a,&
            degree = [1,1])
        call surface_b%define(&
            knots_u  = knot,&
            knots_v  = knot,&
            points     = Xc_b,&
            degree = [1,1])
        call mp%add_patch(&
            patch = surface_a,&
            id    = id_a)
        call mp%add_patch(&
            patch = surface_b,&
            id    = id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "u_max",&
            patch_b    = id_b,&
            side_b     = "u_min",&
            continuity = 0)

        call ut%test(ti)%check(&
            name     = "scaled surface seam validation",&
            res      = .not. mp%is_valid() .and. mp%is_valid(rtol=0.0_rk,atol=2.0_rk*gap),&
            expected = .true.,&
            msg      = "Default validation accepted a gap larger than the surface scale.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_scaled_surface_seam_validation

    subroutine check_sampling_synchronization(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        real(rk), parameter :: Xc_b(4,2) = reshape([&
            1.0_rk,1.0_rk,2.0_rk,2.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk], [4,2])
        integer, parameter :: res(2,2) = reshape([3,5,7,4], [2,2])
        type(surface_t) :: surface_a, surface_b, patch_a, patch_b
        type(multipatch_surface) :: mp
        integer :: id_a, id_b, ng_a(2), ng_b(2)

        call surface_a%define(knot, knot, Xc_a, degree=[1,1])
        call surface_b%define(knot, knot, Xc_b, degree=[1,1])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(id_a, "u_max", id_b, "v_min", 0)
        call mp%sample(counts=res)
        patch_a = mp%patch(id_a)
        patch_b = mp%patch(id_b)
        ng_a = patch_a%sample_count()
        ng_b = patch_b%sample_count()

        call ut%test(ti)%check(&
            name     = "surface sampling synchronization",&
            res      = all(ng_a == [3,7]) .and. all(ng_b == [7,4]),&
            expected = .true.,&
            msg      = "Connected surface edge resolutions were not synchronized.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_sampling_synchronization

    subroutine check_surface_automatic_sampling(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xc_a(4,2) = reshape([&
            0.0_rk,1.0_rk,0.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,2.0_rk,2.0_rk], [4,2])
        real(rk), parameter :: Xc_b(4,2) = reshape([&
            0.0_rk,4.0_rk,0.0_rk,4.0_rk,&
            0.0_rk,0.0_rk,1.0_rk,1.0_rk], [4,2])
        type(surface_t) :: surface_a, surface_b, patch_a, patch_b
        type(multipatch_surface) :: mp
        integer :: id_a, id_b, ng_a(2), ng_b(2)

        call surface_a%define(knot, knot, Xc_a, degree=[1,1])
        call surface_b%define(knot, knot, Xc_b, degree=[1,1])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%sample(&
            target_size = 1.0_rk,&
            min_res     = [2,2],&
            max_res     = [10,10])
        patch_a = mp%patch(id_a)
        patch_b = mp%patch(id_b)
        ng_a = patch_a%sample_count()
        ng_b = patch_b%sample_count()

        call ut%test(ti)%check(&
            name     = "surface automatic sampling",&
            res      = all(ng_a == [2,3]) .and. all(ng_b == [5,2]),&
            expected = .true.,&
            msg      = "Surface target size produced incorrect patch resolutions.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_automatic_sampling

    subroutine check_surface_combined_vtk_export(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(surface_t) :: surface_a, surface_b
        type(multipatch_surface) :: mp
        character(:), allocatable :: prefix
        integer :: id_a, id_b
        logical :: valid

        prefix = output_dir//"surface_combined"
        call surface_a%rectangle([1.0_rk,1.0_rk], [2,2])
        call surface_b%rectangle([1.0_rk,1.0_rk], [2,2])
        call surface_b%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(id_a, "u_max", id_b, "u_min", 0)
        call mp%sample(counts=[4,4])
        call mp%export_controls(prefix=prefix, encoding="ASCII", combined=.true.)
        valid = mp%err%ok
        call mp%export_samples(prefix=prefix, encoding="ASCII", combined=.true.)
        valid = valid .and. mp%err%ok
        call mp%export_mapped_parameters(prefix=prefix, res=3, encoding="ASCII", combined=.true.)
        valid = valid .and. mp%err%ok
        if (valid) valid = combined_files_valid(prefix)

        call ut%test(ti)%check(&
            name     = "surface combined VTK export",&
            res      = valid,&
            expected = .true.,&
            msg      = "Combined surface VTK export did not write all VTK headers.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_combined_vtk_export

    subroutine check_surface_affine_transformation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: linear(3,3) = reshape([&
            1.1_rk,0.1_rk,-0.2_rk,0.2_rk,0.9_rk,0.15_rk,0.0_rk,-0.1_rk,1.2_rk], [3,3])
        real(rk), parameter :: translation(3) = [-0.4_rk,0.8_rk,1.1_rk]
        real(rk), parameter :: center(3) = [0.5_rk,0.5_rk,0.0_rk]
        type(surface_t) :: surface_a, surface_b, patch
        type(multipatch_surface) :: mp
        real(rk), allocatable :: Xc_expected(:, :), Xg_expected(:, :)
        integer :: id_a, id_b
        logical :: correct

        call surface_a%rectangle([1.0_rk,1.0_rk], [2,2])
        call surface_b%rectangle([1.0_rk,1.0_rk], [2,2])
        call surface_b%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
        call mp%add_patch(surface_a, id_a)
        call mp%add_patch(surface_b, id_b)
        call mp%connect(id_a, "u_max", id_b, "u_min", 0)
        call mp%sample(counts = [7,5])
        patch = mp%patch(id_b)
        Xc_expected = affine_points(patch%control_points(), linear, translation, center)
        Xg_expected = affine_points(patch%samples(), linear, translation, center)

        call mp%transform(linear=linear, offset=translation, pivot=center)
        patch = mp%patch(id_b)
        correct = mp%err%ok .and. mp%is_valid() .and. &
            maxval(abs(patch%control_points()-Xc_expected)) <= tol .and. &
            maxval(abs(patch%samples()-Xg_expected)) <= tol

        call ut%test(ti)%check(&
            name     = "multipatch surface affine transformation",&
            res      = correct,&
            expected = .true.,&
            msg      = "Surface multipatch transform broke geometry or joins.",&
            group    = "core_multipatch_surface")
        ti = ti + 1

    end subroutine check_surface_affine_transformation

    subroutine check_composes_intrinsic_periodic(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_t) :: p1, p2, periodic
        type(multipatch_surface) :: cyclic, rational, incompatible
        type(diagnostic) :: status
        real(rk), parameter :: periodic_knots(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knots(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls_periodic(12,3), ring(6,2)
        real(rk) :: weights_a(4), weights_b(4), gauge, residual, row_scale
        real(rk), allocatable :: val(:), raw_val(:)
        integer, allocatable :: map(:), expected_map(:), rowptr(:), col(:), raw_rows(:), raw_col(:)
        integer :: i, j, representation, row
        logical :: correct
        character(len=80) :: name

        ring(1,:) = [1.0_rk,0.0_rk]
        ring(2,:) = [0.0_rk,1.0_rk]
        ring(3,:) = [-1.0_rk,0.0_rk]
        ring(4,:) = [0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do j = 1, 2
            do i = 1, 6
                controls_periodic(i+(j-1)*6,:) = [ring(i,1),ring(i,2),real(j-1,rk)]
            end do
        end do
        call periodic%define(knots_u=periodic_knots,knots_v=linear_knots,points=controls_periodic,degree=[2,1])
        call cyclic%add_patch(periodic)
        map = cyclic%dof_map()
        expected_map = periodic%dof_map()
        call ut%test(ti)%check(name="surface multipatch composes intrinsic periodic DOFs", &
            res=all(map==expected_map).and.maxval(map)==8,expected=.true., &
            msg="A one-patch container lost intrinsic cyclic equivalences.",group="core_multipatch_surface")
        ti = ti + 1
        call check_shifted_span_connectivity(ut,ti,cyclic)

        do representation = 1, 2
            gauge = 1.0e200_rk
            if (representation==2) gauge=1.0e-200_rk
            do i = 1, 2
                weights_a(2*i-1:2*i)=gauge*[1.0_rk,2.0_rk]
                weights_b(2*i-1:2*i)=gauge*[4.0_rk,6.0_rk]
            end do
            call p1%rectangle([1.0_rk,1.0_rk],[2,2],weights=weights_a)
            call p2%rectangle([1.0_rk,1.0_rk],[2,2],weights=weights_b)
        call p2%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
            call rational%clear()
            call rational%add_patch(p1)
            call rational%add_patch(p2)
            call rational%connect(1,"u_max",2,"u_min",1)
            call rational%dof_constraint(raw_rows,raw_col,raw_val)
            call rational%dof_constraint(rowptr,col,val,field=.true.,err=status)
            correct = status%ok.and.rational%err%ok.and.size(rowptr)>1.and.all(col==raw_col)
            residual=0.0_rk
            do row=1,size(rowptr)-1
                residual=max(residual,abs(sum(val(rowptr(row):rowptr(row+1)-1))))
                row_scale=maxval(abs(val(rowptr(row):rowptr(row+1)-1)))
                correct=correct.and.abs(row_scale-1.0_rk)<1.0e-13_rk
            end do
            correct=correct.and.residual<1.0e-13_rk
            write(name,"(a,i0)") "surface rational rows preserve constants and weight gauge ",representation
            call ut%test(ti)%check(name=trim(name),res=correct,expected=.true., &
                msg="Ordinary-field rows rejected compatible denominators or failed scaling/constant preservation.", &
                group="core_multipatch_surface")
            ti = ti + 1
        end do

        weights_b(2) = gauge*7.0_rk
        call p2%rectangle([1.0_rk,1.0_rk],[2,2],weights=weights_b)
        call p2%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
        call incompatible%add_patch(p1)
        call incompatible%add_patch(p2)
        call incompatible%connect(1,"u_max",2,"u_min",1)
        call incompatible%dof_constraint(rowptr,col,val,field=.true.,err=status)
        call ut%test(ti)%check(name="Surface fields reject mismatched denominator derivatives", &
            res=.not.status%ok.and.size(rowptr)==1.and.size(col)==0.and.size(val)==0.and.incompatible%err%ok, &
            expected=.true.,msg="An incompatible rational denominator produced ordinary-field constraints.", &
            group="core_multipatch_surface")
        ti = ti + 1
    end subroutine check_composes_intrinsic_periodic

    subroutine check_shifted_span_connectivity(ut,ti,cyclic)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(multipatch_surface), intent(inout) :: cyclic
        type(surface_t) :: patch
        real(rk), parameter :: u(7)=[-1.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,2.0_rk], &
            v(5)=[-1.0_rk,0.0_rk,0.0_rk,1.0_rk,2.0_rk]
        real(rk) :: xc(15,2)
        integer :: i,e,nodes(4)
        integer, allocatable :: raw(:,:),shared(:,:),owner(:),local(:)
        logical :: ok

        do i=1,size(xc,1)
            xc(i,:)=[mod(i-1,5),mod((i-1)/5,3)]
        end do
        call patch%define(knots_u=u,knots_v=v,degree=[1,1],points=xc)
        call cyclic%add_patch(patch)
        raw=cyclic%elements()
        shared=cyclic%elements(shared=.true.)
        owner=cyclic%element_patch()
        local=cyclic%local_element()
        ok=cyclic%err%ok.and.all(shape(raw)==[6,6]).and.all(shape(shared)==shape(raw))
        ok=ok.and.size(owner)==6.and.size(local)==6
        if (ok) then
            ! Four elements in the preceding periodic patch have 12 stored and 8 independent controls.
            ok=all(owner(:4)==1).and.all(local(:4)==[1,2,3,4])
            do e=1,2
                nodes=7+2*(e-1)+[0,1,5,6]
                ok=ok.and.owner(4+e)==2.and.local(4+e)==e
                ok=ok.and.all(raw(4+e,:4)==12+nodes).and.all(raw(4+e,5:)==0)
                ok=ok.and.all(shared(4+e,:4)==8+nodes).and.all(shared(4+e,5:)==0)
            end do
        end if
        call ut%test(ti)%check(name="Joined surfaces follow shifted full-knot spans on both axes", &
            res=ok,expected=.true.,group="core_multipatch_surface")
        ti=ti+1
    end subroutine check_shifted_span_connectivity

    subroutine narrow_shear(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: mid=0.5_rk, h=spacing(mid), unit(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: small=scale(1.0_rk,-digits(mid)-5)
        real(rk), parameter :: grids(8,2)=reshape([unit(:2),mid,mid,mid+h,mid+h,unit(3:), &
            -1.0_rk,-1.0_rk,small,small,2*small,2*small,unit(3:)],[8,2])
        real(rk) :: controls(12,2), jet(2,2,1), coefficients(24), value
        real(rk), allocatable :: val(:)
        integer, allocatable :: row(:), col(:)
        integer :: i,j,point,rev,grid
        type(surface_t) :: a,b
        type(multipatch_surface) :: mp
        type(diagnostic) :: err
        logical :: ok

        do j=1,6
            do i=1,2
                controls(i+2*(j-1),:)=[i-1,j-1]
            end do
        end do
        jet(:,1,1)=[-1.0_rk,1.0_rk]
        jet(:,2,1)=1.0_rk
        coefficients=0.0_rk
        coefficients(19:20)=1.0_rk
        ok=.true.
        do grid=1,2
            call a%define(unit,grids(:,grid),controls,degree=[1,1])
            do rev=0,1
                call mp%clear()
                call b%define(unit,merge(-grids(8:1:-1,grid),grids(:,grid),rev==1),controls,degree=[1,1])
                call mp%add_patch(a)
                call mp%add_patch(b)
                call mp%connect(1,"u+",2,"u-",1,reverse=rev==1,geometric=.true.,transition_jet=jet)
                call mp%dof_constraint(row,col,val,err=err)
                ok=ok .and. mp%err%ok .and. err%ok .and. size(row)==16
                if (.not.ok) exit
                ! For these domains, shear times normalized trace slope is 2*xi or 2*(1+xi).
                do point=1,3
                    i=row(9+point)
                    j=row(10+point)-1
                    value=dot_product(val(i:j),coefficients(col(i:j)))
                    ok=ok .and. abs(value+2*(grid-1)+real(2*point-1,rk)/3)<64*epsilon(mid)
                end do
            end do
        end do
        call ut%test(ti)%check(name="Explicit shear varies across a one-ULP edge span", &
            res=ok,expected=.true.,group="core_multipatch_surface")
        ti=ti+1
    end subroutine narrow_shear

    subroutine run_multipatch_surface_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory

        output_dir = export_directory

        call narrow_shear(ut,ti)
        call check_connected_surface_dofs(ut, ti)
        call check_first_derivative_constraints(ut, ti)
        call check_geometric_continuity(ut, ti)
        call check_rational_continuity(ut, ti)
        call check_surface_elements(ut, ti)
        call check_constant_rational_basis(ut, ti)
        call check_surface_translate_controls(ut, ti)
        call check_patch_exports(ut, ti)
        call check_discontinuous_interfaces(ut, ti)
        call check_invalid_connections(ut, ti)
        call check_error_recovery(ut, ti)
        call check_surface_rejects_invalid_patch(ut, ti)
        call check_surface_dynamic_storage_growth(ut, ti)
        call check_surface_clear(ut, ti)
        call check_surface_unclamped_c0_trace(ut, ti)
        call check_surface_unclamped_c0_map(ut, ti)
        call check_empty_multipatch_invalid(ut, ti)
        call check_rejects_uninitialized_patch(ut, ti)
        call check_rejects_space_only_patch(ut, ti)
        call check_surface_general_g1(ut, ti)
        call check_surface_general_g1_rows(ut, ti)
        call check_variable_projective_constraint(ut, ti)
        call check_surface_variable_projective_g1(ut, ti)
        call check_surface_general_g2(ut, ti)
        call check_small_projective_csr_terms(ut, ti)
        call check_scaled_surface_seam_validation(ut, ti)
        call check_sampling_synchronization(ut, ti)
        call check_surface_automatic_sampling(ut, ti)
        call check_surface_combined_vtk_export(ut, ti)
        call check_surface_affine_transformation(ut, ti)
        call check_composes_intrinsic_periodic(ut, ti)

    end subroutine run_multipatch_surface_tests

end module test_core_multipatch_surface
