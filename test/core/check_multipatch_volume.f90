module forcad_test_multipatch_volume

    use forcad, only: rk, build_radial_volume, radial_volume_station, build_block_volume
    use fordebug, only: debug, debug_error
    use forcad_multipatch, only: multipatch_connection
    use forcad_multipatch_volume, only: nurbs_multipatch_volume
    use forcad_nurbs_volume, only: nurbs_volume
    use forunittest, only: unit_tests

    implicit none

    private
    public :: run_multipatch_volume_tests

    character(:), allocatable, private :: output_dir

contains

    subroutine forcad_multipatch_volume_0001(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer :: id1
        integer :: id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume valid C0",&
            res      = mp%is_valid(multipatch_volume_tol),&
            expected = .true.,&
            msg      = "volume C0 connection should be valid",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0001


    subroutine forcad_multipatch_volume_0002(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer :: id1
        integer :: id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume npatch",&
            res      = mp%get_npatch(),&
            expected = 2,&
            msg      = "volume multipatch patch count mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0002


    subroutine forcad_multipatch_volume_0003(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer :: id1
        integer :: id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume nconnection",&
            res      = mp%get_nconnection(),&
            expected = 1,&
            msg      = "volume multipatch connection count mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0003


    subroutine forcad_multipatch_volume_0004(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: offsets(:)
        integer :: id1
        integer :: id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)

        offsets = mp%cmp_dof_offsets()
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume offsets",&
            res      = offsets,&
            expected = [0, 8, 16],&
            msg      = "volume patch dof offsets mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0004


    subroutine forcad_multipatch_volume_0005(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: map(:)
        integer, allocatable :: offsets(:)
        integer :: id1
        integer :: id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)

        offsets = mp%cmp_dof_offsets()

        map = mp%cmp_dof_map()
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume shared dofs",&
            res      = maxval(map),&
            expected = 12,&
            msg      = "volume interface dofs were not shared",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0005


    subroutine forcad_multipatch_volume_0006(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp, mp_c1
        real(rk), allocatable :: val(:)
        integer, allocatable :: map(:), offsets(:), rowptr(:), col(:)
        integer :: id1
        integer :: id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)

        offsets = mp%cmp_dof_offsets()

        map = mp%cmp_dof_map()

        call mp_c1%add_patch(v1, id1)
        call mp_c1%add_patch(v2, id2)
        call mp_c1%connect(id1, "u_max", id2, "u_min", 1)
        call mp_c1%cmp_dof_constraint(rowptr, col, val)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()
        call mp_c1%err%print()

        call ut%test(ti)%check(&
            name     = "volume C1 constraint count",&
            res      = size(rowptr)-1,&
            expected = 8,&
            msg      = "Volume C1 constraint count is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0006


    subroutine forcad_multipatch_volume_0007(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp, mp_c1
        real(rk), allocatable :: Xc(:,:), val(:), dof(:)
        real(rk) :: residual, row_res
        integer, allocatable :: map(:), offsets(:), rowptr(:), col(:)
        integer :: id1, id2, row, j

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])

        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)

        offsets = mp%cmp_dof_offsets()

        map = mp%cmp_dof_map()

        call mp_c1%add_patch(v1, id1)
        call mp_c1%add_patch(v2, id2)
        call mp_c1%connect(id1, "u_max", id2, "u_min", 1)
        call mp_c1%cmp_dof_constraint(rowptr, col, val)
        allocate(dof(16))
        Xc = v1%get_Xc()
        dof(1:8) = Xc(:,1)
        Xc = v2%get_Xc()
        dof(9:16) = Xc(:,1)
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()
        call mp_c1%err%print()

        call ut%test(ti)%check(&
            name     = "volume C1 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_volume_tol,&
            msg      = "Volume C1 constraint residual is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0007


    subroutine forcad_multipatch_volume_0008(ut, ti)
        use forcad_nurbs_construction, only: geometry_pattern,mirror_copy,apply_pattern_placement,pattern_join
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: vg2_a
        type(nurbs_volume) :: vg2_b
        type(nurbs_multipatch_volume) :: mp_g2,mirrored
        type(geometry_pattern) :: reflection
        character(5),parameter :: side_names(2)=['u_min','u_max']
        character(:),allocatable :: error
        real(rk) :: derivatives(2)
        integer :: side_a,side_b
        logical :: valid
        real(rk) :: xg2_a(12,3)
        real(rk) :: xg2_b(12,3)
        real(rk) :: knot_open(4)
        real(rk) :: knot_quadratic(6)
        integer :: id1
        integer :: id2

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        call vg2_a%err%print()
        call vg2_b%err%print()
        call mp_g2%err%print()

        valid=mp_g2%is_valid(multipatch_volume_tol)
        reflection=geometry_pattern(mode=mirror_copy,direction=[1.0_rk,-2.0_rk,3.0_rk])
        call apply_pattern_placement(vg2_a,reflection,1,error)
        valid=valid.and.len(error)==0
        call apply_pattern_placement(vg2_b,reflection,1,error)
        valid=valid.and.len(error)==0
        side_a=2
        side_b=1
        derivatives=[0.5_rk,-0.25_rk]
        call pattern_join(mirror_copy,3,side_a,side_b,derivatives)
        call mirrored%add_patch(vg2_a,id1)
        call mirrored%add_patch(vg2_b,id2)
        call mirrored%connect(id1,side_names(side_a),id2,side_names(side_b),continuity=2,geometric=.true.,reparameterization=derivatives)
        valid=valid.and.mirrored%is_valid(multipatch_volume_tol)

        call ut%test(ti)%check(&
            name     = "volume G2 before and after a tilted mirror",&
            res      = valid,&
            expected = .true.,&
            msg      = "nonlinearly reparameterized hexahedral patches should be G2",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0008


    subroutine forcad_multipatch_volume_0009(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: vg2_a
        type(nurbs_volume) :: vg2_b
        type(nurbs_multipatch_volume) :: mp_g2
        type(multipatch_connection) :: conn
        real(rk) :: xg2_a(12,3)
        real(rk) :: xg2_b(12,3)
        real(rk) :: knot_open(4)
        real(rk) :: knot_quadratic(6)
        integer :: id1
        integer :: id2

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        conn = mp_g2%get_connection(1)
        call vg2_a%err%print()
        call vg2_b%err%print()
        call mp_g2%err%print()

        call ut%test(ti)%check(&
            name     = "volume G2 continuity flag",&
            res      = conn%is_geometric(),&
            expected = .true.,&
            msg      = "volume geometric continuity was not preserved",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0009


    subroutine forcad_multipatch_volume_0010(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: vg2_a
        type(nurbs_volume) :: vg2_b
        type(nurbs_multipatch_volume) :: mp_g2
        type(multipatch_connection) :: conn
        real(rk) :: xg2_a(12,3)
        real(rk) :: xg2_b(12,3)
        real(rk) :: knot_open(4)
        real(rk) :: knot_quadratic(6)
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1
        integer :: id2

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        conn = mp_g2%get_connection(1)
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        call vg2_a%err%print()
        call vg2_b%err%print()
        call mp_g2%err%print()

        call ut%test(ti)%check(&
            name     = "volume G2 constraint count",&
            res      = size(rowptr)-1,&
            expected = 12,&
            msg      = "volume G2 should create three rows per tangential control point",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0010


    subroutine forcad_multipatch_volume_0011(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: vg2_a
        type(nurbs_volume) :: vg2_b
        type(nurbs_multipatch_volume) :: mp_g2
        type(multipatch_connection) :: conn
        real(rk) :: xg2_a(12,3)
        real(rk) :: xg2_b(12,3)
        real(rk) :: knot_open(4), knot_quadratic(6), residual, row_res
        real(rk), allocatable :: val(:), dof(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1, id2, row, j

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        conn = mp_g2%get_connection(1)
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        allocate(dof(24))
        dof(1:12) = xg2_a(:,1)
        dof(13:24) = xg2_b(:,1)
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do
        call vg2_a%err%print()
        call vg2_b%err%print()
        call mp_g2%err%print()

        call ut%test(ti)%check(&
            name     = "volume G2 constraint residual",&
            res      = residual,&
            expected = 0.0_rk,&
            tol      = multipatch_volume_tol,&
            msg      = "volume G2 chain-rule constraints should vanish",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0011


    subroutine forcad_multipatch_volume_0012(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: vg2_a, vg2_b, vrg2_a, vrg2_b
        type(nurbs_multipatch_volume) :: mp_g2
        type(nurbs_multipatch_volume) :: mp_rg2
        type(multipatch_connection) :: conn
        real(rk) :: wrg2_a(12), wrg2_b(12), xg2_a(12,3), xg2_b(12,3)
        real(rk) :: knot_open(4), knot_quadratic(6), residual, row_res
        real(rk), allocatable :: val(:), dof(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1, id2, row, j

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        conn = mp_g2%get_connection(1)
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        allocate(dof(24))
        dof(1:12) = xg2_a(:,1)
        dof(13:24) = xg2_b(:,1)
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do
        deallocate(dof)
        wrg2_a = 2.0_rk
        wrg2_b = 3.0_rk
        call vrg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, wrg2_a, degree=[2,1,1])
        call vrg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, wrg2_b, degree=[2,1,1])
        call mp_rg2%add_patch(vrg2_a, id1)
        call mp_rg2%add_patch(vrg2_b, id2)
        call mp_rg2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        call vg2_a%err%print()
        call vg2_b%err%print()
        call vrg2_a%err%print()
        call vrg2_b%err%print()
        call mp_g2%err%print()
        call mp_rg2%err%print()

        call ut%test(ti)%check(&
            name     = "volume rational G2",&
            res      = mp_rg2%is_valid(multipatch_volume_tol),&
            expected = .true.,&
            msg      = "Volume rational G2 is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0012


    subroutine forcad_multipatch_volume_0013(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: vg2_a, vg2_b, vrg2_a, vrg2_b
        type(nurbs_multipatch_volume) :: mp_g2
        type(nurbs_multipatch_volume) :: mp_rg2
        type(multipatch_connection) :: conn
        real(rk) :: wrg2_a(12), wrg2_b(12), xg2_a(12,3), xg2_b(12,3)
        real(rk) :: knot_open(4), knot_quadratic(6), residual, row_res
        real(rk), allocatable :: val(:), dof(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1, id2, row, j

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        conn = mp_g2%get_connection(1)
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        allocate(dof(24))
        dof(1:12) = xg2_a(:,1)
        dof(13:24) = xg2_b(:,1)
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do
        deallocate(dof)
        wrg2_a = 2.0_rk
        wrg2_b = 3.0_rk
        call vrg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, wrg2_a, degree=[2,1,1])
        call vrg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, wrg2_b, degree=[2,1,1])
        call mp_rg2%add_patch(vrg2_a, id1)
        call mp_rg2%add_patch(vrg2_b, id2)
        call mp_rg2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.false.)
        call vg2_a%err%print()
        call vg2_b%err%print()
        call vrg2_a%err%print()
        call vrg2_b%err%print()
        call mp_g2%err%print()
        call mp_rg2%err%print()

        call ut%test(ti)%check(&
            name     = "volume separate C constraints",&
            res      = size(rowptr)-1,&
            expected = 0,&
            msg      = "filtering a G2 connection for C constraints must return no rows",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0013


    subroutine forcad_multipatch_volume_0014(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: vg2_a, vg2_b, vrg2_a, vrg2_b
        type(nurbs_multipatch_volume) :: mp_g2, mp_rg2, mp_not_c2
        type(multipatch_connection) :: conn
        real(rk) :: wrg2_a(12), wrg2_b(12), xg2_a(12,3), xg2_b(12,3)
        real(rk) :: knot_open(4), knot_quadratic(6), residual, row_res
        real(rk), allocatable :: val(:), dof(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id1, id2, row, j

        knot_quadratic = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        xg2_a = 0.0_rk
        xg2_b = 0.0_rk
        xg2_a(:,1) = [0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, &
            0.0_rk, 0.5_rk, 1.0_rk, 0.0_rk, 0.5_rk, 1.0_rk]
        xg2_a(:,2) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
            0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_a(:,3) = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
            1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        xg2_b(:,1) = [1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk, &
            1.0_rk, 2.0_rk, 4.0_rk, 1.0_rk, 2.0_rk, 4.0_rk]
        xg2_b(:,2:3) = xg2_a(:,2:3)
        call vg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, degree=[2,1,1])
        call vg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, degree=[2,1,1])
        call mp_g2%add_patch(vg2_a, id1)
        call mp_g2%add_patch(vg2_b, id2)
        call mp_g2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        conn = mp_g2%get_connection(1)
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        allocate(dof(24))
        dof(1:12) = xg2_a(:,1)
        dof(13:24) = xg2_b(:,1)
        residual = 0.0_rk
        do row = 1, size(rowptr)-1
            row_res = 0.0_rk
            do j = rowptr(row), rowptr(row+1)-1
                row_res = row_res + val(j)*dof(col(j))
            end do
            residual = max(residual, abs(row_res))
        end do
        deallocate(dof)
        wrg2_a = 2.0_rk
        wrg2_b = 3.0_rk
        call vrg2_a%set(knot_quadratic, knot_open, knot_open, xg2_a, wrg2_a, degree=[2,1,1])
        call vrg2_b%set(knot_quadratic, knot_open, knot_open, xg2_b, wrg2_b, degree=[2,1,1])
        call mp_rg2%add_patch(vrg2_a, id1)
        call mp_rg2%add_patch(vrg2_b, id2)
        call mp_rg2%connect(&
            patch_a            = id1,&
            side_a             = "u_max",&
            patch_b            = id2,&
            side_b             = "u_min",&
            continuity         = 2,&
            geometric          = .true.,&
            reparameterization = [0.5_rk, -0.25_rk])
        call mp_g2%cmp_dof_constraint(rowptr, col, val, geometric=.false.)

        call mp_not_c2%add_patch(vg2_a, id1)
        call mp_not_c2%add_patch(vg2_b, id2)
        call mp_not_c2%connect(id1, "u_max", id2, "u_min", 2)
        call vg2_a%err%print()
        call vg2_b%err%print()
        call vrg2_a%err%print()
        call vrg2_b%err%print()
        call mp_g2%err%print()
        call mp_rg2%err%print()
        call mp_not_c2%err%print()

        call ut%test(ti)%check(&
            name     = "volume G2 is not C2",&
            res      = mp_not_c2%is_valid(multipatch_volume_tol),&
            expected = .false.,&
            msg      = "The G2 volume interface must not satisfy C2.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0014


    subroutine forcad_multipatch_volume_0015(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: elem(:,:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume elem shape",&
            res      = shape(elem),&
            expected = [2, 8],&
            msg      = "volume multipatch element shape mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0015


    subroutine forcad_multipatch_volume_0016(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: elem(:,:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume unshared elem max",&
            res      = maxval(elem),&
            expected = 16,&
            msg      = "Volume unshared elem max is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0016


    subroutine forcad_multipatch_volume_0017(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume elem patch ids",&
            res      = patch_id,&
            expected = [1, 2],&
            msg      = "volume element patch ids mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0017


    subroutine forcad_multipatch_volume_0018(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume elem local ids",&
            res      = local_id,&
            expected = [1, 1],&
            msg      = "volume local element ids mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0018


    subroutine forcad_multipatch_volume_0019(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_multipatch_volume) :: mp
        type(multipatch_connection) :: conn
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()

        conn = mp%get_connection(1)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume connection continuity",&
            res      = conn%get_continuity(),&
            expected = 0,&
            msg      = "volume connection continuity metadata mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0019


    subroutine forcad_multipatch_volume_0020(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_multipatch_volume) :: mp
        type(multipatch_connection) :: conn
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()

        conn = mp%get_connection(1)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume connection flip",&
            res      = conn%is_flipped(1),&
            expected = .false.,&
            msg      = "volume connection flip metadata mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0020


    subroutine forcad_multipatch_volume_0021(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_multipatch_volume) :: mp
        type(multipatch_connection) :: conn
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()

        conn = mp%get_connection(1)
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume connection swap",&
            res      = conn%is_swapped(),&
            expected = .false.,&
            msg      = "volume connection swap metadata mismatch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0021


    subroutine forcad_multipatch_volume_0022(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        type(multipatch_connection) :: conn
        real(rk), allocatable :: Xc(:,:)
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()

        conn = mp%get_connection(1)

        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume get patch",&
            res      = Xc(1,:),&
            expected = [1.0_rk, 0.0_rk, 0.0_rk],&
            tol      = multipatch_volume_tol,&
            msg      = "volume get_patch returned wrong patch",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0022


    subroutine forcad_multipatch_volume_0023(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        type(multipatch_connection) :: conn
        real(rk), allocatable :: Xc(:,:)
        integer, allocatable :: elem(:,:), patch_id(:), local_id(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        elem = mp%cmp_elem(shared=.true.)
        elem = mp%cmp_elem(shared=.false.)

        patch_id = mp%cmp_elem_patch()
        local_id = mp%cmp_elem_local()

        conn = mp%get_connection(1)

        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume rational flag",&
            res      = mp%is_rational(),&
            expected = .false.,&
            msg      = "volume multipatch should report non-rational patches",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0023


    subroutine forcad_multipatch_volume_0024(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_volume) :: vr1
        type(nurbs_volume) :: vr2
        type(nurbs_multipatch_volume) :: mp_rational
        real(rk) :: wrv1(8)
        real(rk) :: wrv2(8)
        real(rk) :: knot_open(4)
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        knot_open = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        wrv1 = [1.0_rk, 2.0_rk, 4.0_rk, 3.0_rk, 6.0_rk, 5.0_rk, 8.0_rk, 7.0_rk]
        wrv2 = [8.0_rk, 11.0_rk, 12.0_rk, 13.0_rk, 20.0_rk, 17.0_rk, 28.0_rk, 19.0_rk]
        call vr1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2], wrv1)
        call vr2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2], wrv2)
        call vr2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_rational%add_patch(vr1, id1)
        call mp_rational%add_patch(vr2, id2)
        call mp_rational%connect(id1, "u_max", id2, "u_min", 0)
        map = mp_rational%cmp_dof_map()
        call v1%err%print()
        call v2%err%print()
        call vr1%err%print()
        call vr2%err%print()
        call mp_rational%err%print()

        call ut%test(ti)%check(&
            name     = "volume constant rational basis sharing",&
            res      = mp_rational%is_valid(multipatch_volume_tol) .and. maxval(map) == 12,&
            expected = .true.,&
            msg      = "Constant projective scaling must preserve shared face DOFs.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0024


    subroutine forcad_multipatch_volume_0027(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2, file_unit

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%create(res1=3, res2=3, res3=3)
        call mp%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%translate_Xg([0.0_rk, 0.0_rk, 1.0_rk])
        call mp%rotate_Xc(0.0_rk, 0.0_rk, 0.0_rk)
        call mp%rotate_Xg(0.0_rk, 0.0_rk, 0.0_rk)
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xth_1.vtk", status="replace")
        close(file_unit, status="delete")
        call mp%export_Xc(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xg(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xth_in_Xg(output_dir//"forcad_test_multipatch_volume", res=3)
        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        Xg = patch%get_Xg()
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume translate Xc",&
            res      = Xc(1,:),&
            expected = [2.0_rk, 0.0_rk, 0.0_rk],&
            tol      = multipatch_volume_tol,&
            msg      = "volume multipatch translate_Xc failed",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0027


    subroutine forcad_multipatch_volume_0028(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2, file_unit

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%create(res1=3, res2=3, res3=3)
        call mp%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%translate_Xg([0.0_rk, 0.0_rk, 1.0_rk])
        call mp%rotate_Xc(0.0_rk, 0.0_rk, 0.0_rk)
        call mp%rotate_Xg(0.0_rk, 0.0_rk, 0.0_rk)
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xth_1.vtk", status="replace")
        close(file_unit, status="delete")
        call mp%export_Xc(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xg(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xth_in_Xg(output_dir//"forcad_test_multipatch_volume", res=3)
        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        Xg = patch%get_Xg()
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume translate Xg",&
            res      = Xg(1,3),&
            expected = 1.0_rk,&
            tol      = multipatch_volume_tol,&
            msg      = "volume multipatch translate_Xg failed",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0028


    subroutine forcad_multipatch_volume_0029(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2, file_unit
        logical :: file_exists

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%create(res1=3, res2=3, res3=3)
        call mp%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%translate_Xg([0.0_rk, 0.0_rk, 1.0_rk])
        call mp%rotate_Xc(0.0_rk, 0.0_rk, 0.0_rk)
        call mp%rotate_Xg(0.0_rk, 0.0_rk, 0.0_rk)
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xth_1.vtk", status="replace")
        close(file_unit, status="delete")
        call mp%export_Xc(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xg(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xth_in_Xg(output_dir//"forcad_test_multipatch_volume", res=3)
        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        Xg = patch%get_Xg()
        inquire(file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", exist=file_exists)
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume export Xc",&
            res      = file_exists,&
            expected = .true.,&
            msg      = "volume multipatch export_Xc did not create the first VTK file",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0029


    subroutine forcad_multipatch_volume_0030(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2, file_unit
        logical :: file_exists

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%create(res1=3, res2=3, res3=3)
        call mp%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%translate_Xg([0.0_rk, 0.0_rk, 1.0_rk])
        call mp%rotate_Xc(0.0_rk, 0.0_rk, 0.0_rk)
        call mp%rotate_Xg(0.0_rk, 0.0_rk, 0.0_rk)
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xth_1.vtk", status="replace")
        close(file_unit, status="delete")
        call mp%export_Xc(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xg(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xth_in_Xg(output_dir//"forcad_test_multipatch_volume", res=3)
        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        Xg = patch%get_Xg()
        inquire(file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", exist=file_exists)
        inquire(file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", exist=file_exists)
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume export Xg",&
            res      = file_exists,&
            expected = .true.,&
            msg      = "volume multipatch export_Xg did not create the first VTK file",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0030


    subroutine forcad_multipatch_volume_0031(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, patch
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: Xc(:,:), Xg(:,:)
        integer :: id1, id2, file_unit
        logical :: file_exists

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        call mp%connect(id1, "u_max", id2, "u_min", 0)
        call mp%create(res1=3, res2=3, res3=3)
        call mp%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp%translate_Xg([0.0_rk, 0.0_rk, 1.0_rk])
        call mp%rotate_Xc(0.0_rk, 0.0_rk, 0.0_rk)
        call mp%rotate_Xg(0.0_rk, 0.0_rk, 0.0_rk)
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"forcad_test_multipatch_volume_Xth_1.vtk", status="replace")
        close(file_unit, status="delete")
        call mp%export_Xc(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xg(output_dir//"forcad_test_multipatch_volume")
        call mp%export_Xth_in_Xg(output_dir//"forcad_test_multipatch_volume", res=3)
        patch = mp%get_patch(2)
        Xc = patch%get_Xc()
        Xg = patch%get_Xg()
        inquire(file=output_dir//"forcad_test_multipatch_volume_Xc_1.vtk", exist=file_exists)
        inquire(file=output_dir//"forcad_test_multipatch_volume_Xg_1.vtk", exist=file_exists)
        inquire(file=output_dir//"forcad_test_multipatch_volume_Xth_1.vtk", exist=file_exists)
        call v1%err%print()
        call v2%err%print()
        call patch%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume export Xth in Xg",&
            res      = file_exists,&
            expected = .true.,&
            msg      = "Volume export Xth in Xg is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0031


    subroutine forcad_multipatch_volume_0032(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_multipatch_volume) :: mp_discontinuous
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()
        call v1%err%print()
        call v2%err%print()
        call mp_discontinuous%err%print()

        call ut%test(ti)%check(&
            name     = "volume discontinuous map",&
            res      = maxval(map),&
            expected = 16,&
            msg      = "discontinuous volume interface should not share dofs",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0032


    subroutine forcad_multipatch_volume_0033(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_volume) :: v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        call v1%err%print()
        call v2%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()

        call ut%test(ti)%check(&
            name     = "volume discontinuous mismatch err",&
            res      = mp_discontinuous_mismatch%err%ok,&
            expected = .true.,&
            msg      = "discontinuous volume faces must allow mismatched discretizations",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0033


    subroutine forcad_multipatch_volume_0034(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1
        type(nurbs_volume) :: v2
        type(nurbs_volume) :: v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()
        call v1%err%print()
        call v2%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()

        call ut%test(ti)%check(&
            name     = "volume discontinuous mismatch map",&
            res      = maxval(map),&
            expected = 20,&
            msg      = "discontinuous mismatched volume interface should not share dofs",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0034


    subroutine forcad_multipatch_volume_0035(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()

        call ut%test(ti)%check(&
            name     = "volume invalid geometry",&
            res      = mp_bad_geom%is_valid(multipatch_volume_tol),&
            expected = .false.,&
            msg      = "volume multipatch should reject mismatched interface geometry",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0035


    subroutine forcad_multipatch_volume_0036(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom
        type(nurbs_multipatch_volume) :: mp_bad_side
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()

        call ut%test(ti)%check(&
            name     = "volume invalid side err",&
            res      = mp_bad_side%err%ok,&
            expected = .false.,&
            msg      = "invalid volume side should set multipatch error state",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0036


    subroutine forcad_multipatch_volume_0037(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom
        type(nurbs_multipatch_volume) :: mp_bad_side
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()

        call ut%test(ti)%check(&
            name     = "volume invalid side no connection",&
            res      = mp_bad_side%get_nconnection(),&
            expected = 0,&
            msg      = "invalid volume side should not append a connection",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0037


    subroutine forcad_multipatch_volume_0038(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom
        type(nurbs_multipatch_volume) :: mp_bad_side
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call mp_bad_side%add_patch(v2, id2)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()

        call ut%test(ti)%check(&
            name     = "volume add blocked on err",&
            res      = id2,&
            expected = 0,&
            msg      = "Volume add blocked on err is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0038


    subroutine forcad_multipatch_volume_0039(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom
        type(nurbs_multipatch_volume) :: mp_bad_side
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call mp_bad_side%add_patch(v2, id2)
        call mp_bad_side%err%print()
        call mp_bad_side%err%reset()
        call mp_bad_side%add_patch(v2, id2)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()

        call ut%test(ti)%check(&
            name     = "volume add after reset",&
            res      = id2,&
            expected = 2,&
            msg      = "debug reset should allow volume multipatch operations again",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0039


    subroutine forcad_multipatch_volume_0040(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom, mp_bad_side, mp_bad_continuity
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call mp_bad_side%add_patch(v2, id2)
        call mp_bad_side%err%print()
        call mp_bad_side%err%reset()
        call mp_bad_side%add_patch(v2, id2)

        call mp_bad_continuity%add_patch(v1, id1)
        call mp_bad_continuity%add_patch(v2, id2)
        call mp_bad_continuity%connect(id1, "u_max", id2, "u_min", 2)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()
        call mp_bad_continuity%err%print()

        call ut%test(ti)%check(&
            name     = "volume invalid continuity err",&
            res      = mp_bad_continuity%err%ok,&
            expected = .false.,&
            msg      = "invalid volume continuity should set multipatch error state",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0040


    subroutine forcad_multipatch_volume_0041(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom, mp_bad_side, mp_bad_continuity
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call mp_bad_side%add_patch(v2, id2)
        call mp_bad_side%err%print()
        call mp_bad_side%err%reset()
        call mp_bad_side%add_patch(v2, id2)

        call mp_bad_continuity%add_patch(v1, id1)
        call mp_bad_continuity%add_patch(v2, id2)
        call mp_bad_continuity%connect(id1, "u_max", id2, "u_min", 2)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()
        call mp_bad_continuity%err%print()

        call ut%test(ti)%check(&
            name     = "volume invalid continuity no connection",&
            res      = mp_bad_continuity%get_nconnection(),&
            expected = 0,&
            msg      = "invalid volume continuity should not append a connection",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0041


    subroutine forcad_multipatch_volume_0042(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: multipatch_volume_tol = 1.0e-10_rk
        type(nurbs_volume) :: v1, v2, v_bad, v_mismatch
        type(nurbs_multipatch_volume) :: mp_discontinuous, mp_discontinuous_mismatch
        type(nurbs_multipatch_volume) :: mp_bad_geom, mp_bad_side, mp_bad_continuity
        integer, allocatable :: map(:)
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
        call mp_discontinuous%add_patch(v1, id1)
        call mp_discontinuous%add_patch(v2, id2)
        call mp_discontinuous%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous%cmp_dof_map()

        call v_mismatch%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 3, 2])
        call mp_discontinuous_mismatch%add_patch(v1, id1)
        call mp_discontinuous_mismatch%add_patch(v_mismatch, id2)
        call mp_discontinuous_mismatch%connect(id1, "u_max", id2, "u_min", -1)
        map = mp_discontinuous_mismatch%cmp_dof_map()

        call v_bad%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v_bad%translate_Xc([2.0_rk, 0.0_rk, 0.0_rk])
        call mp_bad_geom%add_patch(v1, id1)
        call mp_bad_geom%add_patch(v_bad, id2)
        call mp_bad_geom%connect(id1, "u_max", id2, "u_min", 0)

        call mp_bad_side%add_patch(v1, id1)
        call mp_bad_side%connect(id1, "bad_side", id1, "u_min", 0)
        call mp_bad_side%add_patch(v2, id2)
        call mp_bad_side%err%print()
        call mp_bad_side%err%reset()
        call mp_bad_side%add_patch(v2, id2)

        call mp_bad_continuity%add_patch(v1, id1)
        call mp_bad_continuity%add_patch(v2, id2)
        call mp_bad_continuity%connect(id1, "u_max", id2, "u_min", 2)
        call v1%err%print()
        call v2%err%print()
        call v_bad%err%print()
        call v_mismatch%err%print()
        call mp_discontinuous%err%print()
        call mp_discontinuous_mismatch%err%print()
        call mp_bad_geom%err%print()
        call mp_bad_side%err%print()
        call mp_bad_continuity%err%print()

        call ut%test(ti)%check(&
            name     = "volume invalid continuity",&
            res      = mp_bad_continuity%is_valid(multipatch_volume_tol),&
            expected = .false.,&
            msg      = "volume multipatch should reject continuity above patch degree",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0042


    subroutine forcad_multipatch_volume_0043(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: invalid_patch
        type(nurbs_volume) :: v1
        type(nurbs_multipatch_volume) :: invalid_patch_mp
        integer :: id1

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call invalid_patch%err%set(&
            code       = 901,&
            severity   = 1,&
            category   = "test_forcad_multipatch_volume",&
            message    = "Intentional invalid patch state.",&
            location   = "dynamic storage test",&
            suggestion = "Used only to verify add_patch validation.")
        call invalid_patch_mp%add_patch(invalid_patch, id1)
        call invalid_patch%err%print()
        call v1%err%print()
        call invalid_patch_mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume rejects invalid patch",&
            res      = [invalid_patch_mp%get_npatch(), id1],&
            expected = [0, 0],&
            msg      = "An invalid volume patch must not be appended or receive an id.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0043


    subroutine forcad_multipatch_volume_0044(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: invalid_patch
        type(nurbs_volume) :: v1
        type(nurbs_multipatch_volume) :: capacity_mp, invalid_patch_mp
        integer :: i, ids(18), id1

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call invalid_patch%err%set(&
            code       = 901,&
            severity   = 1,&
            category   = "test_forcad_multipatch_volume",&
            message    = "Intentional invalid patch state.",&
            location   = "dynamic storage test",&
            suggestion = "Used only to verify add_patch validation.")
        call invalid_patch_mp%add_patch(invalid_patch, id1)

        do i = 1, size(ids)
            call capacity_mp%add_patch(v1, ids(i))
        end do
        do i = 1, size(ids)-1
            call capacity_mp%connect(ids(i), "u_max", ids(i+1), "u_max", -1)
        end do
        call invalid_patch%err%print()
        call v1%err%print()
        call capacity_mp%err%print()
        call invalid_patch_mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume dynamic storage growth",&
            res      = [capacity_mp%get_npatch(), capacity_mp%get_nconnection()],&
            expected = [18, 17],&
            msg      = "Volume dynamic storage growth is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0044


    subroutine forcad_multipatch_volume_0045(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp, mp_copy
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        mp_copy = mp
        call mp%finalize()
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()
        call mp_copy%err%print()

        call ut%test(ti)%check(&
            name     = "volume finalize",&
            res      = mp%get_npatch(),&
            expected = 0,&
            msg      = "volume multipatch finalize failed",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0045


    subroutine forcad_multipatch_volume_0046(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: v1, v2
        type(nurbs_multipatch_volume) :: mp, mp_copy
        integer :: id1, id2

        call v1%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call v2%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call mp%add_patch(v1, id1)
        call mp%add_patch(v2, id2)
        mp_copy = mp
        call mp%finalize()
        call v1%err%print()
        call v2%err%print()
        call mp%err%print()
        call mp_copy%err%print()

        call ut%test(ti)%check(&
            name     = "volume multipatch assignment",&
            res      = mp_copy%get_npatch(),&
            expected = 2,&
            msg      = "Volume multipatch assignment is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0046


    subroutine forcad_multipatch_volume_0047(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: knot_normal(7) = [0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
        real(rk), parameter :: knot_tangent(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xca(16,3) = reshape([&
            -4.0_rk,-2.0_rk,0.0_rk,2.0_rk,-4.0_rk,-2.0_rk,0.0_rk,2.0_rk,&
            -4.0_rk,-2.0_rk,0.0_rk,2.0_rk,-4.0_rk,-2.0_rk,0.0_rk,2.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [16,3])
        real(rk), parameter :: Xcb(16,3) = reshape([&
            -1.0_rk,4.0_rk,5.0_rk,6.0_rk,-1.0_rk,4.0_rk,5.0_rk,6.0_rk,&
            -1.0_rk,4.0_rk,5.0_rk,6.0_rk,-1.0_rk,4.0_rk,5.0_rk,6.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,&
            0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk], [16,3])
        real(rk), parameter :: Wa(16) = [2.0_rk,2.0_rk,1.0_rk,3.0_rk,2.0_rk,2.0_rk,1.0_rk,3.0_rk,&
            2.0_rk,2.0_rk,1.0_rk,3.0_rk,2.0_rk,2.0_rk,1.0_rk,3.0_rk]
        real(rk), parameter :: Wb(16) = [2.0_rk,2.0_rk,3.0_rk,4.0_rk,2.0_rk,2.0_rk,3.0_rk,4.0_rk,&
            2.0_rk,2.0_rk,3.0_rk,4.0_rk,2.0_rk,2.0_rk,3.0_rk,4.0_rk]
        integer, parameter :: degree(3) = [2,1,1]
        type(nurbs_volume) :: va, vb
        type(nurbs_multipatch_volume) :: mp
        integer :: ida, idb

        call va%set(&
            knot1  = knot_normal,&
            knot2  = knot_tangent,&
            knot3  = knot_tangent,&
            Xc     = Xca,&
            Wc     = Wa,&
            degree = degree)
        call vb%set(&
            knot1  = knot_normal,&
            knot2  = knot_tangent,&
            knot3  = knot_tangent,&
            Xc     = Xcb,&
            Wc     = Wb,&
            degree = degree)
        call mp%add_patch(va, ida)
        call mp%add_patch(vb, idb)
        call mp%connect(ida, "u_max", idb, "u_min", 0)
        call va%err%print()
        call vb%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume unclamped C0 trace",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Basis-weighted volume face traces must match.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0047


    subroutine forcad_multipatch_volume_0048(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot_normal(7) = [0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk]
        real(rk), parameter :: knot_tangent(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Xca(16,1) = reshape([&
            -4.0_rk,-2.0_rk,0.0_rk,2.0_rk,-4.0_rk,-2.0_rk,0.0_rk,2.0_rk,&
            -4.0_rk,-2.0_rk,0.0_rk,2.0_rk,-4.0_rk,-2.0_rk,0.0_rk,2.0_rk], [16,1])
        real(rk), parameter :: Xcb(16,1) = reshape([&
            -2.0_rk,4.0_rk,5.0_rk,6.0_rk,-2.0_rk,4.0_rk,5.0_rk,6.0_rk,&
            -2.0_rk,4.0_rk,5.0_rk,6.0_rk,-2.0_rk,4.0_rk,5.0_rk,6.0_rk], [16,1])
        integer, parameter :: degree(3) = [2,1,1]
        type(nurbs_volume) :: va, vb
        type(nurbs_multipatch_volume) :: mp
        integer, allocatable :: map(:)
        integer :: ida, idb

        call va%set(knot_normal, knot_tangent, knot_tangent, Xca, degree=degree)
        call vb%set(knot_normal, knot_tangent, knot_tangent, Xcb, degree=degree)
        call mp%add_patch(va, ida)
        call mp%add_patch(vb, idb)
        call mp%connect(ida, "u_max", idb, "u_min", 0)
        map = mp%cmp_dof_map()
        call va%err%print()
        call vb%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume unclamped C0 map",&
            res      = map,&
            expected = [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,&
                17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32],&
            msg      = "An unclamped volume trace must remain a constraint.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0048


    subroutine forcad_multipatch_volume_0049(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_multipatch_volume) :: mp

        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume empty multipatch invalid",&
            res      = mp%is_valid(),&
            expected = .false.,&
            msg      = "An empty volume multipatch is not geometry.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0049


    subroutine forcad_multipatch_volume_0050(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: volume
        type(nurbs_multipatch_volume) :: mp
        integer :: id

        call mp%add_patch(volume, id)
        call volume%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume rejects uninitialized patch",&
            res      = id,&
            expected = 0,&
            msg      = "An uninitialized volume must not be added.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0050


    subroutine forcad_multipatch_volume_0051(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: volume
        type(nurbs_multipatch_volume) :: mp
        integer :: id

        call volume%set(&
            Xth_dir1    = [0.0_rk,1.0_rk],&
            Xth_dir2    = [0.0_rk,1.0_rk],&
            Xth_dir3    = [0.0_rk,1.0_rk],&
            degree      = [1,1,1],&
            continuity1 = [-1,-1],&
            continuity2 = [-1,-1],&
            continuity3 = [-1,-1])
        call mp%add_patch(volume, id)
        call volume%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume rejects space-only patch",&
            res      = id,&
            expected = 0,&
            msg      = "A volume spline space is not complete geometry.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0051


    subroutine forcad_multipatch_volume_0052(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        real(rk) :: Xc_a(8,3), Xc_b(8,3), transition_jet(2,2,3,1)
        real(rk) :: drift1, drift2, normal_rate, eta
        integer :: id_a, id_b, i, j, k, index

        do k = 0, 1
            do j = 0, 1
                drift1 = 0.1_rk + 0.1_rk*real(j,rk) + 0.05_rk*real(k,rk)
                drift2 = -0.1_rk + 0.05_rk*real(j,rk) + 0.1_rk*real(k,rk)
                normal_rate = 0.5_rk + 0.1_rk*real(j+k,rk)
                transition_jet(j+1,k+1,1,1) = drift1
                transition_jet(j+1,k+1,2,1) = drift2
                transition_jet(j+1,k+1,3,1) = normal_rate
                do i = 0, 1
                    index = i + 1 + 2*j + 4*k
                    eta = real(i-1,rk)
                    Xc_a(index,:) = [&
                        real(j,rk) + drift1*eta,&
                        real(k,rk) + drift2*eta,&
                        normal_rate*eta]
                    Xc_b(index,:) = [real(j,rk),real(k,rk),real(i,rk)]
                end do
            end do
        end do
        call volume_a%set(knot, knot, knot, Xc_a, degree=[1,1,1])
        call volume_b%set(knot, knot, knot, Xc_b, degree=[1,1,1])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 1,&
            geometric      = .true.,&
            transition_jet = transition_jet)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume general G1",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Tangentially varying volume G1 must be valid.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0052


    subroutine forcad_multipatch_volume_0053(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        real(rk) :: Xc_a(8,3), Xc_b(8,3), transition_jet(2,2,3,1)
        real(rk) :: drift1, drift2, normal_rate, eta
        real(rk), allocatable :: val(:)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id_a, id_b, i, j, k, index

        do k = 0, 1
            do j = 0, 1
                drift1 = 0.1_rk + 0.1_rk*real(j,rk) + 0.05_rk*real(k,rk)
                drift2 = -0.1_rk + 0.05_rk*real(j,rk) + 0.1_rk*real(k,rk)
                normal_rate = 0.5_rk + 0.1_rk*real(j+k,rk)
                transition_jet(j+1,k+1,1,1) = drift1
                transition_jet(j+1,k+1,2,1) = drift2
                transition_jet(j+1,k+1,3,1) = normal_rate
                do i = 0, 1
                    index = i + 1 + 2*j + 4*k
                    eta = real(i-1,rk)
                    Xc_a(index,:) = [&
                        real(j,rk) + drift1*eta,&
                        real(k,rk) + drift2*eta,&
                        normal_rate*eta]
                    Xc_b(index,:) = [real(j,rk),real(k,rk),real(i,rk)]
                end do
            end do
        end do
        call volume_a%set(knot, knot, knot, Xc_a, degree=[1,1,1])
        call volume_b%set(knot, knot, knot, Xc_b, degree=[1,1,1])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 1,&
            geometric      = .true.,&
            transition_jet = transition_jet)
        call mp%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume general G1 rows",&
            res      = size(rowptr) - 1,&
            expected = 13,&
            msg      = "Volume general G1 collocation degree is incorrect.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0053


    subroutine forcad_multipatch_volume_0054(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk), parameter :: knot_linear(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot_quadratic(6) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: val(:)
        real(rk) :: Xc_a(12,3), Xc_b(12,3), Wc_a(12), Wc_b(12), projective_jet(2,2,1)
        real(rk) :: coordinate_a(3), coordinate_b(3), weight
        integer, allocatable :: map(:), rowptr(:), col(:)
        integer :: id_a, id_b, i, j, k, index

        do k = 0, 1
            do j = 0, 2
                weight = 1.0_rk + 0.5_rk*real(j,rk)
                do i = 0, 1
                    index = i + 1 + 2*j + 6*k
                    coordinate_a = [&
                        merge(0.0_rk,merge(1.0_rk/3.0_rk,1.0_rk,j == 1),j == 0),&
                        real(k,rk),&
                        real(i-1,rk)]
                    coordinate_b = [0.5_rk*real(j,rk),real(k,rk),real(i,rk)]
                    Xc_a(index,:) = coordinate_a
                    Xc_b(index,:) = coordinate_b
                    Wc_a(index) = weight
                    Wc_b(index) = 1.0_rk + 0.1_rk*real(i*(1+j+3*k),rk)
                end do
            end do
        end do
        projective_jet(1,:,1) = 1.0_rk
        projective_jet(2,:,1) = 2.0_rk
        call volume_a%set(&
            knot_linear,knot_quadratic,knot_linear,Xc_a,Wc_a,degree=[1,2,1])
        call volume_b%set(&
            knot_linear,knot_quadratic,knot_linear,Xc_b,Wc_b,degree=[1,2,1])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 0,&
            geometric      = .true.,&
            projective_jet = projective_jet)
        map = mp%cmp_dof_map()
        call mp%cmp_dof_constraint(rowptr, col, val, geometric=.true.)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume variable projective constraint",&
            res      = volume_a%is_rational() .and. volume_b%is_rational() .and. &
                mp%is_valid(tol) .and. maxval(map) == size(map) .and. &
                size(rowptr) > 1 .and. size(col) == size(val) .and. size(val) > 0,&
            expected = .true.,&
            msg      = "Variable projective face bases must remain sparse constraints.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0054


    subroutine forcad_multipatch_volume_0055(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-10_rk
        real(rk), parameter :: knot_quadratic(6) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knot_linear(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        real(rk) :: Xc_a(18,3), Xc_b(18,3), derivative0(3,3), derivative1(3,3), derivative2(3,3)
        real(rk) :: transition_jet(2,1,3,2)
        integer :: id_a, id_b, i, j, k, index

        derivative0 = 0.0_rk
        derivative1 = 0.0_rk
        derivative2 = 0.0_rk
        derivative0(:,1) = [0.0_rk,0.5_rk,1.0_rk]
        derivative1(:,1) = [0.2_rk,0.25_rk,0.3_rk]
        derivative1(:,2) = [0.5_rk,0.55_rk,0.6_rk]
        derivative1(:,3) = [-0.1_rk,0.175_rk,0.55_rk]
        derivative2(:,1) = [-0.1_rk,-0.075_rk,-0.05_rk]
        derivative2(:,2) = [0.3_rk,0.25_rk,0.2_rk]
        derivative2(:,3) = [0.4_rk,0.67_rk,0.86_rk]
        transition_jet(:,1,1,1) = [0.2_rk,0.3_rk]
        transition_jet(:,1,2,1) = [-0.1_rk,-0.05_rk]
        transition_jet(:,1,3,1) = [0.5_rk,0.6_rk]
        transition_jet(:,1,1,2) = [-0.1_rk,-0.05_rk]
        transition_jet(:,1,2,2) = [0.2_rk,0.3_rk]
        transition_jet(:,1,3,2) = [0.3_rk,0.2_rk]
        do k = 0, 1
            do j = 0, 2
                derivative0(j+1,3) = real(k,rk)
                do i = 0, 2
                    index = i + 1 + 3*j + 9*k
                    Xc_b(index,:) = [&
                        0.5_rk*real(j,rk),&
                        0.5_rk*real(i,rk),&
                        real(k,rk) + 0.25_rk*real(i*j,rk)]
                    Xc_a(index,:) = derivative0(j+1,:) - &
                        (1.0_rk - 0.5_rk*real(i,rk))*derivative1(j+1,:)
                    if (i == 0) Xc_a(index,:) = Xc_a(index,:) + 0.5_rk*derivative2(j+1,:)
                end do
            end do
        end do
        call volume_a%set(&
            knot_quadratic,knot_quadratic,knot_linear,Xc_a,degree=[2,2,1])
        call volume_b%set(&
            knot_quadratic,knot_quadratic,knot_linear,Xc_b,degree=[2,2,1])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(&
            patch_a        = id_a,&
            side_a         = "u_max",&
            patch_b        = id_b,&
            side_b         = "u_min",&
            continuity     = 2,&
            geometric      = .true.,&
            transition_jet = transition_jet)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume general G2",&
            res      = mp%is_valid(tol),&
            expected = .true.,&
            msg      = "Volume G2 must include varying mixed transition terms.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0055


    subroutine forcad_multipatch_volume_0056(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: projective_scale = 1.0e-20_rk
        real(rk), parameter :: tol = 64.0_rk*epsilon(1.0_rk)*projective_scale
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Wc_a(8) = projective_scale*[&
            2.0_rk,1.0_rk,3.0_rk,2.0_rk,4.0_rk,3.0_rk,5.0_rk,4.0_rk]
        real(rk), parameter :: Wc_b(8) = [&
            1.0_rk,2.0_rk,2.0_rk,3.0_rk,3.0_rk,4.0_rk,4.0_rk,5.0_rk]
        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: val(:)
        real(rk) :: Xc_a(8,3), Xc_b(8,3)
        integer, allocatable :: rowptr(:), col(:)
        integer :: id_a, id_b, i, j, k, index, row
        logical :: complete

        do k = 0, 1
            do j = 0, 1
                do i = 0, 1
                    index = i + 1 + 2*j + 4*k
                    Xc_a(index,:) = [real(i,rk),real(j,rk),real(k,rk)]
                    Xc_b(index,:) = [1.0_rk+real(i,rk),real(j,rk),real(k,rk)]
                end do
            end do
        end do
        call volume_a%set(&
            knot1  = knot,&
            knot2  = knot,&
            knot3  = knot,&
            Xc     = Xc_a,&
            Wc     = Wc_a,&
            degree = [1,1,1])
        call volume_b%set(&
            knot1  = knot,&
            knot2  = knot,&
            knot3  = knot,&
            Xc     = Xc_b,&
            Wc     = Wc_b,&
            degree = [1,1,1])
        call mp%add_patch(&
            patch = volume_a,&
            id    = id_a)
        call mp%add_patch(&
            patch = volume_b,&
            id    = id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "u_max",&
            patch_b    = id_b,&
            side_b     = "u_min",&
            continuity = 0)
        call mp%cmp_dof_constraint(&
            rowptr = rowptr,&
            col    = col,&
            val    = val)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        complete = mp%err%ok .and. mp%is_valid(1.0e-12_rk) .and. &
            size(rowptr) == 5 .and. size(col) == 8 .and. size(val) == 8
        if (complete) then
            complete = all(rowptr == [1,3,5,7,9]) .and. &
                all(col == [2,9,4,11,6,13,8,15])
        end if
        if (complete) then
            do row = 1, 4
                complete = complete .and. &
                    abs(val(rowptr(row))-1.0_rk) <= 64.0_rk*epsilon(1.0_rk) .and. &
                    abs(val(rowptr(row)+1)+projective_scale) <= tol
            end do
        end if

        call ut%test(ti)%check(&
            name     = "volume small projective CSR terms",&
            res      = complete,&
            expected = .true.,&
            msg      = "Nonzero projective volume coefficients were discarded.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0056


    subroutine forcad_multipatch_volume_0057(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: geometry_scale = 1.0e-20_rk
        real(rk), parameter :: gap = 1.0e-17_rk
        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: Xc_a(8,3), Xc_b(8,3)
        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        integer :: id_a, id_b, i, j, k, index

        do k = 0, 1
            do j = 0, 1
                do i = 0, 1
                    index = i + 1 + 2*j + 4*k
                    Xc_a(index,:) = geometry_scale*[real(i,rk),real(j,rk),real(k,rk)]
                    Xc_b(index,:) = [&
                        geometry_scale*(1.0_rk+real(i,rk))+gap,&
                        geometry_scale*real(j,rk),&
                        geometry_scale*real(k,rk)]
                end do
            end do
        end do
        call volume_a%set(&
            knot1  = knot,&
            knot2  = knot,&
            knot3  = knot,&
            Xc     = Xc_a,&
            degree = [1,1,1])
        call volume_b%set(&
            knot1  = knot,&
            knot2  = knot,&
            knot3  = knot,&
            Xc     = Xc_b,&
            degree = [1,1,1])
        call mp%add_patch(&
            patch = volume_a,&
            id    = id_a)
        call mp%add_patch(&
            patch = volume_b,&
            id    = id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "u_max",&
            patch_b    = id_b,&
            side_b     = "u_min",&
            continuity = 0)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "scaled volume seam validation",&
            res      = .not. mp%is_valid() .and. mp%is_valid(rtol=0.0_rk,atol=2.0_rk*gap),&
            expected = .true.,&
            msg      = "Default validation accepted a gap larger than the volume scale.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0057


    subroutine forcad_multipatch_volume_0058(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        integer, parameter :: res(3,2) = reshape([3,5,7,4,11,13], [3,2])
        real(rk) :: Xc_a(8,3), Xc_b(8,3)
        type(nurbs_volume) :: volume_a, volume_b, patch_a, patch_b
        type(nurbs_multipatch_volume) :: mp
        integer :: i, id_a, id_b, index, j, k, ng_a(3), ng_b(3)

        do k = 0, 1
            do j = 0, 1
                do i = 0, 1
                    index = i + 1 + 2*j + 4*k
                    Xc_a(index,:) = [real(i,rk),real(j,rk),real(k,rk)]
                    Xc_b(index,:) = [1.0_rk+real(i,rk),real(k,rk),real(j,rk)]
                end do
            end do
        end do
        call volume_a%set(knot, knot, knot, Xc_a, degree=[1,1,1])
        call volume_b%set(knot, knot, knot, Xc_b, degree=[1,1,1])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(&
            patch_a    = id_a,&
            side_a     = "u_max",&
            patch_b    = id_b,&
            side_b     = "u_min",&
            continuity = 0,&
            swap       = .true.)
        call mp%create(res=res)
        patch_a = mp%get_patch(id_a)
        patch_b = mp%get_patch(id_b)
        ng_a = patch_a%get_ng()
        ng_b = patch_b%get_ng()
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume sampling synchronization",&
            res      = all(ng_a == [3,13,11]) .and. all(ng_b == [4,11,13]),&
            expected = .true.,&
            msg      = "Swapped volume face resolutions were not synchronized.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0058


    subroutine forcad_multipatch_volume_0059(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: volume_a, volume_b, patch_a, patch_b
        type(nurbs_multipatch_volume) :: mp
        integer :: id_a, id_b, ng_a(3), ng_b(3)

        call volume_a%set_hexahedron([1.0_rk,2.0_rk,4.0_rk], [2,2,2])
        call volume_b%set_hexahedron([3.0_rk,1.0_rk,2.0_rk], [2,2,2])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%create(&
            target_size = 1.0_rk,&
            min_res     = [2,2,2],&
            max_res     = [10,10,10])
        patch_a = mp%get_patch(id_a)
        patch_b = mp%get_patch(id_b)
        ng_a = patch_a%get_ng()
        ng_b = patch_b%get_ng()
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume automatic sampling",&
            res      = all(ng_a == [2,3,5]) .and. all(ng_b == [4,2,3]),&
            expected = .true.,&
            msg      = "Volume target size produced incorrect patch resolutions.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0059


    subroutine forcad_multipatch_volume_0060(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(nurbs_volume) :: volume_a, volume_b
        type(nurbs_multipatch_volume) :: mp
        integer :: file_unit, id_a, id_b
        logical :: Xc_exists, Xg_exists, Xth_exists

        open(newunit=file_unit, file=output_dir//"volume_combined_Xc.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"volume_combined_Xg.vtk", status="replace")
        close(file_unit, status="delete")
        open(newunit=file_unit, file=output_dir//"volume_combined_Xth.vtk", status="replace")
        close(file_unit, status="delete")
        call volume_a%set_hexahedron([1.0_rk,1.0_rk,1.0_rk], [2,2,2])
        call volume_b%set_hexahedron([1.0_rk,1.0_rk,1.0_rk], [2,2,2])
        call volume_b%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(id_a, "u_max", id_b, "u_min", 0)
        call mp%create(res=[4,4,4])
        call mp%export_Xc(&
            prefix   = output_dir//"volume_combined",&
            encoding = "ASCII",&
            combined = .true.)
        call mp%export_Xg(&
            prefix   = output_dir//"volume_combined",&
            encoding = "ASCII",&
            combined = .true.)
        call mp%export_Xth_in_Xg(&
            prefix   = output_dir//"volume_combined",&
            res      = 3,&
            encoding = "ASCII",&
            combined = .true.)
        inquire(file=output_dir//"volume_combined_Xc.vtk", exist=Xc_exists)
        inquire(file=output_dir//"volume_combined_Xg.vtk", exist=Xg_exists)
        inquire(file=output_dir//"volume_combined_Xth.vtk", exist=Xth_exists)
        call volume_a%err%print()
        call volume_b%err%print()
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "volume combined VTK export",&
            res      = mp%err%ok .and. Xc_exists .and. Xg_exists .and. Xth_exists,&
            expected = .true.,&
            msg      = "Combined volume VTK export did not create every dataset.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0060


    subroutine forcad_multipatch_volume_0061(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: tol = 1.0e-12_rk
        real(rk), parameter :: linear(3,3) = reshape([&
            0.95_rk,-0.2_rk,0.1_rk,0.25_rk,1.1_rk,-0.1_rk,-0.15_rk,0.2_rk,0.9_rk], [3,3])
        real(rk), parameter :: translation(3) = [0.6_rk,-0.9_rk,1.4_rk]
        real(rk), parameter :: center(3) = [0.5_rk,0.5_rk,0.5_rk]
        type(nurbs_volume) :: volume_a, volume_b, patch
        type(nurbs_multipatch_volume) :: mp
        real(rk), allocatable :: Xc_before(:,:), Xc_expected(:,:)
        real(rk), allocatable :: Xg_before(:,:), Xg_expected(:,:)
        integer :: i, id_a, id_b
        logical :: correct

        call volume_a%set_hexahedron([1.0_rk,1.0_rk,1.0_rk], [2,2,2])
        call volume_b%set_hexahedron([1.0_rk,1.0_rk,1.0_rk], [2,2,2])
        call volume_b%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        call mp%add_patch(volume_a, id_a)
        call mp%add_patch(volume_b, id_b)
        call mp%connect(id_a, "u_max", id_b, "u_min", 0)
        call mp%create(res = [5,4,3])
        patch = mp%get_patch(id_b)
        Xc_before = patch%get_Xc()
        Xg_before = patch%get_Xg()
        Xc_expected = Xc_before
        Xg_expected = Xg_before
        do i = 1, size(Xc_expected,1)
            Xc_expected(i,:) = center + matmul(linear,Xc_before(i,:)-center) + translation
        end do
        do i = 1, size(Xg_expected,1)
            Xg_expected(i,:) = center + matmul(linear,Xg_before(i,:)-center) + translation
        end do

        call mp%transform(&
            linear      = linear,&
            translation = translation,&
            center      = center)
        patch = mp%get_patch(id_b)
        correct = mp%err%ok .and. mp%is_valid() .and. &
            maxval(abs(patch%get_Xc()-Xc_expected)) <= tol .and. &
            maxval(abs(patch%get_Xg()-Xg_expected)) <= tol
        call mp%err%print()

        call ut%test(ti)%check(&
            name     = "multipatch volume affine transformation",&
            res      = correct,&
            expected = .true.,&
            msg      = "Volume multipatch transform broke geometry or joins.",&
            group    = "forcad_multipatch_volume")
        ti = ti + 1

    end subroutine forcad_multipatch_volume_0061


    subroutine forcad_multipatch_volume_0062(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_volume) :: p1, p2, periodic
        type(nurbs_multipatch_volume) :: mp, cyclic, rational, incompatible
        type(debug) :: err
        real(rk), parameter :: periodic_knots(9)=[0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]
        real(rk), parameter :: linear_knots(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: controls_periodic(24,3), ring(6,2), radius
        real(rk) :: weights_a(8), weights_b(8), gauge, residual, row_scale
        real(rk), allocatable :: val(:), raw_val(:)
        integer, allocatable :: map(:), expected_map(:), connectivity(:,:), rowptr(:), col(:), raw_rows(:), raw_col(:)
        integer :: i, j, k, representation, row
        logical :: correct
        character(len=80) :: name

        ring(1,:) = [1.0_rk,0.0_rk]
        ring(2,:) = [0.0_rk,1.0_rk]
        ring(3,:) = [-1.0_rk,0.0_rk]
        ring(4,:) = [0.0_rk,-1.0_rk]
        ring(5,:) = ring(1,:)
        ring(6,:) = ring(2,:)
        do k = 1, 2
            do j = 1, 2
                do i = 1, 6
                    radius = 1.0_rk+0.25_rk*real(j-1,rk)
                    controls_periodic(i+(j-1)*6+(k-1)*12,:) = &
                        [radius*ring(i,1),radius*ring(i,2),real(k-1,rk)]
                end do
            end do
        end do
        call periodic%set(knot1=periodic_knots,knot2=linear_knots,knot3=linear_knots, &
            Xc=controls_periodic,degree=[2,1,1])
        call cyclic%add_patch(periodic)
        map = cyclic%cmp_dof_map()
        expected_map = periodic%cmp_dof_map()
        call ut%test(ti)%check(name="volume multipatch composes intrinsic periodic DOFs", &
            res=all(map==expected_map).and.maxval(map)==16,expected=.true., &
            msg="A one-patch container lost intrinsic cyclic equivalences.",group="forcad_multipatch_volume")
        ti = ti + 1
        call check_shifted_span_connectivity(ut,ti,cyclic)
        call periodic%set(knot1=periodic_knots,knot2=linear_knots,knot3=linear_knots, &
            Xc=controls_periodic,degree=[2,1,1],wrap_parameters=[.true.,.false.,.false.])
        call cyclic%finalize()
        call cyclic%add_patch(periodic)
        call cyclic%extend_face(1,1,[-1.0_rk,0.0_rk,0.0_rk],i)
        call ut%test(ti)%check(name="An extension distinguishes a periodic seam from a connected face", &
            res=i==0.and.cyclic%err%has_error().and.cyclic%err%get_code()==1401.and. &
                cyclic%err%get_message()=="A periodic seam cannot be extended.".and.cyclic%get_npatch()==1, &
            expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1

        call p1%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call p2%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[3,2,2])
        call p2%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        call mp%add_patch(p1)
        call mp%add_patch(p2)
        call mp%connect(1,"u_max",2,"u_min",0)
        map = mp%cmp_dof_map()
        connectivity = mp%cmp_elem(shared=.true.)
        correct=all(shape(connectivity)==[2,12]) .and. maxval(map)==16
        if (correct) correct=all(connectivity(1,9:)==0) .and. &
            all(connectivity(2,:)==map([(i,i=9,20)]))
        call ut%test(ti)%check(name="volume mixed-degree connectivity uses compact shared numbering", &
            res=correct,expected=.true.,msg="Mixed-degree connectivity lost zero padding or shared DOFs.", &
            group="forcad_multipatch_volume")
        ti=ti+1

        do representation = 1, 2
            gauge = 1.0e200_rk
            if (representation==2) gauge=1.0e-200_rk
            do i = 1, 4
                weights_a(2*i-1:2*i)=gauge*[1.0_rk,2.0_rk]
                weights_b(2*i-1:2*i)=gauge*[4.0_rk,6.0_rk]
            end do
            call p1%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2],Wc=weights_a)
            call p2%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2],Wc=weights_b)
        call p2%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
            call rational%finalize()
            call rational%add_patch(p1)
            call rational%add_patch(p2)
            call rational%connect(1,"u_max",2,"u_min",1)
            call rational%cmp_dof_constraint(raw_rows,raw_col,raw_val)
            call rational%cmp_dof_constraint(rowptr,col,val,field=.true.,err=err)
            correct = err%ok.and.rational%err%ok.and.size(rowptr)>1.and.all(col==raw_col)
            residual=0.0_rk
            do row=1,size(rowptr)-1
                residual=max(residual,abs(sum(val(rowptr(row):rowptr(row+1)-1))))
                row_scale=maxval(abs(val(rowptr(row):rowptr(row+1)-1)))
                correct=correct.and.abs(row_scale-1.0_rk)<1.0e-13_rk
            end do
            correct=correct.and.residual<1.0e-13_rk
            write(name,"(a,i0)") "volume rational field constraints preserve constants and weight gauge ",representation
            call ut%test(ti)%check(name=trim(name),res=correct,expected=.true., &
                msg="Ordinary-field rows rejected compatible denominators or failed scaling/constant preservation.", &
                group="forcad_multipatch_volume")
            ti = ti + 1
        end do

        weights_b(2) = gauge*7.0_rk
        call p2%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2],Wc=weights_b)
        call p2%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        call incompatible%add_patch(p1)
        call incompatible%add_patch(p2)
        call incompatible%connect(1,"u_max",2,"u_min",1)
        call incompatible%cmp_dof_constraint(rowptr,col,val,field=.true.,err=err)
        call ut%test(ti)%check(name="volume field constraints reject incompatible denominator derivatives", &
            res=.not.err%ok.and.size(rowptr)==1.and.size(col)==0.and.size(val)==0.and.incompatible%err%ok, &
            expected=.true.,msg="An incompatible rational denominator produced ordinary-field constraints.", &
            group="forcad_multipatch_volume")
        ti = ti + 1
    end subroutine forcad_multipatch_volume_0062


    subroutine check_shifted_span_connectivity(ut,ti,cyclic)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_multipatch_volume), intent(inout) :: cyclic
        type(nurbs_volume) :: patch
        real(rk), parameter :: u(7)=[-1.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,2.0_rk], &
            v(5)=[-1.0_rk,0.0_rk,0.0_rk,1.0_rk,2.0_rk]
        real(rk), parameter :: w(6)=[-1.0_rk,0.0_rk,0.0_rk,0.25_rk,1.0_rk,2.0_rk]
        real(rk) :: xc(60,3)
        integer :: i,e,nodes(8)
        integer, allocatable :: raw(:,:),shared(:,:),owner(:),local(:)
        logical :: ok

        do i=1,size(xc,1)
            xc(i,:)=[mod(i-1,5),mod((i-1)/5,3),(i-1)/15]
        end do
        call patch%set(knot1=u,knot2=v,knot3=w,degree=[1,1,1],Xc=xc)
        call cyclic%add_patch(patch)
        raw=cyclic%cmp_elem()
        shared=cyclic%get_elem(shared=.true.)
        owner=cyclic%cmp_elem_patch()
        local=cyclic%cmp_elem_local()
        ok=cyclic%err%ok.and.all(shape(raw)==[8,12]).and.all(shape(shared)==shape(raw))
        ok=ok.and.size(owner)==8.and.size(local)==8
        if (ok) then
            ! Four elements in the preceding periodic patch have 24 stored and 16 independent controls.
            ok=all(owner(:4)==1).and.all(local(:4)==[1,2,3,4])
            do e=1,4
                nodes=22+2*mod(e-1,2)+15*((e-1)/2)+[0,1,5,6,15,16,20,21]
                ok=ok.and.owner(4+e)==2.and.local(4+e)==e
                ok=ok.and.all(raw(4+e,:8)==24+nodes).and.all(raw(4+e,9:)==0)
                ok=ok.and.all(shared(4+e,:8)==16+nodes).and.all(shared(4+e,9:)==0)
            end do
        end if
        call ut%test(ti)%check(name="Multipatch volume connectivity follows shifted full-knot spans on every axis", &
            res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
    end subroutine check_shifted_span_connectivity


    ! On the central cell q_B is the product of the two rising linear Bernstein functions.
    ! The tangential transition slopes are (2*tau1-1,h) = h*(2*xi1,1).
    subroutine check_face_bernstein_shear(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_volume) :: a,b
        type(nurbs_multipatch_volume) :: mp
        type(debug) :: err
        real(rk), parameter :: mid=0.5_rk, h=spacing(mid), t=mid+h
        real(rk), parameter :: knots(8)=[0.0_rk,0.0_rk,mid,mid,t,t,1.0_rk,1.0_rk], normal(6)=[0,0,0,1,1,1]
        real(rk) :: x(108,3), jet(2,1,3,2), xi1, xi2, expected, residual
        real(rk), allocatable :: val(:)
        integer, allocatable :: row(:), col(:)
        integer :: i,r,j,k,first,points,id,term
        logical :: ok

        do i=1,size(x,1)
            x(i,:)=[mod(i-1,3),mod((i-1)/3,6),(i-1)/18]
        end do
        call a%set(normal,knots,knots,x,degree=[2,1,1])
        call b%set(normal,knots,-knots(8:1:-1),x,degree=[2,1,1])
        jet=0
        jet(:,1,1,1)=[-1,1]
        jet(:,1,2,1)=h
        jet(:,1,3,1)=1
        call mp%add_patch(a)
        call mp%add_patch(b)
        call mp%connect(1,"u+",2,"u-",2,swap=.true.,flip=[.false.,.true.],geometric=.true.,transition_jet=jet)
        call mp%cmp_dof_constraint(row,col,val,err=err)
        ok=mp%err%ok .and. err%ok .and. size(row)==163
        first=1
        do r=0,2
            if (.not.ok) exit
            points=2+r
            do k=1,2
                do j=1,points
                    xi1=(j-0.5_rk)/points
                    xi2=(k-0.5_rk)/2
                    select case(r)
                    case(0)
                        expected=(1-xi1)*xi2
                    case(1)
                        expected=2*xi1*xi2+(1-xi1)
                    case default
                        expected=4*xi1
                    end select
                    ! Cell 5 of the nine face cells. B controls 172:174 share both increasing tangent factors.
                    id=first+8*points+(k-1)*points+j-1
                    residual=expected
                    do term=row(id),row(id+1)-1
                        if (col(term)>=172 .and. col(term)<=174) residual=residual+val(term)
                    end do
                    ok=ok .and. abs(residual)<=128*epsilon(mid)
                end do
            end do
            first=first+18*points
        end do
        call ut%test(ti)%check(name="Mixed C2 Bernstein face shear on two one-ULP spans",res=ok,expected=.true., &
            group="forcad_multipatch_volume")
        ti=ti+1
    end subroutine

    subroutine check_matched_fills(ut,ti)
        use forcad_nurbs_construction, only: fill_matched_checked
        use forcad_nurbs_curve, only: nurbs_curve
        use forcad_nurbs_surface, only: nurbs_surface
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_volume) :: box,volume
        type(nurbs_surface) :: face(6),input(6),surface
        type(nurbs_curve) :: edge(4),shuffled(4)
        real(rk),parameter :: uv(2)=[0.24_rk,0.68_rk],uvw(3)=[0.19_rk,0.41_rk,0.77_rk]
        real(rk) :: xyz(3),weights(27)
        integer :: i,j,axis,sources(6),axes(2,6)
        logical :: ok
        character(:),allocatable :: error

        call box%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[3,3,3])
        call box%insert_knots(1,[0.3_rk],[1])
        call box%rotate_Xc(29.0_rk,52.0_rk,13.0_rk)
        do i=1,6
            face(i)=box%slice((i+1)/2,real(mod(i+1,2),rk))
        end do
        do i=1,4
            edge(i)=face(5)%slice((i+1)/2,real(mod(i+1,2),rk))
        end do
        call edge(2)%insert_knots([0.71_rk],[1])
        edge(2)=edge(2)%reparameterize(-3.0_rk,9.0_rk)
        call edge(3)%elevate_degree(1)
        shuffled(1)=edge(3)%reverse()
        shuffled(2)=edge(1)
        shuffled(3)=edge(4)
        shuffled(4)=edge(2)%reverse()
        call fill_matched_checked(shuffled,surface,error,anchor=2,side_sources=sources,side_axes=axes)
        ok=surface%err%ok.and.len(error)==0.and.all(sources(:4)==[2,4,1,3]).and.all(axes(1,:4)==[1,-1,-1,1])
        if (ok) ok=norm2(surface%cmp_Xg(uv)-face(5)%cmp_Xg(uv))<1.0e-10_rk
        call ut%test(ti)%check(name="Arrange tilted, refined curves around an anchored fill",res=ok,expected=.true.,group="forcad_nurbs_construction")
        ti=ti+1

        input(1)=face(5)%reparameterize([-2,1])
        input(2)=face(3)%reparameterize([2,-1])
        input(3)=face(1)
        input(4)=face(6)%reparameterize([-1,-2])
        input(5)=face(2)%reparameterize([2,1])
        input(6)=face(4)%reparameterize([1,-2])
        call input(2)%elevate_degree(1,1)
        call input(6)%insert_knots(1,[0.37_rk],[1])
        call fill_matched_checked(input,volume,error,anchor=3,side_sources=sources,side_axes=axes)
        ok=volume%err%ok.and.len(error)==0.and.all(sources==[3,5,2,6,1,4]).and.all(axes(:,5)==[2,-1])
        if (ok) ok=volume%get_nc(1)==box%get_nc(1)+1.and.norm2(volume%cmp_Xg(uvw)-box%cmp_Xg(uvw))<1.0e-10_rk
        call ut%test(ti)%check(name="Arrange rotated, individually refined and flipped faces",res=ok,expected=.true.,group="forcad_nurbs_construction")
        ti=ti+1

        call fill_matched_checked(edge,surface,error,auto_arrange=.false.)
        ok=surface%err%ok.and.len(error)==0
        if (ok) ok=norm2(surface%cmp_Xg(uv)-face(5)%cmp_Xg(uv))<1.0e-10_rk
        edge(1)=edge(1)%reverse()
        call fill_matched_checked(edge,surface,error,auto_arrange=.false.)
        ok=ok.and..not.surface%err%ok.and.index(error,'shared')>0
        call ut%test(ti)%check(name="Ordered fill matches spline spaces and preserves supplied directions",res=ok,expected=.true.,group="forcad_nurbs_construction")
        ti=ti+1

        call fill_matched_checked(shuffled,surface,error,anchor=0,side_sources=sources)
        ok=surface%err%get_code()==1259.and.all(sources==0)
        call fill_matched_checked(shuffled,surface,error,side_sources=sources,side_axes=axes(:,:3))
        ok=ok.and.surface%err%get_code()==1261.and.all(sources==0)
        call fill_matched_checked(shuffled(:3),surface,error)
        ok=ok.and.surface%err%get_code()==1254
        input(4)=surface
        call fill_matched_checked(input,volume,error)
        ok=ok.and.volume%err%get_code()==1254.and.index(error,'Section 4')>0
        call volume%fill_boundary(input,error)
        ok=ok.and.volume%err%get_code()==1254.and.volume%err%get_location()=='fill_matched'
        call ut%test(ti)%check(name='Boundary maps are atomic and retain the original input error',res=ok,expected=.true., &
            group='forcad_nurbs_construction')
        ti=ti+1

        do i=1,3
            call shuffled(4)%modify_Xc(shuffled(4)%get_Xc(1,i),shuffled(4)%get_nc(),i)
        end do
        call fill_matched_checked(shuffled,surface,error)
        ok=surface%err%get_code()==1264
        shuffled(4)=shuffled(2)
        call fill_matched_checked(shuffled,surface,error)
        ok=ok.and.surface%err%get_code()==1265
        call shuffled(4)%translate_Xc([0.1_rk,0.3_rk,0.8_rk])
        call fill_matched_checked(shuffled,surface,error)
        ok=ok.and.surface%err%get_code()==1263
        call ut%test(ti)%check(name="Automatic fill rejects ambiguous, duplicate and disconnected boundaries",res=ok,expected=.true.,group="forcad_nurbs_construction")
        ti=ti+1

        call box%finalize()
        weights=[(1.0_rk+0.02_rk*i,i=1,27)]
        call box%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[3,3,3],weights)
        do i=1,6
            face(i)=box%slice((i+1)/2,real(mod(i+1,2),rk))
        end do
        call face(4)%elevate_degree(2,1)
        call face(1)%insert_knots(2,[0.4_rk],[1])
        call fill_matched_checked(face,volume,error)
        ok=volume%err%ok.and.len(error)==0
        do i=1,6
            axis=(i+1)/2
            do j=1,3
                if (j==axis) then
                    xyz(j)=real(mod(i+1,2),rk)
                else
                    xyz(j)=uv(merge(j,j-1,j<axis))
                end if
            end do
            if (ok) ok=norm2(volume%cmp_Xg(xyz)-box%cmp_Xg(xyz))<1.0e-10_rk
        end do
        call ut%test(ti)%check(name="Rational fill preserves the six original face traces",res=ok,expected=.true.,group="forcad_nurbs_construction")
        ti=ti+1

        input=face
        call input(1)%modify_Xc(input(1)%get_Xc(2,1)+0.01_rk,2,1)
        call fill_matched_checked(input,volume,error)
        ok=volume%err%get_code()==1280.and.index(error,'shared')>0
        input=face
        call input(1)%modify_Wc(input(1)%get_Wc(2)*1.1_rk,2)
        call fill_matched_checked(input,volume,error)
        ok=ok.and.volume%err%get_code()==1282.and.index(error,'shared')>0
        call ut%test(ti)%check(name="Matching corners cannot hide unequal edge traces or weights",res=ok,expected=.true.,group="forcad_nurbs_construction")
        ti=ti+1
    end subroutine


    subroutine check_boundary_operations(ut,ti)
        use forcad_multipatch, only: opposite_side
        use forcad_nurbs_curve, only: nurbs_curve
        use forcad_nurbs_surface, only: nurbs_surface
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(nurbs_volume) :: box,filled,second
        type(nurbs_surface) :: face(6),surface,original
        type(nurbs_curve) :: edge(4)
        type(nurbs_multipatch_volume) :: mp,split,failed
        real(rk),parameter :: xyz(3)=[0.2_rk,0.3_rk,0.6_rk]
        real(rk) :: sign_,vector(3),weights(27),uv(2),tiny_gauge
        integer :: i,j,axis,id,a
        integer,allocatable :: upper(:),dofs(:),axes(:)
        real(rk),allocatable :: edge_weights(:)
        logical :: ok
        call box%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[4,4,4])
        do i=1,6
            face(i)=box%slice((i+1)/2,real(mod(i+1,2),rk))
        end do
        call filled%fill_boundary(face)
        ok=filled%is_valid().and..not.filled%is_rational()
        if (ok) ok=norm2(filled%cmp_Xg(xyz)-box%cmp_Xg(xyz))<1.0e-10_rk
        call ut%test(ti)%check(name="Fill six faces reproduces a trilinear box",res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        weights=[(1.0_rk+0.03_rk*i,i=1,27)]
        call box%finalize()
        call box%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[3,3,3],weights)
        original=box%slice(3,0.0_rk)
        do i=1,4
            edge(i)=original%slice((i+1)/2,real(mod(i+1,2),rk))
        end do
        tiny_gauge=scale(1.0_rk,minexponent(1.0_rk)-5)
        if (tiny_gauge>0.0_rk) call edge(1)%modify_Wc(Wc=tiny_gauge*edge(1)%get_Wc())
        edge_weights=edge(3)%get_Wc()
        call edge(3)%modify_Wc(Wc=7.0_rk*edge_weights)
        call surface%fill_boundary(edge)
        ok=surface%is_valid()
        do i=1,4
            axis=(i+1)/2
            uv=0.37_rk
            uv(axis)=real(mod(i+1,2),rk)
            if (ok) ok=norm2(surface%cmp_Xg(uv)-original%cmp_Xg(uv))<1.0e-10_rk
        end do
        call ut%test(ti)%check(name="Rational fill reproduces every oriented input edge",res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        edge(1)=edge(1)%reverse()
        call surface%fill_boundary(edge)
        ok=.not.surface%err%ok
        edge(1)=original%slice(1,0.0_rk)
        call edge(3)%modify_Wc(W=14.0_rk*edge_weights(1),num=1)
        call surface%fill_boundary(edge)
        ok=ok.and..not.surface%err%ok
        call edge(3)%modify_Wc(Wc=edge_weights)
        call edge(1)%insert_knots(Xth=[0.35_rk],r=[1])
        call surface%fill_boundary(edge)
        call ut%test(ti)%check(name="Boundary fill rejects inconsistent corners, weights and bases", &
            res=ok.and..not.surface%err%ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        call box%finalize()
        call box%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        ok=all(opposite_side([0,1,2,3,4,5,6,7])==[0,2,1,4,3,6,5,0])
        do i=1,6
            call mp%finalize()
            call mp%add_patch(box)
            vector=0.0_rk
            sign_=merge(-1.0_rk,1.0_rk,mod(i,2)==1)
            axis=(i+1)/2
            vector(axis)=sign_
            call mp%extend_face(1,i,vector,id)
            ok=ok.and.id==2.and.mp%is_valid()
            if (ok) then
                dofs=mp%cmp_dof_map()
                ok=maxval(dofs)==12
            end if
        end do
        call ut%test(ti)%check(name="All six exterior extrusions connect their oriented control faces",res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        failed=mp
        call failed%extend_face(1,6,[0.0_rk,0.0_rk,1.0_rk],id)
        ok=id==0.and.failed%get_npatch()==2.and.failed%get_nconnection()==1
        call ut%test(ti)%check(name="Occupied face extension is atomic",res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        associate(err=>failed%err)
            ok=err%has_error().and.err%get_code()==1402.and.err%get_severity()==debug_error.and. &
                err%get_category()=="multipatch".and.err%get_location()=="extend_face".and. &
                err%get_message()=="The selected face already has a connection.".and. &
                err%get_suggestion()=="Select an unconnected exterior face."
            call ut%test(ti)%check(name="An occupied face explains the cause and correction", &
                res=ok,expected=.true.,group="forcad_multipatch_volume")
            ti=ti+1
            call err%reset()
        end associate
        call failed%extend_face(1,1,[-1.0_rk,0.0_rk,0.0_rk],id)
        call ut%test(ti)%check(name="A valid retry after reset clears the previous failure", &
            res=id==3.and.failed%err%ok.and.failed%err%get_code()==0.and.failed%err%format()=="", &
            expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        second=box%reparameterize([1,-3,2])
        call second%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
        call split%add_patch(box)
        call split%add_patch(second)
        call split%connect(1,'u_max',2,'u_min',0,swap=.true.,flip=[.true.,.false.])
        ok=split%is_valid()
        call split%split_member(1,4,0.25_rk,upper,axes)
        ok=ok.and.split%err%get_code()==1432.and.split%get_npatch()==2.and..not.allocated(upper).and..not.allocated(axes)
        call split%err%reset()
        call split%split_member(1,3,0.25_rk,upper,axes)
        ok=ok.and.split%is_valid().and.split%get_npatch()==4.and.split%get_nconnection()==4
        if(allocated(upper))then
            ok=ok.and.all(upper==[3,4])
        else
            ok=.false.
        end if
        ok=ok.and.allocated(axes)
        if(ok)ok=all(axes==[3,2])
        call ut%test(ti)%check(name="Split follows swapped reversed tangential axes",res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
        call mp%finalize()
        call mp%add_patch(box)
        call mp%extend_face(1,6,[0.0_rk,0.0_rk,1.0_rk],id)
        call mp%split_member(1,3,0.4_rk,upper,axes)
        ok=mp%is_valid().and.mp%get_npatch()==3.and.mp%get_nconnection()==2.and.allocated(axes)
        if(ok)ok=all(axes==[3,0])
        if (ok) then
            a=0
            do j=1,mp%get_nconnection()
                associate(conn=>mp%get_connection(j))
                    if (conn%get_patch_a()==3.and.conn%get_patch_b()==2) a=a+1
                end associate
            end do
            ok=a==1
        end if
        call ut%test(ti)%check(name="Normal split transfers the parent's far connection",res=ok,expected=.true.,group="forcad_multipatch_volume")
        ti=ti+1
    end subroutine check_boundary_operations

    subroutine check_constructed_volumes(ut,ti)
        use forcad, only: coordinate_frame,make_coordinate_frame
        type(coordinate_frame) :: placement
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(radial_volume_station) :: levels(14)
        type(debug) :: issue
        type(nurbs_multipatch_volume) :: solid
        type(nurbs_volume) :: patch
        integer, allocatable :: ids(:,:),owners(:)
        character(:), allocatable :: message
        real(rk) :: lower(3,2),upper(3,2),point(3)
        real(rk), allocatable :: nodes(:,:),reference(:,:)
        integer, allocatable :: hexes(:,:),reference_cells(:,:),slots(:,:)
        integer :: i
        logical :: ok

        levels(1)%radius=2.0_rk
        levels(2)%z=2.0_rk
        levels(2)%radius=2.0_rk
        levels(2)%control_radius=4.0_rk
        call build_radial_volume(levels(:2),solid,ids,message)
        ok=solid%err%ok.and.allocated(ids).and.len(message)==0
        if (ok) ok=solid%get_npatch()==12.and.solid%get_nconnection()==20
        if (ok) then
            patch=solid%get_patch(ids(5,1))
            point=patch%cmp_Xg([1.0_rk,0.37_rk,0.5_rk])
            ok=abs(norm2(point(:2))-3.0_rk)<100*epsilon(1.0_rk).and.abs(point(3)-1.0_rk)<100*epsilon(1.0_rk)
        end if
        call ut%test(ti)%check(name='Radial assembly preserves the circular boundary and joins', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1

        call make_coordinate_frame([4.0_rk,-5.0_rk,2.0_rk],[1.0_rk,1.0_rk,0.0_rk],[-1.0_rk,1.0_rk,2.0_rk],placement,ok)
        slots=ids
        call solid%create(res=[3,3,3])
        call solid%get_conforming_mesh(reference,reference_cells,message)
        call build_radial_volume(levels(:2),solid,ids,message,placement)
        ok=len(message)==0
        if(ok)ok=all(ids==slots).and.solid%get_nconnection()==20
        if(ok)then
            call solid%create(res=[3,3,3])
            call solid%get_conforming_mesh(nodes,hexes,message)
            ok=len(message)==0
        end if
        if(ok)ok=all(shape(reference)==shape(nodes)).and.all(shape(reference_cells)==shape(hexes))
        if(ok)then
            ok=all(hexes==reference_cells)
            do i=1,size(nodes,1)
                ok=ok.and.norm2(nodes(i,:)-placement%point_to_world(reference(i,:)))<200*epsilon(1.0_rk)
            end do
        end if
        call ut%test(ti)%check(name='Oriented radial assembly keeps patch IDs and conforming hex connectivity', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1

        do i=1,size(levels)
            levels(i)%z=real(i-1,rk)
            levels(i)%radius=1.0_rk
            levels(i)%control_radius=0.0_rk
            if (i>1) levels(i)%sectors=[1]
        end do
        call build_radial_volume(levels,solid,ids)
        ok=solid%err%ok.and.solid%get_npatch()==13.and.solid%get_nconnection()==12
        if (ok) ok=all(ids(5,:)==[(i,i=1,13)]).and.count(ids/=0)==13
        call ut%test(ti)%check(name='Radial volumes accept long sparse station lists', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        levels(2)%sectors=[1,4]
        call build_radial_volume(levels(:2),solid,ids,message)
        ok=solid%err%get_code()==1466.and.solid%get_npatch()==0.and..not.allocated(ids).and.index(message,'connect')>0
        ok=ok.and.solid%err%get_location()=='build_radial_volume'.and.message==solid%err%get_message()
        call ut%test(ti)%check(name='Disconnected radial sectors return no partial assembly', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1

        lower(:,1)=0.0_rk
        upper(:,1)=[1.0_rk,2.0_rk,1.0_rk]
        lower(:,2)=[1.0_rk,0.0_rk,0.0_rk]
        upper(:,2)=[2.0_rk,1.0_rk,1.0_rk]
        call build_block_volume(lower,upper,solid,owners,message)
        ok=solid%err%ok.and.len(message)==0.and.solid%get_npatch()==3.and.solid%get_nconnection()==2
        if (ok) ok=all(owners==[1,1,2])
        call ut%test(ti)%check(name='Partial block contacts split into matching whole faces', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        call solid%get_conforming_mesh(nodes,hexes,message,issue)
        ok=issue%get_code()==1506.and.issue%get_category()=='mesh'.and.message==issue%get_message().and. &
            .not.allocated(nodes).and..not.allocated(hexes)
        call ut%test(ti)%check(name='Unsampled assemblies return no mesh',res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        call solid%create(res=[2,2,2])
        call solid%get_conforming_mesh(nodes,hexes,message,issue)
        ok=issue%ok.and.len(message)==0
        if (ok) ok=all(shape(nodes)==[16,3]).and.all(shape(hexes)==[3,8])
        if (ok) ok=count([(any(hexes(1,:)==hexes(2,i)),i=1,8)])==4.and.count([(any(hexes(1,:)==hexes(3,i)),i=1,8)])==4
        call ut%test(ti)%check(name='Conforming hex mesh uses four shared node IDs on each joined face', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        reference=nodes
        reference_cells=hexes
        call build_block_volume(lower,upper,solid,owners,message,placement)
        ok=len(message)==0
        if(ok)ok=all(owners==[1,1,2])
        if(ok)then
            call solid%create(res=[2,2,2])
            call solid%get_conforming_mesh(nodes,hexes,message)
            ok=len(message)==0
        end if
        if(ok)then
            ok=all(hexes==reference_cells)
            do i=1,size(nodes,1)
                ok=ok.and.norm2(nodes(i,:)-placement%point_to_world(reference(i,:)))<200*epsilon(1.0_rk)
            end do
        end if
        call ut%test(ti)%check(name='Oriented block assembly preserves shared face node IDs', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        lower(1,2)=0.5_rk
        call build_block_volume(lower,upper,solid,owners,message)
        ok=solid%err%get_code()==1455.and.solid%get_npatch()==0.and..not.allocated(owners).and.index(message,'overlap')>0
        call solid%get_conforming_mesh(nodes,hexes,message,issue)
        ok=ok.and.issue%get_code()==1455.and.issue%get_location()=='build_block_volume'.and.message==issue%get_message()
        call ut%test(ti)%check(name='Overlapping blocks return a diagnostic and no patches', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        call build_block_volume(lower(:,:1),upper(:,:1),solid)
        call solid%create(res=[2,2,2])
        call solid%get_conforming_mesh(nodes,hexes,message)
        ok=len(message)==0
        if (ok) ok=all(shape(nodes)==[8,3]).and.all(shape(hexes)==[1,8])
        call ut%test(ti)%check(name='One volume returns its mesh without interface records', &
            res=ok,expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
    end subroutine check_constructed_volumes

    subroutine check_periodic_dofs(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(nurbs_volume) :: patch
        type(nurbs_multipatch_volume) :: assembly
        real(rk), parameter :: knots(6)=[0,1,2,3,4,5]*1.0_rk
        real(rk) :: points(64,3),weights(64)
        integer :: i,j,k,n,expected(64)
        integer,allocatable :: map(:)

        n=0
        do k=0,3
            do j=0,3
                do i=0,3
                    n=n+1
                    points(n,:)=real(mod([i,j,k],3),rk)
                    weights(n)=1.0_rk+0.125_rk*mod(k,3)
                    expected(n)=1+mod(i,3)+3*mod(j,3)+9*mod(k,3)
                end do
            end do
        end do
        call patch%set(knot1=knots,knot2=knots,knot3=knots,Xc=points,Wc=weights,degree=[1,1,1])
        call assembly%add_patch(patch)
        map=assembly%cmp_dof_map()
        call ut%test(ti)%check(name='Periodic volume seams share edge and corner IDs in all directions', &
            res=all(patch%get_dof_shape()==3).and.all(patch%cmp_dof_map()==expected).and.all(map==expected), &
            expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        call patch%modify_Wc(W=1.5_rk,num=64)
        call ut%test(ti)%check(name='A changed corner weight breaks all three periodic seams', &
            res=all(patch%get_dof_shape()==4),expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        weights=1.0_rk
        call patch%modify_Wc(Wc=weights)
        call patch%modify_Wc(W=nearest(1.0_rk,1.0_rk),num=64)
        call ut%test(ti)%check(name='A single representable weight difference keeps the rational basis', &
            res=patch%is_rational().and.patch%is_valid(),expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
        call patch%modify_Wc(W=1.0_rk,num=64)
        call ut%test(ti)%check(name='Restoring the last unequal weight recovers the polynomial basis', &
            res=.not.patch%is_rational().and.patch%is_valid(),expected=.true.,group='forcad_multipatch_volume')
        ti=ti+1
    end subroutine check_periodic_dofs

    subroutine run_multipatch_volume_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory

        output_dir = export_directory
        call check_constructed_volumes(ut,ti)
        call check_periodic_dofs(ut,ti)

        call forcad_multipatch_volume_0001(ut, ti)
        call forcad_multipatch_volume_0002(ut, ti)
        call forcad_multipatch_volume_0003(ut, ti)
        call forcad_multipatch_volume_0004(ut, ti)
        call forcad_multipatch_volume_0005(ut, ti)
        call forcad_multipatch_volume_0006(ut, ti)
        call forcad_multipatch_volume_0007(ut, ti)
        call forcad_multipatch_volume_0008(ut, ti)
        call forcad_multipatch_volume_0009(ut, ti)
        call forcad_multipatch_volume_0010(ut, ti)
        call forcad_multipatch_volume_0011(ut, ti)
        call forcad_multipatch_volume_0012(ut, ti)
        call forcad_multipatch_volume_0013(ut, ti)
        call forcad_multipatch_volume_0014(ut, ti)
        call forcad_multipatch_volume_0015(ut, ti)
        call forcad_multipatch_volume_0016(ut, ti)
        call forcad_multipatch_volume_0017(ut, ti)
        call forcad_multipatch_volume_0018(ut, ti)
        call forcad_multipatch_volume_0019(ut, ti)
        call forcad_multipatch_volume_0020(ut, ti)
        call forcad_multipatch_volume_0021(ut, ti)
        call forcad_multipatch_volume_0022(ut, ti)
        call forcad_multipatch_volume_0023(ut, ti)
        call forcad_multipatch_volume_0024(ut, ti)
        call forcad_multipatch_volume_0027(ut, ti)
        call forcad_multipatch_volume_0028(ut, ti)
        call forcad_multipatch_volume_0029(ut, ti)
        call forcad_multipatch_volume_0030(ut, ti)
        call forcad_multipatch_volume_0031(ut, ti)
        call forcad_multipatch_volume_0032(ut, ti)
        call forcad_multipatch_volume_0033(ut, ti)
        call forcad_multipatch_volume_0034(ut, ti)
        call forcad_multipatch_volume_0035(ut, ti)
        call forcad_multipatch_volume_0036(ut, ti)
        call forcad_multipatch_volume_0037(ut, ti)
        call forcad_multipatch_volume_0038(ut, ti)
        call forcad_multipatch_volume_0039(ut, ti)
        call forcad_multipatch_volume_0040(ut, ti)
        call forcad_multipatch_volume_0041(ut, ti)
        call forcad_multipatch_volume_0042(ut, ti)
        call forcad_multipatch_volume_0043(ut, ti)
        call forcad_multipatch_volume_0044(ut, ti)
        call forcad_multipatch_volume_0045(ut, ti)
        call forcad_multipatch_volume_0046(ut, ti)
        call forcad_multipatch_volume_0047(ut, ti)
        call forcad_multipatch_volume_0048(ut, ti)
        call forcad_multipatch_volume_0049(ut, ti)
        call forcad_multipatch_volume_0050(ut, ti)
        call forcad_multipatch_volume_0051(ut, ti)
        call forcad_multipatch_volume_0052(ut, ti)
        call forcad_multipatch_volume_0053(ut, ti)
        call forcad_multipatch_volume_0054(ut, ti)
        call forcad_multipatch_volume_0055(ut, ti)
        call forcad_multipatch_volume_0056(ut, ti)
        call forcad_multipatch_volume_0057(ut, ti)
        call forcad_multipatch_volume_0058(ut, ti)
        call forcad_multipatch_volume_0059(ut, ti)
        call forcad_multipatch_volume_0060(ut, ti)
        call forcad_multipatch_volume_0061(ut, ti)
        call forcad_multipatch_volume_0062(ut, ti)
        call check_face_bernstein_shear(ut, ti)
        call check_boundary_operations(ut,ti)
        call check_matched_fills(ut,ti)

    end subroutine run_multipatch_volume_tests

end module forcad_test_multipatch_volume
