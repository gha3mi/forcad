module test_core_numerics
    use test_core_fixtures, only: nfamily, family_name, knot_family

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_positive_inf, ieee_quiet_nan, &
        ieee_value
    use, intrinsic :: iso_fortran_env, only: file_storage_size, int8
    use forcad_core, only: diagnostic, frame_t => frame, rk, splines, cad_grid => grid, algebra, transform, &
        cad_integration => integration, cad_topology => topology
    use forunittest, only: unit_tests

    implicit none(type, external)

    private
    integer, parameter, public :: numerics_checks = 263
    public :: run_numerics_tests

    integer, parameter :: control_count = 4, basis_degree = 2
    real(rk), parameter :: quadratic_knots(7) = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]

contains

    subroutine check_basis_bspline(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: Xt
        real(rk) :: B4(4)
        real(rk) :: B_ref(4)

        Xt     = 0.5_rk

        B4 = splines%bspline(Xt, quadratic_knots, control_count, basis_degree)
        B_ref = [0.0_rk, 0.5_rk, 0.5_rk, 0.0_rk]

        call ut%test(ti)%check(&
            name     = "basis_bspline",&
            res      = B4,&
            expected = B_ref,&
            msg      = "Partition of unity and shape check",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "basis_sum",&
            res      = sum(B4),&
            expected = 1.0_rk,&
            msg      = "Partition of unity",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_bspline


    subroutine check_basis_bspline_der(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: B4(4)
        real(rk) :: dB(4)
        real(rk) :: dB_ref(4)

        Xt     = 0.5_rk
        call splines%derivatives(Xt, quadratic_knots, control_count, basis_degree, dB, B4)
        dB_ref  = [0.0_rk, -2.0_rk, 2.0_rk, 0.0_rk]

        call ut%test(ti)%check(&
            name     = "basis_bspline_der",&
            res      = dB,&
            expected = dB_ref,&
            msg      = "1st derivative shape check",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_bspline_der


    subroutine check_first_derivative_only(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: dB(4)
        real(rk) :: dB_ref(4)

        Xt     = 0.5_rk
        dB_ref  = [0.0_rk, -2.0_rk, 2.0_rk, 0.0_rk]
        call splines%derivatives(Xt, quadratic_knots, control_count, basis_degree, dB)

        call ut%test(ti)%check(&
            name     = "basis_bspline_der_B",&
            res      = dB,&
            expected = dB_ref,&
            msg      = "1st derivative alternate",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_first_derivative_only


    subroutine check_second_derivative_with_lower_orders(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: B4(4)
        real(rk) :: dB(4)
        real(rk) :: d2B(4)
        real(rk) :: d2B_ref(4)

        Xt     = 0.5_rk
        call splines%second_derivatives(Xt, quadratic_knots, control_count, basis_degree, d2B, dB, B4)
        d2B_ref = [0.0_rk, 4.0_rk, -12.0_rk, 8.0_rk]

        call ut%test(ti)%check(&
            name     = "basis_bspline_2der_A",&
            res      = d2B,&
            expected = d2B_ref,&
            msg      = "2nd derivative shape check A",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_second_derivative_with_lower_orders


    subroutine check_second_derivative_with_first(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: dB(4)
        real(rk) :: d2B(4)
        real(rk) :: d2B_ref(4)

        Xt     = 0.5_rk
        d2B_ref = [0.0_rk, 4.0_rk, -12.0_rk, 8.0_rk]
        call splines%second_derivatives(Xt, quadratic_knots, control_count, basis_degree, d2B, dB)

        call ut%test(ti)%check(&
            name     = "basis_bspline_2der_B",&
            res      = d2B,&
            expected = d2B_ref,&
            msg      = "2nd derivative shape check B",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_second_derivative_with_first


    subroutine check_second_derivative_only(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: d2B(4)
        real(rk) :: d2B_ref(4)

        Xt     = 0.5_rk
        d2B_ref = [0.0_rk, 4.0_rk, -12.0_rk, 8.0_rk]
        call splines%second_derivatives(Xt, quadratic_knots, control_count, basis_degree, d2B)

        call ut%test(ti)%check(&
            name     = "basis_bspline_2der_C",&
            res      = d2B,&
            expected = d2B_ref,&
            msg      = "2nd derivative shape check C",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_second_derivative_only


    subroutine check_basis_out_of_bounds_low(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: B4(4)

        Xt = -0.1_rk
        B4 = splines%bspline(Xt, quadratic_knots, control_count, basis_degree)

        call ut%test(ti)%check(&
            name     = "basis_out_of_bounds_low",&
            res      = sum(B4),&
            expected = 0.0_rk,&
            msg      = "Out-of-bounds left",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_out_of_bounds_low


    subroutine check_basis_out_of_bounds_high(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        real(rk) :: B4(4)

        Xt = 1.1_rk
        B4 = splines%bspline(Xt, quadratic_knots, control_count, basis_degree)

        call ut%test(ti)%check(&
            name     = "basis_out_of_bounds_high",&
            res      = sum(B4),&
            expected = 0.0_rk,&
            msg      = "Out-of-bounds right",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "basis_bernstein_sum",&
            res      = sum(splines%bernstein(0.3_rk, 3)),&
            expected = 1.0_rk,&
            msg      = "Bernstein basis partition of unity",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "compute_multiplicity1",&
            res      = splines%multiplicity([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]),&
            expected = [2, 2],&
            msg      = "Multiplicity vector",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "compute_multiplicity2",&
            res      = splines%multiplicity([0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk], 1.0_rk),&
            expected = 3,&
            msg      = "Multiplicity at value",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_out_of_bounds_high


    subroutine check_ndgrid2_shape(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: X1(:), X2(:), X3(:)
        real(rk), allocatable :: Xt2(:,:), Xt3(:,:)

        X1 = [1.0_rk, 2.0_rk]
        X2 = [10.0_rk, 20.0_rk]
        X3 = [100.0_rk]

        call cad_grid%ndgrid(X1, X2, Xt2)
        call cad_grid%ndgrid(X1, X2, X3, Xt3)

        call ut%test(ti)%check(&
            name     = "ndgrid2_shape",&
            res      = shape(Xt2),&
            expected = [4,2],&
            msg      = "ndgrid2 shape",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "ndgrid3_value",&
            res      = Xt3(:,3),&
            expected = [100.0_rk, 100.0_rk, 100.0_rk, 100.0_rk],&
            msg      = "ndgrid3 constant Z",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_ndgrid2_shape


    subroutine check_dyad(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A(:), vec(:), M(:,:)

        A = [1.0_rk, 2.0_rk]
        vec = [3.0_rk, 4.0_rk, 5.0_rk]
        M = algebra%dyad(A, vec)

        call ut%test(ti)%check(&
            name     = "dyad",&
            res      = M,&
            expected = reshape([3.0_rk, 6.0_rk, 4.0_rk, 8.0_rk, 5.0_rk, 10.0_rk], [2,3]),&
            msg      = "Outer product a .dyad. b",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_dyad


    subroutine check_kron_vector(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: u(2), v(2), w(4)

        u = [1.0_rk, 2.0_rk]
        v = [3.0_rk, 4.0_rk]
        w = algebra%kron(u, v)

        call ut%test(ti)%check(&
            name     = "kron_vector",&
            res      = w,&
            expected = [3.0_rk, 4.0_rk, 6.0_rk, 8.0_rk],&
            msg      = "u .kron. v",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron_vector


    subroutine check_kron_matrix(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: u(2)
        real(rk) :: A2x2(2,2), Bk(4,2)

        u = [1.0_rk, 2.0_rk]
        A2x2 = reshape([1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk], [2,2])
        Bk   = algebra%kron(u, A2x2)

        call ut%test(ti)%check(&
            name     = "kron_matrix",&
            res      = Bk,&
            expected = reshape([1.0_rk, 2.0_rk, 2.0_rk, 4.0_rk, 3.0_rk, 4.0_rk, 6.0_rk, 8.0_rk], [4,2]),&
            msg      = "u .kron. A",&
            group    = "core_numerics")
        ti = ti + 1
    end subroutine check_kron_matrix

    subroutine check_vector_operations(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call ut%test(ti)%check(&
            name     = "unique_integer",&
            res      = algebra%unique([1,2,2,3,1,4]),&
            expected = [1,2,3,4],&
            msg      = "Unique integers",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "unique_real",&
            res      = algebra%unique([1.0_rk, 1.0_rk + 1e-16_rk, 2.0_rk, 1.0_rk, 3.0_rk]),&
            expected = [1.0_rk, 2.0_rk, 3.0_rk],&
            msg      = "Unique real with tolerance",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "repelem",&
            res      = algebra%repelem([1.0_rk, 2.0_rk, 3.0_rk], [2, 1, 3]),&
            expected = [1.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 3.0_rk, 3.0_rk],&
            msg      = "Repeat vector elements",&
            group    = "core_numerics")
        ti = ti + 1
    end subroutine check_vector_operations

    subroutine check_knot_operations(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call ut%test(ti)%check(&
            name     = "Interior knot chooses the right span",&
            res      = splines%find_span(control_count - 1, basis_degree, 0.5_rk, quadratic_knots),&
            expected = 3,&
            msg      = "Find span index at Xt=0.5",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "compute_knot_vector",&
            res      = splines%knot_vector([0.0_rk, 1.0_rk, 2.0_rk], 2, [-1, 1, -1]),&
            expected = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 2.0_rk, 2.0_rk],&
            msg      = "Knot vector construction",&
            group    = "core_numerics")
        ti = ti + 1
    end subroutine check_knot_operations

    subroutine check_grid_shapes(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call ut%test(ti)%check(&
            name     = "hexahedron_Xc_shape",&
            res      = shape(cad_grid%box([1.0_rk, 1.0_rk, 1.0_rk], [2,2,2])),&
            expected = [8,3],&
            msg      = "3D grid shape",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "tetragon_Xc_shape",&
            res      = shape(cad_grid%rectangle([1.0_rk, 1.0_rk], [2,2])),&
            expected = [4,3],&
            msg      = "2D grid shape",&
            group    = "core_numerics")
        ti = ti + 1
    end subroutine check_grid_shapes

    subroutine check_small_matrices(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        block
            type(transform) :: turn
            logical :: valid
            call turn%set_euler_rotation([0.0_rk,0.0_rk,0.0_rk],valid)
            call ut%test(ti)%check(name="rotation_identity",group="core_numerics", &
                res=valid.and.all(turn%linear==reshape([1,0,0,0,1,0,0,0,1],[3,3])),expected=.true.)
        end block
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "det_2x2",&
            res      = algebra%determinant(reshape([1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk], [2,2])),&
            expected = -2.0_rk,&
            msg      = "Determinant 2x2",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "inv_2x2",&
            res      = algebra%inverse(reshape([4.0_rk, 7.0_rk, 2.0_rk, 6.0_rk], [2,2])),&
            expected = reshape([0.6_rk, -0.7_rk, -0.2_rk, 0.4_rk], [2,2]),&
            msg      = "Inverse of 2x2",&
            group    = "core_numerics")
        ti = ti + 1
    end subroutine check_small_matrices


    subroutine check_solve_linear_system(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: A4(2,2)
        real(rk), allocatable :: R(:,:), R_expected(:,:)

        A4 = reshape([4.0_rk, 1.0_rk, 1.0_rk, 3.0_rk], [2,2])
        R_expected = reshape([1.0_rk/11.0_rk, 7.0_rk/11.0_rk], [2,1])
        R = algebra%solve(A4, reshape([1.0_rk, 2.0_rk], [2,1]))

        call ut%test(ti)%check(&
            name     = "solve_linear_system",&
            res      = R,&
            expected = R_expected,&
            msg      = "Solving A.X = B",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_solve_linear_system


    subroutine check_insert_knot_last_index(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: knot_in(:), knot_out(:), Pw(:,:), Qw(:,:)
        integer :: nq, p, rr, s, k

        p = 2
        rr = 1
        s  = 0
        k  = 2
        allocate(knot_in(0:5))
        knot_in = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        allocate(Pw(0:2,1:2))
        Pw(0,:) = [0.0_rk, 0.0_rk]
        Pw(1,:) = [0.5_rk, 0.5_rk]
        Pw(2,:) = [1.0_rk, 1.0_rk]

        call splines%insert_knot(p, knot_in, Pw, 0.5_rk, k, s, rr, nq, knot_out, Qw)

        call ut%test(ti)%check(&
            name     = "insert_knot_A_5_1_nq",&
            res      = nq,&
            expected = 3,&
            msg      = "Inserted knot, new number of control points",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_insert_knot_last_index


    subroutine check_elevate_degree_nc(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc
        real(rk), allocatable :: knot_in(:), knot_out(:), Pw(:,:), Qw(:,:)

        knot_in = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        allocate(Pw(1:2,1:2))
        Pw(1,:) = [0.0_rk, 0.0_rk]
        Pw(2,:) = [0.5_rk, 0.5_rk]
        call splines%elevate_degree(degree_steps=1, knot=knot_in, degree=1, Xcw=Pw, nc_new=nc, knot_new=knot_out, Xcw_new=Qw)

        call ut%test(ti)%check(&
            name     = "elevate_degree_nc",&
            res      = nc,&
            expected = 3,&
            msg      = "New number of control points after elevation",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_elevate_degree_nc


    subroutine check_gauss_legendre_1d_pts(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A(:), vec(:)

        call cad_integration%gauss_legendre([0.0_rk, 1.0_rk], 2, Xksi=vec, Wksi=A)

        call ut%test(ti)%check(&
            name     = "gauss_legendre_1D_pts",&
            res      = size(vec),&
            expected = 3,&
            msg      = "Number of Gauss points (1D)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_gauss_legendre_1d_pts


    subroutine check_gauss_legendre_2d_shape(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: Xksi(:,:), Wksi(:)

        call cad_integration%gauss_legendre([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [2, 2], Xksi=Xksi, Wksi=Wksi)

        call ut%test(ti)%check(&
            name     = "gauss_legendre_2D_shape",&
            res      = shape(Xksi),&
            expected = [9,2],&
            msg      = "Gauss points shape (2D)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_gauss_legendre_2d_shape


    subroutine check_gauss_legendre_3d_size(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: Xksi(:,:), Wksi(:)

        call cad_integration%gauss_legendre([0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [0.0_rk, 1.0_rk], [1, 1, 1], Xksi=Xksi, Wksi=Wksi)

        call ut%test(ti)%check(&
            name     = "gauss_legendre_3D_size",&
            res      = size(Xksi,1),&
            expected = 8,&
            msg      = "Number of Gauss points (3D)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_gauss_legendre_3d_size


    subroutine check_ascii_vtk_export(ut, ti, directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: directory
        real(rk), parameter :: points(2, 3) = reshape([1, 4, 2, 5, 3, 6], [2, 3])
        real(rk) :: xyz(3, 2)
        integer :: unit, io, cell(3), cell_type
        character(80) :: version, title, encoding, dataset, point_header, cell_header, type_header
        logical :: valid

        call cad_topology%export_vtk(directory//'line.vtk', points, reshape([1, 2], [1, 2]), 3, encoding="ascii")
        open(newunit=unit, file=directory//'line.vtk', status="old", action="read", iostat=io)
        if (io == 0) then
            read(unit, '(a)', iostat=io) version, title, encoding, dataset, point_header
            if (io == 0) read(unit, *, iostat=io) xyz
            if (io == 0) read(unit, '(a)', iostat=io) cell_header
            if (io == 0) read(unit, *, iostat=io) cell
            if (io == 0) read(unit, '(a)', iostat=io) type_header
            if (io == 0) read(unit, *, iostat=io) cell_type
            close(unit)
        end if

        valid = io == 0
        if (valid) valid = version == "# vtk DataFile Version 2.0" .and. encoding == "ASCII" .and. &
            dataset == "DATASET UNSTRUCTURED_GRID" .and. point_header == "POINTS 2 double" .and. &
            all(xyz == transpose(points)) .and. cell_header == "CELLS 1 3" .and. all(cell == [2, 0, 1]) .and. &
            type_header == "CELL_TYPES 1" .and. cell_type == 3
        call ut%test(ti)%check(name="ASCII VTK line coordinates, indexing and cell type", &
            group="core_export", res=valid, expected=.true.)
        ti = ti + 1
    end subroutine check_ascii_vtk_export


    subroutine check_uniform_linspace(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call ut%test(ti)%check(&
            name     = "linspace_uniform",&
            res      = cad_grid%linspace(0.0_rk, 1.0_rk, 5),&
            expected = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk],&
            msg      = "Uniform linspace from 0 to 1",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_uniform_linspace


    subroutine check_kron3_product(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: K3(:), K2(:), K1(:), out(:)

        K1 = [1.0_rk, 2.0_rk]
        K2 = [3.0_rk]
        K3 = [4.0_rk, 5.0_rk]
        out = algebra%kron(K1, K2, K3)

        call ut%test(ti)%check(&
            name     = "kron3_product",&
            res      = out,&
            expected = [12.0_rk, 15.0_rk, 24.0_rk, 30.0_rk],&
            msg      = "kron3 result values",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron3_product


    subroutine check_curve_cells_c0(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn1D(:,:)

        conn1D = cad_grid%cells_c0(5, 2)

        call ut%test(ti)%check(&
            name     = "elemConn_C0_L",&
            res      = conn1D,&
            expected = reshape([1,3,2,4,3,5], [2,3]),&
            msg      = "Linear C0 connectivity",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_curve_cells_c0


    subroutine check_curve_cells_cn(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn1D(:,:)

        call cad_grid%cells_cn(5, 2, [0.0_rk, 0.5_rk, 1.0_rk], [3,1,3], conn1D)

        call ut%test(ti)%check(&
            name     = "elemConn_Cn_L",&
            res      = conn1D,&
            expected = reshape([1,2,2,3,3,4], [2,3]),&
            msg      = "Linear Cn connectivity",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_curve_cells_cn


    subroutine check_surface_cells_c0(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn2D(:,:)

        conn2D = cad_grid%cells_c0(5, 5, 2, 2)

        call ut%test(ti)%check(&
            name     = "elemConn_C0_S",&
            res      = shape(conn2D),&
            expected = [4,9],&
            msg      = "Surface C0 connectivity shape",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_surface_cells_c0


    subroutine check_surface_cells_cn(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn2D(:,:)

        call cad_grid%cells_cn(5, 5, 2, 2, [0.0_rk, 0.5_rk, 1.0_rk], [0.0_rk, 0.5_rk, 1.0_rk], &
            [3,1,3], [3,1,3], conn2D)

        call ut%test(ti)%check(&
            name     = "elemConn_Cn_S",&
            res      = shape(conn2D),&
            expected = [4,9],&
            msg      = "Surface Cn connectivity shape",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_surface_cells_cn


    subroutine check_volume_cells_c0(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn3D(:,:)

        conn3D = cad_grid%cells_c0(5, 5, 5, 2, 2, 2)

        call ut%test(ti)%check(&
            name     = "elemConn_C0_V",&
            res      = shape(conn3D),&
            expected = [8,27],&
            msg      = "Volume C0 connectivity shape",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_volume_cells_c0


    subroutine check_volume_cells_cn(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn3D(:,:)

        call cad_grid%cells_cn(5, 5, 5, 2, 2, 2, &
            [0.0_rk, 0.5_rk, 1.0_rk], &
            [0.0_rk, 0.5_rk, 1.0_rk], &
            [0.0_rk, 0.5_rk, 1.0_rk], &
            [3,1,3], [3,1,3], [3,1,3], conn3D)

        call ut%test(ti)%check(&
            name     = "elemConn_Cn_V",&
            res      = shape(conn3D),&
            expected = [8,27],&
            msg      = "Volume Cn connectivity shape",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_volume_cells_cn


    subroutine check_inv_3x3(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A2(:,:), A_inv(:,:)

        allocate(A2(3,3))
        A2 = reshape([1.0_rk, 2.0_rk, 3.0_rk, &
            0.0_rk, 1.0_rk, 4.0_rk, &
            5.0_rk, 6.0_rk, 0.0_rk], [3,3])
        A_inv = algebra%inverse(A2)

        call ut%test(ti)%check(&
            name     = "inv_3x3",&
            res      = matmul(A2, A_inv),&
            expected = algebra%identity(3),&
            msg      = "A . inv(A) = I for 3x3",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_inv_3x3


    subroutine check_inv_rectangular_3x2(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A2(:,:), A_inv(:,:)

        allocate(A2(3,2))
        A2 = reshape([1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk], [3,2])
        A_inv = algebra%inverse(A2)

        call ut%test(ti)%check(&
            name     = "inv_rectangular_3x2",&
            res      = matmul(A_inv, A2),&
            expected = algebra%identity(2),&
            msg      = "inv(A) . A = I for 3x2",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_inv_rectangular_3x2


    subroutine check_inv_rectangular_2x3(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A2(:,:), A_inv(:,:)

        allocate(A2(2,3))
        A2 = reshape([1.0_rk, 4.0_rk, 2.0_rk, 5.0_rk, 3.0_rk, 6.0_rk], [2,3])
        A_inv = algebra%inverse(A2)

        call ut%test(ti)%check(&
            name     = "inv_rectangular_2x3",&
            res      = matmul(A2, A_inv),&
            expected = algebra%identity(2),&
            msg      = "A . inv(A) = I for 2x3",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_inv_rectangular_2x3


    subroutine check_inv_identity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A2(:,:), A_inv(:,:)

        allocate(A2(4,4))
        A2 = algebra%identity(4)
        A_inv = algebra%inverse(A2)

        call ut%test(ti)%check(&
            name     = "inv_identity",&
            res      = A_inv,&
            expected = A2,&
            msg      = "inv(I) = I",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "inv_rectangular_2x3_proj",&
            res      = matmul(A_inv, A2),&
            expected = transpose(matmul(A_inv, A2)),&
            msg      = "inv(A) . A is symmetric projection (2x3)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_inv_identity


    subroutine check_kron_eye_block_diag(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: R(:,:)
        real(rk), allocatable :: A2(:,:)

        allocate(A2(2,2))
        A2 = reshape([1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk],[2,2])
        R = algebra%kron_eye(A2, 2)

        call ut%test(ti)%check(&
            name     = "kron_eye_block_diag",&
            res      = R,&
            expected = reshape([ 1.0_rk,0.0_rk,2.0_rk,0.0_rk, 0.0_rk,1.0_rk,0.0_rk,2.0_rk, 3.0_rk,0.0_rk,4.0_rk,0.0_rk,&
                0.0_rk,3.0_rk,0.0_rk,4.0_rk], [4,4]),&
            msg      = "Kronecker with identity blocks",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron_eye_block_diag


    subroutine check_kronecker_vector_order(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: u2(:), v2(:), w2(:)

        u2 = [-1.0_rk, 0.0_rk, 2.0_rk]
        v2 = [ 5.0_rk, -3.0_rk]
        w2 = algebra%kron(u2, v2)

        call ut%test(ti)%check(&
            name     = "kronecker_vector_order",&
            res      = w2,&
            expected = [-5.0_rk, 3.0_rk, 0.0_rk, 0.0_rk, 10.0_rk, -6.0_rk],&
            msg      = "kron(u,v) concatenates u(i)*v blocks",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "kron_t1_t1_size",&
            res      = size(w2),&
            expected = size(u2)*size(v2),&
            msg      = "Length of kron(u,v)",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "kron_t1_t1_noncommutative",&
            res      = maxval(abs(w2 - algebra%kron(v2, u2))) <= 16.0_rk*epsilon(1.0_rk),&
            expected = .false.,&
            msg      = "kron(u,v) /= kron(v,u) for vectors",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kronecker_vector_order


    subroutine check_kron3_values_mixed(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: u2(:), v2(:)
        real(rk), allocatable :: K3(:), out(:)

        u2 = [-1.0_rk, 2.0_rk]
        v2 = [0.0_rk, 3.0_rk]
        K3 = [-2.0_rk]
        out = algebra%kron(u2, v2, K3)

        call ut%test(ti)%check(&
            name     = "kron3_values_mixed",&
            res      = out,&
            expected = [0.0_rk, 6.0_rk, 0.0_rk, -12.0_rk],&
            msg      = "ordering: (u1*v1*w1, u1*v2*w1, u2*v1*w1, u2*v2*w1)",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "kron3_size",&
            res      = size(out),&
            expected = size(u2) * size(v2) * size(K3),&
            msg      = "length of kron3 output",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron3_values_mixed


    subroutine check_kron3_associativity_vec(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: u2(:), v2(:), w2(:)
        real(rk), allocatable :: A(:)
        real(rk), allocatable :: K3(:), out(:)

        u2 = [1.0_rk, 2.0_rk]
        v2 = [3.0_rk, 4.0_rk]
        K3 = [5.0_rk]
        out = algebra%kron(u2, v2, K3)
        w2  = algebra%kron(v2, K3)
        A   = algebra%kron(u2, w2)

        call ut%test(ti)%check(&
            name     = "kron3_associativity_vec",&
            res      = all(abs(out - A) <= epsilon(0.0_rk)),&
            expected = .true.,&
            msg      = "kron3 equals kron(u, kron(v,w))",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron3_associativity_vec


    subroutine check_kron3_values_ordering(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: u2(:), v2(:)
        real(rk), allocatable :: K3(:), out(:)

        u2 = [2.0_rk, -1.0_rk]
        v2 = [7.0_rk]
        K3 = [1.0_rk, 0.0_rk, -2.0_rk]
        out = algebra%kron(u2, v2, K3)

        call ut%test(ti)%check(&
            name     = "kron3_values_ordering",&
            res      = out,&
            expected = [14.0_rk, 0.0_rk, -28.0_rk, -7.0_rk, 0.0_rk, 14.0_rk],&
            msg      = "iterate i (u), then j (v), then k (w)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron3_values_ordering


    subroutine check_kron3_noncommutative(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: u2(:), v2(:)
        real(rk), allocatable :: K3(:)

        u2 = [1.0_rk, 2.0_rk]
        v2 = [3.0_rk, 4.0_rk]
        K3 = [5.0_rk]

        call ut%test(ti)%check(&
            name     = "kron3_noncommutative",&
            res      = maxval(abs(algebra%kron(u2, v2, K3) - algebra%kron(v2, u2, K3))) <= 16.0_rk*epsilon(1.0_rk),&
            expected = .false.,&
            msg      = "kron3(u,v,w) /= kron3(v,u,w)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_kron3_noncommutative


    subroutine check_valid_knot_vector_nonopen(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)

        degree = 2
        nc = 4
        knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_nonopen",&
            res      = splines%valid_knot_vector(knot, nc, degree),&
            expected = .true.,&
            msg      = "Unclamped uniform knot vector should be valid",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "active_knots_nonopen",&
            res      = splines%active_knots(knot, nc, degree),&
            expected = [2.0_rk, 3.0_rk, 4.0_rk],&
            msg      = "Active knots should exclude inactive end spans",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "active_knot_multiplicity_nonopen",&
            res      = splines%active_knot_multiplicity(knot, nc, degree),&
            expected = [1, 1, 1],&
            msg      = "Active_knot_multiplicity_nonopen is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "active_knot_bounds_nonopen",&
            res      = [splines%knot_start(knot, nc, degree), splines%knot_end(knot, nc, degree)],&
            expected = [2.0_rk, 4.0_rk],&
            msg      = "Active parameter domain should use knot(p+1):knot(nc+1)",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_valid_knot_vector_nonopen


    subroutine check_basis_nonopen_sum(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)
        real(rk) :: B4(4)

        degree = 2
        nc = 4
        knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        B4 = splines%bspline(2.5_rk, knot, nc, degree)

        call ut%test(ti)%check(&
            name     = "basis_nonopen_sum",&
            res      = sum(B4),&
            expected = 1.0_rk,&
            msg      = "Unclamped basis should partition unity inside active domain",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_nonopen_sum


    subroutine check_basis_nonopen_inactive_span(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)
        real(rk) :: B4(4)

        degree = 2
        nc = 4
        knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        B4 = splines%bspline(1.5_rk, knot, nc, degree)

        call ut%test(ti)%check(&
            name     = "basis_nonopen_inactive_span",&
            res      = sum(B4),&
            expected = 0.0_rk,&
            msg      = "Unclamped basis should be zero outside active domain",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "compute_multiplicity_large_scaled",&
            res      = splines%multiplicity([1.0e6_rk, 1.0e6_rk + 8.0_rk*epsilon(1.0_rk)*1.0e6_rk, 2.0e6_rk, 2.0e6_rk]),&
            expected = [1, 1, 2],&
            msg      = "Distinct representable knots must remain topologically distinct",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "compute_multiplicity_value_large_scaled",&
            res      = splines%multiplicity([1.0e6_rk, 1.0e6_rk + 8.0_rk*epsilon(1.0_rk)*1.0e6_rk, 2.0e6_rk, 2.0e6_rk], 1.0e6_rk),&
            expected = 1,&
            msg      = "Multiplicity at a value must use exact knot topology",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "unique_real_large_scaled",&
            res      = algebra%unique([1.0e6_rk, 1.0e6_rk + 8.0_rk*epsilon(1.0_rk)*1.0e6_rk, 2.0e6_rk]),&
            expected = [1.0e6_rk, 2.0e6_rk],&
            msg      = "Unique real tolerance should scale with value magnitude",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_nonopen_inactive_span


    subroutine check_fill_uniform_range(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xu(5)

        call cad_grid%fill_uniform(-1.0_rk, 1.0_rk, Xu)

        call ut%test(ti)%check(&
            name     = "fill_uniform_range",&
            res      = Xu,&
            expected = [-1.0_rk, -0.5_rk, 0.0_rk, 0.5_rk, 1.0_rk],&
            msg      = "Uniform fill should include both end points",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_fill_uniform_range


    subroutine check_fill_uniform_single(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xu_single(1)

        call cad_grid%fill_uniform(7.0_rk, 9.0_rk, Xu_single)

        call ut%test(ti)%check(&
            name     = "fill_uniform_single",&
            res      = Xu_single,&
            expected = [7.0_rk],&
            msg      = "Single-value fill should return the lower bound",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_fill_uniform_single


    subroutine check_boundary_index_2d_umax(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_index([3, 2], 2, .false., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_index_2d_umax",&
            res      = idx1,&
            expected = [3, 6],&
            msg      = "2D u_max boundary indices",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_2d_umax


    subroutine check_boundary_index_3d_wmax(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_index([2, 2, 2], 6, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_index_3d_wmax",&
            res      = idx2,&
            expected = [5, 6, 7, 8],&
            msg      = "3D w_max boundary indices",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_rejects_decreasing",&
            res      = splines%valid_knot_vector([0.0_rk, 1.0_rk, 0.5_rk, 1.0_rk], 2, 1),&
            expected = .false.,&
            msg      = "Knot vectors must be nondecreasing",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_3d_wmax


    subroutine check_infer_knot_shape_2d(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: degree2(2)
        integer :: nc2(2)
        logical :: ok

        call splines%infer_knot_shape([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            4, degree2, nc2, ok)

        call ut%test(ti)%check(&
            name     = "infer_knot_shape_2d",&
            res      = merge(1, 0, ok .and. all(degree2 == [1, 1]) .and. all(nc2 == [2, 2])),&
            expected = 1,&
            msg      = "2D knot shape inference failed",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_infer_knot_shape_2d


    subroutine check_infer_knot_shape_3d(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: degree3(3)
        integer :: nc3(3)
        logical :: ok

        call splines%infer_knot_shape([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], &
            [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], 8, degree3, nc3, ok)

        call ut%test(ti)%check(&
            name     = "infer_knot_shape_3d",&
            res      = merge(1, 0, ok .and. all(degree3 == [1, 1, 1]) .and. all(nc3 == [2, 2, 2])),&
            expected = 1,&
            msg      = "3D knot shape inference failed",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_infer_knot_shape_3d


    subroutine check_disjoint_set_map(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: dsu_map(:)
        integer :: parent(6)
        integer :: k

        parent = [(k, k = 1, 6)]
        call cad_topology%disjoint_set_union(parent, 1, 3)
        call cad_topology%disjoint_set_union(parent, 2, 4)
        call cad_topology%disjoint_set_union(parent, 3, 5)
        call cad_topology%disjoint_set_map(parent, dsu_map)

        call ut%test(ti)%check(&
            name     = "disjoint_set_map",&
            res      = dsu_map,&
            expected = [1, 2, 1, 2, 1, 3],&
            msg      = "Disjoint-set compression/map failed",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_disjoint_set_map


    subroutine check_boundary_index_2d_reverse(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_index([3, 2], 4, .true., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_index_2d_reverse",&
            res      = idx1,&
            expected = [6, 5, 4],&
            msg      = "2D reversed boundary indices",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_2d_reverse


    subroutine check_boundary_index_3d_swap_flip_reverse(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_index([2, 3, 2], 2, .true., .true., [.true., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_index_3d_swap_flip_reverse",&
            res      = idx2,&
            expected = [8, 2, 10, 4, 12, 6],&
            msg      = "3D swapped/flipped/reversed boundary indices",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "eye_identity",&
            res      = algebra%identity(3),&
            expected = reshape([1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk], [3, 3]),&
            msg      = "Identity matrix construction failed",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_3d_swap_flip_reverse


    subroutine check_solve_spd_banded_tridiagonal(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)
        real(rk), allocatable :: Xband(:,:)
        real(rk) :: A_band(0:1,3), B_rhs(3,1)

        degree = 2
        nc = 4
        knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        A_band(0,:) = [2.0_rk, 2.0_rk, 2.0_rk]
        A_band(1,:) = [-1.0_rk, -1.0_rk, 0.0_rk]
        B_rhs(:,1) = [1.0_rk, 0.0_rk, 1.0_rk]
        Xband = algebra%solve_spd_banded(A_band, B_rhs)

        call ut%test(ti)%check(&
            name     = "solve_spd_banded_tridiagonal",&
            res      = Xband(:,1),&
            expected = [1.0_rk, 1.0_rk, 1.0_rk],&
            msg      = "Banded SPD solver failed on tridiagonal system",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_rejects_overfull_run",&
            res      = splines%valid_knot_vector([0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk], 2, 1),&
            expected = .false.,&
            msg      = "Knot multiplicity larger than degree+1 should be invalid",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "knot_start_end_clamped",&
            res      = [splines%knot_start([0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], 2, 1), splines%knot_end([0.0_rk, 0.0_rk, 1.0_rk, &
            1.0_rk], 2, 1)],&
            expected = [0.0_rk, 1.0_rk],&
            msg      = "Clamped active knot bounds failed",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "active_span_count_nonopen",&
            res      = splines%active_span_count(knot, nc, degree),&
            expected = 2,&
            msg      = "Active_span_count_nonopen is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "active_knot_multiplicity_clamped",&
            res      = splines%active_knot_multiplicity([0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk], 5, 2),&
            expected = [3, 2, 3],&
            msg      = "Active multiplicity should count sorted knot runs in one pass",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "repelem_rejects_negative_count",&
            res      = size(algebra%repelem([1.0_rk], [-1])),&
            expected = 0,&
            msg      = "Negative repetition counts must not form an invalid result shape",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "compute_knot_vector_rejects_negative_repetition",&
            res      = size(splines%knot_vector([0.0_rk, 1.0_rk], 1, [2, 2])),&
            expected = 0,&
            msg      = "Compute_knot_vector_rejects_negative_repetition is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_solve_spd_banded_tridiagonal


    subroutine check_infer_knot_shape_2d_rejects_empty_knot(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer :: degree2(2)
        integer :: nc2(2)
        logical :: ok
        real(rk), allocatable :: empty(:)

        allocate(empty(0), source=0.0_rk)
        call splines%infer_knot_shape(empty, [0.0_rk, 0.0_rk], 0, degree2, nc2, ok)

        call ut%test(ti)%check(&
            name     = "infer_knot_shape_2d_rejects_empty_knot",&
            res      = ok,&
            expected = .false.,&
            msg      = "Infer_knot_shape_2d_rejects_empty_knot is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_infer_knot_shape_2d_rejects_empty_knot


    subroutine check_infer_knot_shape_3d_rejects_empty_knot(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: degree3(3)
        integer :: nc3(3)
        logical :: ok
        real(rk), allocatable :: empty(:)

        allocate(empty(0), source=0.0_rk)
        call splines%infer_knot_shape(empty, [0.0_rk, 0.0_rk], [0.0_rk, 0.0_rk], 0, degree3, nc3, ok)

        call ut%test(ti)%check(&
            name     = "infer_knot_shape_3d_rejects_empty_knot",&
            res      = ok,&
            expected = .false.,&
            msg      = "Infer_knot_shape_3d_rejects_empty_knot is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_infer_knot_shape_3d_rejects_empty_knot


    subroutine check_valid_knot_vector_rejects_nan(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_rejects_nan",&
            res      = splines%valid_knot_vector([0.0_rk, ieee_value(1.0_rk, ieee_quiet_nan), 1.0_rk, 1.0_rk], 2, 1),&
            expected = .false.,&
            msg      = "Valid_knot_vector_rejects_nan is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_rejects_infinity",&
            res      = splines%valid_knot_vector([0.0_rk, ieee_value(1.0_rk, ieee_positive_inf), 1.0_rk, 1.0_rk], 2, 1),&
            expected = .false.,&
            msg      = "Valid_knot_vector_rejects_infinity is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_valid_knot_vector_rejects_nan


    subroutine check_basis_derivative_order_above_degree(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)
        real(rk) :: B4(4)

        degree = 2
        nc = 4
        knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        call splines%derivative(2.5_rk, knot, nc, degree, degree + 1, B4)

        call ut%test(ti)%check(&
            name     = "basis_derivative_order_above_degree",&
            res      = B4,&
            expected = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk],&
            msg      = "Basis_derivative_order_above_degree is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_derivative_order_above_degree


    subroutine check_valid_knot_vector_tiny_scale(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)

        degree = 2
        nc = 4
        knot = 1.0e-20_rk*[0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 2.0_rk, 2.0_rk]

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_tiny_scale",&
            res      = splines%valid_knot_vector(knot, nc, degree),&
            expected = .true.,&
            msg      = "Valid_knot_vector_tiny_scale is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_valid_knot_vector_tiny_scale


    subroutine check_basis_tiny_scale_partition(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)
        real(rk) :: B4(4)

        degree = 2
        nc = 4
        knot = 1.0e-20_rk*[0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 2.0_rk, 2.0_rk]

        B4 = splines%bspline(0.5e-20_rk, knot, nc, degree)

        call ut%test(ti)%check(&
            name     = "basis_tiny_scale_partition",&
            res      = sum(B4),&
            expected = 1.0_rk,&
            tol      = 1.0e-12_rk,&
            msg      = "Basis_tiny_scale_partition is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_tiny_scale_partition


    subroutine check_basis_rejects_short_knot_vector(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: B4(4)

        degree = 2
        nc = 4
        B4 = splines%bspline(0.5_rk, [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], nc, degree)

        call ut%test(ti)%check(&
            name     = "basis_rejects_short_knot_vector",&
            res      = B4,&
            expected = [0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk],&
            msg      = "Basis_rejects_short_knot_vector is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "findspan_rejects_short_knot_vector",&
            res      = splines%find_span(nc - 1, degree, 0.5_rk, [0.0_rk, 0.0_rk, 1.0_rk]),&
            expected = 0,&
            msg      = "Findspan_rejects_short_knot_vector is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "findspan_rejects_short_degree_zero_knot_vector",&
            res      = splines%find_span(1, 0, 0.5_rk, [0.0_rk, 1.0_rk]),&
            expected = 0,&
            msg      = "Degree-zero span search still needs knot(n+2) to be present",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "basis_rejects_degree_not_less_than_nc",&
            res      = splines%bspline(0.5_rk, [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], 2, 2),&
            expected = [0.0_rk, 0.0_rk],&
            msg      = "B-spline basis should reject invalid spaces with degree >= nc",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_rejects_short_knot_vector


    subroutine check_elemconn_cn_nonopen_actual_multiplicity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer :: nc, degree
        real(rk) :: knot(7)
        integer, allocatable :: conn1D(:,:)

        degree = 2
        nc = 4
        knot = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk]
        call cad_grid%cells_cn(nc, degree, splines%active_knots(knot, nc, degree), splines%active_knot_multiplicity(knot, nc, &
            degree), conn1D)

        call ut%test(ti)%check(&
            name     = "elemConn_Cn_nonopen_actual_multiplicity",&
            res      = conn1D,&
            expected = reshape([1,2,2,3,3,4], [2,3]),&
            msg      = "ElemConn_Cn_nonopen_actual_multiplicity is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "linspace_rejects_nonpositive_count",&
            res      = size(cad_grid%linspace(0.0_rk, 1.0_rk, 0)),&
            expected = 0,&
            msg      = "Linspace_rejects_nonpositive_count is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "elemConn_C0_rejects_invalid_degree",&
            res      = shape(cad_grid%cells_c0(4, 0)),&
            expected = [0, 0],&
            msg      = "ElemConn_C0_rejects_invalid_degree is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_elemconn_cn_nonopen_actual_multiplicity


    subroutine check_elemconn_cn_rejects_invalid_node_count(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: conn1D(:,:)

        call cad_grid%cells_cn(0, 2, [0.0_rk, 1.0_rk], [1], conn1D)

        call ut%test(ti)%check(&
            name     = "elemConn_Cn_rejects_invalid_node_count",&
            res      = shape(conn1D),&
            expected = [0, 0],&
            msg      = "ElemConn_Cn_rejects_invalid_node_count is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_elemconn_cn_rejects_invalid_node_count


    subroutine check_sparse_left_matmul_values(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: R(:,:)

        call algebra%sparse_left_matmul(reshape([1.0_rk, 0.0_rk, 0.0_rk, 2.0_rk, 3.0_rk, 0.0_rk], [2, 3]), &
            reshape([4.0_rk, 5.0_rk, 6.0_rk, 7.0_rk, 8.0_rk, 9.0_rk], [3, 2]), R)

        call ut%test(ti)%check(&
            name     = "sparse_left_matmul_values",&
            res      = R,&
            expected = reshape([22.0_rk, 10.0_rk, 34.0_rk, 16.0_rk], [2, 2]),&
            msg      = "Sparse_left_matmul_values is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_sparse_left_matmul_values


    subroutine check_sparse_left_matmul_rejects_shape_mismatch(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: R(:,:)

        call algebra%sparse_left_matmul(reshape([1.0_rk, 2.0_rk], [1, 2]), reshape([1.0_rk], [1, 1]), R)

        call ut%test(ti)%check(&
            name     = "sparse_left_matmul_rejects_shape_mismatch",&
            res      = shape(R),&
            expected = [0, 0],&
            msg      = "Sparse_left_matmul_rejects_shape_mismatch is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_sparse_left_matmul_rejects_shape_mismatch


    subroutine check_basis_repeated_active_start_sum(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: B5(5)
        real(rk), allocatable :: knot_in(:)

        allocate(knot_in(8))
        knot_in = [0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk]

        B5 = splines%bspline(1.0_rk, knot_in, 5, 2)

        call ut%test(ti)%check(&
            name     = "basis_repeated_active_start_sum",&
            res      = sum(B5),&
            expected = 1.0_rk,&
            msg      = "Basis_repeated_active_start_sum is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_repeated_active_start_sum


    subroutine check_basis_repeated_active_start_derivative_sum(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: dB5(5)
        real(rk), allocatable :: knot_in(:)

        allocate(knot_in(8))
        knot_in = [0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk]
        call splines%derivative(1.0_rk, knot_in, 5, 2, 1, dB5)

        call ut%test(ti)%check(&
            name     = "basis_repeated_active_start_derivative_sum",&
            res      = sum(dB5),&
            expected = 0.0_rk,&
            msg      = "Basis_repeated_active_start_derivative_sum is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "det_unsupported_shape_returns_nan",&
            res      = merge(1, 0, ieee_is_nan(algebra%determinant(reshape([1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk], [2, &
            3])))),&
            expected = 1,&
            msg      = "Unsupported determinant shapes should not terminate",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_repeated_active_start_derivative_sum


    subroutine check_inv_singular_returns_empty(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A_inv(:,:)

        A_inv = algebra%inverse(reshape([1.0_rk, 2.0_rk, 2.0_rk, 4.0_rk], [2, 2]))

        call ut%test(ti)%check(&
            name     = "inv_singular_returns_empty",&
            res      = shape(A_inv),&
            expected = [0, 0],&
            msg      = "Inv_singular_returns_empty is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_inv_singular_returns_empty


    subroutine check_solve_nonsquare_returns_empty(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A_inv(:,:)

        A_inv = algebra%solve(reshape([1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk, 5.0_rk, 6.0_rk], [2, 3]), &
            reshape([1.0_rk, 2.0_rk], [2, 1]))

        call ut%test(ti)%check(&
            name     = "solve_nonsquare_returns_empty",&
            res      = shape(A_inv),&
            expected = [0, 0],&
            msg      = "Invalid solve shapes should not terminate",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_solve_nonsquare_returns_empty


    subroutine check_solve_singular_returns_empty(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: A_inv(:,:)

        A_inv = algebra%solve(reshape([1.0_rk, 2.0_rk, 2.0_rk, 4.0_rk], [2, 2]), reshape([1.0_rk, 2.0_rk], [2, 1]))

        call ut%test(ti)%check(&
            name     = "solve_singular_returns_empty",&
            res      = shape(A_inv),&
            expected = [0, 0],&
            msg      = "Solve_singular_returns_empty is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_solve_singular_returns_empty


    subroutine check_solve_spd_banded_mismatch_returns_empty(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: Xband(:,:)
        real(rk) :: A_band(0:1,3)

        A_band = 0.0_rk
        Xband = algebra%solve_spd_banded(A_band, reshape([1.0_rk, 2.0_rk], [2, 1]))

        call ut%test(ti)%check(&
            name     = "solve_spd_banded_mismatch_returns_empty",&
            res      = shape(Xband),&
            expected = [0, 0],&
            msg      = "Invalid banded solve shapes should not terminate",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_solve_spd_banded_mismatch_returns_empty


    subroutine check_solve_spd_banded_non_spd_returns_empty(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: Xband(:,:)
        real(rk) :: A_band(0:1,3), B_rhs(3,1)

        A_band = 0.0_rk
        A_band(0,:) = [0.0_rk, 0.0_rk, 1.0_rk]
        A_band(1,:) = [1.0_rk, 0.0_rk, 0.0_rk]
        B_rhs(:,1) = [1.0_rk, 2.0_rk, 3.0_rk]
        Xband = algebra%solve_spd_banded(A_band, B_rhs)

        call ut%test(ti)%check(&
            name     = "solve_spd_banded_non_spd_returns_empty",&
            res      = shape(Xband),&
            expected = [0, 0],&
            msg      = "Solve_spd_banded_non_spd_returns_empty is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_solve_spd_banded_non_spd_returns_empty


    subroutine check_gauss_invalid_interval_returns_nan_points(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: X1(:)
        real(rk), allocatable :: Wksi(:)

        call cad_integration%gauss_legendre([1.0_rk, 0.0_rk], 1, X1, Wksi)

        call ut%test(ti)%check(&
            name     = "gauss_invalid_interval_returns_nan_points",&
            res      = merge(1, 0, ieee_is_nan(X1(1))),&
            expected = 1,&
            msg      = "Invalid quadrature intervals should not terminate",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "gauss_invalid_interval_returns_nan_weights",&
            res      = merge(1, 0, ieee_is_nan(Wksi(1))),&
            expected = 1,&
            msg      = "Invalid quadrature intervals should set NaN weights",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_gauss_invalid_interval_returns_nan_points


    subroutine check_vtk_input_validation(ut, ti, output_dir)
        use forcad_core, only: surface_t => surface
        character(*), intent(in) :: output_dir
        type(surface_t) :: space
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(diagnostic) :: status
        real(rk), parameter :: points(2,2)=reshape([0.0_rk,1.0_rk,0.0_rk,1.0_rk],[2,2])
        integer, parameter :: line(1,2)=reshape([1,2],[1,2])
        character(:),allocatable :: filename
        logical :: correct,exists
        integer :: file_unit

        filename=output_dir//"test_invalid_export.vtk"
        call cad_topology%export_vtk(filename,points,line,3,encoding="invalid",err=status)
        correct=status%has_error().and.status%get_code()==1706.and.status%get_category()=="exchange".and. &
            status%get_location()=="export_vtk".and.status%get_message()=="The VTK encoding is unknown.".and. &
            status%get_suggestion()=="Choose ASCII or BINARY."
        call cad_topology%export_vtk(filename,points,line+1,3,err=status)
        inquire(file=filename,exist=exists)
        correct=correct.and.status%get_code()==1708.and..not.exists
        call space%export_parameters(filename,err=status)
        correct=correct.and.status%get_code()==1160
        call space%define(degree=[1,1],breaks_u=[0.0_rk,1.0_rk],continuity_u=[-1,-1], &
            breaks_v=[0.0_rk,1.0_rk],continuity_v=[-1,-1])
        call space%export_parameters(filename,err=status)
        inquire(file=filename,exist=exists)
        correct=correct.and.status%ok.and.exists
        if(exists)then
            open(newunit=file_unit,file=filename,status="old")
            close(file_unit,status="delete")
        end if
        call ut%test(ti)%check(name="Invalid VTK input opens no file and permits retry", &
            res=correct,expected=.true.,group="core_numerics")
        ti=ti+1
    end subroutine check_vtk_input_validation


    subroutine check_valid_knot_vector_translated_tight(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: knot_in(:)

        knot_in = [&
            1.0e6_rk,&
            1.0e6_rk,&
            1.0e6_rk,&
            1.0e6_rk + 16.0_rk*spacing(1.0e6_rk),&
            1.0e6_rk + 32.0_rk*spacing(1.0e6_rk),&
            1.0e6_rk + 32.0_rk*spacing(1.0e6_rk),&
            1.0e6_rk + 32.0_rk*spacing(1.0e6_rk)]

        call ut%test(ti)%check(&
            name     = "valid_knot_vector_translated_tight",&
            res      = splines%valid_knot_vector(knot_in, 4, 2),&
            expected = .true.,&
            msg      = "Translation must not collapse representable knot spans",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "active_span_count_translated_tight",&
            res      = splines%active_span_count(knot_in, 4, 2),&
            expected = 2,&
            msg      = "Both representable translated spans must remain active",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_valid_knot_vector_translated_tight


    subroutine check_basis_sum_translated_tight(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: B4(4)
        real(rk), allocatable :: knot_in(:)

        knot_in = [&
            1.0e6_rk,&
            1.0e6_rk,&
            1.0e6_rk,&
            1.0e6_rk + 16.0_rk*spacing(1.0e6_rk),&
            1.0e6_rk + 32.0_rk*spacing(1.0e6_rk),&
            1.0e6_rk + 32.0_rk*spacing(1.0e6_rk),&
            1.0e6_rk + 32.0_rk*spacing(1.0e6_rk)]

        B4 = splines%bspline(1.0e6_rk + 8.0_rk*spacing(1.0e6_rk), knot_in, 4, 2)

        call ut%test(ti)%check(&
            name     = "basis_sum_translated_tight",&
            res      = sum(B4),&
            expected = 1.0_rk,&
            tol      = 64.0_rk*epsilon(1.0_rk),&
            msg      = "Tight translated basis must retain partition of unity",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_sum_translated_tight


    subroutine check_basis_all_derivatives_partition(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: knot_in(:)
        real(rk) :: ders_all(0:6,0:5), derivative_sums(0:6), cubic_derivatives(0:6), cubic_coeff(0:5)
        integer :: first_active
        integer :: derivative_order
        integer :: point

        allocate(knot_in(12))
        knot_in(1:6) = 0.0_rk
        knot_in(7:12) = 1.0_rk
        call splines%active_derivatives(&
            Xt     = 0.3_rk,&
            knot   = knot_in,&
            nc     = 6,&
            degree = 5,&
            nder   = 6,&
            first  = first_active,&
            ders   = ders_all)

        cubic_coeff = [0.0_rk, 0.0_rk, 0.0_rk, 0.1_rk, 0.4_rk, 1.0_rk]
        derivative_sums = 0.0_rk
        cubic_derivatives = 0.0_rk
        do derivative_order = 0, 6
            do point = 0, 5
                derivative_sums(derivative_order) = derivative_sums(derivative_order) + ders_all(derivative_order,point)
                cubic_derivatives(derivative_order) = cubic_derivatives(derivative_order) + &
                    ders_all(derivative_order,point)*cubic_coeff(point)
            end do
        end do

        call ut%test(ti)%check(&
            name     = "basis_all_derivatives_partition",&
            res      = derivative_sums,&
            expected = [1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk],&
            tol      = 1024.0_rk*epsilon(1.0_rk),&
            msg      = "Basis_all_derivatives_partition is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "basis_all_derivatives_cubic_reproduction",&
            res      = cubic_derivatives,&
            expected = [0.027_rk, 0.27_rk, 1.8_rk, 6.0_rk, 0.0_rk, 0.0_rk, 0.0_rk],&
            tol      = 512.0_rk*epsilon(1.0_rk),&
            msg      = "Basis_all_derivatives_cubic_reproduction is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "basis_all_derivatives_first_active",&
            res      = first_active,&
            expected = 1,&
            msg      = "Open Bezier basis must start at the first control point",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_basis_all_derivatives_partition


    subroutine check_high_degree_elevation(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: Xt
        integer :: nc
        real(rk), allocatable :: knot_in(:), knot_out(:), Pw(:,:), Qw(:,:)
        integer :: p
        real(rk) :: sample_parameters(5), old_point(3), new_point(3), elevation_error, weight
        real(rk), allocatable :: B_old(:), B_new(:)
        integer :: point, sample, component
        logical :: ok

        p = 180
        allocate(knot_in(2*(p+1)), Pw(p+1,3))
        knot_in(1:p+1) = 0.0_rk
        knot_in(p+2:) = 1.0_rk
        do point = 1, p+1
            Xt = real(point-1,rk)/real(p,rk)
            weight = 1.0_rk + 0.2_rk*Xt
            Pw(point,1) = weight*(Xt*Xt + 0.1_rk*Xt)
            Pw(point,2) = weight*(Xt - 0.25_rk*Xt*Xt)
            Pw(point,3) = weight
        end do

        call splines%elevate_degree(degree_steps=3, knot=knot_in, degree=p, Xcw=Pw, &
            nc_new=nc, knot_new=knot_out, Xcw_new=Qw, success=ok)

        if (ok) ok = allocated(knot_out) .and. allocated(Qw) .and. nc == p + 4
        if (ok) ok = size(knot_out) == 2*nc .and. all(shape(Qw) == [nc, 3]) .and. all(ieee_is_finite(Qw))
        call ut%test(ti)%check(name="High-degree elevation returns finite controls and expected sizes", &
            group="core_numerics", res=ok, expected=.true.)
        ti = ti + 1
        if (.not. ok) return

        allocate(B_old(p+1), B_new(nc))
        sample_parameters = [0.0_rk, 0.1_rk, 0.37_rk, 0.83_rk, 1.0_rk]
        elevation_error = 0.0_rk
        do sample = 1, size(sample_parameters)
            B_old = splines%bspline(sample_parameters(sample), knot_in, p+1, p)
            B_new = splines%bspline(sample_parameters(sample), knot_out, nc, p+3)
            old_point = 0.0_rk
            new_point = 0.0_rk
            do component = 1, 3
                do point = 1, p+1
                    old_point(component) = old_point(component) + B_old(point)*Pw(point,component)
                end do
                do point = 1, nc
                    new_point(component) = new_point(component) + B_new(point)*Qw(point,component)
                end do
            end do
            elevation_error = max(elevation_error, maxval(abs(new_point-old_point))/max(1.0_rk,maxval(abs(old_point))))
        end do

        call ut%test(ti)%check(&
            name     = "High-degree elevation preserves homogeneous geometry",&
            res      = elevation_error,&
            expected = 0.0_rk,&
            tol      = 4096.0_rk*epsilon(1.0_rk),&
            msg      = "High-degree elevation must preserve homogeneous geometry",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_high_degree_elevation


    subroutine check_family_knot_validity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: family_knot(9)
        integer :: family
        do family = 1, NFAMILY
            family_knot = knot_family(:,family)

            call ut%test(ti)%check(&
                name     = trim(family_name(family))//": valid",&
                res      = splines%valid_knot_vector(family_knot, 6, 2),&
                expected = .true.,&
                msg      = "Each knot-vector family must satisfy the validity rules.",&
                group    = "core_numerics")
            ti = ti + 1
        end do

    end subroutine check_family_knot_validity


    subroutine check_family_active_domains(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: family_knot(9)
        real(rk), allocatable :: family_active(:)
        integer, allocatable :: family_multiplicity(:)
        integer :: family
        do family = 1, NFAMILY
            family_knot = knot_family(:,family)

            family_active = splines%active_knots(family_knot, 6, 2)
            family_multiplicity = splines%active_knot_multiplicity(family_knot, 6, 2)

            call ut%test(ti)%check(&
                name     = trim(family_name(family))//": active domain",&
                res      = [family_active(1), family_active(size(family_active))],&
                expected = [family_knot(3), family_knot(7)],&
                tol      = 0.0_rk,&
                msg      = "The active domain must be [U_p,U_(n+1)]",&
                group    = "core_numerics")
            ti = ti + 1
        end do

    end subroutine check_family_active_domains


    subroutine check_family_active_spans(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: family_knot(9)
        real(rk), allocatable :: family_active(:)
        integer, allocatable :: family_multiplicity(:)
        integer :: family
        do family = 1, NFAMILY
            family_knot = knot_family(:,family)

            family_active = splines%active_knots(family_knot, 6, 2)
            family_multiplicity = splines%active_knot_multiplicity(family_knot, 6, 2)

            call ut%test(ti)%check(&
                name     = trim(family_name(family))//": active spans",&
                res      = size(family_active),&
                expected = splines%active_span_count(family_knot, 6, 2) + 1,&
                msg      = "Distinct active knots must delimit every nonzero active span",&
                group    = "core_numerics")
            ti = ti + 1
        end do

    end subroutine check_family_active_spans


    subroutine check_family_knot_multiplicities(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: family_knot(9)
        real(rk), allocatable :: family_active(:)
        integer, allocatable :: family_multiplicity(:)
        integer :: family
        do family = 1, NFAMILY
            family_knot = knot_family(:,family)

            family_active = splines%active_knots(family_knot, 6, 2)
            family_multiplicity = splines%active_knot_multiplicity(family_knot, 6, 2)

            call ut%test(ti)%check(&
                name     = trim(family_name(family))//": multiplicities",&
                res      = size(family_multiplicity),&
                expected = size(family_active),&
                msg      = "Every active knot must have one reported multiplicity",&
                group    = "core_numerics")
            ti = ti + 1
        end do

    end subroutine check_family_knot_multiplicities


    subroutine check_family_basis_partition(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: FAMILY_TOL = 4096.0_rk*epsilon(1.0_rk)
        real(rk) :: family_knot(9), family_parameter, family_derivative(6)
        real(rk), allocatable :: family_active(:), family_basis(:)
        integer, allocatable :: family_multiplicity(:)
        integer :: family
        do family = 1, NFAMILY
            family_knot = knot_family(:,family)

            family_active = splines%active_knots(family_knot, 6, 2)
            family_multiplicity = splines%active_knot_multiplicity(family_knot, 6, 2)

            family_parameter = 0.5_rk*(family_active(1) + family_active(2))
            family_basis = splines%bspline(family_parameter, family_knot, 6, 2)
            call splines%derivative(&
                Xt     = family_parameter,&
                knot   = family_knot,&
                nc     = 6,&
                degree = 2,&
                nder   = 1,&
                B      = family_derivative)

            call ut%test(ti)%check(&
                name     = trim(family_name(family))//": partition",&
                res      = sum(family_basis),&
                expected = 1.0_rk,&
                tol      = FAMILY_TOL,&
                msg      = "Basis functions must form a partition of unity in an active span",&
                group    = "core_numerics")
            ti = ti + 1
        end do

    end subroutine check_family_basis_partition


    subroutine check_family_derivative_sum(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: FAMILY_TOL = 4096.0_rk*epsilon(1.0_rk)
        real(rk) :: family_knot(9), family_parameter, family_derivative(6)
        real(rk), allocatable :: family_active(:), family_basis(:)
        integer, allocatable :: family_multiplicity(:)
        integer :: family
        do family = 1, NFAMILY
            family_knot = knot_family(:,family)

            family_active = splines%active_knots(family_knot, 6, 2)
            family_multiplicity = splines%active_knot_multiplicity(family_knot, 6, 2)

            family_parameter = 0.5_rk*(family_active(1) + family_active(2))
            family_basis = splines%bspline(family_parameter, family_knot, 6, 2)
            call splines%derivative(&
                Xt     = family_parameter,&
                knot   = family_knot,&
                nc     = 6,&
                degree = 2,&
                nder   = 1,&
                B      = family_derivative)

            call ut%test(ti)%check(&
                name     = trim(family_name(family))//": derivative sum",&
                res      = sum(family_derivative),&
                expected = 0.0_rk,&
                tol      = FAMILY_TOL,&
                msg      = "First basis derivatives must sum to zero in an active span",&
                group    = "core_numerics")
            ti = ti + 1
        end do

    end subroutine check_family_derivative_sum


    subroutine check_full_break_insertion_last_index(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: map_knot(8), map_Pw(5,2)
        real(rk), allocatable :: map_knot_new(:), map_Pw_new(:,:), insertion_map(:,:)
        integer :: map_last

        map_knot = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        map_Pw = reshape([&
            0.0_rk, 0.0_rk,&
            0.2_rk, 0.5_rk,&
            0.5_rk, 0.2_rk,&
            0.8_rk, 0.7_rk,&
            1.0_rk, 1.0_rk], shape(map_Pw), order=[2,1])
        call splines%insert_knot(&
            p  = 2,&
            UP = map_knot,&
            Pw = map_Pw,&
            u  = 0.5_rk,&
            k  = 4,&
            s  = 2,&
            r  = 1,&
            nq = map_last,&
            UQ = map_knot_new,&
            Qw = map_Pw_new,&
            T  = insertion_map)

        call ut%test(ti)%check(&
            name     = "full-break insertion last index",&
            res      = map_last,&
            expected = 5,&
            msg      = "Full-break insertion last index is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "full-break insertion transformation",&
            res      = map_Pw_new,&
            expected = matmul(insertion_map, map_Pw),&
            tol      = 16.0_rk*epsilon(1.0_rk),&
            msg      = "Full-break insertion transformation is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_full_break_insertion_last_index


    subroutine check_boundary_layer_index_1d_left(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, allocatable :: idx1(:)

        call cad_topology%boundary_layer_index(7, 1, 2, .false., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_1d_left",&
            res      = idx1,&
            expected = [3],&
            msg      = "The second layer from the left boundary must use index three",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_1d_left


    subroutine check_boundary_layer_index_1d_right(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_layer_index(7, 2, 1, .true., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_1d_right",&
            res      = idx1,&
            expected = [6],&
            msg      = "The first layer from the right boundary must use index six",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_1d_right


    subroutine check_boundary_layer_index_1d_invalid_side(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_layer_index(7, 3, 0, .false., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_1d_invalid_side",&
            res      = idx1,&
            expected = [0],&
            msg      = "Boundary_layer_index_1d_invalid_side is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_1d_invalid_side


    subroutine check_map_parameter_wrapping_interior(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: periodic_knots(9) = [&
            0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,5.0_rk,6.0_rk,7.0_rk,8.0_rk]

        call ut%test(ti)%check(&
            name     = "map_parameter_wrapping_interior",&
            res      = splines%map_parameter(3.5_rk, periodic_knots, 6, 2, .true.),&
            expected = 3.5_rk,&
            tol      = 0.0_rk,&
            msg      = "An interior periodic parameter must remain unchanged",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "map_parameter_wrapping_endpoint",&
            res      = splines%map_parameter(6.0_rk, periodic_knots, 6, 2, .true.),&
            expected = 2.0_rk,&
            tol      = 0.0_rk,&
            msg      = "The periodic upper endpoint must map to the lower endpoint",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "map_parameter_wrapping_above_domain",&
            res      = splines%map_parameter(10.5_rk, periodic_knots, 6, 2, .true.),&
            expected = 2.5_rk,&
            tol      = 0.0_rk,&
            msg      = "Map_parameter_wrapping_above_domain is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "map_parameter_wrapping_below_domain",&
            res      = splines%map_parameter(-1.5_rk, periodic_knots, 6, 2, .true.),&
            expected = 2.5_rk,&
            tol      = 0.0_rk,&
            msg      = "Map_parameter_wrapping_below_domain is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "map_parameter_without_wrapping",&
            res      = splines%map_parameter(10.5_rk, periodic_knots, 6, 2, .false.),&
            expected = 10.5_rk,&
            tol      = 0.0_rk,&
            msg      = "Map_parameter_without_wrapping is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_map_parameter_wrapping_interior


    subroutine check_boundary_index_2d_vmin(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_index([3, 2], 3, .false., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_index_2d_vmin",&
            res      = idx1,&
            expected = [1, 2, 3],&
            msg      = "Boundary_index_2d_vmin is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_2d_vmin


    subroutine check_boundary_index_3d_vmin(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_index([2, 3, 2], 3, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_index_3d_vmin",&
            res      = idx2,&
            expected = [1, 2, 7, 8],&
            msg      = "The minimum-v volume face must preserve u-fast control ordering.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_3d_vmin


    subroutine check_boundary_index_3d_wmin(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_index([2, 3, 2], 5, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_index_3d_wmin",&
            res      = idx2,&
            expected = [1, 2, 3, 4, 5, 6],&
            msg      = "The minimum-w volume face must contain the first control layer.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_3d_wmin


    subroutine check_boundary_index_3d_invalid_side(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_index([2, 3, 2], 7, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_index_3d_invalid_side",&
            res      = size(idx2),&
            expected = 0,&
            msg      = "An invalid volume side must return an empty boundary index set.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_index_3d_invalid_side


    subroutine check_boundary_layer_index_2d_vmin(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_layer_index([3, 4], 3, 1, .false., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_2d_vmin",&
            res      = idx1,&
            expected = [4, 5, 6],&
            msg      = "Boundary_layer_index_2d_vmin is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_2d_vmin


    subroutine check_boundary_layer_index_2d_vmax_reverse(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx1(:)

        call cad_topology%boundary_layer_index([3, 4], 4, 1, .true., idx1)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_2d_vmax_reverse",&
            res      = idx1,&
            expected = [9, 8, 7],&
            msg      = "Boundary_layer_index_2d_vmax_reverse is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_2d_vmax_reverse


    subroutine check_boundary_layer_index_3d_vmin(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_layer_index([2, 4, 2], 3, 1, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_3d_vmin",&
            res      = idx2,&
            expected = [3, 4, 11, 12],&
            msg      = "The first interior minimum-v volume layer has incorrect indices.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_3d_vmin


    subroutine check_boundary_layer_index_3d_wmin(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_layer_index([2, 3, 3], 5, 1, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_3d_wmin",&
            res      = idx2,&
            expected = [7, 8, 9, 10, 11, 12],&
            msg      = "The first interior minimum-w volume layer has incorrect indices.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_3d_wmin


    subroutine check_boundary_layer_index_3d_invalid_side(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, allocatable :: idx2(:)

        call cad_topology%boundary_layer_index([2, 3, 3], 7, 1, .false., .false., [.false., .false.], idx2)

        call ut%test(ti)%check(&
            name     = "boundary_layer_index_3d_invalid_side",&
            res      = size(idx2),&
            expected = 0,&
            msg      = "Boundary_layer_index_3d_invalid_side is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

        call ut%test(ti)%check(&
            name     = "knot_tolerance_reversed_bounds",&
            res      = splines%knot_tolerance([0.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, 1.0_rk], 5, 1) > 0.0_rk,&
            expected = .true.,&
            msg      = "Knot tolerance must normalize reversed index bounds.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_boundary_layer_index_3d_invalid_side


    subroutine check_knot_tolerance_empty_vector(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), allocatable :: empty_knot(:)

        allocate(empty_knot(0), source=0.0_rk)

        call ut%test(ti)%check(&
            name     = "knot_tolerance_empty_vector",&
            res      = splines%knot_tolerance(empty_knot, 1, 1),&
            expected = 0.0_rk,&
            tol      = 0.0_rk,&
            msg      = "An empty knot vector must have zero comparison tolerance.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_knot_tolerance_empty_vector


    subroutine check_zero_knot_insertion_identity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: identity_knot(0:3), identity_controls(2,2)
        real(rk), allocatable :: refined_knot(:), refined_controls(:,:), refinement_map(:,:)
        integer :: last_control

        identity_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        identity_controls = reshape([0.0_rk, 1.0_rk, 0.0_rk, 2.0_rk], [2,2])
        call splines%insert_knot(&
            p  = 1,&
            UP = identity_knot,&
            Pw = identity_controls,&
            u  = 0.5_rk,&
            k  = 1,&
            s  = 0,&
            r  = 0,&
            nq = last_control,&
            UQ = refined_knot,&
            Qw = refined_controls,&
            T  = refinement_map)

        call ut%test(ti)%check(&
            name     = "zero knot insertion identity",&
            res      = last_control == 1 .and. maxval(abs(refined_knot-identity_knot)) <= tiny(1.0_rk) .and. &
                maxval(abs(refined_controls-identity_controls)) <= tiny(1.0_rk) .and. &
                maxval(abs(refinement_map-algebra%identity(2))) <= &
                tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Zero knot insertion identity is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_zero_knot_insertion_identity


    subroutine check_zero_degree_elevation_identity(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: identity_knot(0:3), identity_controls(2,2)
        real(rk), allocatable :: refined_knot(:), refined_controls(:,:), refinement_map(:,:)
        integer :: elevated_nc
        logical :: success

        identity_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        identity_controls = reshape([0.0_rk, 1.0_rk, 0.0_rk, 2.0_rk], [2,2])
        call splines%elevate_degree(&
            degree_steps        = 0,&
            knot     = identity_knot,&
            degree   = 1,&
            Xcw      = identity_controls,&
            nc_new   = elevated_nc,&
            knot_new = refined_knot,&
            Xcw_new  = refined_controls,&
            Tmap     = refinement_map,&
            success  = success)

        call ut%test(ti)%check(&
            name     = "zero degree elevation identity",&
            res      = success .and. elevated_nc == 2 .and. maxval(abs(refined_knot-identity_knot)) <= tiny(1.0_rk) .and. &
                maxval(abs(refined_controls-identity_controls)) <= tiny(1.0_rk) .and. &
                maxval(abs(refinement_map-algebra%identity(2))) <= &
                tiny(1.0_rk),&
            expected = .true.,&
            msg      = "Zero degree elevation identity is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_zero_degree_elevation_identity


    subroutine check_negative_degree_elevation_diagnostic(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: identity_knot(0:3), identity_controls(2,2)
        real(rk), allocatable :: refined_knot(:), refined_controls(:,:), refinement_map(:,:)
        integer :: elevated_nc
        logical :: success

        identity_knot = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        identity_controls = reshape([0.0_rk, 1.0_rk, 0.0_rk, 2.0_rk], [2,2])
        call splines%elevate_degree(&
            degree_steps        = -1,&
            knot     = identity_knot,&
            degree   = 1,&
            Xcw      = identity_controls,&
            nc_new   = elevated_nc,&
            knot_new = refined_knot,&
            Xcw_new  = refined_controls,&
            Tmap     = refinement_map,&
            success  = success)

        call ut%test(ti)%check(&
            name     = "negative degree elevation diagnostic",&
            res      = .not. success .and. elevated_nc == 0 .and. size(refined_knot) == 0 .and. size(refined_controls,1) == 0 &
                .and. size(refinement_map) == 0,&
            expected = .true.,&
            msg      = "Negative degree elevation must return defined empty outputs.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_negative_degree_elevation_diagnostic


    subroutine check_binary_vtk_big_endian_representation(ut, ti, output_dir)
        character(*), intent(in) :: output_dir
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(len=*), parameter :: vtk_file = "test_binary_endian.vtk"
        character(len=*), parameter :: points_header = &
            "# vtk DataFile Version 2.0"//achar(10)//&
            "Generated by ForCAD"//achar(10)//&
            "BINARY"//achar(10)//&
            "DATASET UNSTRUCTURED_GRID"//achar(10)//&
            "POINTS 2 double"//achar(10)
        character(len=*), parameter :: cells_header = achar(10)//"CELLS 1 3"//achar(10)
        character(len=*), parameter :: types_header = achar(10)//"CELL_TYPES 1"//achar(10)
        character(len=*), parameter :: field_header = &
            achar(10)//"POINT_DATA 2"//achar(10)//&
            "SCALARS temperature double"//achar(10)//&
            "LOOKUP_TABLE default"//achar(10)
        integer, parameter :: expected_points(48) = [&
            63, 240, 0, 0, 0, 0, 0, 0,&
            64,   0, 0, 0, 0, 0, 0, 0,&
            64,   8, 0, 0, 0, 0, 0, 0,&
            64,  16, 0, 0, 0, 0, 0, 0,&
            64,  20, 0, 0, 0, 0, 0, 0,&
            64,  24, 0, 0, 0, 0, 0, 0]
        integer, parameter :: expected_cells(12) = [&
            0, 0, 0, 2,&
            0, 0, 0, 0,&
            0, 0, 0, 1]
        integer, parameter :: expected_type(4) = [0, 0, 0, 3]
        integer, parameter :: expected_field(16) = [&
            64, 28, 0, 0, 0, 0, 0, 0,&
            64, 32, 0, 0, 0, 0, 0, 0]
        character(len=len(points_header)) :: actual_points_header
        character(len=len(cells_header)) :: actual_cells_header
        character(len=len(types_header)) :: actual_types_header
        character(len=len(field_header)) :: actual_field_header
        character :: actual_line_feed
        character(len=11) :: field_names(1)
        integer(int8) :: actual_points(size(expected_points))
        integer(int8) :: actual_cells(size(expected_cells))
        integer(int8) :: actual_type(size(expected_type))
        integer(int8) :: actual_field(size(expected_field))
        real(rk) :: points(2,3), point_data(2,1)
        integer :: bit, file_unit, i, io_status
        integer :: elem_conn(1,2)
        logical :: exists, valid

        points(1,1) = 1.0_rk
        points(1,2) = 2.0_rk
        points(1,3) = 3.0_rk
        points(2,1) = 4.0_rk
        points(2,2) = 5.0_rk
        points(2,3) = 6.0_rk
        elem_conn(1,1) = 1
        elem_conn(1,2) = 2
        point_data(1,1) = 7.0_rk
        point_data(2,1) = 8.0_rk
        field_names(1) = "temperature"

        open(&
            newunit = file_unit,&
            file    = output_dir//vtk_file,&
            access  = "stream",&
            form    = "unformatted",&
            status  = "old",&
            iostat  = io_status)
        if (io_status == 0) close(file_unit, status="delete")

        call cad_topology%export_vtk(&
            filename    = output_dir//vtk_file,&
            points      = points,&
            elemConn    = elem_conn,&
            vtkCellType = 3,&
            point_data  = point_data,&
            field_names = field_names,&
            encoding    = "BINARY")

        actual_points_header = ""
        actual_cells_header = ""
        actual_types_header = ""
        actual_field_header = ""
        actual_line_feed = achar(0)
        actual_points = 0_int8
        actual_cells = 0_int8
        actual_type = 0_int8
        actual_field = 0_int8
        io_status = 1
        inquire(file=output_dir//vtk_file, exist=exists)
        valid = exists .and. file_storage_size == 8 .and. bit_size(0_int8) == 8
        if (valid) then
            open(&
                newunit = file_unit,&
                file    = output_dir//vtk_file,&
                access  = "stream",&
                form    = "unformatted",&
                action  = "read",&
                status  = "old",&
                iostat  = io_status)
            if (io_status == 0) then
                read(file_unit, iostat=io_status) actual_points_header
                if (io_status == 0) read(file_unit, iostat=io_status) actual_points
                if (io_status == 0) read(file_unit, iostat=io_status) actual_cells_header
                if (io_status == 0) read(file_unit, iostat=io_status) actual_cells
                if (io_status == 0) read(file_unit, iostat=io_status) actual_types_header
                if (io_status == 0) read(file_unit, iostat=io_status) actual_type
                if (io_status == 0) read(file_unit, iostat=io_status) actual_field_header
                if (io_status == 0) read(file_unit, iostat=io_status) actual_field
                if (io_status == 0) read(file_unit, iostat=io_status) actual_line_feed
                close(file_unit)
            end if
        end if

        valid = valid .and. io_status == 0 .and. actual_points_header == points_header .and. &
            actual_cells_header == cells_header .and. actual_types_header == types_header .and. &
            actual_field_header == field_header .and. actual_line_feed == achar(10)
        do i = 1, size(expected_points)
            do bit = 0, 7
                valid = valid .and. (btest(actual_points(i),bit) .eqv. btest(expected_points(i),bit))
            end do
        end do
        do i = 1, size(expected_cells)
            do bit = 0, 7
                valid = valid .and. (btest(actual_cells(i),bit) .eqv. btest(expected_cells(i),bit))
            end do
        end do
        do i = 1, size(expected_type)
            do bit = 0, 7
                valid = valid .and. (btest(actual_type(i),bit) .eqv. btest(expected_type(i),bit))
            end do
        end do
        do i = 1, size(expected_field)
            do bit = 0, 7
                valid = valid .and. (btest(actual_field(i),bit) .eqv. btest(expected_field(i),bit))
            end do
        end do

        call ut%test(ti)%check(&
            name     = "binary VTK big-endian representation",&
            res      = valid,&
            expected = .true.,&
            msg      = "Binary VTK big-endian representation is incorrect.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_binary_vtk_big_endian_representation


    subroutine check_a5_8_rejects_geometry_changing_removal(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(8) = [&
            0.0_rk,0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: Pw(5,1) = reshape([&
            0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk], [5,1])
        real(rk), allocatable :: knot_new(:), Pw_new(:,:)
        logical :: preserved
        integer :: t

        call splines%remove_knots(&
            p        = 2,&
            knot     = knot,&
            Pw       = Pw,&
            u        = 0.5_rk,&
            r        = 5,&
            s        = 2,&
            num      = 1,&
            t        = t,&
            knot_new = knot_new,&
            Pw_new   = Pw_new)

        preserved = t == 0 .and. size(knot_new) == size(knot) .and. &
            size(Pw_new,1) == size(Pw,1) .and. size(Pw_new,2) == size(Pw,2)
        if (preserved) preserved = maxval(abs(knot_new-knot)) <= epsilon(1.0_rk) .and. &
            maxval(abs(Pw_new-Pw)) <= epsilon(1.0_rk)

        call ut%test(ti)%check(&
            name     = "A5.8 rejects geometry-changing removal",&
            res      = preserved,&
            expected = .true.,&
            msg      = "A5.8 accepted a removal that changes the curve.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_a5_8_rejects_geometry_changing_removal


    subroutine check_verified_periodic_topology(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(9) = [&
            -2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk), parameter :: Xc(6,2) = reshape([&
            1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk], [6,2])
        real(rk), parameter :: Wc(6) = [1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.4_rk]

        call ut%test(ti)%check(&
            name     = "verified periodic topology",&
            res      = splines%periodic_topology(knot, 2, Xc, Wc),&
            expected = .true.,&
            msg      = "A complete cyclic representation was not recognized.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_verified_periodic_topology


    subroutine check_periodic_knot_extension_rejection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk) :: knot(9)
        real(rk), parameter :: Xc(6,2) = reshape([&
            1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk], [6,2])

        knot = [-2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.9_rk]

        call ut%test(ti)%check(&
            name     = "periodic knot extension rejection",&
            res      = splines%periodic_topology(knot, 2, Xc),&
            expected = .false.,&
            msg      = "Inconsistent cyclic knot spacing was accepted.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_periodic_knot_extension_rejection


    subroutine check_periodic_control_closure_rejection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(9) = [&
            -2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk) :: Xc(6,2)

        Xc = reshape([&
            1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.25_rk], [6,2])

        call ut%test(ti)%check(&
            name     = "periodic control closure rejection",&
            res      = splines%periodic_topology(knot, 2, Xc),&
            expected = .false.,&
            msg      = "Mismatched repeated controls were accepted.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_periodic_control_closure_rejection


    subroutine check_periodic_weight_closure_rejection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(9) = [&
            -2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk), parameter :: Xc(6,2) = reshape([&
            1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk], [6,2])
        real(rk) :: Wc(6)

        Wc = [1.0_rk,1.4_rk,0.8_rk,1.2_rk,1.0_rk,1.5_rk]

        call ut%test(ti)%check(&
            name     = "periodic weight closure rejection",&
            res      = splines%periodic_topology(knot, 2, Xc, Wc),&
            expected = .false.,&
            msg      = "Mismatched repeated weights were accepted.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_periodic_weight_closure_rejection


    subroutine check_small_nonsymmetric_dense_solve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A(2,2) = reshape([&
            1.0e-20_rk,0.0_rk,1.0e-20_rk,1.0e-20_rk], [2,2])
        real(rk), parameter :: B(2,1) = reshape([&
            2.0e-20_rk,1.0e-20_rk], [2,1])
        real(rk), parameter :: expected(2,1) = reshape([&
            1.0_rk,1.0_rk], [2,1])
        real(rk), allocatable :: X(:,:)

        X = algebra%solve(A, B)

        call ut%test(ti)%check(&
            name     = "small nonsymmetric dense solve",&
            res      = X,&
            expected = expected,&
            tol      = 64.0_rk*epsilon(1.0_rk),&
            msg      = "A small nonsymmetric system must use pivoted LU.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_small_nonsymmetric_dense_solve


    subroutine check_small_spd_dense_solve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A(2,2) = reshape([&
            2.0e-20_rk,1.0e-20_rk,1.0e-20_rk,3.0e-20_rk], [2,2])
        real(rk), parameter :: B(2,1) = reshape([&
            0.0_rk,-5.0e-20_rk], [2,1])
        real(rk), parameter :: expected(2,1) = reshape([&
            1.0_rk,-2.0_rk], [2,1])
        real(rk), allocatable :: X(:,:)

        X = algebra%solve(A, B)

        call ut%test(ti)%check(&
            name     = "small SPD dense solve",&
            res      = X,&
            expected = expected,&
            tol      = 64.0_rk*epsilon(1.0_rk),&
            msg      = "Uniform scaling must preserve the SPD solution.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_small_spd_dense_solve


    subroutine check_scale_separated_lu_pivots(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A(2,2) = reshape([&
            1.0_rk,0.0_rk,1.0_rk,1.0e-20_rk], [2,2])
        real(rk), parameter :: B(2,1) = reshape([&
            2.0_rk,1.0e-20_rk], [2,1])
        real(rk), parameter :: expected(2,1) = reshape([&
            1.0_rk,1.0_rk], [2,1])
        real(rk), allocatable :: X(:,:)

        X = algebra%solve(A, B)

        call ut%test(ti)%check(&
            name     = "scale-separated LU pivots",&
            res      = X,&
            expected = expected,&
            tol      = 64.0_rk*epsilon(1.0_rk),&
            msg      = "A nonzero LU pivot must not be rejected by scale.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_scale_separated_lu_pivots


    subroutine check_small_scale_inverse(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A(2,2) = reshape([&
            1.0e-8_rk,0.0_rk,0.0_rk,1.0e-8_rk], [2,2])
        real(rk), parameter :: expected(2,2) = reshape([&
            1.0e8_rk,0.0_rk,0.0_rk,1.0e8_rk], [2,2])
        real(rk), allocatable :: A_inv(:,:)

        A_inv = algebra%inverse(A)

        call ut%test(ti)%check(&
            name     = "small-scale inverse",&
            res      = A_inv,&
            expected = expected,&
            tol      = 64.0_rk*epsilon(1.0_rk)*1.0e8_rk,&
            msg      = "A well-conditioned inverse must be scale invariant.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_small_scale_inverse


    subroutine check_large_scale_inverse(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A(3,3) = reshape([&
            1.0e120_rk,0.0_rk,0.0_rk,&
            0.0_rk,1.0e120_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0e120_rk], [3,3])
        real(rk), parameter :: expected(3,3) = reshape([&
            1.0e-120_rk,0.0_rk,0.0_rk,&
            0.0_rk,1.0e-120_rk,0.0_rk,&
            0.0_rk,0.0_rk,1.0e-120_rk], [3,3])
        real(rk), allocatable :: A_inv(:,:)

        A_inv = algebra%inverse(A)

        call ut%test(ti)%check(&
            name     = "large-scale inverse",&
            res      = A_inv,&
            expected = expected,&
            tol      = 64.0_rk*epsilon(1.0_rk)*1.0e-120_rk,&
            msg      = "Inverse scaling must avoid determinant overflow.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_large_scale_inverse


    subroutine check_ill_conditioned_inverse_rejection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A(2,2) = reshape([&
            1.0_rk,0.0_rk,0.0_rk,epsilon(1.0_rk)], [2,2])
        real(rk), allocatable :: A_inv(:,:)

        A_inv = algebra%inverse(A)

        call ut%test(ti)%check(&
            name     = "ill-conditioned inverse rejection",&
            res      = shape(A_inv),&
            expected = [0,0],&
            msg      = "A numerically singular inverse must be rejected.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_ill_conditioned_inverse_rejection


    subroutine check_small_scale_banded_spd_solve(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A_band(0:1,3) = reshape([&
            4.0e-20_rk,1.0e-20_rk,&
            3.0e-20_rk,1.0e-20_rk,&
            2.0e-20_rk,0.0_rk], [2,3])
        real(rk), parameter :: B(3,1) = reshape([&
            6.0e-20_rk,1.0e-19_rk,8.0e-20_rk], [3,1])
        real(rk), parameter :: expected(3,1) = reshape([&
            1.0_rk,2.0_rk,3.0_rk], [3,1])
        real(rk), allocatable :: X(:,:)

        X = algebra%solve_spd_banded(A_band, B)

        call ut%test(ti)%check(&
            name     = "small-scale banded SPD solve",&
            res      = X,&
            expected = expected,&
            tol      = 128.0_rk*epsilon(1.0_rk),&
            msg      = "Banded Cholesky must be invariant under scaling.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_small_scale_banded_spd_solve


    subroutine check_singular_banded_spd_rejection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: A_band(0:1,2) = reshape([&
            1.0e-20_rk,1.0e-20_rk,&
            1.0e-20_rk,0.0_rk], [2,2])
        real(rk), parameter :: B(2,1) = reshape([&
            2.0e-20_rk,2.0e-20_rk], [2,1])
        real(rk), allocatable :: X(:,:)

        X = algebra%solve_spd_banded(A_band, B)

        call ut%test(ti)%check(&
            name     = "singular banded SPD rejection",&
            res      = shape(X),&
            expected = [0,0],&
            msg      = "A rank-deficient band matrix must be rejected.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_singular_banded_spd_rejection


    subroutine check_scaled_periodic_seam_rejection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: knot(9) = [&
            -2.2_rk,-1.6_rk,0.0_rk,0.7_rk,1.8_rk,2.4_rk,4.0_rk,4.7_rk,5.8_rk]
        real(rk) :: Xc(6,2)

        Xc = 1.0e-20_rk*reshape([&
            1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk,0.0_rk,&
            0.0_rk,1.0_rk,0.0_rk,-1.0_rk,0.0_rk,1.0_rk], [6,2])
        Xc(6,2) = Xc(2,2) + 1.0e-15_rk

        call ut%test(ti)%check(&
            name     = "scaled periodic seam rejection",&
            res      = splines%periodic_topology(knot, 2, Xc),&
            expected = .false.,&
            msg      = "A seam error larger than the geometry scale was accepted.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_scaled_periodic_seam_rejection


    subroutine check_pivoted_qr_least_squares(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        real(rk), parameter :: delta = 1.0e-8_rk
        real(rk), parameter :: A(3,2) = reshape([&
            1.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk+delta,1.0_rk-delta], [3,2])
        real(rk), parameter :: expected(2,1) = reshape([2.0_rk,-1.0_rk], [2,1])
        real(rk) :: B(3,1)
        real(rk), allocatable :: X(:,:)

        B(:,1) = 2.0_rk*A(:,1) - A(:,2)
        X = algebra%solve_least_squares_qr(A, B)

        call ut%test(ti)%check(&
            name     = "pivoted QR least squares",&
            res      = X,&
            expected = expected,&
            tol      = 1.0e-6_rk,&
            msg      = "Pivoted QR did not recover a full-rank ill-conditioned fit.",&
            group    = "core_numerics")
        ti = ti + 1

    end subroutine check_pivoted_qr_least_squares


    subroutine check_local_rational_jets_with_oversized_workspaces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: ders(0:2,0:1), identity(0:2,0:0), basis(0:2), gradient(0:3,1), hessian(0:4,1,1)
        real(rk) :: weights(2), gauge, denominator
        integer :: exponent_
        logical :: ok

        ders(:,0) = [0.7_rk,-1.0_rk,0.0_rk]
        ders(:,1) = [0.3_rk,1.0_rk,0.0_rk]
        identity(:,0) = [1.0_rk,0.0_rk,0.0_rk]
        denominator = 1.3_rk
        ok = .true.
        do exponent_ = -200, 200, 200
            gauge = 10.0_rk**exponent_
            weights = gauge*[1.0_rk,2.0_rk]
            call splines%tensor_basis_derivatives2_local(1,2,ders,1,1,identity,1,1,identity,basis,gradient,hessian,weights)
            ok = ok .and. maxval(abs(basis(:1)-[0.7_rk,0.6_rk]/denominator)) < 1.0e-12_rk
            ok = ok .and. maxval(abs(gradient(:1,1)-[-2.0_rk,2.0_rk]/denominator**2)) < 1.0e-12_rk
            ok = ok .and. maxval(abs(hessian(:1,1,1)-[4.0_rk,-4.0_rk]/denominator**3)) < 1.0e-12_rk
            ok = ok .and. basis(2) == 0.0_rk .and. all(gradient(2:,1) == 0.0_rk)
            ok = ok .and. all(hessian(2:,1,1) == 0.0_rk)
            call splines%tensor_basis_derivative_local(1,2,ders(:0,:),1,1,identity(:0,:),1,1,identity(:0,:),basis,weights)
            ok = ok .and. maxval(abs(basis(:1)-[0.7_rk,0.6_rk]/denominator)) < 1.0e-12_rk
            ok = ok .and. basis(2) == 0.0_rk
        end do
        call splines%tensor_basis_derivatives2_local(1,2,ders,1,1,identity,1,1,identity,basis,gradient,hessian)
        ok = ok .and. all(basis(:1) == ders(0,:)) .and. all(gradient(:1,1) == ders(1,:))
        ok = ok .and. all(hessian == 0.0_rk)
        weights = 0.0_rk
        call splines%tensor_basis_derivatives2_local(1,2,ders,1,1,identity,1,1,identity,basis,gradient,hessian,weights)
        ok = ok .and. all(basis == 0.0_rk) .and. all(gradient == 0.0_rk) .and. all(hessian == 0.0_rk)
        call ut%test(ti)%check(name="local rational jets with oversized workspaces",res=ok,expected=.true., &
            msg="Analytic values and derivatives, projective scales, polynomial and zero denominator",group="core_numerics")
        ti = ti+1
    end subroutine check_local_rational_jets_with_oversized_workspaces


    subroutine check_scaled_integration_products(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: factors(4), result, ordinary(8)
        real(rk), parameter :: empty(0) = [real(rk) ::]
        logical :: ok

        factors = [1.0e200_rk,1.0e200_rk,1.0e-200_rk,1.0e-200_rk]
        result = algebra%scaled_product(factors)
        ok = ieee_is_finite(result) .and. abs(result-1.0_rk) < 8.0_rk*epsilon(1.0_rk)
        ok = ok .and. abs(algebra%scaled_product(factors(4:1:-1))-1.0_rk) < 8.0_rk*epsilon(1.0_rk)
        ordinary = 1.0e38_rk
        ok = ok .and. abs(algebra%scaled_product(ordinary)/1.0e304_rk-1.0_rk)<1.0e-12_rk
        ordinary = 1.0e-38_rk
        ok = ok .and. abs(algebra%scaled_product(ordinary)/1.0e-304_rk-1.0_rk)<1.0e-12_rk
        factors(1) = -factors(1)
        ok = ok .and. abs(algebra%scaled_product(factors)+1.0_rk) < 8.0_rk*epsilon(1.0_rk)
        factors(3) = 0.0_rk
        ok = ok .and. algebra%scaled_product(factors) == 0.0_rk .and. algebra%scaled_product(empty) == 1.0_rk
        call ut%test(ti)%check(name="scaled integration products",res=ok,expected=.true., &
            msg="Finite products survive intermediate range limits, ordering, signs, zero and empty factors.",group="core_numerics")
        ti = ti+1
    end subroutine check_scaled_integration_products


    subroutine check_embedded_jacobian_qr(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: jacobian(4,3), frame(4,3), expected(4,3), measure
        integer :: d
        logical :: ok, inverted, valid

        jacobian = 0.0_rk
        do d = 1, 3
            jacobian(d,d) = 1.0_rk
        end do
        jacobian(4,:) = 1.0_rk
        expected = -0.25_rk
        do d = 1, 3
            expected(d,d) = 0.75_rk
        end do
        expected(4,:) = 0.25_rk
        call cad_integration%jacobian_frame(jacobian,frame,measure,inverted,valid)
        ok = valid .and. .not. inverted .and. abs(measure-2.0_rk) < 1.0e-13_rk
        ok = ok .and. maxval(abs(frame-expected)) < 1.0e-13_rk
        ok = ok .and. abs(algebra%determinant(frame(:3,:))-0.25_rk) < 1.0e-13_rk
        call ut%test(ti)%check(name="embedded Jacobian frame uses an in-place QR solve",res=ok,expected=.true., &
            msg="The 4D graph of x+y+z has analytic frame J*(I-ones/4) and volume factor two.",group="core_numerics")
        ti = ti+1
    end subroutine check_embedded_jacobian_qr


    subroutine check_active_element_span_lookup(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: knots(10)=[0.0_rk,0.0_rk,0.0_rk,0.4_rk,0.4_rk,0.4_rk,0.7_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk) :: storage(20)
        logical :: ok
        storage = -1.0_rk
        storage(1::2) = knots
        ok = splines%active_span(storage(1::2),7,2,1)==3 .and. splines%active_span(knots,7,2,2)==6
        ok = ok .and. splines%active_span(knots,7,2,3)==7 .and. splines%active_span(knots,7,2,4)==0
        ok = ok .and. splines%active_span(knots,7,2,0)==0 .and. splines%active_span(knots(:5),7,2,1)==0
        call ut%test(ti)%check(name="active element span lookup",res=ok,expected=.true., &
            msg="Stored span indices must skip repeated knots and reject absent elements.",group="core_numerics")
        ti = ti+1
    end subroutine check_active_element_span_lookup


    subroutine check_inverse_chain_rule(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: jacobian(3,3), frame(3,3), geometry_hessian(3,3,3), measure
        real(rk) :: expected_gradient(2,3), expected_hessian(2,3,3), param_gradient(2,3), param_hessian(2,3,3)
        real(rk) :: gradient(2,3), hessian(2,3,3)
        integer :: ndim, a, i, j, d
        logical :: ok, valid, inverted

        jacobian = reshape([2.0_rk,0.2_rk,0.1_rk,0.5_rk,3.0_rk,0.0_rk,0.0_rk,0.0_rk,4.0_rk],[3,3])
        expected_gradient(1,:) = [1.0_rk,-2.0_rk,0.5_rk]
        expected_gradient(2,:) = [-0.3_rk,0.2_rk,1.0_rk]
        do j = 1, 3
            do i = 1, 3
                geometry_hessian(:,i,j) = [0.1_rk,0.2_rk,0.3_rk]*real(i+j,rk)
                expected_hessian(:,i,j) = [0.4_rk,0.7_rk]*real(i+j,rk)
            end do
        end do
        ok = .true.
        do ndim = 2, 3
            call cad_integration%jacobian_frame(jacobian(:ndim,:ndim),frame(:ndim,:ndim),measure,inverted,valid)
            param_gradient(:,:ndim) = matmul(expected_gradient(:,:ndim),jacobian(:ndim,:ndim))
            do a = 1, 2
                param_hessian(a,:ndim,:ndim) = matmul(transpose(jacobian(:ndim,:ndim)), &
                    matmul(expected_hessian(a,:ndim,:ndim),jacobian(:ndim,:ndim)))
                do d = 1, ndim
                    param_hessian(a,:ndim,:ndim) = param_hessian(a,:ndim,:ndim) + &
                        expected_gradient(a,d)*geometry_hessian(d,:ndim,:ndim)
                end do
            end do
            call cad_integration%map_basis_derivatives(param_gradient(:,:ndim),frame(:ndim,:ndim),gradient(:,:ndim), &
                param_hessian(:,:ndim,:ndim),geometry_hessian(:ndim,:ndim,:ndim),hessian(:,:ndim,:ndim))
            ok = ok .and. valid .and. maxval(abs(gradient(:,:ndim)-expected_gradient(:,:ndim)))<1.0e-12_rk
            ok = ok .and. maxval(abs(hessian(:,:ndim,:ndim)-expected_hessian(:,:ndim,:ndim)))<1.0e-12_rk
        end do
        frame = 0.0_rk
        frame(1,1) = 1.0e200_rk
        frame(2,2) = 1.0e-200_rk
        param_gradient = 0.0_rk
        param_hessian = 0.0_rk
        param_hessian(:,1,2) = 1.0e200_rk
        param_hessian(:,2,1) = 1.0e200_rk
        call cad_integration%map_basis_derivatives(param_gradient(:,:2),frame(:2,:2),gradient(:,:2), &
            param_hessian(:,:2,:2),0.0_rk*geometry_hessian(:2,:2,:2),hessian(:,:2,:2))
        ok = ok .and. all(ieee_is_finite(hessian(:,:2,:2))) .and. &
            maxval(abs(hessian(:,1,2)/1.0e200_rk-1.0_rk))<1.0e-13_rk
        call ut%test(ti)%check(name="physical derivatives invert the nonlinear chain rule",res=ok,expected=.true., &
            msg="Gradient and symmetric Hessian mapping must undo the forward geometry chain rule.",group="core_numerics")
        ti = ti+1
    end subroutine check_inverse_chain_rule


    subroutine check_closed_endpoint_traces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: knots(5), ders(0:3,0:1), constant(0:3,0:0), tiny_span(6), u
        real(rk) :: values(4), expected(4)
        integer :: model, endpoint, first
        logical :: correct

        correct = .true.
        do model = 1, 2
            knots = [0.0_rk,0.0_rk,1.0_rk,1.0_rk,2.0_rk]
            if (model==2) knots = [-1.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk]
            correct = correct .and. splines%valid_knot_vector(knots,3,1)
            do endpoint = 0, 1
                call splines%active_derivatives(real(endpoint,rk),knots,3,1,3,first,ders)
                correct = correct .and. first==model .and. ders(0,endpoint)==1.0_rk .and. &
                    ders(0,1-endpoint)==0.0_rk .and. all(ders(1,:)==[-1.0_rk,1.0_rk]) .and. all(ders(2:,:)==0.0_rk)
                correct = correct .and. splines%find_span(2,1,real(3*endpoint-1,rk),knots)==model
            end do
        end do
        call splines%active_derivatives(1.0_rk,[0.0_rk,0.5_rk,1.0_rk],2,0,3,first,constant)
        correct = correct .and. first==2 .and. constant(0,0)==1.0_rk .and. all(constant(1:,:)==0.0_rk)
        tiny_span = [0.0_rk,0.0_rk,1.0_rk-4.0_rk*epsilon(1.0_rk), &
            1.0_rk-4.0_rk*epsilon(1.0_rk),1.0_rk,1.0_rk]
        u = 1.0_rk-8.0_rk*epsilon(1.0_rk)
        values = splines%bspline(u,tiny_span,4,1)
        expected = [1.0_rk-u/tiny_span(3),u/tiny_span(3),0.0_rk,0.0_rk]
        correct = correct .and. maxval(abs(values-expected))<1.0e-14_rk .and. all(values>=0.0_rk)
        call ut%test(ti)%check(name="Endpoint traces skip zero spans without snapping interior values", &
            res=correct,expected=.true.,group="core_numerics")
        ti = ti+1
    end subroutine check_closed_endpoint_traces


    subroutine check_tensor_refinement_maps(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk) :: A(3,2)
        real(rk), allocatable :: old_weights(:), new_weights(:), expected(:,:), B(:,:), Bs(:,:)
        integer :: nc_old(3), nc_new(3), old_index(3), new_index(3), rank_, dir, i, j, d, old_flat, new_flat
        logical :: correct

        A = reshape([1.0_rk,0.25_rk,0.0_rk,0.0_rk,0.75_rk,1.0_rk],[3,2])
        correct = .true.
        do rank_ = 1, 3
            nc_old = 1
            nc_old(:rank_) = 2
            do dir = 1, rank_
                nc_new = nc_old
                nc_new(dir) = 3
                allocate(expected(product(nc_new),product(nc_old)),source=0.0_rk)
                do j = 1, product(nc_old)
                    do i = 1, product(nc_new)
                        old_flat = j-1
                        new_flat = i-1
                        do d = 1, 3
                            old_index(d) = mod(old_flat,nc_old(d))+1
                            new_index(d) = mod(new_flat,nc_new(d))+1
                            old_flat = old_flat/nc_old(d)
                            new_flat = new_flat/nc_new(d)
                        end do
                        if (all(old_index(:dir-1)==new_index(:dir-1)) .and. &
                            all(old_index(dir+1:)==new_index(dir+1:))) expected(i,j) = A(new_index(dir),old_index(dir))
                    end do
                end do
                call splines%refinement_operators(A,nc_old(:rank_),nc_new(:rank_),dir,2,old_weights,new_weights,scalar_map=Bs)
                correct = correct .and. all(Bs==expected)
                old_weights = [(real(j,rk),j=1,product(nc_old))]
                new_weights = matmul(expected,old_weights)
                do j = 1, product(nc_old)
                    expected(:,j) = expected(:,j)*old_weights(j)/new_weights
                end do
                call splines%refinement_operators(A,nc_old(:rank_),nc_new(:rank_),dir,2,old_weights,new_weights,B,Bs)
                correct = correct .and. maxval(abs(Bs-expected))<1.0e-13_rk .and. &
                    maxval(abs(B-algebra%kron_eye(expected,2)))<1.0e-13_rk
                call splines%refinement_operators(A,nc_old(:rank_),nc_new(:rank_),dir,2,old_weights,new_weights,coordinate_map=B)
                correct = correct .and. maxval(abs(B-algebra%kron_eye(Bs,2)))<1.0e-13_rk
                deallocate(expected,old_weights,new_weights)
            end do
        end do
        A(2,:) = [1.0_rk,1.0e-100_rk]
        old_weights = [1.0e-300_rk,2.0e-300_rk]
        new_weights = matmul(A,old_weights)
        call splines%refinement_operators(A,[2],[3],1,1,old_weights,new_weights,scalar_map=Bs)
        correct = correct .and. abs(Bs(2,2)/2.0e-100_rk-1.0_rk)<1.0e-13_rk
        call ut%test(ti)%check(name="Refinement preserves tensor order and finite weight ratios", &
            res=correct,expected=.true.,group="core_numerics")
        ti = ti+1
    end subroutine check_tensor_refinement_maps


    subroutine check_refinement_packing(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), allocatable :: controls(:,:), weights(:), packed(:,:), expected(:,:), fields(:,:)
        real(rk), allocatable :: recovered(:,:), recovered_weights(:), reference(:,:)
        real(rk) :: smallest
        integer :: nc(3), rank_, dir, model, npoint, nline, i, c, gauge, reference_gauge
        logical :: correct

        correct=.true.
        do rank_=1,3
            nc=[2,3,4]
            nc(rank_+1:)=1
            npoint=product(nc)
            allocate(controls(npoint,3))
            do c=1,3
                controls(:,c)=[(real(100*c+i,rk),i=1,npoint)]
            end do
            controls(:,3)=-controls(:,3)
            do dir=1,rank_
                nline=npoint/nc(dir)
                do model=0,2
                    if(allocated(weights)) deallocate(weights)
                    if(model==1) weights=[(scale(1.0_rk,mod(i,5)),i=1,npoint)]
                    if(model==2) allocate(weights(npoint),source=2.0_rk)
                    call splines%pack_refinement_controls(controls,weights,nc(:rank_),dir,packed,gauge)
                    if(allocated(fields)) deallocate(fields)
                    allocate(fields(npoint,3+merge(1,0,allocated(weights))))
                    fields(:,:3)=controls
                    if(allocated(weights)) then
                        correct=correct .and. gauge==exponent(maxval(weights))
                        fields(:,4)=scale(weights,-gauge)
                        do c=1,3
                            fields(:,c)=controls(:,c)*fields(:,4)
                        end do
                    else
                        correct=correct .and. gauge==0
                    end if
                    select case(dir)
                    case(1)
                        expected=reshape(fields,[nc(1),nline*size(fields,2)])
                    case(2)
                        expected=reshape(reshape(fields,[nc(2),nc(1),nc(3),size(fields,2)],order=[2,1,3,4]), &
                            [nc(2),nline*size(fields,2)])
                    case default
                        expected=reshape(reshape(fields,[nc(3),nc(1),nc(2),size(fields,2)],order=[2,3,1,4]), &
                            [nc(3),nline*size(fields,2)])
                    end select
                    correct=correct .and. all(shape(packed)==shape(expected))
                    if(any(shape(packed)/=shape(expected))) cycle
                    correct=correct .and. all(packed==expected)
                    call splines%unpack_refinement_controls(packed,nc(:rank_),dir,3,gauge,recovered,recovered_weights)
                    correct=correct .and. all(recovered==controls) &
                        .and. (allocated(recovered_weights) .eqv. allocated(weights))
                    if(allocated(weights) .and. allocated(recovered_weights)) then
                        correct=correct .and. all(recovered_weights==weights)
                    end if
                end do
            end do
            deallocate(controls)
        end do

        smallest=nearest(0.0_rk,1.0_rk)
        allocate(controls(2,2))
        do model=1,5
            controls=0.0_rk
            select case(model)
            case(1)
                weights=[1.0e-300_rk,1.0e300_rk]
                controls(:,1)=[1.0_rk,2.0_rk]
                controls(:,2)=[0.0_rk,-3.0_rk]
            case(2)
                weights=[scale(1.0_rk,-500),scale(1.0_rk,500)]
                controls(:,1)=[scale(1.0_rk,-400),-scale(1.0_rk,400)]
                controls(:,2)=[0.0_rk,3.0_rk]
            case(3)
                weights=[smallest,huge(1.0_rk)]
                controls=1.0_rk
            case(4)
                weights=[1.0_rk,1.0_rk]
                controls(:,1)=[smallest,huge(1.0_rk)]
            case default
                weights=[smallest,huge(1.0_rk)]
                controls(:,1)=[1.0_rk,2.0_rk]
            end select
            call splines%pack_refinement_controls(controls,weights,[2],1,packed,gauge)
            if(model==5) then
                correct=correct .and. size(packed)==0
                cycle
            end if
            correct=correct .and. all(shape(packed)==[2,3])
            if(any(shape(packed)/=[2,3])) cycle
            correct=correct .and. all(ieee_is_finite(packed)) .and. all(packed(:,3)>0.0_rk)
            call splines%unpack_refinement_controls(packed,[2],1,2,gauge,recovered,recovered_weights)
            correct=correct .and. all(recovered_weights==weights) &
                .and. all((recovered/=0.0_rk) .eqv. (controls/=0.0_rk)) &
                .and. maxval(abs(recovered-controls)/max(tiny(1.0_rk),abs(controls)))<16.0_rk*epsilon(1.0_rk)
            if(model/=1) correct=correct .and. all(recovered==controls)
            if(model==2) then
                reference=packed
                reference_gauge=gauge
                weights=scale(weights,100)
                call splines%pack_refinement_controls(controls,weights,[2],1,packed,gauge)
                correct=correct .and. gauge==reference_gauge+100 .and. all(packed==reference)
            end if
            if(model==3 .or. model==4) correct=correct .and. gauge==0
        end do
        call ut%test(ti)%check(name="Tensor packing preserves layout, gauges and coordinates", &
            res=correct,expected=.true., &
            msg="Shared packing must retain exact control order and avoid lost weights or homogeneous coordinates.", &
            group="core_numerics")
        ti=ti+1
    end subroutine check_refinement_packing


    subroutine check_coordinate_frames(ut,ti)
        use forcad_core, only: world_frame, topology
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(frame_t) :: f,g
        type(transform) :: alignment
        real(rk) :: corners(3,8),heights(8),fraction(12),vertex(3),pivot(3),expected(3)
        integer :: ends(2,12),n,i,j
        real(rk),parameter :: orig(3)=[2,5,7],x(3)=[1,0,1],z(3)=[-1,0,1],p(3)=[2,-3,4]
        real(rk) :: matrix(3,3),offset(3)
        logical :: ok
        call f%define(orig,x+z,2*z,ok)
        call ut%test(ti)%check(name="Tilted right-handed frame",group="core_numerics",res=ok.and.f%is_valid(),expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="Local point round trip",group="core_numerics",res=f%point_to_local(f%point_to_world(p)), &
            expected=p)
        ti=ti+1
        call ut%test(ti)%check(name="Free vector excludes origin",group="core_numerics",res=f%vector_to_world(p)+orig, &
            expected=f%point_to_world(p))
        ti=ti+1
        call g%from_points(orig,orig+x,orig+[0,2,0],ok)
        call ut%test(ti)%check(name="Three picked points orient XY",group="core_numerics",res=ok.and. &
            maxval(abs(g%axes-f%axes))<128*epsilon(1.0_rk),expected=.true.)
        ti=ti+1
        matrix=world_frame%axes
        matrix(1,1)=2.0_rk
        offset=[0,0,1]
        pivot=[1,2,3]
        expected=f%point_to_world(pivot+matmul(matrix,p-pivot)+offset)
        call f%resolve_affine(matrix,offset,pivot)
        call ut%test(ti)%check(name="Anisotropic scale about a tilted pivot followed by a local move",group="core_numerics", &
            res=pivot+matmul(matrix,f%point_to_world(p)-pivot)+offset,expected=expected)
        ti=ti+1
        call alignment%align(f,world_frame)
        call ut%test(ti)%check(name="Rigid alignment maps the source placement",group="core_numerics", &
            res=alignment%point(f%point_to_world(p)),expected=p)
        ti=ti+1
        call alignment%align(f,f)
        call ut%test(ti)%check(name="Alignment with the same tilted frame is exactly identity",group="core_numerics", &
            res=all(alignment%linear==world_frame%axes).and.all(alignment%offset==0.0_rk),expected=.true.)
        ti=ti+1
        g=f
        g%origin=f%origin+[1,2,-3]
        call alignment%align(f,g)
        call ut%test(ti)%check(name="Equally oriented tilted frames translate without rotation",group="core_numerics", &
            res=all(alignment%linear==world_frame%axes).and.all(alignment%offset==[1,2,-3]),expected=.true.)
        ti=ti+1
        call g%define(orig,x,2*x,ok)
        call ut%test(ti)%check(name="Parallel frame directions rejected",group="core_numerics",res=ok,expected=.false.)
        ti=ti+1
        g=f%on_plane(1)
        ok=g%is_valid().and.all(g%origin==orig).and.all(g%axes==f%axes)
        g=f%on_plane(2)
        ok=ok.and.g%is_valid().and.all(g%origin==orig).and.all(g%axes(:,1)==f%axes(:,1)).and. &
            all(g%axes(:,2)==f%axes(:,3)).and.all(g%axes(:,3)==-f%axes(:,2))
        g=f%on_plane(3)
        ok=ok.and.g%is_valid().and.all(g%origin==orig).and.all(g%axes==f%axes(:,[2,3,1]))
        g=f%on_plane(0)
        call ut%test(ti)%check(name="Three oriented planes share the frame origin",group="core_numerics",res=ok.and. &
            .not.g%is_valid(),expected=.true.)
        ti=ti+1
        g=world_frame
        g%axes(:,2)=-g%axes(:,2)
        call ut%test(ti)%check(name="Left-handed placement rejected",group="core_numerics",res=g%is_valid(),expected=.false.)
        ti=ti+1
        call g%from_normal(orig,[1,1,1]*1.0_rk,ok)
        do i=1,8
            corners(:,i)=orig+real([(merge(1,-1,btest(i-1,j)),j=0,2)],rk)
            heights(i)=g%plane_distance(corners(:,i))
        end do
        call g%section(corners,heights,ends,fraction,n)
        ok=ok.and.n==6
        do i=1,n
            vertex=corners(:,ends(1,i))+fraction(i)*(corners(:,ends(2,i))-corners(:,ends(1,i)))
            ok=ok.and.abs(g%plane_distance(vertex))<64*epsilon(1.0_rk)
        end do
        call ut%test(ti)%check(name="An oblique plane cuts six cube edges at the same World plane",group="core_numerics",res=ok, &
            expected=.true.)
        ti=ti+1
        call g%from_normal(orig,0*orig,ok)
        call ut%test(ti)%check(name="Reject zero normals and interpolate large opposite edge heights",group="core_numerics", &
            res=.not.ok.and.abs(topology%plane_edge_fraction(-huge(1.0_rk),huge(1.0_rk))-0.5_rk)<epsilon(1.0_rk),expected=.true.)
        ti=ti+1
    end subroutine check_coordinate_frames

    subroutine check_frame_control_edits(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(frame_t) :: f,world,bad
        real(rk),parameter :: xyz(3)=[1.0_rk,-2.0_rk,0.5_rk],zero(3)=0.0_rk
        logical,parameter :: x_only(3)=[.true.,.false.,.false.],none(3)=.false.
        real(rk) :: current(3),target(3),delta(3),nan,distance
        logical :: ok,correct

        f%origin=[10.0_rk,-8.0_rk,7.0_rk]
        f%axes=reshape([0,1,0,0,0,1,1,0,0],[3,3])
        current=[4.0_rk,5.0_rk,6.0_rk]
        call f%resolve_edit(current,target,ok,position=xyz)
        correct=ok.and.all(target==[10.5_rk,-7.0_rk,5.0_rk])
        call f%resolve_edit(current,target,ok,offset=xyz)
        correct=correct.and.ok.and.all(target==[4.5_rk,6.0_rk,4.0_rk])
        call ut%test(ti)%check(name='Frame edits distinguish an absolute point from a vector',group='core_numerics',res=correct, &
            expected=.true.)
        ti=ti+1

        f%origin(1)=1.0_rk/epsilon(1.0_rk)
        call f%measure_displacement(current,current+[5.0_rk,0.0_rk,0.0_rk],delta,distance)
        correct=all(delta==[0.0_rk,0.0_rk,5.0_rk]).and.distance==5.0_rk
        call ut%test(ti)%check(name='Distance and local displacement ignore the frame origin',group='core_numerics',res=correct, &
            expected=.true.)
        ti=ti+1
        current=[tiny(1.0_rk),-0.0_rk,2.0_rk]
        call f%resolve_edit(current,target,ok,position=f%point_to_local(current))
        correct=ok.and.all(transfer(current,[0_int8])==transfer(target,[0_int8]))
        call f%resolve_edit(current,target,ok,offset=zero)
        correct=correct.and.ok.and.all(transfer(current,[0_int8])==transfer(target,[0_int8]))
        call f%grid_point(current,1.0_rk,target,ok,axes=none)
        correct=correct.and.ok.and.all(transfer(current,[0_int8])==transfer(target,[0_int8]))
        call ut%test(ti)%check(name='Unchanged local edits preserve the original world bits',group='core_numerics',res=correct, &
            expected=.true.)
        ti=ti+1

        f%origin(1)=10.0_rk
        current=f%point_to_world([1.5_rk,-1.5_rk,0.625_rk])
        call f%grid_point(current,1.0_rk,target,ok)
        correct=ok.and.all(target==f%point_to_world([2.0_rk,-2.0_rk,1.0_rk]))
        call f%grid_point(current,1.0_rk,target,ok,axes=x_only)
        correct=correct.and.ok.and.all(target==current+[0.0_rk,0.5_rk,0.0_rk])
        call ut%test(ti)%check(name='Rotated frame grid snaps selected axes and rounds signed ties',group='core_numerics', &
            res=correct,expected=.true.)
        ti=ti+1

        current=[huge(1.0_rk),tiny(1.0_rk),0.0_rk]
        call world%grid_point(current,tiny(1.0_rk),target,ok)
        correct=ok.and.all(target==current)
        call world%grid_point(current,0.75_rk*huge(1.0_rk),target,ok,axes=x_only)
        correct=correct.and.ok.and.target(1)==0.75_rk*huge(1.0_rk).and.all(target(2:)==current(2:))
        call ut%test(ti)%check(name='Snapping handles large grid indices without integer conversion',group='core_numerics', &
            res=correct,expected=.true.)
        ti=ti+1

        bad=f
        bad%axes(:,2)=bad%axes(:,3)
        nan=ieee_value(0.0_rk,ieee_quiet_nan)
        correct=.true.
        call world%resolve_edit(current,target,ok,offset=current)
        correct=correct.and..not.ok.and.all(target==current)
        call f%resolve_edit(current,target,ok)
        correct=correct.and..not.ok.and.all(target==current)
        call f%resolve_edit(current,target,ok,position=xyz,offset=xyz)
        correct=correct.and..not.ok.and.all(target==current)
        call f%resolve_edit(current,target,ok,position=xyz(:2))
        correct=correct.and..not.ok.and.all(target==current)
        call bad%resolve_edit(current,target,ok,offset=xyz)
        correct=correct.and..not.ok.and.all(target==current)
        call world%grid_point(current,0.6_rk*huge(1.0_rk),target,ok,axes=x_only)
        correct=correct.and..not.ok.and.all(target==current)
        call f%grid_point(current,0.0_rk,target,ok)
        correct=correct.and..not.ok.and.all(target==current)
        call f%grid_point(current,nan,target,ok)
        correct=correct.and..not.ok.and.all(target==current)
        call ut%test(ti)%check(name='Invalid or overflowing edits preserve the point', &
            group='core_numerics',res=correct,expected=.true.)
        ti=ti+1

        delta=f%vector_to_world([20.0_rk,3.0_rk,4.0_rk])
        correct=f%accepts_displacement(delta,x_only,5.0_rk).and..not.f%accepts_displacement(delta,x_only,4.99_rk)
        correct=correct.and.f%accepts_displacement(delta,[.true.,.false.,.true.],3.0_rk)
        correct=correct.and.f%accepts_displacement(delta,.not.none,0.0_rk).and..not.f%accepts_displacement(delta,none,5.0_rk)
        correct=correct.and..not.f%accepts_displacement(delta,x_only,-1.0_rk).and..not.f%accepts_displacement(delta,x_only,nan)
        correct=correct.and..not.bad%accepts_displacement(zero,x_only,1.0_rk)
        delta(1)=nan
        correct=correct.and..not.f%accepts_displacement(delta,.not.none,0.0_rk)
        call ut%test(ti)%check(name='Locked local components obey Euclidean model-space tolerance',group='core_numerics', &
            res=correct,expected=.true.)
        ti=ti+1
    end subroutine check_frame_control_edits

    subroutine check_planning_limits(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(diagnostic) :: issue
        integer :: growth(2, 2), divisions, steps, limit
        logical :: correct

        growth = 1
        call splines%refinement_limits([2, 2], [1, 1], growth, divisions, steps)
        call splines%check_refinement([2, 2], [1, 1], growth, divisions, 0, issue)
        correct = issue%ok .and. divisions == steps + 1
        call splines%check_refinement([2, 2], [1, 1], growth, divisions, 1, issue)
        correct = correct .and. issue%has_error()
        growth(:, 2) = 0
        call splines%check_refinement([2, 2], [1, 1], growth, divisions, 1, issue)
        correct = correct .and. issue%ok
        call ut%test(ti)%check(name="refinement limits account for all active axes", &
            res=correct, expected=.true., group="core_numerics")
        ti = ti + 1

        limit = cad_topology%axis_cell_limit(3, 1)
        call cad_topology%check_samples(reshape([limit + 1, 2, 2], [3, 1]), issue)
        correct = issue%ok
        call cad_topology%check_samples(reshape([limit + 2, 2, 2], [3, 1]), issue)
        correct = correct .and. issue%has_error()
        call cad_topology%check_samples(reshape([limit + 2, 2, 1], [3, 1]), issue, dimension=2)
        correct = correct .and. issue%ok
        call ut%test(ti)%check(name="mesh sample limits preserve inactive directions", &
            res=correct, expected=.true., group="core_numerics")
        ti = ti + 1
    end subroutine check_planning_limits

    subroutine run_numerics_tests(ut, ti, export_directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: export_directory

        real(rk) :: corners(3,8), folded(3,4),value,ratio
        integer :: i,j
        call check_coordinate_frames(ut,ti)
        call check_frame_control_edits(ut,ti)
        do i=1,8
            corners(:,i)=[(real(ibits(i-1,j,1),rk),j=0,2)]
        end do
        call cad_topology%cell_quality(corners,3,value,ratio)
        call ut%test(ti)%check(name="Unit hex sampled quality",group="core_numerics",res=[value,ratio],expected=[1.0_rk,1.0_rk])
        ti=ti+1
        corners(1,:)=-corners(1,:)
        call cad_topology%cell_quality(corners,3,value,ratio)
        call ut%test(ti)%check(name="Reversed hex orientation",group="core_numerics",res=value,expected=-1.0_rk)
        ti=ti+1
        corners(2,:)=corners(2,:)*0.001_rk
        call cad_topology%cell_quality(corners(:,:4),2,value,ratio)
        call ut%test(ti)%check(name="Flat slender quad edge ratio",group="core_numerics",res=ratio,expected=0.001_rk)
        ti=ti+1
        folded=corners(:,:4)
        folded(:,4)=0.4_rk*(folded(:,2)+folded(:,3))
        call cad_topology%cell_quality(folded,2,value,ratio)
        call ut%test(ti)%check(name="Folded surface cell",group="core_numerics",res=value<0,expected=.true.)
        ti=ti+1
        corners(:,2)=corners(:,1)
        call cad_topology%cell_quality(corners(:,:2),1,value,ratio)
        call ut%test(ti)%check(name="Collapsed segment",group="core_numerics",res=[value,ratio],expected=[0.0_rk,0.0_rk])
        ti=ti+1

        call check_basis_bspline(ut, ti)
        call check_basis_bspline_der(ut, ti)
        call check_first_derivative_only(ut, ti)
        call check_second_derivative_with_lower_orders(ut, ti)
        call check_second_derivative_with_first(ut, ti)
        call check_second_derivative_only(ut, ti)
        call check_basis_out_of_bounds_low(ut, ti)
        call check_basis_out_of_bounds_high(ut, ti)
        call check_ndgrid2_shape(ut, ti)
        call check_dyad(ut, ti)
        call check_kron_vector(ut, ti)
        call check_kron_matrix(ut, ti)
        call check_vector_operations(ut, ti)
        call check_knot_operations(ut, ti)
        call check_grid_shapes(ut, ti)
        call check_small_matrices(ut, ti)
        call check_solve_linear_system(ut, ti)
        call check_insert_knot_last_index(ut, ti)
        call check_elevate_degree_nc(ut, ti)
        call check_gauss_legendre_1d_pts(ut, ti)
        call check_gauss_legendre_2d_shape(ut, ti)
        call check_gauss_legendre_3d_size(ut, ti)
        call check_ascii_vtk_export(ut, ti, export_directory)
        call check_uniform_linspace(ut, ti)
        call check_kron3_product(ut, ti)
        call check_curve_cells_c0(ut, ti)
        call check_curve_cells_cn(ut, ti)
        call check_surface_cells_c0(ut, ti)
        call check_surface_cells_cn(ut, ti)
        call check_volume_cells_c0(ut, ti)
        call check_volume_cells_cn(ut, ti)
        call check_inv_3x3(ut, ti)
        call check_inv_rectangular_3x2(ut, ti)
        call check_inv_rectangular_2x3(ut, ti)
        call check_inv_identity(ut, ti)
        call check_kron_eye_block_diag(ut, ti)
        call check_kronecker_vector_order(ut, ti)
        call check_kron3_values_mixed(ut, ti)
        call check_kron3_associativity_vec(ut, ti)
        call check_kron3_values_ordering(ut, ti)
        call check_kron3_noncommutative(ut, ti)
        call check_valid_knot_vector_nonopen(ut, ti)
        call check_basis_nonopen_sum(ut, ti)
        call check_basis_nonopen_inactive_span(ut, ti)
        call check_fill_uniform_range(ut, ti)
        call check_fill_uniform_single(ut, ti)
        call check_boundary_index_2d_umax(ut, ti)
        call check_boundary_index_3d_wmax(ut, ti)
        call check_infer_knot_shape_2d(ut, ti)
        call check_infer_knot_shape_3d(ut, ti)
        call check_disjoint_set_map(ut, ti)
        call check_boundary_index_2d_reverse(ut, ti)
        call check_boundary_index_3d_swap_flip_reverse(ut, ti)
        call check_solve_spd_banded_tridiagonal(ut, ti)
        call check_infer_knot_shape_2d_rejects_empty_knot(ut, ti)
        call check_infer_knot_shape_3d_rejects_empty_knot(ut, ti)
        call check_valid_knot_vector_rejects_nan(ut, ti)
        call check_basis_derivative_order_above_degree(ut, ti)
        call check_valid_knot_vector_tiny_scale(ut, ti)
        call check_basis_tiny_scale_partition(ut, ti)
        call check_basis_rejects_short_knot_vector(ut, ti)
        call check_elemconn_cn_nonopen_actual_multiplicity(ut, ti)
        call check_elemconn_cn_rejects_invalid_node_count(ut, ti)
        call check_sparse_left_matmul_values(ut, ti)
        call check_sparse_left_matmul_rejects_shape_mismatch(ut, ti)
        call check_basis_repeated_active_start_sum(ut, ti)
        call check_basis_repeated_active_start_derivative_sum(ut, ti)
        call check_inv_singular_returns_empty(ut, ti)
        call check_solve_nonsquare_returns_empty(ut, ti)
        call check_solve_singular_returns_empty(ut, ti)
        call check_solve_spd_banded_mismatch_returns_empty(ut, ti)
        call check_solve_spd_banded_non_spd_returns_empty(ut, ti)
        call check_gauss_invalid_interval_returns_nan_points(ut, ti)
        call check_vtk_input_validation(ut, ti, export_directory)
        call check_valid_knot_vector_translated_tight(ut, ti)
        call check_basis_sum_translated_tight(ut, ti)
        call check_basis_all_derivatives_partition(ut, ti)
        call check_high_degree_elevation(ut, ti)
        call check_family_knot_validity(ut, ti)
        call check_family_active_domains(ut, ti)
        call check_family_active_spans(ut, ti)
        call check_family_knot_multiplicities(ut, ti)
        call check_family_basis_partition(ut, ti)
        call check_family_derivative_sum(ut, ti)
        call check_full_break_insertion_last_index(ut, ti)
        call check_boundary_layer_index_1d_left(ut, ti)
        call check_boundary_layer_index_1d_right(ut, ti)
        call check_boundary_layer_index_1d_invalid_side(ut, ti)
        call check_map_parameter_wrapping_interior(ut, ti)
        call check_boundary_index_2d_vmin(ut, ti)
        call check_boundary_index_3d_vmin(ut, ti)
        call check_boundary_index_3d_wmin(ut, ti)
        call check_boundary_index_3d_invalid_side(ut, ti)
        call check_boundary_layer_index_2d_vmin(ut, ti)
        call check_boundary_layer_index_2d_vmax_reverse(ut, ti)
        call check_boundary_layer_index_3d_vmin(ut, ti)
        call check_boundary_layer_index_3d_wmin(ut, ti)
        call check_boundary_layer_index_3d_invalid_side(ut, ti)
        call check_knot_tolerance_empty_vector(ut, ti)
        call check_zero_knot_insertion_identity(ut, ti)
        call check_zero_degree_elevation_identity(ut, ti)
        call check_negative_degree_elevation_diagnostic(ut, ti)
        call check_binary_vtk_big_endian_representation(ut, ti, export_directory)
        call check_a5_8_rejects_geometry_changing_removal(ut, ti)
        call check_verified_periodic_topology(ut, ti)
        call check_periodic_knot_extension_rejection(ut, ti)
        call check_periodic_control_closure_rejection(ut, ti)
        call check_periodic_weight_closure_rejection(ut, ti)
        call check_small_nonsymmetric_dense_solve(ut, ti)
        call check_small_spd_dense_solve(ut, ti)
        call check_scale_separated_lu_pivots(ut, ti)
        call check_small_scale_inverse(ut, ti)
        call check_large_scale_inverse(ut, ti)
        call check_ill_conditioned_inverse_rejection(ut, ti)
        call check_small_scale_banded_spd_solve(ut, ti)
        call check_singular_banded_spd_rejection(ut, ti)
        call check_scaled_periodic_seam_rejection(ut, ti)
        call check_pivoted_qr_least_squares(ut, ti)
        call check_local_rational_jets_with_oversized_workspaces(ut, ti)
        call check_scaled_integration_products(ut, ti)
        call check_embedded_jacobian_qr(ut, ti)
        call check_active_element_span_lookup(ut, ti)
        call check_inverse_chain_rule(ut, ti)
        call check_closed_endpoint_traces(ut, ti)
        call check_tensor_refinement_maps(ut, ti)
        call check_refinement_packing(ut, ti)
        call check_planning_limits(ut, ti)

        call check_padded_basis(ut, ti)
    end subroutine run_numerics_tests

    subroutine check_padded_basis(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(rk), parameter :: knots(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk) :: du(0:2,0:1), dv(0:2,0:1), identity(0:2,0:0), values(4)
        real(rk) :: gradient(4,2), hessian(4,2,2), unused_v(0:2,0:0)
        real(rk), parameter :: unit_axis(3)=[1.0_rk,0.0_rk,0.0_rk]
        integer :: first(2),order
        logical :: valid

        call splines%tensor_basis_jet([0.25_rk,0.5_rk],knots,knots,degree=[1,1],nc=[2,2],order=0, &
           first=first,basis=values,ders1=du,ders2=dv,ders3=identity)
        call ut%test(ti)%check(name="Surface basis with padded derivative tables",res=values, &
           expected=[0.375_rk,0.125_rk,0.375_rk,0.125_rk],tol=64*epsilon(1.0_rk),group="core_numerics")
        ti = ti + 1

        valid=.true.
        do order=1,2
            call splines%tensor_basis_jet([0.25_rk,0.5_rk],knots,knots,degree=[1,1],nc=[2,2],order=order, &
                first=first,basis=values,gradient=gradient,hessian=hessian,ders1=du,ders2=dv,ders3=identity)
            valid=valid.and.all(first==1).and.all(identity(:,0)==unit_axis).and.sum(values)==1.0_rk
            valid=valid.and.all(gradient(:,1)==[-0.5_rk,0.5_rk,-0.5_rk,0.5_rk])
            valid=valid.and.all(gradient(:,2)==[-0.75_rk,-0.25_rk,0.75_rk,0.25_rk])
            if (order==2) then
                valid=valid.and.all(hessian(:,1,2)==[1.0_rk,-1.0_rk,-1.0_rk,1.0_rk])
                valid=valid.and.all(hessian(:,2,1)==hessian(:,1,2))
            end if
        end do
        call ut%test(ti)%check(name="Surface gradients and Hessians with an inactive W axis", &
            res=valid,expected=.true.,group="core_numerics")
        ti=ti+1

        call splines%tensor_basis_jet([0.25_rk],knots,degree=[1],nc=[2],order=2,first=first(:1),basis=values(:2), &
            gradient=gradient(:2,:1),hessian=hessian(:2,:1,:1),ders1=du,ders2=unused_v,ders3=identity)
        valid=all(unused_v(:,0)==unit_axis).and.all(identity(:,0)==unit_axis).and.first(1)==1
        valid=valid.and.all(values(:2)==[0.75_rk,0.25_rk]).and.all(gradient(:2,1)==[-1.0_rk,1.0_rk])
        call ut%test(ti)%check(name="Curve basis with inactive V and W axes", &
            res=valid.and.all(hessian(:2,1,1)==0.0_rk),expected=.true.,group="core_numerics")
        ti=ti+1
    end subroutine check_padded_basis

end module test_core_numerics
