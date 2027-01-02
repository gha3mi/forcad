! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Construct coordinate grids, control nets and tensor-product cell connectivity.
module forcad_core_grid

    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: connectivity_product, cells_c0, fill_uniform, box_controls, ndgrid, rectangle_controls

    integer, parameter, public :: quad_perimeter(4) = [1, 2, 4, 3]
    integer, parameter, public :: hex_face_perimeters(4, 6) = reshape([1, 3, 7, 5, 2, 4, 8, 6, 1, 2, 6, 5, 3, 4, 8, 7, &
        1, 2, 4, 3, 5, 6, 8, 7], [4, 6])

    type :: grid_operations
    contains

        procedure, private, nopass :: cells_c0_1d
        procedure, private, nopass :: cells_c0_2d
        procedure, private, nopass :: cells_c0_3d
        generic :: cells_c0 => cells_c0_1d, cells_c0_2d, cells_c0_3d
        procedure, private, nopass :: cells_cn_1d
        procedure, private, nopass :: cells_cn_2d
        procedure, private, nopass :: cells_cn_3d
        !> Build one-based connectivity from active knots and knot multiplicities.
        !!
        !! In each direction, `size(Xth)-1` supplies the number of active spans; the
        !! numerical values in `Xth` are not inspected. Interior entries
        !! `vecKnot_mul(2:nelem)` shift the first supported control index by the
        !! stored knot multiplicity. Entry 1 and the final active-endpoint
        !! multiplicity are not used. For a valid degree-\(p\) spline direction,
        !! the metadata must satisfy
        !!
        !! \[
        !! n_c=p+1+\sum_{i=2}^{n_e}s_i,
        !! \]
        !!
        !! where \(s_i\) is the multiplicity at the interior active knot preceding
        !! element \(i\). The routines check only basic array dimensions; callers
        !! must provide consistent positive multiplicities and control counts. At
        !! multiplicity \(s\), the spline space has guaranteed continuity
        !! \(C^{p-s}\). Returned support indices are one-based, with direction 1
        !! varying fastest.
        generic :: cells_cn => cells_cn_1d, cells_cn_2d, cells_cn_3d
        procedure, nopass :: fill_uniform
        procedure, nopass :: box => box_controls
        procedure, nopass :: linspace
        procedure, private, nopass :: ndgrid_2d
        procedure, private, nopass :: ndgrid_3d
        generic :: ndgrid => ndgrid_2d, ndgrid_3d
        procedure, nopass :: quad_offsets => quad_grid_offsets
        procedure, nopass :: rectangle => rectangle_controls
    end type grid_operations

    type(grid_operations), parameter, public :: grid = grid_operations()

    !> Build one-based \(C^0\) tensor-product element connectivity.
    !!
    !! These constructors describe a regular positive-degree \(C^0\) layout:
    !! each directional count must satisfy `nnode=nelem*p+1` with `p>=1`.
    !! Overloads accept scalar counts for curves and directional counts for
    !! surfaces or volumes. Direction 1 varies fastest in every element row.
    !! Use `cells_cn` or the rank-specific NURBS `elements` bindings for
    !! arbitrary knot vectors, repeated knots, or degree-zero spaces.
    interface cells_c0
        module procedure cells_c0_1d
        module procedure cells_c0_2d
        module procedure cells_c0_3d
    end interface cells_c0

    !> Form a two- or three-dimensional tensor-product coordinate grid.
    !!
    !! Returned point rows follow Fortran ordering: the first input vector
    !! varies fastest.
    interface ndgrid
        module procedure ndgrid_2d
        module procedure ndgrid_3d
    end interface ndgrid

contains

    !> Fill an existing array with inclusive uniformly spaced values.
    !!
    !! A one-element output receives `a`; an empty output is unchanged.
    !!
    pure subroutine fill_uniform(a, b, x)
        real(rk), intent(in) :: a
            !! First value.
        real(rk), intent(in) :: b
            !! Last value when `size(x)>1`.
        real(rk), intent(out), contiguous :: x(:)
            !! Caller-owned contiguous output array.
        integer :: n

        n = size(x)
        if (n < 1) return
        if (n == 1) then
            x(1) = a
        else
            do concurrent (integer :: i = 1:n)
                x(i) = a + (b - a) * real(i - 1, rk) / real(n - 1, rk)
            end do
        end if
    end subroutine fill_uniform

    !> Form all pairs from two directional coordinate vectors.
    !! Row `i+(j-1)*size(X_dir1)` contains
    !! `[X_dir1(i),X_dir2(j)]`.
    pure subroutine ndgrid_2d(x_dir1, x_dir2, xt)
        real(rk), intent(in), contiguous :: x_dir1(:), x_dir2(:)
        real(rk), allocatable, intent(out) :: xt(:, :)
        integer :: s1, s2

        s1 = size(x_dir1)
        s2 = size(x_dir2)
        allocate(xt(s1 * s2, 2))
        do concurrent (integer :: j = 1:s2, i = 1:s1)
            xt((j - 1) * s1 + i, 1) = x_dir1(i)
            xt((j - 1) * s1 + i, 2) = x_dir2(j)
        end do
    end subroutine ndgrid_2d

    !> Form all triples from three directional coordinate vectors.
    !! Direction 1 varies fastest, followed by directions 2 and 3.
    pure subroutine ndgrid_3d(x_dir1, x_dir2, x_dir3, xt)
        real(rk), intent(in), contiguous :: x_dir1(:), x_dir2(:), x_dir3(:)
        real(rk), allocatable, intent(out) :: xt(:, :)
        integer :: s1, s2, s3, idx

        s1 = size(x_dir1)
        s2 = size(x_dir2)
        s3 = size(x_dir3)
        allocate(xt(s1 * s2 * s3, 3))
        do concurrent (integer :: k = 1:s3, j = 1:s2, i = 1:s1) local(idx)
            idx = ((k - 1) * s2 + j - 1) * s1 + i
            xt(idx, 1) = x_dir1(i)
            xt(idx, 2) = x_dir2(j)
            xt(idx, 3) = x_dir3(k)
        end do
    end subroutine ndgrid_3d

    !> Allocate `n` inclusive uniformly spaced values from `a` to `b`.
    !! `n=1` returns `[a]`; `n<1` returns a zero-length array.
    pure function linspace(a, b, n) result(x)
        real(rk), intent(in) :: a, b
        integer, intent(in) :: n
        real(rk), allocatable :: x(:)

        if (n < 1) then
            allocate(x(0))
            return
        end if
        allocate(x(n))
        call fill_uniform(a, b, x)
    end function linspace

    !> Build curve connectivity for degree-`p` elements joined with \(C^0\).
    !! The required node count satisfies `nnode=nelem*p+1`.
    pure function cells_c0_1d(nnode, p) result(elemconn)
        integer, intent(in) :: nnode, p
        integer, allocatable :: elemconn(:, :)
        integer :: nelem

        if (p < 1 .or. nnode < 1) then
            allocate(elemconn(0, 0))
            return
        end if
        if (mod(nnode - 1, p) /= 0) then
            allocate(elemconn(0, 0))
            return
        end if

        nelem = (nnode - 1) / p

        allocate(elemconn(nelem, p + 1))
        do concurrent (integer :: e = 1:nelem, j = 0:p)
            elemconn(e, j + 1) = (e - 1) * p + 1 + j
        end do
    end function cells_c0_1d

    pure function quad_grid_offsets(width) result(offsets)
        integer, intent(in) :: width
        integer :: offsets(4), tensor(4)

        tensor = [0, 1, width, width + 1]
        offsets = tensor(quad_perimeter)
    end function quad_grid_offsets

    !> Build direction-1-fastest \(C^0\) tensor connectivity for a surface.
    !! The result has \((p_1+1)(p_2+1)\) local controls per element.
    pure function cells_c0_2d(nnode1, nnode2, p1, p2) result(elemconn)
        integer, intent(in) :: nnode1, nnode2, p1, p2
        integer, allocatable :: elemconn(:, :)

        elemconn = connectivity_product(cells_c0_1d(nnode1, p1), cells_c0_1d(nnode2, p2), nnode1)
    end function cells_c0_2d

    !> Build direction-1-fastest \(C^0\) tensor connectivity for a volume.
    !! The result has \((p_1+1)(p_2+1)(p_3+1)\) controls per element.
    pure function cells_c0_3d(nnode1, nnode2, nnode3, p1, p2, p3) result(elemconn)
        integer, intent(in) :: nnode1, nnode2, nnode3, p1, p2, p3
        integer, allocatable :: elemconn(:, :)

        elemconn = connectivity_product(cells_c0_2d(nnode1, nnode2, p1, p2), cells_c0_1d(nnode3, p3), nnode1 * nnode2)
    end function cells_c0_3d

    !> Build curve connectivity from distinct active knots and multiplicities.
    !! At an interior knot of multiplicity \(s\), adjacent degree-`p` elements
    !! share \(p-s+1\) basis functions and have guaranteed spline-space
    !! continuity \(C^{p-s}\). Special control data may produce smoother
    !! geometry than the underlying spline space. Knot values are not read;
    !! only `size(Xth)-1` determines the element count. The caller must ensure
    !! `nnode=p+1+sum(vecKnot_mul(2:nelem))` and valid multiplicities.
    !> Tensor product of element maps, with the left direction varying fastest.
    pure function connectivity_product(left, right, stride) result(elem)
        integer, intent(in) :: left(:, :), right(:, :), stride
        integer, allocatable :: elem(:, :)

        allocate(elem(size(left, 1) * size(right, 1), size(left, 2) * size(right, 2)))
        do concurrent (integer :: j = 1:size(right, 1), i = 1:size(left, 1), b = 1:size(right, 2), a = 1:size(left, 2))
            elem(i + size(left, 1) * (j - 1), a + size(left, 2) * (b - 1)) = left(i, a) + stride * (right(j, b) - 1)
        end do
    end function connectivity_product

    pure subroutine cells_cn_1d(nnode, p, xth, vecknot_mul, elemconn)
        integer, intent(in) :: nnode, p
            !! Control count and nonnegative polynomial degree.
        real(rk), intent(in), contiguous :: xth(:)
            !! Active-knot metadata; only its size is used.
        integer, intent(in), contiguous :: vecknot_mul(:)
            !! Run data whose entries `2:nelem` determine support shifts.
        integer, allocatable, intent(out) :: elemconn(:, :)
            !! One-based connectivity `[nelem,p+1]`, or shape `[0,0]` for invalid dimensions.

        integer :: nelem, i
        integer, allocatable :: pref(:)

        nelem = size(xth) - 1

        if (nnode < 1 .or. p < 0 .or. nelem < 1 .or. size(vecknot_mul) < nelem) then
            allocate(elemconn(0, 0))
            return
        end if

        allocate(elemconn(nelem, p + 1))
        allocate(pref(nelem))
        pref(1) = p + 1
        do i = 2, nelem
            pref(i) = pref(i - 1) + vecknot_mul(i)
        end do

        do concurrent (integer :: i = 1:nelem, j = 0:p)
            elemconn(i, j + 1) = pref(i) - p + j
        end do
    end subroutine cells_cn_1d

    !> Build surface connectivity as the tensor product of two span maps.
    !! Rows and local controls both use direction-1-fastest ordering. The knot
    !! values are not read; each directional size supplies its element count.
    !! Directional control counts and multiplicities must satisfy the scalar
    !! consistency relation documented by `cells_cn`.
    pure subroutine cells_cn_2d(nnode1, nnode2, p1, p2, xth1, xth2, vecknot_mul1, vecknot_mul2, elemconn)
        integer, intent(in) :: nnode1, nnode2, p1, p2
            !! Directional control counts and nonnegative polynomial degrees.
        real(rk), intent(in), contiguous :: xth1(:), xth2(:)
            !! Active-knot metadata; only the two array sizes are used.
        integer, intent(in), contiguous :: vecknot_mul1(:), vecknot_mul2(:)
            !! Stored multiplicities corresponding to `Xth1` and `Xth2`.
        integer, allocatable, intent(out) :: elemconn(:, :)
            !! Direction-1-fastest one-based connectivity, or shape `[0,0]` for invalid dimensions.

        integer, allocatable :: left(:, :), right(:, :)

        call cells_cn_1d(nnode1, p1, xth1, vecknot_mul1, left)
        call cells_cn_1d(nnode2, p2, xth2, vecknot_mul2, right)
        elemconn = connectivity_product(left, right, nnode1)
    end subroutine cells_cn_2d

    !> Build volume connectivity as the tensor product of three span maps.
    !! Rows and local controls both use direction-1-fastest ordering. Knot
    !! values are not read; directional array sizes supply element counts.
    !! Every directional control count and multiplicity vector must satisfy the
    !! scalar consistency relation documented by `cells_cn`.
    pure subroutine cells_cn_3d(nnode1, nnode2, nnode3, p1, p2, p3, xth1, xth2, xth3, vecknot_mul1, vecknot_mul2, &
        vecknot_mul3, elemconn)
        integer, intent(in) :: nnode1, nnode2, nnode3, p1, p2, p3
            !! Directional control counts and nonnegative polynomial degrees.
        real(rk), intent(in), contiguous :: xth1(:), xth2(:), xth3(:)
            !! Active-knot metadata; only the three array sizes are used.
        integer, intent(in), contiguous :: vecknot_mul1(:), vecknot_mul2(:), vecknot_mul3(:)
            !! Stored multiplicities corresponding to the directional active knots.
        integer, allocatable, intent(out) :: elemconn(:, :)
            !! Direction-1-fastest one-based connectivity, or shape `[0,0]` for invalid dimensions.

        integer, allocatable :: left(:, :), right(:, :)

        call cells_cn_2d(nnode1, nnode2, p1, p2, xth1, xth2, vecknot_mul1, vecknot_mul2, left)
        call cells_cn_1d(nnode3, p3, xth3, vecknot_mul3, right)
        elemconn = connectivity_product(left, right, nnode1 * nnode2)
    end subroutine cells_cn_3d

    !> Generate a uniformly spaced axis-aligned hexahedral control net.
    !!
    !! `L` and `nc` must each have exactly three entries and every count must be
    !! greater than one; these shape preconditions are not checked. Coordinates
    !! run from zero to the corresponding signed extent, so negative extents
    !! reverse an axis and a zero extent produces a degenerate net.
    !!
    pure function box_controls(l, nc) result(xc)
        real(rk), intent(in), contiguous :: l(:)
            !! Signed axis extents `[Lx,Ly,Lz]`.
        integer, intent(in), contiguous :: nc(:)
            !! Directional point counts `[nx,ny,nz]`, each greater than one. The result has shape `[product(nc),3]`,
            !! with x/direction 1 fastest.
        real(rk), allocatable :: xc(:, :)
        real(rk) :: d(3)
        integer :: idx

        d = l / real(nc - 1, rk)

        allocate(xc(nc(1) * nc(2) * nc(3), 3))
        do concurrent (integer :: k = 0:nc(3) - 1, j = 0:nc(2) - 1, i = 0:nc(1) - 1) local(idx)
            idx = i + nc(1) * (j + k * nc(2)) + 1
            xc(idx, 1) = real(i, rk) * d(1)
            xc(idx, 2) = real(j, rk) * d(2)
            xc(idx, 3) = real(k, rk) * d(3)
        end do
    end function box_controls

    !> Generate a uniformly spaced planar rectangular control net.
    !!
    !! `L` and `nc` must each have exactly two entries and every count must be
    !! greater than one; these shape preconditions are not checked. Coordinates
    !! run from zero to each signed extent and the third coordinate is zero.
    !!
    pure function rectangle_controls(l, nc) result(xc)
        real(rk), intent(in), contiguous :: l(:)
            !! Signed axis extents `[Lx,Ly]`.
        integer, intent(in), contiguous :: nc(:)
            !! Directional point counts `[nx,ny]`, each greater than one. The result has shape `[product(nc),3]`, lies
            !! in `z=0`, and stores x/direction 1 fastest.
        real(rk), allocatable :: xc(:, :)
        real(rk) :: d(2)
        integer :: idx

        d = l / real(nc - 1, rk)

        allocate(xc(nc(1) * nc(2), 3))
        do concurrent (integer :: j = 0:nc(2) - 1, i = 0:nc(1) - 1) local(idx)
            idx = i + j * nc(1) + 1
            xc(idx, 1) = real(i, rk) * d(1)
            xc(idx, 2) = real(j, rk) * d(2)
            xc(idx, 3) = 0.0_rk
        end do
    end function rectangle_controls
end module forcad_core_grid
