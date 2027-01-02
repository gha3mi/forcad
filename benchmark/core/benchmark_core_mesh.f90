!> Time assembly and production of native, connected hexahedral grids.
module benchmark_core_mesh
    use, intrinsic :: iso_fortran_env, only: real64
    use forcad_core, only: rk, diagnostic, surface, volume, multipatch_volume, mesh
    use benchmark_core_timing, only: measurement, checked_abs
    implicit none(type, external)
    private

    public :: assembly, mesh_volume, mesh_multipatch

contains

    ! Reverse V and W on alternate blocks so every join needs an oriented face map.
    subroutine prepare_blocks(blocks)
        type(volume), intent(out) :: blocks(:)
        integer :: i

        do i = 1, size(blocks)
            associate (block => blocks(i))
                call block%box([1.0_rk, 1.0_rk, 1.0_rk], counts=[2, 2, 2])
                call block%transform(offset=[real(i - 1, rk), 0.0_rk, 0.0_rk])
                if (mod(i, 2) == 0) then
                    block = block%reverse(2)
                    block = block%reverse(3)
                end if
                if (.not. block%err%ok) error stop block%err%get_message()
            end associate
        end do
    end subroutine prepare_blocks

    subroutine join_blocks(blocks, domain)
        type(volume), intent(in) :: blocks(:)
        type(multipatch_volume), intent(out) :: domain
        integer :: i, id

        do i = 1, size(blocks)
            call domain%add_patch(blocks(i), id=id)
            if (i > 1) call domain%connect(i - 1, "u_max", i, "u_min", reverse=.true., continuity=0)
            if (.not. domain%err%ok) error stop domain%err%get_message()
            if (id /= i) error stop "Unexpected block numbering"
        end do
    end subroutine join_blocks

    ! The same face orientation applies to the control net and the sampled mesh.
    subroutine check_interfaces(cells, patches, divisions)
        integer, intent(in) :: cells(:, :), patches, divisions
        integer :: patch, j, k, left, right

        if (any(shape(cells) /= [patches * divisions**3, 8])) error stop "Incorrect hex count"
        do patch = 1, patches - 1
            do k = 0, divisions - 1
                do j = 0, divisions - 1
                    left = (patch - 1) * divisions**3 + divisions * (1 + j + divisions * k)
                    right = (patch + 1) * divisions**3 - (j + divisions * k + 1) * divisions + 1
                    if (any(cells(left, [2, 4, 6, 8]) /= cells(right, [7, 5, 3, 1]))) error stop "Nonconforming face"
                end do
            end do
        end do
    end subroutine check_interfaces

    subroutine assembly(scale, m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(volume) :: blocks(2 * scale), member
        type(multipatch_volume) :: domain
        integer, allocatable :: cells(:, :)
        real(rk), parameter :: offset(3) = [2, 3, 4], uvw(3) = [0.37_rk, 0.24_rk, 0.62_rk]
        real(rk) :: expected(3)
        integer :: i

        call prepare_blocks(blocks)
        m%work = size(blocks)
        call m%start()
        call join_blocks(blocks, domain)
        cells = domain%elements(shared=.true.)
        call domain%transform(offset=offset)
        call m%stop()

        if (.not. domain%err%ok) error stop domain%err%get_message()
        if (.not. domain%is_valid() .or. domain%connection_count() /= m%work - 1) error stop "Invalid assembly"
        call check_interfaces(cells, m%work, 1)
        if (maxval(cells) /= 4 * (m%work + 1)) error stop "Incorrect shared control count"
        do i = 1, m%work
            member = domain%patch(i)
            expected = uvw
            expected(1) = uvw(1) + i - 1
            if (mod(i, 2) == 0) expected(2:) = 1 - uvw(2:)
            call m%check(real(maxval(checked_abs(member%evaluate(uvw) - offset - expected)), real64))
        end do
    end subroutine assembly

    subroutine mesh_volume(scale, m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(surface) :: ring
        type(volume) :: pipe
        type(mesh) :: grid
        type(diagnostic) :: issue
        integer :: nu, nv, nw, i, j, k, id, expected(8), cell
        real(rk) :: radial
        logical :: ok

        nu = 12 * scale
        nv = 4 * scale
        nw = 3 * scale
        call ring%ring(center=[0.0_rk, 0.0_rk, 0.0_rk], radius1=1.0_rk, radius2=2.0_rk)
        if (.not. ring%err%ok) error stop ring%err%get_message()
        call pipe%extrude(ring, [0.0_rk, 0.0_rk, 3.0_rk])
        if (.not. pipe%err%ok) error stop pipe%err%get_message()

        m%work = nu * nv * nw
        call m%start()
        call grid%generate(pipe, [nu + 1, nv + 1, nw + 1], ok, issue)
        call m%stop()

        if (.not. ok) error stop issue%get_message()
        if (size(grid%points, 1) /= (nu + 1) * (nv + 1) * (nw + 1)) error stop "Invalid mesh nodes"
        if (any(shape(grid%cells) /= [m%work, 8])) error stop "Invalid mesh dimensions"
        do k = 0, nw
            do j = 0, nv
                radial = 1 + real(j, rk) / nv
                do i = 0, nu
                    id = 1 + i + (nu + 1) * (j + (nv + 1) * k)
                    call m%check(real(norm2(checked_abs(grid%points(id, 1:2))) - radial, real64))
                    call m%check(real(grid%points(id, 3) - 3 * real(k, rk) / nw, real64))
                    if (i == nu .or. j == nv .or. k == nw) cycle
                    cell = 1 + i + nu * (j + nv * k)
                    expected(1:4) = id + [0, 1, nu + 1, nu + 2]
                    expected(5:8) = expected(1:4) + (nu + 1) * (nv + 1)
                    if (any(grid%cells(cell, :) /= expected)) error stop "Invalid hex connectivity"
                end do
            end do
        end do
    end subroutine mesh_volume

    subroutine mesh_multipatch(scale, m)
        integer, intent(in) :: scale
        type(measurement), intent(inout) :: m
        type(volume) :: blocks(2 * scale)
        type(multipatch_volume) :: domain
        type(mesh) :: grid
        type(diagnostic) :: issue
        integer :: divisions, nodes, i
        real(rk) :: index_xyz(3)
        logical :: ok

        call prepare_blocks(blocks)
        call join_blocks(blocks, domain)
        divisions = 4 * scale
        m%work = size(blocks) * divisions**3
        call m%start()
        call domain%sample(counts=[divisions + 1, divisions + 1, divisions + 1])
        call grid%from_samples(domain, ok, issue)
        call m%stop()

        if (.not. domain%err%ok) error stop domain%err%get_message()
        if (.not. ok) error stop issue%get_message()
        call check_interfaces(grid%cells, size(blocks), divisions)
        nodes = (size(blocks) * divisions + 1) * (divisions + 1)**2
        if (any(shape(grid%points) /= [nodes, 3])) error stop "Incorrect joined node count"
        if (minval(grid%cells) /= 1 .or. maxval(grid%cells) /= nodes) error stop "Invalid joined node numbering"
        do i = 1, nodes
            index_xyz = grid%points(i, :) * divisions
            call m%check(real(maxval(checked_abs(index_xyz - anint(index_xyz))), real64))
        end do
    end subroutine mesh_multipatch
end module benchmark_core_mesh
