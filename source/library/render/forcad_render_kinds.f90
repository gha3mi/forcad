!> Rendering uses double precision for geometry and lighting independently of the Core build precision.
!! Pixel storage and file formats use explicit kinds at their conversion boundaries.
module forcad_render_kinds

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none(type, external)
    private

    public :: dp, pi
    real(dp), parameter :: pi = acos(-1.0_dp)
end module forcad_render_kinds
