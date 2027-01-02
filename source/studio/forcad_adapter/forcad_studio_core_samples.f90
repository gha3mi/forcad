module forcad_studio_core_samples
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume
    implicit none(type, external)
    private

    public :: make_sample_patch

contains

    subroutine make_sample_patch(kind,variant,geometry)
        integer, intent(in) :: kind,variant
        class(*), allocatable, intent(out) :: geometry
        real(rk), parameter :: curve_controls(3,3)=reshape([ &
            0.0_rk,0.5_rk,1.0_rk, 0.0_rk,1.0_rk,0.0_rk, 0.0_rk,0.0_rk,0.0_rk],[3,3])
        type(curve_t) :: curve
        type(surface_t) :: surface
        type(volume_t) :: volume

        select case(kind)
        case(1)
            if(variant==2)then
                curve=make_showcase_curve()
            else
                call curve%define(points=curve_controls)
            end if
            allocate(geometry,source=curve)
        case(2)
            if(variant==2)then
                surface=make_showcase_surface()
            else
                call surface%rectangle(lengths=[1.0_rk,1.0_rk],counts=[2,2])
            end if
            allocate(geometry,source=surface)
        case(3)
            if(variant==2)then
                volume=make_showcase_volume()
            else
                call volume%box(lengths=[1.0_rk,1.0_rk,1.0_rk],counts=[2,2,2])
            end if
            allocate(geometry,source=volume)
        case default
            return
        end select
    end subroutine make_sample_patch

    function make_showcase_curve() result(curve)
        type(curve_t) :: curve
        real(rk), parameter :: knots(12)=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.19_rk,0.41_rk,0.62_rk,0.81_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk]
        ! The centerline rises into two banks and drops through the middle turn.
        real(rk), parameter :: controls(8,3)=reshape([ &
            -1.65_rk,-1.20_rk,-0.72_rk,-0.15_rk,0.32_rk,0.88_rk,1.30_rk,1.74_rk, &
             -0.48_rk, -0.40_rk, 0.88_rk,1.18_rk,-0.72_rk,-1.18_rk,0.26_rk,0.46_rk, &
              0.05_rk,  0.41_rk, 0.46_rk, 0.13_rk,-0.19_rk,  0.13_rk,0.55_rk,0.59_rk],[8,3])

        call curve%define(knots_u=knots,points=controls,degree=3)
        call curve%transform(angles=[30.0_rk, 0.0_rk, -37.0_rk] * (acos(-1.0_rk)/180.0_rk))
        call curve%transform(offset=[-3.3_rk,1.5_rk,0.25_rk])
    end function make_showcase_curve

    function make_showcase_surface() result(surface)
        type(surface_t) :: surface
        real(rk), parameter :: knots_u(9)=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.54_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: knots_v(8)=[0.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk,1.0_rk]
        ! Crosswise rows flare at their ends. U varies fastest in the control net.
        real(rk), parameter :: controls(20,3)=reshape([ &
            -1.40_rk,-0.93_rk,-0.16_rk,0.85_rk,1.48_rk, &
            -1.55_rk,-1.03_rk,-0.08_rk,0.90_rk,1.55_rk, &
            -1.58_rk,-1.08_rk,-0.11_rk,0.84_rk,1.56_rk, &
            -1.48_rk,-1.01_rk,-0.18_rk,0.77_rk,1.42_rk, &
            -1.15_rk,-1.20_rk,-1.11_rk,-1.02_rk,-0.98_rk, &
             -0.51_rk,-0.50_rk,-0.42_rk,-0.34_rk,-0.30_rk, &
              0.40_rk,0.45_rk,0.47_rk,0.46_rk,0.49_rk, &
             1.05_rk,1.16_rk,1.22_rk,1.18_rk,1.08_rk, &
              0.68_rk,0.61_rk,0.04_rk,-0.32_rk,-0.75_rk, &
              0.42_rk,0.24_rk,-0.28_rk,-0.08_rk,-0.29_rk, &
             -0.25_rk,-0.18_rk,-0.36_rk,0.26_rk,0.49_rk, &
             -0.61_rk,-0.35_rk,0.06_rk,0.81_rk,0.90_rk],[20,3])

        call surface%define(knots_u=knots_u,knots_v=knots_v,points=controls,degree=[3,3])
        call surface%transform(angles=[40.0_rk, 0.0_rk, 0.0_rk] * (acos(-1.0_rk)/180.0_rk))
        call surface%transform(offset=[-0.9_rk,-0.6_rk,0.18_rk])
    end function make_showcase_surface

    function make_showcase_volume() result(volume)
        type(volume_t) :: volume

        ! ForCAD builds the rational angular section, radial thickness, and axial depth.
        call volume%half_ring(center=[0.0_rk,0.0_rk,-0.57_rk],radius1=1.04_rk,radius2=1.625_rk,length=1.14_rk)
        call volume%transform(angles=[8.0_rk, -12.0_rk, -18.0_rk] * (acos(-1.0_rk)/180.0_rk))
        call volume%transform(offset=[2.3_rk,-2.7_rk,0.0_rk])
    end function make_showcase_volume


end module forcad_studio_core_samples
