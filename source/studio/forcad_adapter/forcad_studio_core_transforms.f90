module forcad_studio_core_transforms
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use forcad_core, only: transform_t => transform, rk, curve_t => curve, surface_t => surface, volume_t => volume, &
        multipatch_curve_t => multipatch_curve, multipatch_surface_t => multipatch_surface, &
        multipatch_volume_t => multipatch_volume
    use fordebug, only: debug
    implicit none(type, external)
    private

    public :: studio_native_patch, native_patch_kind, rotation_matrix, transform_patch, transform_assembly

    type :: studio_native_patch
        class(*), allocatable :: geometry
    end type studio_native_patch

contains

    integer function native_patch_kind(geometry) result(kind)
        class(*), intent(in) :: geometry
        kind=0
        select type(geometry)
        type is(curve_t)
            kind=1
        type is(surface_t)
            kind=2
        type is(volume_t)
            kind=3
        end select
    end function native_patch_kind

    pure function rotation_matrix(angles) result(matrix)
        real(c_double), intent(in) :: angles(3)
        real(c_double) :: matrix(3,3)

        type(transform_t) :: turn
        logical :: ok
        if(.not.all(ieee_is_finite(angles)))then
            matrix=ieee_value(0.0_c_double,ieee_quiet_nan)
            return
        end if
        call turn%set_euler_rotation(real(mod(angles,360.0_c_double),rk)*(acos(-1.0_rk)/180.0_rk),ok)
        matrix=real(turn%linear,c_double)
        if(.not.ok)matrix=ieee_value(0.0_c_double,ieee_quiet_nan)
    end function rotation_matrix

    logical function transform_patch(geometry,transform,diagnostic) result(valid)
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        type(transform_t), intent(in) :: transform

        valid=.false.
        select type(geometry)
        type is(curve_t)
            call geometry%transform(transform)
            if(present(diagnostic))diagnostic=geometry%err
            valid=geometry%err%ok
        type is(surface_t)
            call geometry%transform(transform)
            if(present(diagnostic))diagnostic=geometry%err
            valid=geometry%err%ok
        type is(volume_t)
            call geometry%transform(transform)
            if(present(diagnostic))diagnostic=geometry%err
            valid=geometry%err%ok
        end select
    end function transform_patch

    logical function transform_assembly(native_assembly,patch_kind,transform,patches,diagnostic) result(valid)
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(in) :: native_assembly
        integer, intent(in) :: patch_kind
        type(transform_t), intent(in) :: transform
        type(studio_native_patch), intent(out) :: patches(:)
        class(*), allocatable :: assembly
        integer :: i

        allocate(assembly,source=native_assembly)
        valid=.false.
        select type(assembly)
        type is(multipatch_curve_t)
            if(assembly%patch_count()/=size(patches).or.patch_kind/=1)return
            call assembly%transform(transform)
            if(present(diagnostic))diagnostic=assembly%err
            if(.not.assembly%err%ok)return
            if(.not.assembly%is_valid())return
            do i=1,size(patches)
                allocate(patches(i)%geometry,source=assembly%patch(i))
            end do
        type is(multipatch_surface_t)
            if(assembly%patch_count()/=size(patches).or.patch_kind/=2)return
            call assembly%transform(transform)
            if(present(diagnostic))diagnostic=assembly%err
            if(.not.assembly%err%ok)return
            if(.not.assembly%is_valid())return
            do i=1,size(patches)
                allocate(patches(i)%geometry,source=assembly%patch(i))
            end do
        type is(multipatch_volume_t)
            if(assembly%patch_count()/=size(patches).or.patch_kind/=3)return
            call assembly%transform(transform)
            if(present(diagnostic))diagnostic=assembly%err
            if(.not.assembly%err%ok)return
            if(.not.assembly%is_valid())return
            do i=1,size(patches)
                allocate(patches(i)%geometry,source=assembly%patch(i))
            end do
        class default
            return
        end select
        valid=.true.
    end function transform_assembly
end module forcad_studio_core_transforms
