!===============================================================================
! author: Seyed Ali Ghasemi
!> license: BSD 3-Clause
!> Tensor-product construction and interpolation operations for NURBS geometry.
!!
!! The public generics construct a higher-rank NURBS object without sampling
!! the source geometry. Polynomial source objects remain polynomial except for
!! revolution, which necessarily introduces the rational quadratic weights of
!! exact circular arcs.
!!
!! **Constructions**
!!
!! - `extrude` forms
!!   \(\mathbf{S}(u,v)=\mathbf{C}(u)+v\mathbf d\) or
!!   \(\mathbf{V}(u,v,w)=\mathbf{S}(u,v)+w\mathbf d\), with degree one and
!!   active interval \([0,1]\) in the new direction.
!! - `revolve` constructs exact rational quadratic-arc control layers about a
!!   three-dimensional axis. Arc endpoints are rotated source controls; each
!!   intermediate control lies at the intersection of endpoint tangents. For
!!   unit axis \(\widehat{\mathbf a}\), axis point \(\mathbf a_0\),
!!   \(\mathbf r=(\mathbf I-\widehat{\mathbf a}\widehat{\mathbf a}^{T})
!!   (\mathbf P-\mathbf a_0)\), and axial projection
!!   \(\mathbf h=\widehat{\mathbf a}\widehat{\mathbf a}^{T}
!!   (\mathbf P-\mathbf a_0)\), Rodrigues' formula gives
!!
!!   \[
!!   \mathcal R_\theta(\mathbf P)=\mathbf a_0+\mathbf h+
!!   \cos\theta\,\mathbf r+
!!   \sin\theta\,(\widehat{\mathbf a}\mathbin{\times}\mathbf r).
!!   \]
!!
!!   The signed angle is split into exact rational quadratic arcs no larger
!!   than \(\pi/2\).
!! - `sweep` forms the translational tensor product
!!   \(\mathbf S(u,v)=\mathbf P(u)+\mathbf Q(v)-\mathbf o\), with
!!   tensor-product weights \(w^P_iw^Q_j\). It intentionally keeps the profile
!!   frame fixed; it is not a Frenet-, rotation-minimizing-, or guide-rail
!!   sweep.
!! - `loft` globally interpolates compatible sections in homogeneous
!!   coordinates. Section degree, control-net shape, coordinate dimension, and
!!   inherited wrapping mode must agree. Knot arrays must have equal shape and
!!   agree within the precision-scaled tolerance documented by
!!   `same_knot_vector`; the first section's knots are retained.
!!
!! For a loft through homogeneous section controls \(\mathbf H_i^{(\ell)}\)
!! at parameters \(t_\ell\), the new controls satisfy
!!
!! \[
!! \sum_{j=1}^{n_s}N_{j,q}(t_\ell)\mathbf Q_{ij}
!!   =\mathbf H_i^{(\ell)},\qquad \ell=1,\ldots,n_s.
!! \]
!!
!! Thus the supplied homogeneous control data are reproduced to the accepted
!! linear-system residual; no sampled fitting approximation is introduced. If
!! all section knots are identical, this reproduces each section geometry at
!! its supplied loft parameter. If knots differ only within the accepted
!! tolerance, the output still uses the first section's knots and exact equality
!! to every independently parameterized input section is not asserted. A result
!! is accepted only when all interpolated homogeneous weights remain finite and
!! strictly positive.
!!
!! Invalid input produces an invalid result whose `err` member describes the
!! failure. No partially constructed geometry is returned.
!!
!! **Reference**
!!
!! L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer,
!! 1997, Chapters 8, 9, and 11.
!! [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
module forcad_nurbs_construction

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug, debug_error
    use forcad_kinds, only: rk
    use forcad_utils, only: axis_rotation,plane_reflection
    use forcad_multipatch, only: opposite_side
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forcad_utils, only: basis_bspline, solve, coordinate_frame, place_frame_controls
    use, intrinsic :: iso_fortran_env, only: int64

    implicit none

    private
    public fillet_corners_checked, chamfer_corners_checked, corner_candidates
    public circular_arc, extrude, revolve, sweep, loft, loft_matched, sweep_follow, fillet_corner, chamfer_corner

    public :: geometry_pattern,mirror_copy,linear_pattern,circular_pattern,pattern_step,pattern_extent,pattern_full
    public :: pattern_placement,apply_pattern_placement,pattern_side,pattern_join
    integer,parameter :: mirror_copy=1,linear_pattern=2,circular_pattern=3
    integer,parameter :: pattern_step=1,pattern_extent=2,pattern_full=3

    !> A mirror or indexed sequence of placements for additional copies of a patch.
    type :: geometry_pattern
        integer :: mode=0,copies=1
        real(rk) :: direction(3)=[1.0_rk,0.0_rk,0.0_rk],origin(3)=0,angle=0
        integer :: spacing=pattern_step
    end type

    public :: loft_checked
    !> Interpolate ordered sections and return a diagnostic when construction fails.
    interface loft_checked
        module procedure loft_curves_checked, loft_surfaces_checked
    end interface

    public :: fill_matched_checked
    !> Orient four edges or six faces and match their spline spaces before transfinite interpolation.
    !! The anchor is the one-based input used as U min; its increasing axes fix the other directions.
    !! The side maps report input indices and signed input axes in U, V, W min/max order.
    interface fill_matched_checked
        module procedure fill_matched_curves, fill_matched_surfaces
    end interface

    public :: loft_matched_checked
    !> Match spline spaces and orientations before interpolating, with a diagnostic on failure.
    interface loft_matched_checked
        module procedure loft_matched_curves_checked, loft_matched_surfaces_checked
    end interface

    public :: sweep_follow_checked
    !> Carry a section along a smooth path and return the reason if its frame cannot be constructed.
    interface sweep_follow_checked
        module procedure sweep_follow_curve_checked, sweep_follow_surface_checked
    end interface

    public :: place_profile
    interface place_profile
        module procedure place_curve_profile,place_surface_profile
    end interface

    interface loft_matched
        module procedure loft_matched_curves, loft_matched_surfaces
    end interface

    interface sweep_follow
        module procedure sweep_follow_curve, sweep_follow_surface
    end interface

    real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]

    !> Construct a degree-one extrusion of a curve or surface.
    !!
    !! Curve input returns a surface; surface input returns a volume. The source
    !! directions are copied exactly and the new direction has knot vector
    !! `[0,0,1,1]`, degree one, and no parameter wrapping.
    interface extrude
        module procedure extrude_curve
        module procedure extrude_surface
    end interface

    !> Construct an exact rational revolution of a curve or surface.
    !!
    !! Curve input returns a surface and surface input returns a volume. The
    !! output adds a quadratic rational direction whose control count and knot
    !! multiplicities depend only on the number of at-most-quarter-circle arcs.
    interface revolve
        module procedure revolve_curve
        module procedure revolve_surface
    end interface

    !> Construct a fixed-frame translational sweep along a NURBS curve.
    !!
    !! The first argument is a curve or surface profile and the second argument
    !! is the spine curve. Source knot vectors, degrees, and wrapping policies
    !! are retained in their corresponding output directions.
    interface sweep
        module procedure sweep_curve
        module procedure sweep_surface
    end interface

    !> Interpolate compatible curve or surface sections in homogeneous space.
    !!
    !! Curve sections return a surface and surface sections return a volume.
    !! The output interpolation direction uses an averaged clamped knot vector;
    !! its degree defaults to `min(3,size(sections)-1)`.
    interface loft
        module procedure loft_curves
        module procedure loft_surfaces
    end interface

contains

    !> Return the exact affine placement of additional copy i relative to the original.
    pure subroutine pattern_placement(pattern,i,linear,offset,pivot,error,step_angle)
        type(geometry_pattern),intent(in) :: pattern
        integer,intent(in) :: i
        real(rk),intent(out) :: linear(3,3),offset(3),pivot(3)
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(out) :: step_angle
        real(rk) :: angle,step,factor
        integer(int64) :: positions,index
        logical :: ok
        linear=reshape([1,0,0,0,1,0,0,0,1],[3,3])
        offset=0
        pivot=0
        if (present(step_angle)) step_angle=0
        error='Choose a copy index between one and the number of additional copies.'
        if (i<1.or.i>pattern%copies) return
        error='Supply a nonzero, finite direction.'
        if (.not.all(ieee_is_finite(pattern%direction)).or.all(pattern%direction==0)) return
        select case(pattern%mode)
        case(mirror_copy)
            error='Mirror creates one reflected copy.'
            if (pattern%copies/=1.or.pattern%spacing/=pattern_step) return
            pivot=pattern%origin
            call plane_reflection(pattern%direction,linear,ok)
        case(linear_pattern)
            select case(pattern%spacing)
            case(pattern_step)
                factor=real(i,rk)
            case(pattern_extent)
                factor=real(i,rk)/real(pattern%copies,rk)
            case default
                error='Choose step or total extent for a linear pattern.'
                return
            end select
            error='Linear displacement exceeds the representable range.'
            if (factor>1) then
                if (any(abs(pattern%direction)>huge(factor)/factor)) return
            end if
            offset=pattern%direction*factor
            error='The requested linear spacing is too small to represent.'
            if (all(offset==0)) return
            ok=all(ieee_is_finite(offset))
        case(circular_pattern)
            pivot=pattern%origin
            error='Supply a finite angle in degrees.'
            if (.not.ieee_is_finite(pattern%angle)) return
            select case(pattern%spacing)
            case(pattern_step)
                step=pattern%angle
                angle=real(i,rk)*mod(step,360.0_rk)
            case(pattern_extent)
                step=pattern%angle/real(pattern%copies,rk)
                angle=(real(i,rk)/real(pattern%copies,rk))*pattern%angle
            case(pattern_full)
                positions=int(pattern%copies,int64)+1_int64
                index=i
                if (index>positions/2) index=index-positions
                step=sign(360.0_rk,pattern%angle)/real(positions,rk)
                angle=sign(360.0_rk,pattern%angle)*(real(index,rk)/real(positions,rk))
            case default
                error='Choose step, total extent or full circle for a circular pattern.'
                return
            end select
            error='A circular copy coincides with the source. Use full circle to exclude the repeated endpoint.'
            if (mod(angle,360.0_rk)==0) return
            if (present(step_angle)) step_angle=step
            call axis_rotation(pattern%direction,angle,linear,ok)
        case default
            error='Choose mirror, linear pattern or circular pattern.'
            return
        end select
        error='The placement needs a finite origin and a representable transform.'
        if (ok.and.all(ieee_is_finite(pivot))) error=''
    end subroutine

    !> Apply one placement to a source copy, preserving the orientation of mirrored volumes.
    pure subroutine apply_pattern_placement(geometry,pattern,i,error)
        class(*),intent(inout) :: geometry
        type(geometry_pattern),intent(in) :: pattern
        integer,intent(in) :: i
        character(:),allocatable,intent(out) :: error
        real(rk) :: linear(3,3),offset(3),pivot(3)
        logical :: ok
        call pattern_placement(pattern,i,linear,offset,pivot,error)
        if (len(error)>0) return
        error='A pattern source must be a valid NURBS curve, surface or volume in physical space.'
        select type(geometry)
        type is(nurbs_curve)
            if (.not.geometry%is_valid()) return
            call geometry%transform(linear,offset,pivot,spatial=.true.)
            ok=geometry%is_valid()
        type is(nurbs_surface)
            if (.not.geometry%is_valid()) return
            call geometry%transform(linear,offset,pivot,spatial=.true.)
            ok=geometry%is_valid()
        type is(nurbs_volume)
            if (.not.geometry%is_valid()) return
            if (pattern%mode==mirror_copy) geometry=geometry%reparameterize([-1,-2,-3])
            call geometry%transform(linear,offset,pivot,spatial=.true.)
            ok=geometry%is_valid()
        class default
            return
        end select
        if (ok) then
            error=''
        else
            error='The patch could not be placed in three-dimensional space.'
        end if
    end subroutine

    !> Return the boundary identifier after a pattern placement.
    elemental integer function pattern_side(mode,rank,side) result(mapped)
        integer,intent(in) :: mode,rank,side
        mapped=side
        if (rank==3.and.mode==mirror_copy) mapped=opposite_side(side)
    end function

    !> Map interface sides and normalized-coordinate derivative fields to the placed patches.
    pure subroutine pattern_join(mode,rank,side_a,side_b,reparameterization,transition_jet,projective_jet)
        integer,intent(in) :: mode,rank
        integer,intent(inout) :: side_a,side_b
        real(rk),optional,intent(inout) :: reparameterization(:),transition_jet(:,:,:,:),projective_jet(:,:,:)
        integer :: i
        if (rank/=3.or.mode/=mirror_copy) return
        side_a=pattern_side(mode,rank,side_a)
        side_b=pattern_side(mode,rank,side_b)
        if (present(reparameterization)) reparameterization(2::2)=-reparameterization(2::2)
        if (present(transition_jet)) then
            do i=1,size(transition_jet,4)
                transition_jet(:,:,:,i)=(-1)**(i-1)*transition_jet(size(transition_jet,1):1:-1,size(transition_jet,2):1:-1,:,i)
            end do
        end if
        if (present(projective_jet)) then
            do i=1,size(projective_jet,3)
                projective_jet(:,:,i)=(-1)**(i-1)*projective_jet(size(projective_jet,1):1:-1,size(projective_jet,2):1:-1,i)
            end do
        end if
    end subroutine

    pure function place_curve_profile(profile,frame) result(placed)
        type(nurbs_curve),intent(in) :: profile
        type(coordinate_frame),intent(in) :: frame
        type(nurbs_curve) :: placed
        real(rk),allocatable :: xyz(:,:),weights(:)
        if (.not.profile%err%ok.or..not.profile%is_valid().or..not.profile%in_xy_plane()) then
            call construction_error(placed%err,'place_profile','Choose a valid XY curve.')
            return
        end if
        call embed_profile_controls(profile%get_Xc(),frame,xyz,placed%err)
        if (.not.placed%err%ok) return
        weights=profile%get_Wc()
        if (size(weights)==0) deallocate(weights)
        call placed%set(profile%get_knot(),xyz,Wc=weights,degree=profile%get_degree(),wrap_parameters=profile%get_parameter_wrapping())
    end function

    pure function place_surface_profile(profile,frame) result(placed)
        type(nurbs_surface),intent(in) :: profile
        type(coordinate_frame),intent(in) :: frame
        type(nurbs_surface) :: placed
        real(rk),allocatable :: xyz(:,:),weights(:)
        if (.not.profile%err%ok.or..not.profile%is_valid().or..not.profile%in_xy_plane()) then
            call construction_error(placed%err,'place_profile','Choose a valid XY surface.')
            return
        end if
        call embed_profile_controls(profile%get_Xc(),frame,xyz,placed%err)
        if (.not.placed%err%ok) return
        weights=profile%get_Wc()
        if (size(weights)==0) deallocate(weights)
        call placed%set(profile%get_knot(1),profile%get_knot(2),xyz,Wc=weights,degree=profile%get_degree(), &
            wrap_parameters=[profile%get_parameter_wrapping(1),profile%get_parameter_wrapping(2)])
    end function

    pure subroutine embed_profile_controls(points,frame,xyz,err)
        real(rk),intent(in) :: points(:,:)
        type(coordinate_frame),intent(in) :: frame
        real(rk),allocatable,intent(out) :: xyz(:,:)
        type(debug),intent(inout) :: err
        allocate(xyz(size(points,1),3))
        xyz(:,:2)=points(:,:2)
        xyz(:,3)=0.0_rk
        call place_frame_controls(xyz,frame,err)
    end subroutine

    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Extrude a NURBS curve exactly into a degree-one tensor-product surface.
    !!
    !! The source knot vector, degree, control points, weights, and parameter
    !! wrapping are preserved in direction 1. Direction 2 uses the clamped
    !! linear knot vector `[0,0,1,1]`; the two control layers are separated by
    !! `vector` and carry identical weights.
    !!
    !! In homogeneous coordinates
    !! \(\mathbf H_i=(w_i\mathbf P_i,w_i)\), the output layers are
    !! \(\mathbf H_{i0}=\mathbf H_i\) and
    !! \(\mathbf H_{i1}=(w_i(\mathbf P_i+\mathbf d),w_i)\).
    !!
    pure function extrude_curve(curve, vector) result(surface)
        type(nurbs_curve), intent(in) :: curve
            !! Valid source curve.
        real(rk), intent(in), contiguous :: vector(:)
            !! Finite, nonzero extrusion vector. Its size determines the output coordinate dimension and must be between
            !! the source dimension and three.
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc(:,:), Wc(:), knot(:), Xc_out(:,:), Wc_out(:)
        integer :: degree, nc, ndim, n

        if (.not. curve%err%ok) then
            call surface%err%set(&
                code       = 102,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot extrude an invalid NURBS curve.",&
                location   = "extrude_curve",&
                suggestion = "Construct a valid curve before calling extrude.")
            return
        end if

        Xc = curve%get_Xc()
        if (size(vector) < size(Xc,2) .or. size(vector) > 3 .or. &
            .not. all(ieee_is_finite(vector)) .or. all(abs(vector) <= 0.0_rk)) then
            call surface%err%set(&
                code       = 100,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "The extrusion vector is invalid or has insufficient dimension.",&
                location   = "extrude_curve",&
                suggestion = "Pass a finite nonzero vector with at least the curve coordinate dimension.")
            return
        end if

        Wc = curve%get_Wc()
        if (size(Wc) == 0) then
            deallocate(Wc)
            allocate(Wc(size(Xc,1)), source=1.0_rk)
        end if
        knot = curve%get_knot()
        degree = curve%get_degree()
        nc = size(Xc,1)
        ndim = size(vector)
        allocate(Xc_out(2*nc,ndim), Wc_out(2*nc))

        do concurrent (integer :: j = 1:2, i = 1:nc, d = 1:ndim) local(n)
            n = i + (j-1)*nc
            if (d <= size(Xc,2)) then
                Xc_out(n,d) = Xc(i,d)
            else
                Xc_out(n,d) = 0.0_rk
            end if
            if (j == 2) Xc_out(n,d) = Xc_out(n,d) + vector(d)
        end do
        do concurrent (integer :: j = 1:2, i = 1:nc)
            Wc_out(i+(j-1)*nc) = Wc(i)
        end do

        call surface%set(&
            knot1    = knot,&
            knot2    = linear_knot,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [degree,1],&
            wrap_parameters = [curve%get_parameter_wrapping(),.false.])
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Extrude a NURBS surface exactly into a degree-one tensor-product volume.
    !!
    !! Source directions 1 and 2 are copied unchanged. Direction 3 uses
    !! `[0,0,1,1]`, and the second control layer is translated by `vector`.
    !! The construction is exact because both layers retain the source weights.
    !!
    pure function extrude_surface(surface, vector) result(volume)
        type(nurbs_surface), intent(in) :: surface
            !! Valid source surface.
        real(rk), intent(in), contiguous :: vector(:)
            !! Finite, nonzero extrusion vector. Its size determines the output coordinate dimension and must be between
            !! the source dimension and three.
        type(nurbs_volume) :: volume
        real(rk), allocatable :: Xc(:,:), Wc(:), knot1(:), knot2(:), Xc_out(:,:), Wc_out(:)
        integer :: degree(2), nc, ndim, n

        if (.not. surface%err%ok) then
            call volume%err%set(&
                code       = 102,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot extrude an invalid NURBS surface.",&
                location   = "extrude_surface",&
                suggestion = "Construct a valid surface before calling extrude.")
            return
        end if

        Xc = surface%get_Xc()
        if (size(vector) < size(Xc,2) .or. size(vector) > 3 .or. &
            .not. all(ieee_is_finite(vector)) .or. all(abs(vector) <= 0.0_rk)) then
            call volume%err%set(&
                code       = 100,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "The extrusion vector is invalid or has insufficient dimension.",&
                location   = "extrude_surface",&
                suggestion = "Pass a finite nonzero vector with at least the surface coordinate dimension.")
            return
        end if

        Wc = surface%get_Wc()
        if (size(Wc) == 0) then
            deallocate(Wc)
            allocate(Wc(size(Xc,1)), source=1.0_rk)
        end if
        knot1 = surface%get_knot(1)
        knot2 = surface%get_knot(2)
        degree = surface%get_degree()
        nc = size(Xc,1)
        ndim = size(vector)
        allocate(Xc_out(2*nc,ndim), Wc_out(2*nc))

        do concurrent (integer :: j = 1:2, i = 1:nc, d = 1:ndim) local(n)
            n = i + (j-1)*nc
            if (d <= size(Xc,2)) then
                Xc_out(n,d) = Xc(i,d)
            else
                Xc_out(n,d) = 0.0_rk
            end if
            if (j == 2) Xc_out(n,d) = Xc_out(n,d) + vector(d)
        end do
        do concurrent (integer :: j = 1:2, i = 1:nc)
            Wc_out(i+(j-1)*nc) = Wc(i)
        end do

        call volume%set(&
            knot1    = knot1,&
            knot2    = knot2,&
            knot3    = linear_knot,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [degree,1],&
            wrap_parameters = [surface%get_parameter_wrapping(1),surface%get_parameter_wrapping(2),.false.])
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Revolve a NURBS curve exactly into a rational quadratic-arc surface.
    !! The angle is signed and measured in radians. The axis is defined by a
    !! three-dimensional point and any finite nonzero direction vector.
    !! Every arc spans at most \(\pi/2\); its middle-layer weight is multiplied
    !! by \(\cos(\Delta\theta/2)\). The source parameter is direction 1 and the
    !! revolution parameter is direction 2.
    !!
    !! For an arc of signed angle \(\Delta\theta\), endpoint layers use the
    !! original section weight \(w_i\), while the tangent-intersection layer
    !! uses \(w_i\cos(\Delta\theta/2)\). This is the exact projective conic
    !! construction, not a polynomial approximation. One- and two-coordinate
    !! source controls are embedded in three dimensions by appending zeros.
    !!
    !! See Piegl and Tiller, *The NURBS Book*, 2nd ed., Section 8.4.
    pure function revolve_curve(curve, axis_point, axis_direction, angle) result(surface)
        type(nurbs_curve), intent(in) :: curve
            !! Valid source curve with at most three coordinate components.
        real(rk), intent(in), contiguous :: axis_point(:)
            !! Point on the axis, shape `[3]`.
        real(rk), intent(in), contiguous :: axis_direction(:)
            !! Finite nonzero axis direction, shape `[3]`; it need not be normalized.
        real(rk), intent(in) :: angle
            !! Nonzero signed revolution angle in radians.
        type(nurbs_surface) :: surface
        real(rk), allocatable :: Xc(:,:), Wc(:), knot(:), Xc_out(:,:), Wc_out(:), knot_revolve(:)
        integer :: degree

        if (.not. curve%err%ok) then
            call surface%err%set(&
                code       = 102,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot revolve an invalid NURBS curve.",&
                location   = "revolve_curve",&
                suggestion = "Construct a valid curve before calling revolve.")
            return
        end if

        Xc = curve%get_Xc()
        if (.not. valid_revolution(Xc, axis_point, axis_direction, angle)) then
            call surface%err%set(&
                code       = 100,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "The revolution axis, angle, or source coordinate dimension is invalid.",&
                location   = "revolve_curve",&
                suggestion = "Pass finite three-component axis data, a nonzero axis and angle, and at most 3D coordinates.")
            return
        end if

        Wc = curve%get_Wc()
        if (size(Wc) == 0) then
            deallocate(Wc)
            allocate(Wc(size(Xc,1)), source=1.0_rk)
        end if
        knot = curve%get_knot()
        degree = curve%get_degree()
        call revolution_control_net(&
            Xc             = Xc,&
            Wc             = Wc,&
            axis_point     = axis_point,&
            axis_direction = axis_direction,&
            angle          = angle,&
            Xc_out         = Xc_out,&
            Wc_out         = Wc_out,&
            knot           = knot_revolve,err=surface%err)
        if (.not.surface%err%ok) return
        call surface%set(&
            knot1    = knot,&
            knot2    = knot_revolve,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [degree,2],&
            wrap_parameters = [curve%get_parameter_wrapping(),.false.])
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Revolve a NURBS surface exactly into a rational quadratic-arc volume.
    !! The angle is signed and measured in radians. The axis is defined by a
    !! three-dimensional point and any finite nonzero direction vector.
    !! Source directions 1 and 2 are retained; the revolution parameter becomes
    !! direction 3. Every rational arc spans at most \(\pi/2\). One- and
    !! two-coordinate source controls are embedded in three dimensions by
    !! appending zeros.
    !!
    !! See Piegl and Tiller, *The NURBS Book*, 2nd ed., Section 8.4.
    pure function revolve_surface(surface, axis_point, axis_direction, angle) result(volume)
        type(nurbs_surface), intent(in) :: surface
            !! Valid source surface with at most three coordinate components.
        real(rk), intent(in), contiguous :: axis_point(:)
            !! Point on the axis, shape `[3]`.
        real(rk), intent(in), contiguous :: axis_direction(:)
            !! Finite nonzero axis direction, shape `[3]`; it need not be normalized.
        real(rk), intent(in) :: angle
            !! Nonzero signed revolution angle in radians.
        type(nurbs_volume) :: volume
        real(rk), allocatable :: Xc(:,:), Wc(:), knot1(:), knot2(:), Xc_out(:,:), Wc_out(:), knot_revolve(:)
        integer :: degree(2)

        if (.not. surface%err%ok) then
            call volume%err%set(&
                code       = 102,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot revolve an invalid NURBS surface.",&
                location   = "revolve_surface",&
                suggestion = "Construct a valid surface before calling revolve.")
            return
        end if

        Xc = surface%get_Xc()
        if (.not. valid_revolution(Xc, axis_point, axis_direction, angle)) then
            call volume%err%set(&
                code       = 100,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "The revolution axis, angle, or source coordinate dimension is invalid.",&
                location   = "revolve_surface",&
                suggestion = "Pass finite three-component axis data, a nonzero axis and angle, and at most 3D coordinates.")
            return
        end if

        Wc = surface%get_Wc()
        if (size(Wc) == 0) then
            deallocate(Wc)
            allocate(Wc(size(Xc,1)), source=1.0_rk)
        end if
        knot1 = surface%get_knot(1)
        knot2 = surface%get_knot(2)
        degree = surface%get_degree()
        call revolution_control_net(&
            Xc             = Xc,&
            Wc             = Wc,&
            axis_point     = axis_point,&
            axis_direction = axis_direction,&
            angle          = angle,&
            Xc_out         = Xc_out,&
            Wc_out         = Wc_out,&
            knot           = knot_revolve,err=volume%err)
        if (.not.volume%err%ok) return
        call volume%set(&
            knot1    = knot1,&
            knot2    = knot2,&
            knot3    = knot_revolve,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [degree,2],&
            wrap_parameters = [surface%get_parameter_wrapping(1),surface%get_parameter_wrapping(2),.false.])
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Check the common revolution input invariants.
    pure logical function valid_revolution(Xc, axis_point, axis_direction, angle) result(ok)
        real(rk), intent(in), contiguous :: Xc(:,:), axis_point(:), axis_direction(:)
        real(rk), intent(in) :: angle

        ok = .false.
        if (size(Xc,2) < 1 .or. size(Xc,2) > 3 .or. &
            size(axis_point) /= 3 .or. size(axis_direction) /= 3) return
        if (.not. all(ieee_is_finite(axis_point)) .or. &
            .not. all(ieee_is_finite(axis_direction)) .or. .not. ieee_is_finite(angle)) return

        ok = maxval(abs(axis_direction)) > 0.0_rk .and. abs(angle) > 0.0_rk
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Exact circular arc in the frame XY plane. Angles are in radians.
    !! Revolve just the starting point in local coordinates to avoid
    !! subtracting large world coordinates or building a carrier surface.
    pure subroutine circular_arc(frame,radius,start,sweep_angle,curve,error)
        type(coordinate_frame), intent(in) :: frame
        real(rk), intent(in) :: radius,start,sweep_angle
        type(nurbs_curve), intent(out) :: curve
        character(:), allocatable, intent(out) :: error
        real(rk), parameter :: zero(3)=0.0_rk, axis(3)=[0,0,1]
        real(rk), allocatable :: controls(:,:),weights(:),knots(:)
        real(rk) :: initial(1,3)

        error='Use a valid frame, positive radius and nonzero sweep of at most one turn.'
        if (.not.frame%valid().or..not.all(ieee_is_finite([radius,start,sweep_angle]))) return
        if (radius<=0.or.sweep_angle==0.or.abs(sweep_angle)>2*acos(-1.0_rk)) return
        initial(1,:)=radius*[cos(start),sin(start),0.0_rk]
        call revolution_control_net(initial,[1.0_rk],zero,axis,sweep_angle,controls,weights,knots,curve%err)
        if (.not.curve%err%ok) return
        call place_frame_controls(controls,frame,curve%err)
        if (.not.curve%err%ok) return
        call curve%set(degree=2,knot=knots,Xc=controls,Wc=weights)
        if (curve%err%ok) error=''
    end subroutine

    !> Construct exact quadratic rational-arc control layers for a revolution.
    pure subroutine revolution_control_net(Xc, Wc, axis_point, axis_direction, angle, Xc_out, Wc_out, knot, err)
        real(rk), intent(in), contiguous :: Xc(:,:), Wc(:), axis_point(:), axis_direction(:)
        real(rk), intent(in) :: angle
        real(rk), allocatable, intent(out) :: Xc_out(:,:), Wc_out(:), knot(:)
        real(rk) :: axis(3), point(3), projection(3), radial(3), tangent(3), rotated(3)
        real(rk) :: pi, step, theta, arc_weight, factor, axis_scale
        type(debug),intent(inout) :: err
        integer(int64) :: arcs
        real(rk) :: arc_count
        integer :: narc, nlayer, nc, k, n, d, allocation_status

        pi = acos(-1.0_rk)
        nc = size(Xc,1)
        arc_count=abs(angle)/(0.5_rk*pi)
        if (arc_count>=real(huge(narc),rk)) then
            call construction_error(err,'revolve','The revolution exceeds the representable control count.')
            return
        end if
        arcs=max(1_int64,ceiling(arc_count,kind=int64))
        if (arcs>shiftr(int(huge(narc),int64)-4,1).or.arcs>shiftr(int(huge(narc)/max(1,nc),int64)-1,1)) then
            call construction_error(err,'revolve','The revolution exceeds the representable control count.')
            return
        end if
        narc=int(arcs)
        nlayer=2*narc+1
        step = angle/real(narc,rk)
        arc_weight = cos(0.5_rk*step)
        axis_scale = maxval(abs(axis_direction))
        axis = axis_direction/axis_scale
        axis = axis/sqrt(dot_product(axis,axis))
        allocate(Xc_out(nc*nlayer,3),stat=allocation_status)
        if(allocation_status==0)allocate(Wc_out(nc*nlayer),stat=allocation_status)
        if(allocation_status==0)allocate(knot(nlayer+3),stat=allocation_status)
        if (allocation_status/=0) then
            call construction_error(err,'revolve','Insufficient memory for the requested revolution.')
            return
        end if

        knot(1:3) = 0.0_rk
        do k = 1, narc - 1
            knot(2*k+2:2*k+3) = real(k,rk)/real(narc,rk)
        end do
        knot(size(knot)-2:) = 1.0_rk

        do concurrent (integer :: j = 1:nlayer, i = 1:nc) &
            local(point, projection, radial, tangent, rotated, theta, factor, n, d)
            point = 0.0_rk
            point(1:size(Xc,2)) = Xc(i,:)
            projection = axis_point + dot_product(point-axis_point,axis)*axis
            radial = point - projection
            tangent = [axis(2)*radial(3)-axis(3)*radial(2), &
                axis(3)*radial(1)-axis(1)*radial(3), &
                axis(1)*radial(2)-axis(2)*radial(1)]
            if (mod(j,2) == 1) then
                theta = real((j-1)/2,rk)*step
                factor = 1.0_rk
            else
                theta = (real(j/2,rk)-0.5_rk)*step
                factor = 1.0_rk/arc_weight
            end if
            rotated = projection + factor*(cos(theta)*radial+sin(theta)*tangent)
            n = i + (j-1)*nc
            do d = 1, size(rotated)
                Xc_out(n,d) = rotated(d)
            end do
            if (mod(j,2) == 1) then
                Wc_out(n) = Wc(i)
            else
                Wc_out(n) = arc_weight*Wc(i)
            end if
        end do
    end subroutine
    !===============================================================================


    pure subroutine sweep_coordinates(profile_dim, spine_dim, origin, ndim, offset)
        integer, intent(in) :: profile_dim, spine_dim
        real(rk), optional, intent(in) :: origin(:)
        integer, intent(out) :: ndim
        real(rk), intent(out) :: offset(3)

        ndim = max(profile_dim, spine_dim)
        offset = 0.0_rk
        if (present(origin)) then
            if (size(origin)<1 .or. size(origin)>3 .or. .not.all(ieee_is_finite(origin))) then
                ndim = 0
                return
            end if
            ndim = max(ndim, size(origin))
            offset(:size(origin)) = origin
        end if
    end subroutine sweep_coordinates


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Sweep a NURBS curve by exact translation along a NURBS spine.
    !! The profile orientation remains fixed. The optional origin is subtracted
    !! from the spine before translation. The output control net is the tensor
    !! sum of both control polygons and its weights are the pairwise products
    !! \(w^{P}_i w^{Q}_j\).
    !!
    !! The resulting homogeneous tensor product evaluates exactly to
    !! \(\mathbf P(u)+\mathbf Q(v)-\mathbf o\), provided both source weight
    !! denominators are nonzero.
    !!
    pure function sweep_curve(profile, spine, origin) result(surface)
        type(nurbs_curve), intent(in) :: profile
            !! Valid profile curve; output direction 1.
        type(nurbs_curve), intent(in) :: spine
            !! Valid translation curve; output direction 2.
        real(rk), intent(in), contiguous, optional :: origin(:)
            !! Optional finite translation origin. Supply one to three coordinates. Missing trailing coordinates are zero.
        type(nurbs_surface) :: surface
        real(rk), allocatable :: profile_Xc(:,:), spine_Xc(:,:), profile_Wc(:), spine_Wc(:)
        real(rk), allocatable :: profile_knot(:), spine_knot(:), Xc_out(:,:), Wc_out(:)
        real(rk) :: coordinate, offset(3)
        integer :: profile_degree, spine_degree, np, ns, ndim, n

        if (.not. profile%err%ok .or. .not. spine%err%ok) then
            call surface%err%set(&
                code       = 102,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot sweep an invalid NURBS profile or spine.",&
                location   = "sweep_curve",&
                suggestion = "Construct valid profile and spine curves before calling sweep.")
            return
        end if

        profile_Xc = profile%get_Xc()
        spine_Xc = spine%get_Xc()
        call sweep_coordinates(size(profile_Xc,2),size(spine_Xc,2),origin,ndim,offset)
        if (ndim < 1 .or. ndim > 3) then
            call surface%err%set(&
                code       = 100,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "The sweep coordinate dimension or spine origin is invalid.",&
                location   = "sweep_curve",&
                suggestion = "Use at most 3D geometry and supply one to three finite origin coordinates.")
            return
        end if

        profile_Wc = profile%get_Wc()
        if (size(profile_Wc) == 0) then
            deallocate(profile_Wc)
            allocate(profile_Wc(size(profile_Xc,1)), source=1.0_rk)
        end if
        spine_Wc = spine%get_Wc()
        if (size(spine_Wc) == 0) then
            deallocate(spine_Wc)
            allocate(spine_Wc(size(spine_Xc,1)), source=1.0_rk)
        end if
        profile_knot = profile%get_knot()
        spine_knot = spine%get_knot()
        profile_degree = profile%get_degree()
        spine_degree = spine%get_degree()
        np = size(profile_Xc,1)
        ns = size(spine_Xc,1)
        allocate(Xc_out(np*ns,ndim), Wc_out(np*ns))

        do concurrent (integer :: j = 1:ns, i = 1:np, d = 1:ndim) local(coordinate, n)
            coordinate = -offset(d)
            if (d <= size(profile_Xc,2)) coordinate = coordinate + profile_Xc(i,d)
            if (d <= size(spine_Xc,2)) coordinate = coordinate + spine_Xc(j,d)
            n = i + (j-1)*np
            Xc_out(n,d) = coordinate
        end do
        do concurrent (integer :: j = 1:ns, i = 1:np)
            Wc_out(i+(j-1)*np) = profile_Wc(i)*spine_Wc(j)
        end do

        call surface%set(&
            knot1    = profile_knot,&
            knot2    = spine_knot,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [profile_degree,spine_degree],&
            wrap_parameters = [profile%get_parameter_wrapping(),spine%get_parameter_wrapping()])
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Sweep a NURBS surface by exact translation along a NURBS spine.
    !! The profile orientation remains fixed. The optional origin is subtracted
    !! from the spine before translation. The surface directions become output
    !! directions 1 and 2; the spine becomes direction 3.
    !!
    pure function sweep_surface(profile, spine, origin) result(volume)
        type(nurbs_surface), intent(in) :: profile
            !! Valid profile surface.
        type(nurbs_curve), intent(in) :: spine
            !! Valid translation curve.
        real(rk), intent(in), contiguous, optional :: origin(:)
            !! Optional finite translation origin. Supply one to three coordinates. Missing trailing coordinates are zero.
        type(nurbs_volume) :: volume
        real(rk), allocatable :: profile_Xc(:,:), spine_Xc(:,:), profile_Wc(:), spine_Wc(:)
        real(rk), allocatable :: profile_knot1(:), profile_knot2(:), spine_knot(:)
        real(rk), allocatable :: Xc_out(:,:), Wc_out(:)
        real(rk) :: coordinate, offset(3)
        integer :: profile_degree(2), spine_degree, np, ns, ndim, n

        if (.not. profile%err%ok .or. .not. spine%err%ok) then
            call volume%err%set(&
                code       = 102,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot sweep an invalid NURBS profile or spine.",&
                location   = "sweep_surface",&
                suggestion = "Construct a valid profile surface and spine curve before calling sweep.")
            return
        end if

        profile_Xc = profile%get_Xc()
        spine_Xc = spine%get_Xc()
        call sweep_coordinates(size(profile_Xc,2),size(spine_Xc,2),origin,ndim,offset)
        if (ndim < 1 .or. ndim > 3) then
            call volume%err%set(&
                code       = 100,&
                severity   = debug_error,&
                category   = "forcad_nurbs_construction",&
                message    = "The sweep coordinate dimension or spine origin is invalid.",&
                location   = "sweep_surface",&
                suggestion = "Use at most 3D geometry and supply one to three finite origin coordinates.")
            return
        end if

        profile_Wc = profile%get_Wc()
        if (size(profile_Wc) == 0) then
            deallocate(profile_Wc)
            allocate(profile_Wc(size(profile_Xc,1)), source=1.0_rk)
        end if
        spine_Wc = spine%get_Wc()
        if (size(spine_Wc) == 0) then
            deallocate(spine_Wc)
            allocate(spine_Wc(size(spine_Xc,1)), source=1.0_rk)
        end if
        profile_knot1 = profile%get_knot(1)
        profile_knot2 = profile%get_knot(2)
        spine_knot = spine%get_knot()
        profile_degree = profile%get_degree()
        spine_degree = spine%get_degree()
        np = size(profile_Xc,1)
        ns = size(spine_Xc,1)
        allocate(Xc_out(np*ns,ndim), Wc_out(np*ns))

        do concurrent (integer :: j = 1:ns, i = 1:np, d = 1:ndim) local(coordinate, n)
            coordinate = -offset(d)
            if (d <= size(profile_Xc,2)) coordinate = coordinate + profile_Xc(i,d)
            if (d <= size(spine_Xc,2)) coordinate = coordinate + spine_Xc(j,d)
            n = i + (j-1)*np
            Xc_out(n,d) = coordinate
        end do
        do concurrent (integer :: j = 1:ns, i = 1:np)
            Wc_out(i+(j-1)*np) = profile_Wc(i)*spine_Wc(j)
        end do

        call volume%set(&
            knot1    = profile_knot1,&
            knot2    = profile_knot2,&
            knot3    = spine_knot,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [profile_degree,spine_degree],&
            wrap_parameters = [profile%get_parameter_wrapping(1),profile%get_parameter_wrapping(2),spine%get_parameter_wrapping()])
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Interpolate compatible NURBS curve sections by a NURBS surface.
    !! Section knot vectors, degrees, control counts and coordinate dimensions
    !! must match, with knot values compared by `same_knot_vector`. Parameters
    !! must be finite and strictly increasing. The default loft degree is
    !! `min(3,number_of_sections-1)`. Interpolation is performed on homogeneous
    !! coordinates. With identical section knots, rational section geometry is
    !! reproduced at each supplied section parameter to the accepted linear
    !! residual. When knots differ within tolerance, the first knot vector is
    !! retained and only homogeneous control-data reproduction is asserted.
    !! For each source control index \(i\), the routine solves
    !! \(A\mathbf Q_i=\mathbf H_i\), where
    !! \(A_{\ell j}=N_{j,q}(t_\ell)\).
    !!
    !! Uses the averaged open knot vector and global interpolation construction
    !! of Piegl and Tiller, *The NURBS Book*, 2nd ed., Section 9.2.1. The result
    !! is rejected if the solve residual exceeds the criterion documented by
    !! `interpolate_loft` or any interpolated weight is nonpositive/nonfinite.
    pure function loft_curves(sections, parameters, degree) result(surface)
        type(nurbs_curve), intent(in), contiguous :: sections(:)
            !! Two or more valid and mutually compatible curves.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional strictly increasing section parameters, one per section. Uniform values on `[0,1]` are used when
            !! absent.
        integer, intent(in), optional :: degree
            !! Optional loft-direction degree in `[1,size(sections)-1]`.
        type(nurbs_surface) :: surface
        call loft_curves_checked(sections, parameters, degree,surface)
    end function

    pure subroutine loft_curves_checked(sections, parameters, degree,surface,detail)
        type(nurbs_curve), intent(in), contiguous :: sections(:)
        real(rk), intent(in), contiguous, optional :: parameters(:)
        integer, intent(in), optional :: degree
        type(nurbs_surface),intent(out) :: surface
        character(:),allocatable,optional,intent(out) :: detail
        real(rk), allocatable :: Xc(:,:), knot(:), section_Xc(:,:), section_Wc(:), section_knot(:)
        real(rk), allocatable :: parameters_(:), data(:,:), control(:,:), loft_knot(:), Xc_out(:,:), Wc_out(:)
        integer :: nsection, section_degree, loft_degree, nc, ndim, section, n
        logical :: ok

        if(present(detail))detail=''
        nsection = size(sections)
        if (nsection < 2) then
            call construction_error(surface%err,"loft_curves","A curve loft requires at least two sections.", &
                    detail,100,"Pass an array containing two or more compatible NURBS curves.")
            return
        end if
        do section = 1, nsection
            if (.not. sections(section)%is_valid().or..not.sections(section)%err%ok) then
                call construction_error(surface%err,"loft_curves","Cannot loft an invalid NURBS curve section.", &
                    detail,102,"Construct every section successfully before calling loft.")
                return
            end if
        end do

        Xc = sections(1)%get_Xc()
        knot = sections(1)%get_knot()
        section_degree = sections(1)%get_degree()
        nc = size(Xc,1)
        ndim = size(Xc,2)
        if (ndim > 3) then
            call construction_error(surface%err,"loft_curves","Curve lofting supports geometry coordinates through dimension three.", &
                    detail,100,"Use one-, two-, or three-dimensional curve control points.")
            return
        end if

        allocate(parameters_(nsection))
        if (present(parameters)) then
            if (size(parameters) /= nsection .or. .not. all(ieee_is_finite(parameters))) then
                call construction_error(surface%err,"loft_curves","Loft parameters must provide one finite value per curve section.", &
                    detail,101,"Pass a finite parameter array with size equal to the number of sections.")
                return
            end if
            parameters_ = parameters
        else
            do concurrent (section = 1:nsection)
                parameters_(section) = real(section-1,rk)/real(nsection-1,rk)
            end do
        end if
        if (any(parameters_(2:) <= parameters_(:nsection-1))) then
            call construction_error(surface%err,"loft_curves","Loft parameters must be strictly increasing.", &
                    detail,100,"Remove duplicate parameters and order the sections along the loft direction.")
            return
        end if

        loft_degree = min(3,nsection-1)
        if (present(degree)) loft_degree = degree
        if (loft_degree < 1 .or. loft_degree >= nsection) then
            call construction_error(surface%err,"loft_curves","The loft degree must be between one and number_of_sections-1.", &
                    detail,100,"Reduce the degree or provide more curve sections.")
            return
        end if

        allocate(data(nsection,nc*(ndim+1)))
        do section = 1, nsection
            section_Xc = sections(section)%get_Xc()
            section_knot = sections(section)%get_knot()
            if (any(shape(section_Xc) /= shape(Xc)) .or. &
                sections(section)%get_degree() /= section_degree .or. &
                .not. same_knot_vector(section_knot,knot) .or. &
                (sections(section)%get_parameter_wrapping() .neqv. sections(1)%get_parameter_wrapping())) then
                call construction_error(surface%err,"loft_curves","Curve loft sections do not share one compatible NURBS space.", &
                    detail,101,"Match section degrees, knot vectors, control counts, and coordinate dimensions.")
                return
            end if
            section_Wc = sections(section)%get_Wc()
            if (size(section_Wc) == 0) then
                deallocate(section_Wc)
                allocate(section_Wc(nc), source=1.0_rk)
            end if
            do concurrent (integer :: i = 1:nc, d = 1:ndim)
                data(section,(i-1)*(ndim+1)+d) = section_Xc(i,d)*section_Wc(i)
            end do
            do concurrent (integer :: i = 1:nc)
                data(section,i*(ndim+1)) = section_Wc(i)
            end do
        end do

        call interpolate_loft(parameters_, loft_degree, data, loft_knot, control, ok)
        if (.not. ok) then
            call construction_error(surface%err,"loft_curves","The homogeneous curve-loft interpolation system could not be solved accurately.", &
                    detail,108,"Improve parameter spacing, reduce the loft degree, or remove duplicate sections.")
            return
        end if

        allocate(Wc_out(nc*nsection))
        do concurrent (integer :: section = 1:nsection, i = 1:nc) local(n)
            n = i + (section-1)*nc
            Wc_out(n) = control(section,i*(ndim+1))
        end do
        if (.not. all(ieee_is_finite(Wc_out) .and. Wc_out > 0.0_rk)) then
            call construction_error(surface%err,"loft_curves","Curve-loft interpolation produced a nonpositive homogeneous weight.", &
                    detail,100,"Use degree one or provide section weights with a smoother variation.")
            return
        end if
        allocate(Xc_out(nc*nsection,ndim))
        do concurrent (integer :: section = 1:nsection, i = 1:nc, d = 1:ndim) local(n)
            n = i + (section-1)*nc
            Xc_out(n,d) = control(section,(i-1)*(ndim+1)+d)/Wc_out(n)
        end do

        call surface%set(&
            knot1    = knot,&
            knot2    = loft_knot,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [section_degree,loft_degree],&
            wrap_parameters = [sections(1)%get_parameter_wrapping(),.false.])
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Interpolate compatible NURBS surface sections by a NURBS volume.
    !! Section knot vectors, degrees, control counts and coordinate dimensions
    !! must match, with directional knot values compared by
    !! `same_knot_vector`. Parameters must be finite and strictly increasing.
    !! The default loft degree is `min(3,number_of_sections-1)`.
    !! Interpolation is performed independently for every homogeneous
    !! control-net coordinate, including the weight. Identical section knots
    !! yield section-geometry interpolation to the accepted solve residual. If
    !! knots differ within tolerance, the first surface's knots are retained and
    !! only homogeneous control-data reproduction is asserted.
    !! For each flattened source control index \(i\), the routine solves
    !! \(A\mathbf Q_i=\mathbf H_i\), where
    !! \(A_{\ell j}=N_{j,q}(t_\ell)\).
    !!
    !! Uses the averaged open knot vector and global interpolation construction
    !! of Piegl and Tiller, *The NURBS Book*, 2nd ed., Section 9.2.1. The result
    !! is rejected if the solve residual exceeds the criterion documented by
    !! `interpolate_loft` or any interpolated weight is nonpositive/nonfinite.
    pure function loft_surfaces(sections, parameters, degree) result(volume)
        type(nurbs_surface), intent(in), contiguous :: sections(:)
            !! Two or more valid and mutually compatible surfaces.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional strictly increasing section parameters, one per section. Uniform values on `[0,1]` are used when
            !! absent.
        integer, intent(in), optional :: degree
            !! Optional loft-direction degree in `[1,size(sections)-1]`.
        type(nurbs_volume) :: volume
        call loft_surfaces_checked(sections, parameters, degree,volume)
    end function

    pure subroutine loft_surfaces_checked(sections, parameters, degree,volume,detail)
        type(nurbs_surface), intent(in), contiguous :: sections(:)
        real(rk), intent(in), contiguous, optional :: parameters(:)
        integer, intent(in), optional :: degree
        type(nurbs_volume),intent(out) :: volume
        character(:),allocatable,optional,intent(out) :: detail
        real(rk), allocatable :: Xc(:,:), knot1(:), knot2(:)
        real(rk), allocatable :: section_Xc(:,:), section_Wc(:), section_knot1(:), section_knot2(:)
        real(rk), allocatable :: parameters_(:), data(:,:), control(:,:), loft_knot(:), Xc_out(:,:), Wc_out(:)
        integer :: nsection, section_degree(2), section_nc(2), loft_degree, nc, ndim, section, n
        logical :: ok

        if(present(detail))detail=''
        nsection = size(sections)
        if (nsection < 2) then
            call construction_error(volume%err,"loft_surfaces","A surface loft requires at least two sections.", &
                    detail,100,"Pass an array containing two or more compatible NURBS surfaces.")
            return
        end if
        do section = 1, nsection
            if (.not. sections(section)%is_valid().or..not.sections(section)%err%ok) then
                call construction_error(volume%err,"loft_surfaces","Cannot loft an invalid NURBS surface section.", &
                    detail,102,"Construct every section successfully before calling loft.")
                return
            end if
        end do

        Xc = sections(1)%get_Xc()
        knot1 = sections(1)%get_knot(1)
        knot2 = sections(1)%get_knot(2)
        section_degree = sections(1)%get_degree()
        section_nc = sections(1)%get_nc()
        nc = size(Xc,1)
        ndim = size(Xc,2)
        if (ndim > 3) then
            call construction_error(volume%err,"loft_surfaces","Surface lofting supports geometry coordinates through dimension three.", &
                    detail,100,"Use one-, two-, or three-dimensional surface control points.")
            return
        end if

        allocate(parameters_(nsection))
        if (present(parameters)) then
            if (size(parameters) /= nsection .or. .not. all(ieee_is_finite(parameters))) then
                call construction_error(volume%err,"loft_surfaces","Loft parameters must provide one finite value per surface section.", &
                    detail,101,"Pass a finite parameter array with size equal to the number of sections.")
                return
            end if
            parameters_ = parameters
        else
            do concurrent (section = 1:nsection)
                parameters_(section) = real(section-1,rk)/real(nsection-1,rk)
            end do
        end if
        if (any(parameters_(2:) <= parameters_(:nsection-1))) then
            call construction_error(volume%err,"loft_surfaces","Loft parameters must be strictly increasing.", &
                    detail,100,"Remove duplicate parameters and order the sections along the loft direction.")
            return
        end if

        loft_degree = min(3,nsection-1)
        if (present(degree)) loft_degree = degree
        if (loft_degree < 1 .or. loft_degree >= nsection) then
            call construction_error(volume%err,"loft_surfaces","The loft degree must be between one and number_of_sections-1.", &
                    detail,100,"Reduce the degree or provide more surface sections.")
            return
        end if

        allocate(data(nsection,nc*(ndim+1)))
        do section = 1, nsection
            section_Xc = sections(section)%get_Xc()
            section_knot1 = sections(section)%get_knot(1)
            section_knot2 = sections(section)%get_knot(2)
            if (any(shape(section_Xc) /= shape(Xc)) .or. &
                any(sections(section)%get_degree() /= section_degree) .or. &
                any(sections(section)%get_nc() /= section_nc) .or. &
                .not. same_knot_vector(section_knot1,knot1) .or. &
                .not. same_knot_vector(section_knot2,knot2) .or. &
                (sections(section)%get_parameter_wrapping(1) .neqv. sections(1)%get_parameter_wrapping(1)) .or. &
                (sections(section)%get_parameter_wrapping(2) .neqv. sections(1)%get_parameter_wrapping(2))) then
                call construction_error(volume%err,"loft_surfaces","Surface loft sections do not share one compatible NURBS space.", &
                    detail,101,"Match section degrees, knot vectors, control counts, and coordinate dimensions.")
                return
            end if
            section_Wc = sections(section)%get_Wc()
            if (size(section_Wc) == 0) then
                deallocate(section_Wc)
                allocate(section_Wc(nc), source=1.0_rk)
            end if
            do concurrent (integer :: i = 1:nc, d = 1:ndim)
                data(section,(i-1)*(ndim+1)+d) = section_Xc(i,d)*section_Wc(i)
            end do
            do concurrent (integer :: i = 1:nc)
                data(section,i*(ndim+1)) = section_Wc(i)
            end do
        end do

        call interpolate_loft(parameters_, loft_degree, data, loft_knot, control, ok)
        if (.not. ok) then
            call construction_error(volume%err,"loft_surfaces","The homogeneous surface-loft interpolation system could not be solved accurately.", &
                    detail,108,"Improve parameter spacing, reduce the loft degree, or remove duplicate sections.")
            return
        end if

        allocate(Wc_out(nc*nsection))
        do concurrent (integer :: section = 1:nsection, i = 1:nc) local(n)
            n = i + (section-1)*nc
            Wc_out(n) = control(section,i*(ndim+1))
        end do
        if (.not. all(ieee_is_finite(Wc_out) .and. Wc_out > 0.0_rk)) then
            call construction_error(volume%err,"loft_surfaces","Surface-loft interpolation produced a nonpositive homogeneous weight.", &
                    detail,100,"Use degree one or provide section weights with a smoother variation.")
            return
        end if
        allocate(Xc_out(nc*nsection,ndim))
        do concurrent (integer :: section = 1:nsection, i = 1:nc, d = 1:ndim) local(n)
            n = i + (section-1)*nc
            Xc_out(n,d) = control(section,(i-1)*(ndim+1)+d)/Wc_out(n)
        end do

        call volume%set(&
            knot1    = knot1,&
            knot2    = knot2,&
            knot3    = loft_knot,&
            Xc       = Xc_out,&
            Wc       = Wc_out,&
            degree   = [section_degree,loft_degree],&
            wrap_parameters = [sections(1)%get_parameter_wrapping(1),sections(1)%get_parameter_wrapping(2),.false.])
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Compare same-shaped knot vectors with a scale-free numerical tolerance.
    !! For the combined knot-span width
    !! \(h=\max(\max U-\min U,\max V-\min V)\), entry \(i\) is accepted when
    !!
    !! \[
    !! |U_i-V_i|\le64\max\{
    !! \operatorname{ulp}(U_i),\operatorname{ulp}(V_i),
    !! \epsilon_{\rm mach}h\}.
    !! \]
    !!
    !! This is a numerical compatibility test, not exact knot identity. It is
    !! invariant under uniform rescaling of the parameter domain and accounts
    !! for representable spacing when the domain has a large origin.
    pure logical function same_knot_vector(knot_a, knot_b) result(same)
        real(rk), intent(in), contiguous :: knot_a(:), knot_b(:)
        real(rk) :: knot_scale, knot_tol, ulp_a, ulp_b
        integer :: i

        same = .false.
        if (size(knot_a) /= size(knot_b)) return
        if (size(knot_a) == 0) then
            same = .true.
            return
        end if
        if (.not. all(ieee_is_finite(knot_a)) .or. .not. all(ieee_is_finite(knot_b))) return
        knot_scale = max(&
            maxval(knot_a)-minval(knot_a),&
            maxval(knot_b)-minval(knot_b))
        do i = 1, size(knot_a)
            ulp_a = abs(knot_a(i)-nearest(&
                knot_a(i),merge(-1.0_rk,1.0_rk,knot_a(i) > 0.0_rk)))
            ulp_b = abs(knot_b(i)-nearest(&
                knot_b(i),merge(-1.0_rk,1.0_rk,knot_b(i) > 0.0_rk)))
            knot_tol = 64.0_rk*max(&
                ulp_a,&
                ulp_b,&
                epsilon(1.0_rk)*knot_scale)
            if (abs(knot_a(i)-knot_b(i)) > knot_tol) return
        end do
        same = .true.
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Interpolate homogeneous section data with an averaged open knot vector.
    !! Uses global B-spline interpolation from Piegl and Tiller, The NURBS Book,
    !! 2nd edition, Section 9.2.1. For zero-based section parameters
    !! \(t_0<\cdots<t_n\) and degree \(q\), each endpoint is repeated \(q+1\)
    !! times and the internal knots are
    !!
    !! \[
    !! U_{j+q}=\frac1q\sum_{i=j}^{j+q-1}t_i,
    !! \qquad j=1,\ldots,n-q.
    !! \]
    !!
    !! The square collocation system is solved by [[solve]]. `ok` is true only
    !! for a finite solution whose maximum componentwise interpolation residual
    !! satisfies
    !!
    !! \[
    !! r_{\max}\le4096\,\epsilon_{rk}(n+1)
    !! \max\!\left(1,\max_{\ell,c}|H_{\ell c}|\right).
    !! \]
    pure subroutine interpolate_loft(parameters, degree, data, knot, control, ok)
        real(rk), intent(in), contiguous :: parameters(:), data(:,:)
        integer, intent(in) :: degree
        real(rk), allocatable, intent(out) :: knot(:), control(:,:)
        logical, intent(out) :: ok
        real(rk), allocatable :: collocation(:,:)
        real(rk) :: residual, data_scale, fitted_value
        integer :: nsection, section, j, column

        ok = .false.
        nsection = size(parameters)
        if (nsection < 2 .or. degree < 1 .or. degree >= nsection .or. &
            size(data,1) /= nsection) then
            allocate(knot(0), control(0,0))
            return
        end if

        if(degree==1)then
            knot=[parameters(1),parameters,parameters(nsection)]
            control=data
            ok=all(ieee_is_finite(data))
            return
        end if
        allocate(knot(nsection+degree+1))
        knot(1:degree+1) = parameters(1)
        do j = 1, nsection - degree - 1
            knot(degree+1+j) = sum(parameters(j+1:j+degree))/real(degree,rk)
        end do
        knot(nsection+1:) = parameters(nsection)

        allocate(collocation(nsection,nsection))
        do section = 1, nsection
            collocation(section,:) = basis_bspline(parameters(section),knot,nsection,degree)
        end do
        control = solve(collocation,data)
        if (size(control,1) /= nsection .or. size(control,2) /= size(data,2)) return
        if (.not. all(ieee_is_finite(control))) return

        residual = 0.0_rk
        do column = 1, size(data,2)
            do section = 1, nsection
                fitted_value = dot_product(collocation(section,:),control(:,column))
                residual = max(residual,abs(fitted_value-data(section,column)))
            end do
        end do
        data_scale = max(1.0_rk,maxval(abs(data)))
        ok = residual <= 4096.0_rk*epsilon(1.0_rk)*real(nsection,rk)*data_scale
    end subroutine
    !===============================================================================

    !> Loft through section copies after aligning their axes and matching their spline spaces.
    !! Signed axes explicitly define correspondence. The first oriented section sets the domains.
    !! Compatible exterior knots are preserved; automatic degree/knot matching accepts clamped sections.
    pure function loft_matched_curves(sections,parameters,degree,axes) result(result)
        type(nurbs_curve), intent(in) :: sections(:)
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:)
        type(nurbs_surface) :: result
        call loft_matched_curves_checked(sections,parameters,degree,axes,result)
    end function

    pure subroutine loft_matched_curves_checked(sections,parameters,degree,axes,result,detail)
        type(nurbs_curve), intent(in) :: sections(:)
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:)
        type(nurbs_surface),intent(out) :: result
        character(:),allocatable,optional,intent(out) :: detail
        type(nurbs_curve), allocatable :: work(:)
        real(rk), allocatable :: knot(:)
        real(rk) :: a,b
        integer :: i, p, n

        if(present(detail))detail=''
        if(size(sections)<2)then
            call construction_error(result%err,'loft_matched','Supply at least two valid sections.',detail)
            return
        end if
        if(present(axes))then
            if(size(axes)/=size(sections))then
                call construction_error(result%err,'loft_matched','Supply one signed axis map per section.',detail)
                return
            end if
        end if
        allocate(work(size(sections)))
        do i=1,size(work)
            if(.not.sections(i)%err%ok.or..not.sections(i)%is_valid())then
                call construction_error(result%err,'loft_matched','One of the input sections is invalid.',detail)
                return
            end if
            if(present(axes))then
                work(i)=sections(i)%reparameterize([axes(i)])
            else
                work(i)=sections(i)%reparameterize([1])
            end if
            if(.not.work(i)%err%ok)then
                call section_error(result%err,work(i)%err,i,detail)
                return
            end if
        end do
        p=work(1)%get_degree()
        n=work(1)%get_nc()
        knot=work(1)%get_knot()
        a=knot(p+1)
        b=knot(n+1)
        call match_curve_space(work,a,b,result%err,detail)
        if (.not.result%err%ok) return
        call loft_checked(work,parameters,degree,result,detail)
    end subroutine


    !> Loft through section copies after aligning their axes and matching their spline spaces.
    !! Signed axes explicitly define correspondence. The first oriented section sets the domains.
    !! Compatible exterior knots are preserved; automatic degree/knot matching accepts clamped sections.
    pure function loft_matched_surfaces(sections,parameters,degree,axes) result(result)
        type(nurbs_surface), intent(in) :: sections(:)
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:,:)
        type(nurbs_volume) :: result
        call loft_matched_surfaces_checked(sections,parameters,degree,axes,result)
    end function

    pure subroutine loft_matched_surfaces_checked(sections,parameters,degree,axes,result,detail)
        type(nurbs_surface), intent(in) :: sections(:)
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:,:)
        type(nurbs_volume),intent(out) :: result
        character(:),allocatable,optional,intent(out) :: detail
        type(nurbs_surface), allocatable, target :: work(:)
        real(rk), allocatable :: knot(:)
        real(rk) :: a,b
        integer :: i, p, n, axis

        if(present(detail))detail=''
        if(size(sections)<2)then
            call construction_error(result%err,'loft_matched','Supply at least two valid sections.',detail)
            return
        end if
        if(present(axes))then
            if(any(shape(axes)/=[2,size(sections)]))then
                call construction_error(result%err,'loft_matched','Supply one signed axis map per section.',detail)
                return
            end if
        end if
        allocate(work(size(sections)))
        do i=1,size(work)
            if(.not.sections(i)%err%ok.or..not.sections(i)%is_valid())then
                call construction_error(result%err,'loft_matched','One of the input sections is invalid.',detail)
                return
            end if
            if(present(axes))then
                work(i)=sections(i)%reparameterize(axes(:,i))
            else
                work(i)=sections(i)%reparameterize([1,2])
            end if
            if(.not.work(i)%err%ok)then
                call section_error(result%err,work(i)%err,i,detail)
                return
            end if
        end do
        do axis=1,2
            p=work(1)%get_degree(axis)
            n=work(1)%get_nc(axis)
            knot=work(1)%get_knot(axis)
            a=knot(p+1)
            b=knot(n+1)
            call match_face_space(work,[(axis,i=1,size(work))],a,b,result%err,detail)
            if (.not.result%err%ok) return
        end do
        call loft_checked(work,parameters,degree,result,detail)
    end subroutine


    pure subroutine match_curve_space(work,a,b,err,detail)
        type(nurbs_curve),intent(inout) :: work(:)
        real(rk),intent(in) :: a,b
        type(debug),intent(inout) :: err
        character(:),allocatable,optional,intent(inout) :: detail
        real(rk),allocatable :: knot(:),common(:),inserted(:)
        integer,allocatable :: copies(:)
        integer :: i,p,n,target
        real(rk) :: tolerance
        tolerance=huge(a)
        target=maxval(work%get_degree())
        do i=1,size(work)
            p=work(i)%get_degree()
            n=work(i)%get_nc()
            knot=work(i)%get_knot()
            if(max(abs(knot(p+1)-a),abs(knot(n+1)-b))>0.0_rk)then
                work(i)=work(i)%reparameterize(a,b)
                if(.not.work(i)%err%ok)then
                    call section_error(err,work(i)%err,i,detail)
                    return
                end if
            end if
            if(target>p)then
                call work(i)%elevate_degree(target-p)
                if(.not.work(i)%err%ok)then
                    call section_error(err,work(i)%err,i,detail)
                    return
                end if
            end if
            knot=work(i)%get_knot()
            tolerance=min(tolerance,matching_knot_tolerance(knot))
        end do
        common=work(1)%get_knot()
        do i=2,size(work)
            knot=work(i)%get_knot()
            call merge_knot_spaces(common,knot,tolerance)
        end do
        do i=1,size(work)
            knot=work(i)%get_knot()
            call missing_knots(knot,common,tolerance,inserted,copies)
            if(size(inserted)==0)cycle
            if(any(inserted<=a).or.any(inserted>=b))then
                call construction_error(err,'match_curve_space','Incompatible exterior knots or end multiplicities.',detail)
                return
            end if
            call work(i)%insert_knots(inserted,copies)
            if(.not.work(i)%err%ok)then
                call section_error(err,work(i)%err,i,detail)
                return
            end if
        end do
    end subroutine

    pure subroutine match_face_space(work,directions,a,b,err,detail)
        type(nurbs_surface),intent(inout) :: work(:)
        integer,intent(in) :: directions(:)
        real(rk),intent(in) :: a,b
        type(debug),intent(inout) :: err
        character(:),allocatable,optional,intent(inout) :: detail
        real(rk),allocatable :: knot(:),common(:),inserted(:)
        integer,allocatable :: copies(:)
        integer :: i,p,n,axis,target
        real(rk) :: tolerance
        tolerance=huge(a)
        target=0
        do i=1,size(work)
            axis=directions(i)
            if (axis/=0) target=max(target,work(i)%get_degree(axis))
        end do
        do i=1,size(work)
            axis=directions(i)
            if (axis==0) cycle
            p=work(i)%get_degree(axis)
            n=work(i)%get_nc(axis)
            knot=work(i)%get_knot(axis)
            if(max(abs(knot(p+1)-a),abs(knot(n+1)-b))>0.0_rk)then
                work(i)=work(i)%reparameterize(axis,a,b)
                if(.not.work(i)%err%ok)then
                    call section_error(err,work(i)%err,i,detail)
                    return
                end if
            end if
            if(target>p)then
                call work(i)%elevate_degree(axis,target-p)
                if(.not.work(i)%err%ok)then
                    call section_error(err,work(i)%err,i,detail)
                    return
                end if
            end if
            knot=work(i)%get_knot(axis)
            tolerance=min(tolerance,matching_knot_tolerance(knot))
        end do
        allocate(common(0))
        do i=1,size(work)
            axis=directions(i)
            if (axis==0) cycle
            knot=work(i)%get_knot(axis)
            call merge_knot_spaces(common,knot,tolerance)
        end do
        do i=1,size(work)
            axis=directions(i)
            if (axis==0) cycle
            knot=work(i)%get_knot(axis)
            call missing_knots(knot,common,tolerance,inserted,copies)
            if(size(inserted)==0)cycle
            if(any(inserted<=a).or.any(inserted>=b))then
                call construction_error(err,'match_face_space','Incompatible exterior knots or end multiplicities.',detail)
                return
            end if
            call work(i)%insert_knots(axis,inserted,copies)
            if(.not.work(i)%err%ok)then
                call section_error(err,work(i)%err,i,detail)
                return
            end if
        end do
    end subroutine

    pure subroutine fill_matched_curves(boundaries, output, error, auto_arrange, anchor, side_sources, side_axes)
        type(nurbs_curve), intent(in) :: boundaries(:)
        type(nurbs_surface), intent(out) :: output
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: auto_arrange
        integer, optional, intent(in) :: anchor
        integer, optional, intent(out) :: side_sources(:), side_axes(:,:)
        type(nurbs_curve) :: work(4)
        real(rk), allocatable :: corners(:,:,:), knots(:)
        integer :: i, p, n, ndim, sources(4), axes(1,4)

        error=''
        if (present(side_sources)) side_sources=0
        if (present(side_axes)) side_axes=0
        if (size(boundaries)/=4) then
            call construction_error(output%err,'fill_matched','Supply four open boundary curves.',error)
            return
        end if
        do i=1,4
            if (.not.boundaries(i)%err%ok.or..not.boundaries(i)%is_valid()) then
                call construction_error(output%err,'fill_matched','An input curve is invalid.',error)
                return
            end if
            ndim=size(boundaries(i)%get_Xc(1))
            if (i==1) allocate(corners(ndim,2,4))
            if (ndim/=size(corners,1).or.ndim<2) then
                call construction_error(output%err,'fill_matched','Boundary coordinate dimensions must agree and be at least two.',error)
                return
            end if
            p=boundaries(i)%get_degree()
            n=boundaries(i)%get_nc()
            knots=boundaries(i)%get_knot()
            if (.not.fill_clamped(knots,n,p).or.boundaries(i)%get_parameter_wrapping()) then
                call construction_error(output%err,'fill_matched','A boundary curve must be open and clamped.',error)
                return
            end if
            corners(:,1,i)=boundaries(i)%get_Xc(1)
            corners(:,2,i)=boundaries(i)%get_Xc(n)
        end do
        call arrange_boundaries(corners,auto_arrange,anchor,sources,axes,error)
        if (len(error)==0) call return_boundary_map(sources,axes,side_sources,side_axes,error)
        if (len(error)>0) then
            call set_fill_failure(output%err,error)
            return
        end if
        do i=1,4
            work(i)=boundaries(sources(i))%reparameterize(axes(:,i))
            if (.not.work(i)%err%ok) then
                call section_error(output%err,work(i)%err,sources(i),error)
                return
            end if
        end do
        do i=1,4,2
            call match_curve_space(work(i:i+1),0.0_rk,1.0_rk,output%err,error)
            if (.not.output%err%ok) return
        end do
        call output%fill_boundary(work,error)
        if (.not.output%err%ok.and.len(error)==0) error='Could not construct a valid patch from the supplied boundaries.'
    end subroutine

    pure subroutine fill_matched_surfaces(boundaries, output, error, auto_arrange, anchor, side_sources, side_axes)
        type(nurbs_surface), intent(in) :: boundaries(:)
        type(nurbs_volume), intent(out) :: output
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: auto_arrange
        integer, optional, intent(in) :: anchor
        integer, optional, intent(out) :: side_sources(:), side_axes(:,:)
        type(nurbs_surface) :: work(6)
        real(rk), allocatable :: corners(:,:,:), knots(:)
        integer :: i,d,p,n,nu,nv,ndim,sources(6),axes(2,6),local_axis(6),normal

        error=''
        if (present(side_sources)) side_sources=0
        if (present(side_axes)) side_axes=0
        if (size(boundaries)/=6) then
            call construction_error(output%err,'fill_matched','Supply six open boundary surfaces.',error)
            return
        end if
        do i=1,6
            if (.not.boundaries(i)%err%ok.or..not.boundaries(i)%is_valid()) then
                call construction_error(output%err,'fill_matched','An input face is invalid.',error)
                return
            end if
            ndim=size(boundaries(i)%get_Xc(1))
            if (i==1) allocate(corners(ndim,4,6))
            if (ndim/=size(corners,1).or.ndim<3) then
                call construction_error(output%err,'fill_matched','Boundary coordinate dimensions must agree and be at least three.',error)
                return
            end if
            do d=1,2
                p=boundaries(i)%get_degree(d)
                n=boundaries(i)%get_nc(d)
                knots=boundaries(i)%get_knot(d)
                if (.not.fill_clamped(knots,n,p).or.boundaries(i)%get_parameter_wrapping(d)) then
                    call construction_error(output%err,'fill_matched','Each boundary face must have two open clamped directions.',error)
                    return
                end if
            end do
            nu=boundaries(i)%get_nc(1)
            nv=boundaries(i)%get_nc(2)
            corners(:,1,i)=boundaries(i)%get_Xc(1)
            corners(:,2,i)=boundaries(i)%get_Xc(nu)
            corners(:,3,i)=boundaries(i)%get_Xc(1+nu*(nv-1))
            corners(:,4,i)=boundaries(i)%get_Xc(nu*nv)
        end do
        call arrange_boundaries(corners,auto_arrange,anchor,sources,axes,error)
        if (len(error)==0) call return_boundary_map(sources,axes,side_sources,side_axes,error)
        if (len(error)>0) then
            call set_fill_failure(output%err,error)
            return
        end if
        do i=1,6
            work(i)=boundaries(sources(i))%reparameterize(axes(:,i))
            if (.not.work(i)%err%ok) then
                call section_error(output%err,work(i)%err,sources(i),error)
                return
            end if
        end do
        do d=1,3
            do i=1,6
                normal=(i+1)/2
                local_axis(i)=0
                if (d<normal) local_axis(i)=d
                if (d>normal) local_axis(i)=d-1
            end do
            call match_face_space(work,local_axis,0.0_rk,1.0_rk,output%err,error)
            if (.not.output%err%ok) return
        end do
        call output%fill_boundary(work,error)
        if (.not.output%err%ok.and.len(error)==0) error='Could not construct a valid patch from the supplied boundaries.'
    end subroutine

    pure logical function fill_clamped(knots,n,p) result(ok)
        integer,intent(in) :: n,p
        real(rk),intent(in) :: knots(:)
        ok=p>=1.and.n>p.and.size(knots)==n+p+1
        if (ok) ok=all(knots(:p+1)==knots(p+1)).and.all(knots(n+1:)==knots(n+1)).and.knots(p+1)<knots(n+1)
    end function

    pure subroutine set_fill_failure(status,message)
        type(debug),intent(inout) :: status
        character(*),intent(in) :: message
        call construction_error(status,'fill_matched',message)
    end subroutine

    pure subroutine return_boundary_map(sources,axes,side_sources,side_axes,error)
        integer,intent(in) :: sources(:),axes(:,:)
        integer,optional,intent(out) :: side_sources(:),side_axes(:,:)
        character(:),allocatable,intent(inout) :: error
        if (present(side_sources)) then
            if (size(side_sources)<size(sources)) then
                error='The side-source output is too small for the fill.'
                return
            end if
            side_sources=0
            side_sources(:size(sources))=sources
        end if
        if (present(side_axes)) then
            if (any(shape(side_axes)<shape(axes))) then
                error='The side-axis output is too small for the fill.'
                return
            end if
            side_axes=0
            side_axes(:size(axes,1),:size(axes,2))=axes
        end if
    end subroutine

    pure subroutine arrange_boundaries(corners,auto_arrange,anchor,sources,axes,error)
        real(rk),intent(in) :: corners(:,:,:)
        logical,optional,intent(in) :: auto_arrange
        integer,optional,intent(in) :: anchor
        integer,intent(out) :: sources(:),axes(:,:)
        character(:),allocatable,intent(out) :: error
        real(rk) :: span
        integer :: first,i,d,rank,nside
        logical :: automatic

        rank=size(axes,1)+1
        nside=size(sources)
        first=1
        if (present(anchor)) first=anchor
        automatic=.true.
        if (present(auto_arrange)) automatic=auto_arrange
        error=''
        if (first<1.or.first>nside.or.(.not.automatic.and.first/=1)) then
            error='Choose an input boundary as U min in automatic mode. Ordered mode uses the first boundary.'
            return
        end if
        if (.not.automatic) then
            sources=[(i,i=1,nside)]
            do i=1,nside
                axes(:,i)=[(d,d=1,rank-1)]
            end do
            return
        end if
        call match_boundary_corners(corners,first,0.0_rk,sources,axes,error)
        if (len(error)==0) return
        span=0.0_rk
        do d=1,size(corners,1)
            span=max(span,maxval(corners(d,:,:))-minval(corners(d,:,:)))
        end do
        call match_boundary_corners(corners,first,256*epsilon(span)*span,sources,axes,error)
    end subroutine

    pure subroutine match_boundary_corners(corners,first,tol,sources,axes,error)
        real(rk),intent(in) :: corners(:,:,:),tol
        integer,intent(in) :: first
        integer,intent(out) :: sources(:),axes(:,:)
        character(:),allocatable,intent(out) :: error
        real(rk) :: vertices(size(corners,1),2*size(corners,2))
        integer :: ids(size(corners,2),size(sources)),codes(2*size(corners,2))
        logical :: shared(size(corners,2)),wanted(size(corners,2)),used(2*size(corners,2))
        integer :: rank,nside,nlocal,nvert,side,i,j,v,k,role,d,b,local,code,corner(0:size(corners,2)-1),delta,source

        rank=size(axes,1)+1
        nside=size(sources)
        nlocal=size(corners,2)
        error=''
        nvert=0
        do side=1,nside
            do i=1,nlocal
                v=0
                do j=1,nvert
                    if (maxval(abs(corners(:,i,side)-vertices(:,j)))>tol) cycle
                    if (v/=0) then
                        error='Ambiguous boundary corners coincide within the matching tolerance.'
                        return
                    end if
                    v=j
                end do
                if (v==0) then
                    if (nvert==size(vertices,2)) then
                        error='A boundary corner is disconnected. Check for a gap or a missing side.'
                        return
                    end if
                    nvert=nvert+1
                    vertices(:,nvert)=corners(:,i,side)
                    v=nvert
                end if
                if (any(ids(:i-1,side)==v)) then
                    error='A boundary has coincident corners. Its orientation is ambiguous.'
                    return
                end if
                ids(i,side)=v
            end do
        end do
        if (nvert/=size(vertices,2).or.any([(count(ids==v)/=rank,v=1,nvert)])) then
            error='A corner has the wrong number of incident boundaries. Check for missing or duplicate sides.'
            return
        end if
        sources=0
        sources(1)=first
        do side=1,nside
            if (side==first) cycle
            do i=1,nlocal
                shared(i)=any(ids(:,side)==ids(i,first))
            end do
            role=0
            if (.not.any(shared)) role=2
            do d=1,rank-1
                do b=0,1
                    do i=1,nlocal
                        wanted(i)=ibits(i-1,d-1,1)==b
                    end do
                    if (all(shared.eqv.wanted)) role=2*d+1+b
                end do
            end do
            if (role==0) then
                error='The boundaries do not form the sides of a single tensor-product patch.'
                return
            end if
            if (sources(role)/=0) then
                error='Multiple boundaries match the same side of the anchor.'
                return
            end if
            sources(role)=side
        end do
        used=.false.
        do v=1,nvert
            code=0
            do d=1,rank
                if (any(ids(:,sources(2*d-1))==v).eqv.any(ids(:,sources(2*d))==v)) then
                    error='The corner adjacency does not define a unique opposite side.'
                    return
                end if
                if (any(ids(:,sources(2*d))==v)) code=ibset(code,d-1)
            end do
            if (used(1+code)) then
                error='Two corners map to the same patch corner.'
                return
            end if
            used(1+code)=.true.
            codes(v)=code
        end do
        do role=1,nside
            source=sources(role)
            do i=1,nlocal
                code=codes(ids(i,source))
                j=(role+1)/2-1
                local=ibits(code,0,j)+ishft(ishft(code,-(j+1)),j)
                corner(local)=i-1
            end do
            do d=1,rank-1
                delta=ieor(corner(0),corner(2**(d-1)))
                if (popcnt(delta)/=1) then
                    error='A boundary has inconsistent corner ordering along a shared edge.'
                    return
                end if
                k=trailz(delta)+1
                axes(d,role)=merge(-k,k,btest(corner(0),k-1))
            end do
        end do
    end subroutine


    pure subroutine section_error(err,cause,i,detail)
        type(debug),intent(out) :: err
        type(debug),intent(in) :: cause
        character(:),allocatable,optional,intent(inout) :: detail
        integer,intent(in) :: i
        character(32) :: buffer
        err=cause
        if(present(detail))then
            write(buffer,'(i0)')i
            detail='Could not orient or match section '//trim(buffer)//' to the common spline space.'
        end if
    end subroutine

    pure subroutine construction_error(err,location,message,detail,code,suggestion)
        character(:),allocatable,optional,intent(inout) :: detail
        integer,optional,intent(in) :: code
        character(*),optional,intent(in) :: suggestion
        type(debug),intent(inout) :: err
        character(*),intent(in) :: location,message
        integer :: number
        character(:),allocatable :: advice
        number=101
        if(present(code))number=code
        advice='Check the operation inputs and try again.'
        if(present(suggestion))advice=suggestion
        call err%set(code=number,severity=debug_error,category='forcad_nurbs_construction',location=location,message=message,suggestion=advice)
        if(present(detail))detail=message
    end subroutine

    pure real(rk) function matching_knot_tolerance(knots) result(tolerance)
        real(rk),intent(in) :: knots(:)
        integer :: i
        tolerance=huge(tolerance)
        do i=2,size(knots)
            if (knots(i)>knots(i-1)) tolerance=min(tolerance,knots(i)-knots(i-1))
        end do
        tolerance=tolerance*(16*epsilon(tolerance))
    end function

    pure integer function knot_run(knots,i) result(n)
        real(rk),intent(in) :: knots(:)
        integer,intent(in) :: i
        n=1
        do while(i+n<=size(knots))
            if (knots(i+n)/=knots(i)) exit
            n=n+1
        end do
    end function

    pure subroutine merge_knot_spaces(common,knots,tolerance)
        real(rk),allocatable,intent(inout) :: common(:)
        real(rk),intent(in) :: knots(:),tolerance
        real(rk),allocatable :: merged(:)
        integer :: i,j,n,left,right,copies
        allocate(merged(size(common)+size(knots)))
        i=1
        j=1
        n=0
        do while(i<=size(common).and.j<=size(knots))
            left=knot_run(common,i)
            right=knot_run(knots,j)
            if (abs(common(i)-knots(j))<=tolerance) then
                copies=max(left,right)
                merged(n+1:n+copies)=common(i)
                n=n+copies
                i=i+left
                j=j+right
            else if (common(i)<knots(j)) then
                merged(n+1:n+left)=common(i)
                n=n+left
                i=i+left
            else
                merged(n+1:n+right)=knots(j)
                n=n+right
                j=j+right
            end if
        end do
        if (i<=size(common)) then
            merged(n+1:n+size(common)-i+1)=common(i:)
            n=n+size(common)-i+1
        end if
        if (j<=size(knots)) then
            merged(n+1:n+size(knots)-j+1)=knots(j:)
            n=n+size(knots)-j+1
        end if
        common=merged(:n)
    end subroutine

    pure subroutine missing_knots(knots,common,tolerance,values,copies)
        real(rk),intent(in) :: knots(:),common(:),tolerance
        real(rk),allocatable,intent(out) :: values(:)
        integer,allocatable,intent(out) :: copies(:)
        real(rk),allocatable :: missing(:)
        integer,allocatable :: counts(:)
        real(rk) :: value
        integer :: i,j,n,available,required
        allocate(missing(size(common)),counts(size(common)))
        i=1
        j=1
        n=0
        do while(j<=size(common))
            value=common(j)
            required=knot_run(common,j)
            available=0
            if (i<=size(knots)) then
                if (abs(knots(i)-value)<=tolerance) then
                    value=knots(i)
                    available=knot_run(knots,i)
                    i=i+available
                end if
            end if
            if (required>available) then
                n=n+1
                missing(n)=value
                counts(n)=required-available
            end if
            j=j+required
        end do
        values=missing(:n)
        copies=counts(:n)
    end subroutine

    !> Carry a section along a smooth spine using minimum-twist transport, or a supplied fixed reference.
    !! The initial section orientation is retained. The optional origin is the point of the
    !! profile attached to the initial spine point. It defaults to that spine point.
    !! A positive absolute tolerance bounds the tested section displacements at three
    !! interior parameters of each accepted interval. This is a sampled approximation.
    pure function sweep_follow_curve(profile,spine,tolerance,origin,reference) result(surface)
        type(nurbs_curve),intent(in) :: profile,spine
        real(rk),intent(in) :: tolerance
        real(rk),optional,intent(in) :: origin(:),reference(:)
        type(nurbs_surface) :: surface
        call sweep_follow_curve_checked(profile,spine,tolerance,origin,reference,surface)
    end function

    pure subroutine sweep_follow_curve_checked(profile,spine,tolerance,origin,reference,surface,detail)
        type(nurbs_curve),intent(in) :: profile,spine
        real(rk),intent(in) :: tolerance
        real(rk),optional,intent(in) :: origin(:),reference(:)
        type(nurbs_surface),intent(out) :: surface
        character(:),allocatable,optional,intent(out) :: detail
        real(rk),allocatable :: controls(:,:),weights(:),knots(:)
        if(present(detail))detail=''
        if(.not.profile%err%ok.or..not.profile%is_valid())then
            call construction_error(surface%err,'sweep_follow','Choose a valid curve profile.',detail)
            return
        end if
        call follow_net(profile%get_Xc(),profile%get_Wc(),spine,tolerance,origin,reference,controls,weights,knots,surface%err,detail)
        if(surface%err%ok)call surface%set(profile%get_knot(),knots,controls,weights,[profile%get_degree(),1], &
            wrap_parameters=[profile%get_parameter_wrapping(),spine%get_parameter_wrapping()])
    end subroutine

    !> Carry a surface section along a smooth spine with the same frame and error metric as sweep_follow_curve.
    pure function sweep_follow_surface(profile,spine,tolerance,origin,reference) result(volume)
        type(nurbs_surface),intent(in) :: profile
        type(nurbs_curve),intent(in) :: spine
        real(rk),intent(in) :: tolerance
        real(rk),optional,intent(in) :: origin(:),reference(:)
        type(nurbs_volume) :: volume
        call sweep_follow_surface_checked(profile,spine,tolerance,origin,reference,volume)
    end function

    pure subroutine sweep_follow_surface_checked(profile,spine,tolerance,origin,reference,volume,detail)
        type(nurbs_surface),intent(in) :: profile
        type(nurbs_curve),intent(in) :: spine
        real(rk),intent(in) :: tolerance
        real(rk),optional,intent(in) :: origin(:),reference(:)
        type(nurbs_volume),intent(out) :: volume
        character(:),allocatable,optional,intent(out) :: detail
        real(rk),allocatable :: controls(:,:),weights(:),knots(:)
        if(present(detail))detail=''
        if(.not.profile%err%ok.or..not.profile%is_valid())then
            call construction_error(volume%err,'sweep_follow','Choose a valid surface profile.',detail)
            return
        end if
        call follow_net(profile%get_Xc(),profile%get_Wc(),spine,tolerance,origin,reference,controls,weights,knots,volume%err,detail)
        if(volume%err%ok)call volume%set(profile%get_knot(1),profile%get_knot(2),knots,controls,weights,[profile%get_degree(),1], &
            wrap_parameters=[profile%get_parameter_wrapping(1),profile%get_parameter_wrapping(2),spine%get_parameter_wrapping()])
    end subroutine

    pure function vector_cross(a,b) result(c)
        real(rk),intent(in) :: a(3),b(3)
        real(rk) :: c(3)
        c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
    end function

    pure subroutine follow_frame(spine,t,side,up,frame,err,detail)
        character(:),allocatable,optional,intent(inout) :: detail
        type(nurbs_curve),intent(in) :: spine
        real(rk),intent(in) :: t
        real(rk),optional,intent(in) :: up(3)
        integer,intent(in) :: side
        real(rk),intent(out) :: frame(3,4)
        type(debug),intent(inout) :: err
        real(rk),allocatable :: x(:),dx(:)
        real(rk) :: length
        x=spine%cmp_Xg(t,side=side)
        dx=spine%cmp_Xg(t,order=1,side=side)
        frame=0.0_rk
        frame(:size(x),4)=x
        frame(:size(dx),3)=dx
        length=norm2(frame(:,3))
        if(.not.ieee_is_finite(length).or.length<=0.0_rk)then
            call construction_error(err,'sweep_follow','The path has an undefined tangent.',detail)
            return
        end if
        frame(:,3)=frame(:,3)/length
        if (present(up)) then
            frame(:,1)=vector_cross(up,frame(:,3))
        else
            frame(:,1)=0.0_rk
            frame(minloc(abs(frame(:,3)),dim=1),1)=1.0_rk
            frame(:,1)=vector_cross(frame(:,1),frame(:,3))
        end if
        length=norm2(frame(:,1))
        if(length<=sqrt(epsilon(t)))then
            call construction_error(err,'sweep_follow','The reference direction is parallel to a path tangent.',detail)
            return
        end if
        frame(:,1)=frame(:,1)/length
        frame(:,2)=vector_cross(frame(:,3),frame(:,1))
    end subroutine

    pure subroutine follow_net(profile,weight,spine,tolerance,origin,reference,controls,weights,knots,err,detail)
        character(:),allocatable,optional,intent(inout) :: detail
        real(rk),intent(in) :: profile(:,:),weight(:),tolerance
        type(nurbs_curve),intent(in) :: spine
        real(rk),optional,intent(in) :: origin(:),reference(:)
        real(rk),allocatable,intent(out) :: controls(:,:),weights(:),knots(:)
        type(debug),intent(inout) :: err
        real(rk),allocatable :: values(:),local(:,:),ts(:),frames(:,:,:),dx(:)
        real(rk),allocatable :: up(:)
        real(rk) :: anchor(3),radius,left(3,4),right(3,4),last(3,4)
        integer :: i,j,k,p,nc,n,np,dim,first
        if(.not.spine%err%ok.or..not.spine%is_valid().or..not.ieee_is_finite(tolerance).or.tolerance<=0.0_rk)then
            call construction_error(err,'sweep_follow','Supply a valid path and positive finite absolute tolerance.',detail)
            return
        end if
        dx=spine%get_Xc(1)
        dim=size(dx)
        if(dim>3.or.size(profile,2)>3)then
            call construction_error(err,'sweep_follow','Path and profile must have at most three coordinates.',detail)
            return
        end if
        p=spine%get_degree()
        nc=spine%get_nc()
        values=spine%get_knot()
        if(p<1)then
            call construction_error(err,'sweep_follow','Supply a path with a defined tangent.',detail)
            return
        end if
        if(present(reference))then
            if(size(reference)/=3.or..not.all(ieee_is_finite(reference)).or.norm2(reference)<=0.0_rk)then
                call construction_error(err,'sweep_follow','Supply a finite nonzero reference direction in three dimensions.',detail)
                return
            end if
            up=reference/norm2(reference)
        end if
        call follow_frame(spine,values(p+1),1,up,left,err,detail)
        if(.not.err%ok)return
        anchor=left(:,4)
        if(present(origin))then
            if(size(origin)/=3.or..not.all(ieee_is_finite(origin)))then
                call construction_error(err,'sweep_follow','Supply a three-dimensional finite attachment point.',detail)
                return
            end if
            anchor=origin
        end if
        np=size(profile,1)
        allocate(local(np,3),source=0.0_rk)
        local(:,:size(profile,2))=profile
        do j=1,3
            local(:,j)=local(:,j)-anchor(j)
        end do
        radius=maxval(norm2(local,dim=2))
        local=matmul(local,left(:,:3))
        allocate(ts(16),frames(3,4,16))
        n=1
        ts(n)=values(p+1)
        frames(:,:,n)=left
        do i=p+1,nc
            if(values(i+1)<=values(i))cycle
            if(n>1)then
                last=frames(:,:,n)
                call follow_frame(spine,values(i),1,up,left,err,detail)
                if(.not.err%ok)return
                if(norm2(left(:,3)-last(:,3))>sqrt(epsilon(radius)).or. &
                    norm2(left(:,4)-last(:,4))>64.0_rk*epsilon(radius)*max(tiny(radius),norm2(left(:,4)),radius))then
                    call construction_error(err,'sweep_follow','Split the path at its discontinuous tangent or position.',detail)
                    return
                end if
                left(:,:3)=last(:,:3)
            end if
            call follow_frame(spine,values(i+1),-1,up,right,err,detail)
            if(.not.err%ok)return
            call follow_interval(spine,up,radius,tolerance,values(i),values(i+1),left,right,ts,frames,n,err,detail)
            if(.not.err%ok)return
        end do
        if(spine%get_parameter_wrapping())then
            if(norm2(frames(:,3,n)-frames(:,3,1))>sqrt(epsilon(radius)).or. &
                norm2(frames(:,4,n)-frames(:,4,1))>64.0_rk*epsilon(radius)*max(tiny(radius),norm2(frames(:,4,1)),radius))then
                call construction_error(err,'sweep_follow','The wrapped path has a discontinuous seam.',detail)
                return
            end if
            if (.not.present(reference)) then
                if (radius*norm2(frames(:,1,n)-frames(:,1,1))>max(tolerance,64*epsilon(radius)*radius)) then
                    call construction_error(err,'sweep_follow','Minimum twist has a rotational seam on this closed path. Supply a fixed reference.',detail)
                    return
                end if
                frames(:,:,n)=frames(:,:,1)
            end if
        end if
        if(n>huge(n)/np.or.n>huge(n)-2)then
            call construction_error(err,'sweep_follow','The requested tolerance exceeds the representable control count.',detail)
            return
        end if
        allocate(controls(np*n,3),knots(n+2))
        if(size(weight)>0)then
            allocate(weights(np*n))
        else
            allocate(weights(np*n),source=1.0_rk)
        end if
        do i=1,n
            first=(i-1)*np+1
            controls(first:first+np-1,:)=matmul(local,transpose(frames(:,:3,i)))
            do k=1,3
                controls(first:first+np-1,k)=controls(first:first+np-1,k)+frames(k,4,i)
            end do
            if(size(weight)>0)weights(first:first+np-1)=weight
        end do
        knots=[ts(1),ts(:n),ts(n)]
    end subroutine

    pure subroutine transport_section(previous,current,ok)
        real(rk),intent(in) :: previous(3,4)
        real(rk),intent(inout) :: current(3,4)
        logical,intent(out) :: ok
        real(rk) :: axis(3),column(3),crossed(3),denominator
        denominator=1.0_rk+dot_product(previous(:,3),current(:,3))
        ok=denominator>sqrt(epsilon(denominator))
        if (.not.ok) return
        axis=vector_cross(previous(:,3),current(:,3))
        column=previous(:,1)
        crossed=vector_cross(axis,column)
        column=column+crossed+vector_cross(axis,crossed)/denominator
        column=column-dot_product(column,current(:,3))*current(:,3)
        current(:,1)=column/norm2(column)
        current(:,2)=vector_cross(current(:,3),current(:,1))
    end subroutine

    recursive pure subroutine follow_interval(spine,up,radius,tolerance,a,b,left,right,ts,frames,n,err,detail)
        character(:),allocatable,optional,intent(inout) :: detail
        type(nurbs_curve),intent(in) :: spine
        real(rk),optional,intent(in) :: up(3)
        real(rk),intent(in) :: radius,tolerance,a,b,left(3,4),right(3,4)
        real(rk),allocatable,intent(inout) :: ts(:),frames(:,:,:)
        integer,intent(inout) :: n
        type(debug),intent(inout) :: err
        real(rk) :: stations(3,4,0:4),diff(3,4),f,error,mid,coarse(3,4),start(3,4)
        real(rk),allocatable :: next_ts(:),next_frames(:,:,:)
        integer :: j,capacity
        logical :: regular
        mid=a+(b-a)*0.5_rk
        stations(:,:,0)=left
        stations(:,:,4)=right
        do j=1,3
            f=real(j,rk)*0.25_rk
            call follow_frame(spine,a+f*(b-a),0,up,stations(:,:,j),err,detail)
            if(.not.err%ok)return
        end do
        error=0.0_rk
        regular=.true.
        if (.not.present(up)) then
            do j=1,4
                call transport_section(stations(:,:,j-1),stations(:,:,j),regular)
                if (.not.regular) exit
            end do
            if (regular) then
                coarse=right
                call transport_section(left,coarse,regular)
                if (regular) error=radius*norm2(coarse(:,:3)-stations(:,:3,4))
            end if
        end if
        do j=1,3
            f=real(j,rk)*0.25_rk
            diff=(stations(:,:,j)-left)-f*(stations(:,:,4)-left)
            error=max(error,norm2(diff(:,4))+radius*norm2(diff(:,:3)))
        end do
        if(.not.regular.or.error>tolerance)then
            if(mid<=a.or.mid>=b)then
                call construction_error(err,'sweep_follow','The tangent or requested tolerance cannot be resolved at this precision.',detail)
                return
            end if
            call follow_interval(spine,up,radius,tolerance,a,mid,left,stations(:,:,2),ts,frames,n,err,detail)
            if (.not.err%ok) return
            start=frames(:,:,n)
            call follow_interval(spine,up,radius,tolerance,mid,b,start,right,ts,frames,n,err,detail)
            return
        end if
        if(n==size(ts))then
            if(n>=huge(n)-n)then
                call construction_error(err,'sweep_follow','The requested tolerance exceeds the representable section count.',detail)
                return
            end if
            capacity=2*n
            allocate(next_ts(capacity),next_frames(3,4,capacity))
            next_ts(:n)=ts
            next_frames(:,:,:n)=frames
            call move_alloc(next_ts,ts)
            call move_alloc(next_frames,frames)
        end if
        n=n+1
        ts(n)=b
        frames(:,:,n)=stations(:,:,4)
    end subroutine

    !> Round one interior vertex of a spatial or planar profile with an exact circular arc.
    pure function fillet_corner(profile,corner,radius) result(curve)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corner
        real(rk),intent(in) :: radius
        type(nurbs_curve) :: curve
        call fillet_corners_checked(profile,[corner],radius,curve)
    end function

    !> Bevel one interior vertex. Distances follow the incoming and outgoing spans.
    pure function chamfer_corner(profile,corner,distance,distance_out) result(curve)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corner
        real(rk),intent(in) :: distance
        real(rk),optional,intent(in) :: distance_out
        type(nurbs_curve) :: curve
        call chamfer_corners_checked(profile,[corner],distance,curve,distance_out=distance_out)
    end function

    !> One-based controls where consecutive straight Bezier spans meet at a turn.
    pure function corner_candidates(profile) result(corners)
        type(nurbs_curve),intent(in) :: profile
        integer,allocatable :: corners(:),indices(:)
        real(rk),allocatable :: points(:,:)
        real(rk) :: directions(3,2),lengths(2),angle
        integer :: degree,spans,i,n,vertex
        call corner_layout(profile,degree,spans)
        allocate(indices(max(0,spans-1)))
        n=0
        if(spans>1)then
            points=profile%get_Xc()
            do i=1,spans-1
                vertex=1+i*degree
                call corner_geometry(points,vertex,degree,directions,lengths,angle)
                if(angle<=0.0_rk)cycle
                n=n+1
                indices(n)=vertex
            end do
        end if
        corners=indices(:n)
    end function

    !> Round selected vertices of an open clamped Bezier chain. Its turns may lie in different planes.
    !! Trim points are ordered (coordinate, incoming/outgoing, input corner).
    pure subroutine fillet_corners_checked(profile,corners,radius,result,detail,trim_points)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corners(:)
        real(rk),intent(in) :: radius
        type(nurbs_curve),intent(out) :: result
        character(:),allocatable,optional,intent(out) :: detail
        real(rk),allocatable,optional,intent(out) :: trim_points(:,:,:)
        call modify_corners(profile,corners,radius,radius,.true.,result,detail,trim_points)
    end subroutine

    !> Bevel selected vertices in one pass, checking the combined setbacks on shared spans.
    pure subroutine chamfer_corners_checked(profile,corners,distance,result,detail,distance_out,trim_points)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corners(:)
        real(rk),intent(in) :: distance
        real(rk),optional,intent(in) :: distance_out
        type(nurbs_curve),intent(out) :: result
        character(:),allocatable,optional,intent(out) :: detail
        real(rk),allocatable,optional,intent(out) :: trim_points(:,:,:)
        real(rk) :: outgoing
        outgoing=distance
        if(present(distance_out))outgoing=distance_out
        call modify_corners(profile,corners,distance,outgoing,.false.,result,detail,trim_points)
    end subroutine

    pure subroutine corner_layout(profile,degree,spans)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(out) :: degree,spans
        real(rk),allocatable :: knots(:)
        integer :: n,i,first,last,dim
        spans=0
        degree=0
        if(.not.profile%err%ok.or..not.profile%is_valid())return
        if(profile%get_parameter_wrapping())return
        dim=size(profile%get_Xc(1))
        if(dim<2.or.dim>3)return
        degree=profile%get_degree()
        if(degree<1)return
        n=profile%get_nc()
        if(mod(n-1,degree)/=0)return
        knots=profile%get_knot()
        if(knots(1)<knots(degree+1).or.knots(n+1)<knots(n+degree+1))return
        do i=1,(n-1)/degree
            first=i*degree+2
            last=first+degree-1
            if(knots(first-1)>=knots(first).or.knots(first)<knots(last))return
        end do
        spans=(n-1)/degree
    end subroutine

    pure subroutine corner_geometry(points,vertex,degree,directions,lengths,angle)
        real(rk),intent(in) :: points(:,:)
        integer,intent(in) :: vertex,degree
        real(rk),intent(out) :: directions(3,2),lengths(2),angle
        real(rk) :: chord(3),offset(3),projection,previous,tolerance,sine
        integer :: i,j,step,dim
        dim=size(points,2)
        directions=0.0_rk
        lengths=0.0_rk
        angle=0.0_rk
        do j=1,2
            step=2*j-3
            chord=0.0_rk
            chord(:dim)=points(vertex+step*degree,:)-points(vertex,:)
            lengths(j)=norm2(chord)
            if(.not.ieee_is_finite(lengths(j)).or.lengths(j)<=0.0_rk)return
            directions(:,j)=chord/lengths(j)
            tolerance=64.0_rk*epsilon(angle)*lengths(j)
            previous=0.0_rk
            offset=0.0_rk
            do i=1,degree-1
                offset(:dim)=points(vertex+step*i,:)-points(vertex,:)
                projection=dot_product(offset,directions(:,j))
                if(norm2(offset-projection*directions(:,j))>tolerance)return
                if(projection<previous-tolerance.or.projection>lengths(j)+tolerance)return
                previous=projection
            end do
        end do
        sine=norm2(vector_cross(directions(:,1),directions(:,2)))
        if(sine<=64.0_rk*epsilon(angle))return
        angle=atan2(sine,dot_product(directions(:,1),directions(:,2)))
    end subroutine

    pure subroutine modify_corners(profile,corners,incoming,outgoing,rounded,result,detail,trim_points)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corners(:)
        real(rk),intent(in) :: incoming,outgoing
        logical,intent(in) :: rounded
        type(nurbs_curve),intent(out) :: result
        character(:),allocatable,optional,intent(out) :: detail
        real(rk),allocatable,optional,intent(out) :: trim_points(:,:,:)
        integer,allocatable :: selected(:)
        real(rk),allocatable :: points(:,:),w(:),trimmed(:,:,:),setbacks(:,:),arc_weight(:),controls(:,:),weights(:),knots(:)
        real(rk) :: directions(3,2),lengths(2),angle,limit,tangent,unit(3)
        character(80) :: label,available
        integer :: degree,spans,p,dim,i,j,k,c,vertex,total,first,last,offset
        logical :: too_large
        if(present(detail))detail=''
        if(size(corners)==0.or..not.all(ieee_is_finite([incoming,outgoing])).or.min(incoming,outgoing)<=0.0_rk)then
            call construction_error(result%err,'modify_corners','Select one or more corners and supply finite positive sizes.',detail)
            return
        end if
        call corner_layout(profile,degree,spans)
        if(spans<2)then
            call construction_error(result%err,'modify_corners','Choose an open, clamped curve of connected Bezier spans.',detail)
            return
        end if
        points=profile%get_Xc()
        dim=size(points,2)
        w=profile%get_Wc()
        if(size(w)==0)then
            deallocate(w)
            allocate(w(size(points,1)),source=1.0_rk)
        end if
        if(any(w<=0.0_rk).or..not.all(ieee_is_finite(w)).or..not.all(ieee_is_finite(points)))then
            call construction_error(result%err,'modify_corners','The profile requires finite controls and positive finite weights.',detail)
            return
        end if
        allocate(selected(0:spans),source=0)
        allocate(trimmed(dim,2,size(corners)),setbacks(2,0:spans),arc_weight(size(corners)))
        setbacks=0.0_rk
        do c=1,size(corners)
            vertex=corners(c)
            write(label,'(i0)')vertex
            if(vertex<=1.or.vertex>=size(points,1))then
                call construction_error(result%err,'modify_corners','Control '//trim(label)//' is outside the interior of the profile.',detail)
                return
            end if
            if(mod(vertex-1,degree)/=0)then
                call construction_error(result%err,'modify_corners','Control '//trim(label)//' is not a span endpoint.',detail)
                return
            end if
            j=(vertex-1)/degree
            if(selected(j)/=0)then
                call construction_error(result%err,'modify_corners','Control '//trim(label)//' was selected twice.',detail)
                return
            end if
            call corner_geometry(points,vertex,degree,directions,lengths,angle)
            if(angle<=0.0_rk)then
                call construction_error(result%err,'modify_corners','Control '//trim(label)//' must join two straight, noncollinear spans of positive length.',detail)
                return
            end if
            selected(j)=c
            setbacks(:,j)=[incoming,outgoing]
            if(rounded)then
                tangent=tan(angle/2)
                if(tangent<=1.0_rk)then
                    too_large=incoming>=minval(lengths)*tangent
                else
                    too_large=incoming/tangent>=minval(lengths)
                end if
                if(too_large)then
                    write(available,'(g0.8)')minval(lengths)*tangent
                    call construction_error(result%err,'modify_corners','At control '//trim(label)//' the radius must be below '//trim(available)//'.',detail)
                    return
                end if
                setbacks(:,j)=incoming/tangent
                arc_weight(c)=sin(angle/2)
            else if(any(setbacks(:,j)>=lengths))then
                write(available,'(2(g0.7,1x))')lengths
                call construction_error(result%err,'modify_corners','At control '//trim(label)//' incoming and outgoing setbacks must be below '//trim(available)//'.',detail)
                return
            end if
            do k=1,2
                trimmed(:,k,c)=points(vertex,:)+setbacks(k,j)*directions(:dim,k)
                if(dot_product(trimmed(:,k,c)-points(vertex,:),directions(:dim,k))<=0.0_rk.or. &
                    dot_product(points(vertex+(2*k-3)*degree,:)-trimmed(:,k,c),directions(:dim,k))<=0.0_rk)then
                    call construction_error(result%err,'modify_corners','The trim point at control '//trim(label)//' is indistinguishable from an endpoint at this precision.',detail)
                    return
                end if
            end do
        end do
        do j=1,spans
            if(selected(j-1)==0.or.selected(j)==0)cycle
            first=1+(j-1)*degree
            last=first+degree
            limit=norm2(points(last,:)-points(first,:))
            unit(:dim)=(points(last,:)-points(first,:))/limit
            if(setbacks(2,j-1)>=limit-setbacks(1,j).or. &
                dot_product(trimmed(:,1,selected(j))-trimmed(:,2,selected(j-1)),unit(:dim))<=0.0_rk)then
                write(label,'(i0)')j
                write(available,'(g0.8)')limit
                call construction_error(result%err,'modify_corners','The combined setbacks on span '//trim(label)//' must be below '//trim(available)//'.',detail)
                return
            end if
        end do
        p=max(degree,merge(2,1,rounded))
        if(spans>(huge(total)-p-2)/p-size(corners))then
            call construction_error(result%err,'modify_corners','The resulting control count is too large to represent.',detail)
            return
        end if
        total=spans+size(corners)
        allocate(controls(total*p+1,dim),weights(total*p+1),knots((total+1)*p+2))
        offset=1
        do j=1,spans
            first=1+(j-1)*degree
            last=first+degree
            if(selected(j-1)==0.and.selected(j)==0.and.degree==p)then
                controls(offset:offset+p,:)=points(first:last,:)
                weights(offset:offset+p)=w(first:last)
            else
                controls(offset,:)=points(first,:)
                weights(offset)=w(first)
                controls(offset+p,:)=points(last,:)
                weights(offset+p)=w(last)
                if(selected(j-1)>0)then
                    controls(offset,:)=trimmed(:,2,selected(j-1))
                    weights(offset)=1.0_rk
                end if
                if(selected(j)>0)then
                    controls(offset+p,:)=trimmed(:,1,selected(j))
                    weights(offset+p)=1.0_rk
                end if
                call linear_bezier_controls(controls(offset:offset+p,:),weights(offset:offset+p))
            end if
            offset=offset+p
            c=selected(j)
            if(c==0)cycle
            if(rounded)then
                call fillet_bezier_controls(trimmed(:,1,c),points(last,:),trimmed(:,2,c),arc_weight(c), &
                    controls(offset:offset+p,:),weights(offset:offset+p))
            else
                controls(offset,:)=trimmed(:,1,c)
                controls(offset+p,:)=trimmed(:,2,c)
                weights(offset)=1.0_rk
                weights(offset+p)=1.0_rk
                call linear_bezier_controls(controls(offset:offset+p,:),weights(offset:offset+p))
            end if
            offset=offset+p
        end do
        knots(:p+1)=0.0_rk
        do i=1,total
            knots(i*p+2:(i+1)*p+1)=real(i,rk)/real(total,rk)
        end do
        knots(size(knots))=1.0_rk
        if(all(abs(weights-1.0_rk)<=0.0_rk))then
            call result%set(knots,controls,degree=p)
        else
            call result%set(knots,controls,weights,p)
        end if
        if(result%err%ok.and.present(trim_points))call move_alloc(trimmed,trim_points)
    end subroutine

    pure subroutine linear_bezier_controls(controls,weights)
        real(rk),intent(inout) :: controls(:,:),weights(:)
        real(rk) :: t,a,b
        integer :: i,n
        n=size(weights)
        do i=2,n-1
            t=real(i-1,rk)/real(n-1,rk)
            a=(1.0_rk-t)*weights(1)
            b=t*weights(n)
            weights(i)=a+b
            controls(i,:)=(a/weights(i))*controls(1,:)+(b/weights(i))*controls(n,:)
        end do
    end subroutine

    pure subroutine fillet_bezier_controls(start,corner,finish,weight,controls,weights)
        real(rk),intent(in) :: start(:),corner(:),finish(:),weight
        real(rk),intent(out) :: controls(:,:),weights(:)
        integer :: i,p
        real(rk) :: a,b,c
        p=size(weights)-1
        do i=0,p
            a=(real(p-i,rk)/p)*(real(p-1-i,rk)/(p-1))
            b=(2.0_rk*i/p)*(real(p-i,rk)/(p-1))*weight
            c=(real(i,rk)/p)*(real(i-1,rk)/(p-1))
            weights(i+1)=a+b+c
            controls(i+1,:)=(a/weights(i+1))*start+(b/weights(i+1))*corner+(c/weights(i+1))*finish
        end do
    end subroutine

end module forcad_nurbs_construction
