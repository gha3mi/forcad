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
    use fordebug, only: debug
    use forcad_kinds, only: rk
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forcad_utils, only: basis_bspline, solve

    implicit none

    private
    public extrude, revolve, sweep, loft, loft_matched, sweep_follow, fillet_corner, chamfer_corner
    public interpolate_curve,curve_interpolation_parameters

    interface loft_matched
        module procedure loft_matched_curves, loft_matched_surfaces
    end interface

    interface sweep_follow
        module procedure sweep_follow_curve, sweep_follow_surface
    end interface

    real(rk), parameter :: linear_knot(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]

    !> Construct a degree-one extrusion of a curve or surface.
    !!
    !! Point input returns a line, curve input a surface, and surface input a volume. The source
    !! directions are copied exactly and the new direction has knot vector
    !! `[0,0,1,1]`, degree one, and no parameter wrapping.
    interface extrude
        module procedure extrude_point, extrude_curve
        module procedure extrude_surface
    end interface

    !> Construct an exact rational revolution of a curve or surface.
    !!
    !! Point input returns a circular curve, curve input a surface, and surface input a volume. The
    !! output adds a quadratic rational direction whose control count and knot
    !! multiplicities depend only on the number of at-most-quarter-circle arcs.
    interface revolve
        module procedure revolve_point, revolve_curve
        module procedure revolve_surface
    end interface

    !> Construct a fixed-frame translational sweep along a NURBS curve.
    !!
    !! The first argument is a curve or surface profile and the second argument
    !! is the spine curve. Source knot vectors, degrees, and wrapping policies
    !! are retained in their corresponding output directions.
    interface sweep
        module procedure sweep_point, sweep_curve
        module procedure sweep_surface
    end interface

    !> Interpolate compatible curve or surface sections in homogeneous space.
    !!
    !! Point sections return a curve, curve sections a surface, and surface sections a volume.
    !! The output interpolation direction uses an averaged clamped knot vector;
    !! its degree defaults to `min(3,size(sections)-1)`.
    interface loft
        module procedure loft_points, loft_curves
        module procedure loft_surfaces
    end interface

contains

    !> Exact segment from a Cartesian point and a displacement.
    pure function extrude_point(point,vector) result(curve)
        real(rk),intent(in) :: point(:),vector(:)
        type(nurbs_curve) :: curve
        real(rk) :: controls(2,size(vector))

        if(size(point)<1.or.size(point)>size(vector).or.size(vector)>3.or. &
            .not.all(ieee_is_finite(point)).or..not.all(ieee_is_finite(vector)).or.all(vector==0.0_rk))then
            call construction_error(curve%err,'extrude_point','Supply a finite point and a compatible nonzero displacement.')
            return
        end if
        controls(1,:)=0.0_rk
        controls(1,:size(point))=point
        controls(2,:)=controls(1,:)+vector
        if(any(.not.ieee_is_finite(controls)).or.all(controls(2,:)==controls(1,:)))then
            call construction_error(curve%err,'extrude_point','The displaced endpoint is not a distinct finite point.')
            return
        end if
        call curve%set(knot=linear_knot,Xc=controls,degree=1)
    end function extrude_point

    !> Exact rational arc traced by revolving one Cartesian point.
    pure function revolve_point(point,axis_point,axis_direction,angle) result(curve)
        real(rk),intent(in),contiguous :: point(:),axis_point(:),axis_direction(:)
        real(rk),intent(in) :: angle
        type(nurbs_curve) :: curve
        real(rk) :: sample(1,size(point))
        real(rk),allocatable :: controls(:,:),weights(:),knots(:)

        sample(1,:)=point
        if(.not.all(ieee_is_finite(point)).or..not.valid_revolution(sample,axis_point,axis_direction,angle))then
            call construction_error(curve%err,'revolve_point','Supply a finite point, axis and nonzero signed angle.')
            return
        end if
        if(abs(angle)>=0.5_rk*acos(-1.0_rk)*real((huge(1)-1)/2,rk))then
            call construction_error(curve%err,'revolve_point','The requested arc layer count does not fit the index type.')
            return
        end if
        call revolution_control_net(sample,[1.0_rk],axis_point,axis_direction,angle,controls,weights,knots)
        if(.not.allocated(controls).or..not.allocated(weights).or..not.allocated(knots))then
            call construction_error(curve%err,'revolve_point','ForCAD could not construct the circular trace.')
            return
        end if
        call curve%set(knot=knots,Xc=controls,Wc=weights,degree=2)
    end function revolve_point

    !> Translate the exact spine so its chosen attachment maps to the point.
    pure function sweep_point(point,spine,origin) result(curve)
        real(rk),intent(in) :: point(:)
        type(nurbs_curve),intent(in) :: spine
        real(rk),optional,intent(in) :: origin(:)
        type(nurbs_curve) :: curve
        real(rk),allocatable :: controls(:,:),positions(:,:),start(:),knots(:),weights(:)
        real(rk) :: offset(3)
        integer :: dim,i,section_degree

        if(size(point)<1.or.size(point)>3.or..not.all(ieee_is_finite(point)).or..not.spine%is_valid())then
            call construction_error(curve%err,'sweep_point','Supply a finite point and a valid spine.')
            return
        end if
        controls=spine%get_Xc()
        dim=max(size(point),size(controls,2))
        if(dim>3)then
            call construction_error(curve%err,'sweep_point','Point traces support up to three coordinates.')
            return
        end if
        knots=spine%get_knot()
        weights=spine%get_Wc()
        section_degree=spine%get_degree()
        offset=0.0_rk
        offset(:size(point))=point
        if(present(origin))then
            if(size(origin)/=dim.or..not.all(ieee_is_finite(origin)))then
                call construction_error(curve%err,'sweep_point','The attachment needs one finite value per coordinate.')
                return
            end if
            offset(:dim)=offset(:dim)-origin
        else
            start=spine%cmp_Xg(knots(section_degree+1))
            if(size(start)/=size(controls,2).or..not.all(ieee_is_finite(start)))then
                call construction_error(curve%err,'sweep_point','Cannot evaluate the start of the spine.')
                return
            end if
            offset(:size(start))=offset(:size(start))-start
        end if
        allocate(positions(size(controls,1),dim))
        do i=1,dim
            positions(:,i)=offset(i)
            if(i<=size(controls,2))positions(:,i)=positions(:,i)+controls(:,i)
        end do
        if(size(weights)>0)then
            call curve%set(knot=knots,Xc=positions,Wc=weights,degree=section_degree,wrap_parameters=spine%get_parameter_wrapping())
        else
            call curve%set(knot=knots,Xc=positions,degree=section_degree,wrap_parameters=spine%get_parameter_wrapping())
        end if
    end function sweep_point

    !> Interpolate ordered points with the same solver used for section lofts.
    pure function loft_points(points,parameters,degree) result(curve)
        real(rk),intent(in),contiguous :: points(:,:)
        real(rk),optional,intent(in) :: parameters(:)
        integer,optional,intent(in) :: degree
        type(nurbs_curve) :: curve
        real(rk),allocatable :: sites(:),knots(:),controls(:,:)
        integer :: n,i,order
        logical :: ready

        n=size(points,1)
        if(n<2.or.size(points,2)<1.or.size(points,2)>3.or..not.all(ieee_is_finite(points)))then
            call construction_error(curve%err,'loft_points','Supply at least two finite points in one to three dimensions.')
            return
        end if
        order=min(3,n-1)
        if(present(degree))order=degree
        if(order<1.or.order>=n)then
            call construction_error(curve%err,'loft_points','Degree must be between one and the point count minus one.')
            return
        end if
        if(present(parameters))then
            if(size(parameters)/=n.or..not.all(ieee_is_finite(parameters)))then
                call construction_error(curve%err,'loft_points','Supply one finite parameter per point.')
                return
            end if
            sites=parameters
        else
            sites=[(real(i-1,rk)/real(n-1,rk),i=1,n)]
        end if
        if(any(sites(2:)<=sites(:n-1)))then
            call construction_error(curve%err,'loft_points','Point parameters must be strictly increasing.')
            return
        end if
        call interpolate_loft(sites,order,points,knots,controls,ready)
        if(.not.ready)then
            call construction_error(curve%err,'loft_points','The point interpolation could not be solved accurately.')
            return
        end if
        call curve%set(knot=knots,Xc=controls,degree=order)
    end function loft_points

    !> Interpolate ordered Cartesian points as an exact polynomial cubic NURBS curve.
    !! By default point i has parameter (i-1)/(n-1). Set centripetal for spacing
    !! proportional to the square root of the distance between adjacent points.
    !! Spans share position and first derivative. Optional endpoint derivatives
    !! are in the normalized whole-curve parameter, and may be zero.
    pure function interpolate_curve(points,start_derivative,end_derivative,centripetal) result(curve)
        real(rk),intent(in) :: points(:,:)
        real(rk),optional,intent(in) :: start_derivative(:),end_derivative(:)
        logical,optional,intent(in) :: centripetal
        type(nurbs_curve) :: curve
        real(rk),allocatable :: parameters(:),knots(:),controls(:,:),tangents(:,:),steps(:),chords(:,:)
        real(rk) :: before,after,fraction
        integer :: n,dim,i,j,nc

        n=size(points,1)
        dim=size(points,2)
        if(n<2.or.dim<1.or.dim>3.or.n>shiftr(huge(n),2))then
            call construction_error(curve%err,'interpolate_curve','Supply at least two points with one to three coordinates.')
            return
        end if
        if(.not.all(ieee_is_finite(points)))then
            call construction_error(curve%err,'interpolate_curve','Point coordinates must be finite.')
            return
        end if
        do i=1,n-1
            if(any(points(i,:)/=points(i+1,:)))cycle
            call construction_error(curve%err,'interpolate_curve','Consecutive points must be distinct.')
            return
        end do
        if(present(start_derivative))then
            if(size(start_derivative)/=dim.or..not.all(ieee_is_finite(start_derivative)))then
                call construction_error(curve%err,'interpolate_curve','Supply one finite starting derivative per coordinate.')
                return
            end if
        end if
        if(present(end_derivative))then
            if(size(end_derivative)/=dim.or..not.all(ieee_is_finite(end_derivative)))then
                call construction_error(curve%err,'interpolate_curve','Supply one finite ending derivative per coordinate.')
                return
            end if
        end if
        parameters=curve_interpolation_parameters(points,centripetal)
        if(size(parameters)/=n)then
            call construction_error(curve%err,'interpolate_curve','Adjacent points are too close for distinct parameters.')
            return
        end if
        steps=parameters(2:)-parameters(:n-1)
        chords=points(2:,:)-points(:n-1,:)
        nc=3*n-2
        allocate(knots(nc+4),controls(nc,dim),tangents(n,dim))
        tangents(1,:)=chords(1,:)/steps(1)
        tangents(n,:)=chords(n-1,:)/steps(n-1)
        if(present(start_derivative))tangents(1,:)=start_derivative
        if(present(end_derivative))tangents(n,:)=end_derivative
        do i=2,n-1
            before=steps(i-1)
            after=steps(i)
            fraction=before/(before+after)
            tangents(i,:)=(1.0_rk-fraction)*(chords(i-1,:)/before)+fraction*(chords(i,:)/after)
        end do
        knots(:4)=0.0_rk
        knots(nc+1:)=1.0_rk
        do i=2,n-1
            knots(3*i-1:3*i+1)=parameters(i)
        end do
        do i=1,n-1
            j=3*i-2
            controls(j,:)=points(i,:)
            controls(j+1,:)=points(i,:)+(steps(i)/3.0_rk)*tangents(i,:)
            controls(j+2,:)=points(i+1,:)-(steps(i)/3.0_rk)*tangents(i+1,:)
        end do
        controls(nc,:)=points(n,:)
        if(.not.all(ieee_is_finite(controls)))then
            call construction_error(curve%err,'interpolate_curve','Point or derivative magnitudes exceed the working precision.')
            return
        end if
        call curve%set(knot=knots,Xc=controls,degree=3)
    end function interpolate_curve

    !> Parameters for ordered curve sites, or an empty array for invalid input.
    pure function curve_interpolation_parameters(points,centripetal) result(parameters)
        real(rk),intent(in) :: points(:,:)
        logical,optional,intent(in) :: centripetal
        real(rk),allocatable :: parameters(:),weights(:)
        real(rk) :: scale,total
        integer :: n,i
        logical :: chord_spacing

        allocate(parameters(0))
        n=size(points,1)
        if(n<2.or.size(points,2)<1.or.size(points,2)>3)return
        if(.not.all(ieee_is_finite(points)))return
        do i=1,n-1
            if(all(points(i,:)==points(i+1,:)))return
        end do
        chord_spacing=.false.
        if(present(centripetal))chord_spacing=centripetal
        if(.not.chord_spacing)then
            parameters=[(real(i-1,rk)/real(n-1,rk),i=1,n)]
            if(any(parameters(2:)<=parameters(:n-1)))parameters=[real(rk)::]
            return
        end if
        scale=1.0_rk
        if(maxval(abs(points))>0.25_rk*huge(1.0_rk))scale=maxval(abs(points))
        allocate(weights(n-1))
        do i=1,n-1
            weights(i)=sqrt(norm2(points(i+1,:)/scale-points(i,:)/scale))
        end do
        total=sum(weights)
        if(.not.ieee_is_finite(total).or.total<=0.0_rk.or.any(weights<=0.0_rk))return
        deallocate(parameters)
        allocate(parameters(n))
        parameters(1)=0.0_rk
        do i=2,n-1
            parameters(i)=parameters(i-1)+weights(i-1)/total
        end do
        parameters(n)=1.0_rk
        if(any(parameters(2:)<=parameters(:n-1)))parameters=[real(rk)::]
    end function curve_interpolation_parameters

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
                severity   = 1,&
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
                severity   = 1,&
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
                severity   = 1,&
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
                severity   = 1,&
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
                severity   = 1,&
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
                severity   = 1,&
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
            knot           = knot_revolve)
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
                severity   = 1,&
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
                severity   = 1,&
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
            knot           = knot_revolve)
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
    !> Construct exact quadratic rational-arc control layers for a revolution.
    pure subroutine revolution_control_net(Xc, Wc, axis_point, axis_direction, angle, Xc_out, Wc_out, knot)
        real(rk), intent(in), contiguous :: Xc(:,:), Wc(:), axis_point(:), axis_direction(:)
        real(rk), intent(in) :: angle
        real(rk), allocatable, intent(out) :: Xc_out(:,:), Wc_out(:), knot(:)
        real(rk) :: axis(3), point(3), projection(3), radial(3), tangent(3), rotated(3)
        real(rk) :: pi, step, theta, arc_weight, factor, axis_scale
        integer :: narc, nlayer, nc, k, n, d

        pi = acos(-1.0_rk)
        narc = ceiling(abs(angle)/(0.5_rk*pi))
        nlayer = 2*narc + 1
        nc = size(Xc,1)
        step = angle/real(narc,rk)
        arc_weight = cos(0.5_rk*step)
        axis_scale = maxval(abs(axis_direction))
        axis = axis_direction/axis_scale
        axis = axis/sqrt(dot_product(axis,axis))
        allocate(Xc_out(nc*nlayer,3), Wc_out(nc*nlayer), knot(nlayer+3))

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
            !! Optional finite translation origin. If present, its size must equal the output coordinate dimension.
        type(nurbs_surface) :: surface
        real(rk), allocatable :: profile_Xc(:,:), spine_Xc(:,:), profile_Wc(:), spine_Wc(:)
        real(rk), allocatable :: profile_knot(:), spine_knot(:), Xc_out(:,:), Wc_out(:)
        real(rk) :: coordinate
        integer :: profile_degree, spine_degree, np, ns, ndim, n
        logical :: invalid_origin

        if (.not. profile%err%ok .or. .not. spine%err%ok) then
            call surface%err%set(&
                code       = 102,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot sweep an invalid NURBS profile or spine.",&
                location   = "sweep_curve",&
                suggestion = "Construct valid profile and spine curves before calling sweep.")
            return
        end if

        profile_Xc = profile%get_Xc()
        spine_Xc = spine%get_Xc()
        ndim = max(size(profile_Xc,2),size(spine_Xc,2))
        invalid_origin = .false.
        if (present(origin)) invalid_origin = size(origin) /= ndim .or. .not. all(ieee_is_finite(origin))
        if (ndim > 3 .or. invalid_origin) then
            call surface%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "The sweep coordinate dimension or spine origin is invalid.",&
                location   = "sweep_curve",&
                suggestion = "Use at most 3D geometry and pass a finite origin matching the output dimension.")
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
            coordinate = 0.0_rk
            if (present(origin)) coordinate = -origin(d)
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
            !! Optional finite translation origin. If present, its size must equal the output coordinate dimension.
        type(nurbs_volume) :: volume
        real(rk), allocatable :: profile_Xc(:,:), spine_Xc(:,:), profile_Wc(:), spine_Wc(:)
        real(rk), allocatable :: profile_knot1(:), profile_knot2(:), spine_knot(:)
        real(rk), allocatable :: Xc_out(:,:), Wc_out(:)
        real(rk) :: coordinate
        integer :: profile_degree(2), spine_degree, np, ns, ndim, n
        logical :: invalid_origin

        if (.not. profile%err%ok .or. .not. spine%err%ok) then
            call volume%err%set(&
                code       = 102,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Cannot sweep an invalid NURBS profile or spine.",&
                location   = "sweep_surface",&
                suggestion = "Construct a valid profile surface and spine curve before calling sweep.")
            return
        end if

        profile_Xc = profile%get_Xc()
        spine_Xc = spine%get_Xc()
        ndim = max(size(profile_Xc,2),size(spine_Xc,2))
        invalid_origin = .false.
        if (present(origin)) invalid_origin = size(origin) /= ndim .or. .not. all(ieee_is_finite(origin))
        if (ndim > 3 .or. invalid_origin) then
            call volume%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "The sweep coordinate dimension or spine origin is invalid.",&
                location   = "sweep_surface",&
                suggestion = "Use at most 3D geometry and pass a finite origin matching the output dimension.")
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
            coordinate = 0.0_rk
            if (present(origin)) coordinate = -origin(d)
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
        real(rk), allocatable :: Xc(:,:), knot(:), section_Xc(:,:), section_Wc(:), section_knot(:)
        real(rk), allocatable :: parameters_(:), data(:,:), control(:,:), loft_knot(:), Xc_out(:,:), Wc_out(:)
        integer :: nsection, section_degree, loft_degree, nc, ndim, section, n
        logical :: ok

        nsection = size(sections)
        if (nsection < 2) then
            call surface%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "A curve loft requires at least two sections.",&
                location   = "loft_curves",&
                suggestion = "Pass an array containing two or more compatible NURBS curves.")
            return
        end if
        do section = 1, nsection
            if (.not. sections(section)%is_valid().or..not.sections(section)%err%ok) then
                call surface%err%set(&
                    code       = 102,&
                    severity   = 1,&
                    category   = "forcad_nurbs_construction",&
                    message    = "Cannot loft an invalid NURBS curve section.",&
                    location   = "loft_curves",&
                    suggestion = "Construct every section successfully before calling loft.")
                return
            end if
        end do

        Xc = sections(1)%get_Xc()
        knot = sections(1)%get_knot()
        section_degree = sections(1)%get_degree()
        nc = size(Xc,1)
        ndim = size(Xc,2)
        if (ndim > 3) then
            call surface%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Curve lofting supports geometry coordinates through dimension three.",&
                location   = "loft_curves",&
                suggestion = "Use one-, two-, or three-dimensional curve control points.")
            return
        end if

        allocate(parameters_(nsection))
        if (present(parameters)) then
            if (size(parameters) /= nsection .or. .not. all(ieee_is_finite(parameters))) then
                call surface%err%set(&
                    code       = 101,&
                    severity   = 1,&
                    category   = "forcad_nurbs_construction",&
                    message    = "Loft parameters must provide one finite value per curve section.",&
                    location   = "loft_curves",&
                    suggestion = "Pass a finite parameter array with size equal to the number of sections.")
                return
            end if
            parameters_ = parameters
        else
            do concurrent (section = 1:nsection)
                parameters_(section) = real(section-1,rk)/real(nsection-1,rk)
            end do
        end if
        if (any(parameters_(2:) <= parameters_(:nsection-1))) then
            call surface%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Loft parameters must be strictly increasing.",&
                location   = "loft_curves",&
                suggestion = "Remove duplicate parameters and order the sections along the loft direction.")
            return
        end if

        loft_degree = min(3,nsection-1)
        if (present(degree)) loft_degree = degree
        if (loft_degree < 1 .or. loft_degree >= nsection) then
            call surface%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "The loft degree must be between one and number_of_sections-1.",&
                location   = "loft_curves",&
                suggestion = "Reduce the degree or provide more curve sections.")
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
                call surface%err%set(&
                    code       = 101,&
                    severity   = 1,&
                    category   = "forcad_nurbs_construction",&
                    message    = "Curve loft sections do not share one compatible NURBS space.",&
                    location   = "loft_curves",&
                    suggestion = "Match section degrees, knot vectors, control counts, and coordinate dimensions.")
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
            call surface%err%set(&
                code       = 108,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "The homogeneous curve-loft interpolation system could not be solved accurately.",&
                location   = "loft_curves",&
                suggestion = "Improve parameter spacing, reduce the loft degree, or remove duplicate sections.")
            return
        end if

        allocate(Wc_out(nc*nsection))
        do concurrent (integer :: section = 1:nsection, i = 1:nc) local(n)
            n = i + (section-1)*nc
            Wc_out(n) = control(section,i*(ndim+1))
        end do
        if (.not. all(ieee_is_finite(Wc_out) .and. Wc_out > 0.0_rk)) then
            call surface%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Curve-loft interpolation produced a nonpositive homogeneous weight.",&
                location   = "loft_curves",&
                suggestion = "Use degree one or provide section weights with a smoother variation.")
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
    end function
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
        real(rk), allocatable :: Xc(:,:), knot1(:), knot2(:)
        real(rk), allocatable :: section_Xc(:,:), section_Wc(:), section_knot1(:), section_knot2(:)
        real(rk), allocatable :: parameters_(:), data(:,:), control(:,:), loft_knot(:), Xc_out(:,:), Wc_out(:)
        integer :: nsection, section_degree(2), section_nc(2), loft_degree, nc, ndim, section, n
        logical :: ok

        nsection = size(sections)
        if (nsection < 2) then
            call volume%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "A surface loft requires at least two sections.",&
                location   = "loft_surfaces",&
                suggestion = "Pass an array containing two or more compatible NURBS surfaces.")
            return
        end if
        do section = 1, nsection
            if (.not. sections(section)%is_valid().or..not.sections(section)%err%ok) then
                call volume%err%set(&
                    code       = 102,&
                    severity   = 1,&
                    category   = "forcad_nurbs_construction",&
                    message    = "Cannot loft an invalid NURBS surface section.",&
                    location   = "loft_surfaces",&
                    suggestion = "Construct every section successfully before calling loft.")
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
            call volume%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Surface lofting supports geometry coordinates through dimension three.",&
                location   = "loft_surfaces",&
                suggestion = "Use one-, two-, or three-dimensional surface control points.")
            return
        end if

        allocate(parameters_(nsection))
        if (present(parameters)) then
            if (size(parameters) /= nsection .or. .not. all(ieee_is_finite(parameters))) then
                call volume%err%set(&
                    code       = 101,&
                    severity   = 1,&
                    category   = "forcad_nurbs_construction",&
                    message    = "Loft parameters must provide one finite value per surface section.",&
                    location   = "loft_surfaces",&
                    suggestion = "Pass a finite parameter array with size equal to the number of sections.")
                return
            end if
            parameters_ = parameters
        else
            do concurrent (section = 1:nsection)
                parameters_(section) = real(section-1,rk)/real(nsection-1,rk)
            end do
        end if
        if (any(parameters_(2:) <= parameters_(:nsection-1))) then
            call volume%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Loft parameters must be strictly increasing.",&
                location   = "loft_surfaces",&
                suggestion = "Remove duplicate parameters and order the sections along the loft direction.")
            return
        end if

        loft_degree = min(3,nsection-1)
        if (present(degree)) loft_degree = degree
        if (loft_degree < 1 .or. loft_degree >= nsection) then
            call volume%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "The loft degree must be between one and number_of_sections-1.",&
                location   = "loft_surfaces",&
                suggestion = "Reduce the degree or provide more surface sections.")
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
                call volume%err%set(&
                    code       = 101,&
                    severity   = 1,&
                    category   = "forcad_nurbs_construction",&
                    message    = "Surface loft sections do not share one compatible NURBS space.",&
                    location   = "loft_surfaces",&
                    suggestion = "Match section degrees, knot vectors, control counts, and coordinate dimensions.")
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
            call volume%err%set(&
                code       = 108,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "The homogeneous surface-loft interpolation system could not be solved accurately.",&
                location   = "loft_surfaces",&
                suggestion = "Improve parameter spacing, reduce the loft degree, or remove duplicate sections.")
            return
        end if

        allocate(Wc_out(nc*nsection))
        do concurrent (integer :: section = 1:nsection, i = 1:nc) local(n)
            n = i + (section-1)*nc
            Wc_out(n) = control(section,i*(ndim+1))
        end do
        if (.not. all(ieee_is_finite(Wc_out) .and. Wc_out > 0.0_rk)) then
            call volume%err%set(&
                code       = 100,&
                severity   = 1,&
                category   = "forcad_nurbs_construction",&
                message    = "Surface-loft interpolation produced a nonpositive homogeneous weight.",&
                location   = "loft_surfaces",&
                suggestion = "Use degree one or provide section weights with a smoother variation.")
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
    end function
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
        type(nurbs_curve), allocatable :: work(:)
        real(rk), allocatable :: knot(:), common(:), inserted(:)
        integer, allocatable :: copies(:)
        real(rk) :: a,b
        integer :: i, p, n, target

        if(size(sections)<2)then
            call construction_error(result%err,'loft_matched','Supply at least two valid sections.')
            return
        end if
        if(present(axes))then
            if(size(axes)/=size(sections))then
                call construction_error(result%err,'loft_matched','Supply one signed axis map per section.')
                return
            end if
        end if
        allocate(work(size(sections)))
        do i=1,size(work)
            if(.not.sections(i)%err%ok.or..not.sections(i)%is_valid())then
                call construction_error(result%err,'loft_matched','One of the input sections is invalid.')
                return
            end if
            if(present(axes))then
                work(i)=sections(i)%reparameterize([axes(i)])
            else
                work(i)=sections(i)%reparameterize([1])
            end if
            if(.not.work(i)%err%ok)then
                result%err=work(i)%err
                return
            end if
        end do
        p=work(1)%get_degree()
        n=work(1)%get_nc()
        knot=work(1)%get_knot()
        a=knot(p+1)
        b=knot(n+1)
        target=maxval(work%get_degree())
        do i=1,size(work)
            p=work(i)%get_degree()
            n=work(i)%get_nc()
            knot=work(i)%get_knot()
            if(max(abs(knot(p+1)-a),abs(knot(n+1)-b))>0.0_rk)then
                work(i)=work(i)%reparameterize(a,b)
                if(.not.work(i)%err%ok)then
                    result%err=work(i)%err
                    return
                end if
            end if
            if(target>p)then
                call work(i)%elevate_degree(target-p)
                if(.not.work(i)%err%ok)then
                    result%err=work(i)%err
                    return
                end if
            end if
        end do
        common=work(1)%get_knot()
        do i=2,size(work)
            knot=work(i)%get_knot()
            call merge_knot_spaces(common,knot)
        end do
        do i=1,size(work)
            knot=work(i)%get_knot()
            call missing_knots(knot,common,inserted,copies)
            if(size(inserted)==0)cycle
            if(any(inserted<=a).or.any(inserted>=b))then
                call construction_error(result%err,'loft_matched','Incompatible exterior knots or end multiplicities.')
                return
            end if
            call work(i)%insert_knots(inserted,copies)
            if(.not.work(i)%err%ok)then
                result%err=work(i)%err
                return
            end if
        end do
        result=loft(work,parameters,degree)
    end function loft_matched_curves


    !> Loft through section copies after aligning their axes and matching their spline spaces.
    !! Signed axes explicitly define correspondence. The first oriented section sets the domains.
    !! Compatible exterior knots are preserved; automatic degree/knot matching accepts clamped sections.
    pure function loft_matched_surfaces(sections,parameters,degree,axes) result(result)
        type(nurbs_surface), intent(in) :: sections(:)
        real(rk), optional, contiguous, intent(in) :: parameters(:)
        integer, optional, intent(in) :: degree, axes(:,:)
        type(nurbs_volume) :: result
        type(nurbs_surface), allocatable, target :: work(:)
        real(rk), allocatable :: knot(:), common(:), inserted(:)
        integer, allocatable :: copies(:)
        real(rk) :: a,b
        integer :: i, p, n, target, axis

        if(size(sections)<2)then
            call construction_error(result%err,'loft_matched','Supply at least two valid sections.')
            return
        end if
        if(present(axes))then
            if(any(shape(axes)/=[2,size(sections)]))then
                call construction_error(result%err,'loft_matched','Supply one signed axis map per section.')
                return
            end if
        end if
        allocate(work(size(sections)))
        do i=1,size(work)
            if(.not.sections(i)%err%ok.or..not.sections(i)%is_valid())then
                call construction_error(result%err,'loft_matched','One of the input sections is invalid.')
                return
            end if
            if(present(axes))then
                work(i)=sections(i)%reparameterize(axes(:,i))
            else
                work(i)=sections(i)%reparameterize([1,2])
            end if
            if(.not.work(i)%err%ok)then
                result%err=work(i)%err
                return
            end if
        end do
        do axis=1,2
            p=work(1)%get_degree(axis)
            n=work(1)%get_nc(axis)
            knot=work(1)%get_knot(axis)
            a=knot(p+1)
            b=knot(n+1)
            target=maxval(work%get_degree(axis))
            do i=1,size(work)
                p=work(i)%get_degree(axis)
                n=work(i)%get_nc(axis)
                knot=work(i)%get_knot(axis)
                if(max(abs(knot(p+1)-a),abs(knot(n+1)-b))>0.0_rk)then
                    work(i)=work(i)%reparameterize(axis,a,b)
                    if(.not.work(i)%err%ok)then
                        result%err=work(i)%err
                        return
                    end if
                end if
                if(target>p)then
                    call work(i)%elevate_degree(axis,target-p)
                    if(.not.work(i)%err%ok)then
                        result%err=work(i)%err
                        return
                    end if
                end if
            end do
            common=work(1)%get_knot(axis)
            do i=2,size(work)
                knot=work(i)%get_knot(axis)
                call merge_knot_spaces(common,knot)
            end do
            do i=1,size(work)
                knot=work(i)%get_knot(axis)
                call missing_knots(knot,common,inserted,copies)
                if(size(inserted)==0)cycle
                if(any(inserted<=a).or.any(inserted>=b))then
                    call construction_error(result%err,'loft_matched','Incompatible exterior knots or end multiplicities.')
                    return
                end if
                call work(i)%insert_knots(axis,inserted,copies)
                if(.not.work(i)%err%ok)then
                    result%err=work(i)%err
                    return
                end if
            end do
        end do
        result=loft(work,parameters,degree)
    end function loft_matched_surfaces


    pure subroutine construction_error(err,location,message)
        type(debug),intent(inout) :: err
        character(*),intent(in) :: location,message
        call err%set(code=101,severity=1,category='forcad_nurbs_construction',location=location,message=message, &
            suggestion='Check the operation inputs and try again.')
    end subroutine

    pure subroutine merge_knot_spaces(common,knots)
        real(rk),allocatable,intent(inout) :: common(:)
        real(rk),intent(in) :: knots(:)
        real(rk),allocatable :: merged(:)
        integer :: i,j,n
        allocate(merged(size(common)+size(knots)))
        i=1
        j=1
        n=0
        do while(i<=size(common).and.j<=size(knots))
            n=n+1
            if(common(i)<knots(j))then
                merged(n)=common(i)
                i=i+1
            else if(knots(j)<common(i))then
                merged(n)=knots(j)
                j=j+1
            else
                merged(n)=common(i)
                i=i+1
                j=j+1
            end if
        end do
        if(i<=size(common))then
            merged(n+1:n+size(common)-i+1)=common(i:)
            n=n+size(common)-i+1
        end if
        if(j<=size(knots))then
            merged(n+1:n+size(knots)-j+1)=knots(j:)
            n=n+size(knots)-j+1
        end if
        common=merged(:n)
    end subroutine

    pure subroutine missing_knots(knots,common,values,copies)
        real(rk),intent(in) :: knots(:),common(:)
        real(rk),allocatable,intent(out) :: values(:)
        integer,allocatable,intent(out) :: copies(:)
        real(rk),allocatable :: missing(:)
        integer,allocatable :: counts(:)
        integer :: i,j,n
        allocate(missing(size(common)-size(knots)),counts(size(common)-size(knots)))
        i=1
        n=0
        do j=1,size(common)
            if(i<=size(knots))then
                if(knots(i)<=common(j))then
                    i=i+1
                    cycle
                end if
            end if
            if(n>0)then
                if(missing(n)>=common(j))then
                    counts(n)=counts(n)+1
                    cycle
                end if
            end if
            n=n+1
            missing(n)=common(j)
            counts(n)=1
        end do
        values=missing(:n)
        copies=counts(:n)
    end subroutine

    !> Carry a section along a smooth spine using its tangent and a fixed reference direction.
    !! The initial section orientation is retained. The optional origin is the point of the
    !! profile attached to the initial spine point. It defaults to that spine point.
    !! A positive absolute tolerance bounds the tested section displacements at three
    !! interior parameters of each accepted interval. This is a sampled approximation.
    pure function sweep_follow_curve(profile,spine,tolerance,origin,reference) result(surface)
        type(nurbs_curve),intent(in) :: profile,spine
        real(rk),intent(in) :: tolerance
        real(rk),optional,intent(in) :: origin(:),reference(:)
        type(nurbs_surface) :: surface
        real(rk),allocatable :: controls(:,:),weights(:),knots(:)
        if(.not.profile%err%ok.or..not.profile%is_valid())then
            call construction_error(surface%err,'sweep_follow','Choose a valid curve profile.')
            return
        end if
        call follow_net(profile%get_Xc(),profile%get_Wc(),spine,tolerance,origin,reference,controls,weights,knots,surface%err)
        if(surface%err%ok)call surface%set(profile%get_knot(),knots,controls,weights,[profile%get_degree(),1], &
            wrap_parameters=[profile%get_parameter_wrapping(),spine%get_parameter_wrapping()])
    end function

    !> Carry a surface section along a smooth spine with the same frame and error metric as sweep_follow_curve.
    pure function sweep_follow_surface(profile,spine,tolerance,origin,reference) result(volume)
        type(nurbs_surface),intent(in) :: profile
        type(nurbs_curve),intent(in) :: spine
        real(rk),intent(in) :: tolerance
        real(rk),optional,intent(in) :: origin(:),reference(:)
        type(nurbs_volume) :: volume
        real(rk),allocatable :: controls(:,:),weights(:),knots(:)
        if(.not.profile%err%ok.or..not.profile%is_valid())then
            call construction_error(volume%err,'sweep_follow','Choose a valid surface profile.')
            return
        end if
        call follow_net(profile%get_Xc(),profile%get_Wc(),spine,tolerance,origin,reference,controls,weights,knots,volume%err)
        if(volume%err%ok)call volume%set(profile%get_knot(1),profile%get_knot(2),knots,controls,weights,[profile%get_degree(),1], &
            wrap_parameters=[profile%get_parameter_wrapping(1),profile%get_parameter_wrapping(2),spine%get_parameter_wrapping()])
    end function

    pure function vector_cross(a,b) result(c)
        real(rk),intent(in) :: a(3),b(3)
        real(rk) :: c(3)
        c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
    end function

    pure subroutine follow_frame(spine,t,side,up,frame,err)
        type(nurbs_curve),intent(in) :: spine
        real(rk),intent(in) :: t,up(3)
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
            call construction_error(err,'sweep_follow','The path has an undefined tangent.')
            return
        end if
        frame(:,3)=frame(:,3)/length
        frame(:,1)=vector_cross(up,frame(:,3))
        length=norm2(frame(:,1))
        if(length<=sqrt(epsilon(t)))then
            call construction_error(err,'sweep_follow','The reference direction is parallel to a path tangent.')
            return
        end if
        frame(:,1)=frame(:,1)/length
        frame(:,2)=vector_cross(frame(:,3),frame(:,1))
    end subroutine

    pure subroutine follow_net(profile,weight,spine,tolerance,origin,reference,controls,weights,knots,err)
        real(rk),intent(in) :: profile(:,:),weight(:),tolerance
        type(nurbs_curve),intent(in) :: spine
        real(rk),optional,intent(in) :: origin(:),reference(:)
        real(rk),allocatable,intent(out) :: controls(:,:),weights(:),knots(:)
        type(debug),intent(inout) :: err
        real(rk),allocatable :: values(:),local(:,:),ts(:),frames(:,:,:),dx(:)
        real(rk) :: up(3),anchor(3),radius,left(3,4),right(3,4),last(3,4),length,tangent(3),score(3),t
        integer :: i,j,k,p,nc,n,np,dim,first
        if(.not.spine%err%ok.or..not.spine%is_valid().or..not.ieee_is_finite(tolerance).or.tolerance<=0.0_rk)then
            call construction_error(err,'sweep_follow','Supply a valid path and positive finite absolute tolerance.')
            return
        end if
        dx=spine%get_Xc(1)
        dim=size(dx)
        if(dim>3.or.size(profile,2)>3)then
            call construction_error(err,'sweep_follow','Path and profile must have at most three coordinates.')
            return
        end if
        p=spine%get_degree()
        nc=spine%get_nc()
        values=spine%get_knot()
        if(p<1)then
            call construction_error(err,'sweep_follow','Supply a path with a defined tangent.')
            return
        end if
        if(present(reference))then
            if(size(reference)/=3.or..not.all(ieee_is_finite(reference)).or.norm2(reference)<=0.0_rk)then
                call construction_error(err,'sweep_follow','Supply a finite nonzero reference direction in three dimensions.')
                return
            end if
            up=reference/norm2(reference)
        else
            score=0.0_rk
            do i=p+1,nc
                if(values(i+1)<=values(i))cycle
                do j=0,4
                    t=values(i)+(values(i+1)-values(i))*real(j,rk)/4.0_rk
                    dx=spine%cmp_Xg(t,order=1,side=merge(-1,1,j==4))
                    length=norm2(dx)
                    if(length<=0.0_rk)cycle
                    tangent=0.0_rk
                    tangent(:dim)=dx/length
                    score=max(score,abs(tangent))
                end do
            end do
            up=0.0_rk
            up(minloc(score,dim=1))=1.0_rk
        end if
        call follow_frame(spine,values(p+1),1,up,left,err)
        if(.not.err%ok)return
        anchor=left(:,4)
        if(present(origin))then
            if(size(origin)/=3.or..not.all(ieee_is_finite(origin)))then
                call construction_error(err,'sweep_follow','Supply a three-dimensional finite attachment point.')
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
                call follow_frame(spine,values(i),1,up,left,err)
                if(.not.err%ok)return
                if(norm2(left(:,3)-last(:,3))>sqrt(epsilon(t)).or. &
                    norm2(left(:,4)-last(:,4))>64.0_rk*epsilon(t)*max(tiny(t),norm2(left(:,4)),radius))then
                    call construction_error(err,'sweep_follow','Split the path at its discontinuous tangent or position.')
                    return
                end if
            end if
            call follow_frame(spine,values(i+1),-1,up,right,err)
            if(.not.err%ok)return
            call follow_interval(spine,up,radius,tolerance,values(i),values(i+1),left,right,ts,frames,n,err)
            if(.not.err%ok)return
        end do
        if(spine%get_parameter_wrapping())then
            if(norm2(frames(:,3,n)-frames(:,3,1))>sqrt(epsilon(t)).or. &
                norm2(frames(:,4,n)-frames(:,4,1))>64.0_rk*epsilon(t)*max(tiny(t),norm2(frames(:,4,1)),radius))then
                call construction_error(err,'sweep_follow','The wrapped path has a discontinuous seam.')
                return
            end if
        end if
        if(n>huge(n)/np.or.n>huge(n)-2)then
            call construction_error(err,'sweep_follow','The requested tolerance exceeds the representable control count.')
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

    recursive pure subroutine follow_interval(spine,up,radius,tolerance,a,b,left,right,ts,frames,n,err,midpoint)
        type(nurbs_curve),intent(in) :: spine
        real(rk),intent(in) :: up(3),radius,tolerance,a,b,left(3,4),right(3,4)
        real(rk),allocatable,intent(inout) :: ts(:),frames(:,:,:)
        integer,intent(inout) :: n
        type(debug),intent(inout) :: err
        real(rk),optional,intent(in) :: midpoint(3,4)
        real(rk) :: samples(3,4,3),diff(3,4),f,error,mid,parameters(3)
        real(rk),allocatable :: next_ts(:),next_frames(:,:,:)
        integer :: j,capacity
        mid=a+(b-a)*0.5_rk
        parameters=[a+(mid-a)*0.5_rk,mid,mid+(b-mid)*0.5_rk]
        error=0.0_rk
        do j=1,3
            f=real(j,rk)*0.25_rk
            if(j==2.and.present(midpoint))then
                samples(:,:,j)=midpoint
            else
                call follow_frame(spine,parameters(j),0,up,samples(:,:,j),err)
                if(.not.err%ok)return
            end if
            diff=(samples(:,:,j)-left)-f*(right-left)
            error=max(error,norm2(diff(:,4))+radius*norm2(diff(:,:3)))
        end do
        if(error>tolerance)then
            if(mid<=a.or.mid>=b)then
                call construction_error(err,'sweep_follow','The requested tolerance is below the available precision.')
                return
            end if
            call follow_interval(spine,up,radius,tolerance,a,mid,left,samples(:,:,2),ts,frames,n,err,samples(:,:,1))
            if(err%ok)call follow_interval(spine,up,radius,tolerance,mid,b,samples(:,:,2),right,ts,frames,n,err,samples(:,:,3))
            return
        end if
        if(n==size(ts))then
            if(n>=huge(n)-n)then
                call construction_error(err,'sweep_follow','The requested tolerance exceeds the representable section count.')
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
        frames(:,:,n)=right
    end subroutine

    !> Replace one interior vertex of a continuous clamped planar polyline by an exact tangent arc.
    !! Corner is a one-based control index. The adjacent segments must both exceed the trim length.
    !! The returned composite quadratic has one parameter span per segment, on [0,1].
    pure function fillet_corner(profile,corner,radius) result(curve)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corner
        real(rk),intent(in) :: radius
        type(nurbs_curve) :: curve
        call modify_corner(profile,corner,radius,.true.,curve)
    end function

    !> Replace one interior vertex of a planar polyline by an equal-distance straight chamfer.
    pure function chamfer_corner(profile,corner,distance) result(curve)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corner
        real(rk),intent(in) :: distance
        type(nurbs_curve) :: curve
        call modify_corner(profile,corner,distance,.false.,curve)
    end function

    pure subroutine modify_corner(profile,corner,value,round_corner,curve)
        type(nurbs_curve),intent(in) :: profile
        integer,intent(in) :: corner
        real(rk),intent(in) :: value
        logical,intent(in) :: round_corner
        type(nurbs_curve),intent(out) :: curve
        real(rk),allocatable :: points(:,:),source_knots(:),vertices(:,:),controls(:,:),weights(:),knots(:)
        real(rk) :: a(3),b(3),normal(3),angle,length(2),distance,arc_weight,d(3)
        integer :: n,dim,i,p,first,k
        if(.not.profile%err%ok.or..not.profile%is_valid().or..not.ieee_is_finite(value).or.value<=0.0_rk)then
            call construction_error(curve%err,'modify_corner','Supply a valid polyline and a finite positive corner size.')
            return
        end if
        points=profile%get_Xc()
        n=size(points,1)
        dim=size(points,2)
        if(profile%get_degree()/=1.or.profile%get_parameter_wrapping().or.dim<2.or.dim>3.or.corner<=1.or.corner>=n)then
            call construction_error(curve%err,'modify_corner','Select an interior control of a planar degree-one polyline.')
            return
        end if
        source_knots=profile%get_knot()
        if(source_knots(1)<source_knots(2).or.source_knots(n+1)<source_knots(n+2).or. &
            any(source_knots(3:n+1)<=source_knots(2:n)))then
            call construction_error(curve%err,'modify_corner','The polyline must have clamped ends and continuous segments.')
            return
        end if
        a=0.0_rk
        b=0.0_rk
        a(:dim)=points(corner-1,:)-points(corner,:)
        b(:dim)=points(corner+1,:)-points(corner,:)
        length=[norm2(a),norm2(b)]
        if(any(length<=0.0_rk))then
            call construction_error(curve%err,'modify_corner','A neighboring edge has zero length.')
            return
        end if
        a=a/length(1)
        b=b/length(2)
        normal=vector_cross(a,b)
        if(norm2(normal)<=sqrt(epsilon(value)))then
            call construction_error(curve%err,'modify_corner','The selected edges are collinear.')
            return
        end if
        normal=normal/norm2(normal)
        if(dim==3)then
            do i=1,n
                d=points(i,:)-points(corner,:)
                if(abs(dot_product(d,normal))>64.0_rk*epsilon(value)*max(norm2(d),maxval(length)))then
                    call construction_error(curve%err,'modify_corner','The profile is not planar.')
                    return
                end if
            end do
        end if
        angle=atan2(norm2(vector_cross(a,b)),dot_product(a,b))
        arc_weight=sin(angle/2.0_rk)
        distance=value
        if(round_corner)distance=value/tan(angle/2.0_rk)
        if(distance>=minval(length))then
            call construction_error(curve%err,'modify_corner','The corner size consumes an entire neighboring edge.')
            return
        end if
        allocate(vertices(n+1,dim))
        vertices(:corner-1,:)=points(:corner-1,:)
        vertices(corner,:)=points(corner,:)+distance*a(:dim)
        vertices(corner+1,:)=points(corner,:)+distance*b(:dim)
        vertices(corner+2:,:)=points(corner+1:,:)
        p=merge(2,1,round_corner)
        if(n>(huge(n)-p-2)/p)then
            call construction_error(curve%err,'modify_corner','The resulting control count is too large to represent.')
            return
        end if
        k=p*n+1
        allocate(controls(k,dim),weights(k),knots(k+p+1))
        weights=1.0_rk
        knots(:p+1)=0.0_rk
        do i=1,n
            first=p*(i-1)+1
            controls(first,:)=vertices(i,:)
            if(round_corner)then
                if(i==corner)then
                    controls(first+1,:)=points(corner,:)
                    weights(first+1)=arc_weight
                else
                    controls(first+1,:)=0.5_rk*(vertices(i,:)+vertices(i+1,:))
                end if
            end if
            knots(first+p+1:first+2*p)=real(i,rk)/real(n,rk)
        end do
        controls(k,:)=vertices(n+1,:)
        knots(k+p+1)=1.0_rk
        if(round_corner)then
            call curve%set(knots,controls,weights,p)
        else
            call curve%set(knots,controls,degree=p)
        end if
    end subroutine

end module forcad_nurbs_construction
