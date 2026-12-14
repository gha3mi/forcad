title: Round or chamfer a profile corner
category: Construction

Select an interior control where two straight spans meet. Each turn uses its own plane, so the profile can be spatial. A fillet inserts an exact tangent arc. A chamfer joins two setback points with a straight segment.

```fortran
program finish_corners
    use forcad, only: rk, nurbs_curve, corner_candidates, fillet_corner, chamfer_corners_checked
    implicit none
    type(nurbs_curve) :: profile, rounded, beveled
    real(rk) :: vertices(4,3)
    real(rk), allocatable :: trims(:,:,:)
    integer, allocatable :: corners(:)
    character(:), allocatable :: detail

    vertices(1,:) = [0.0_rk,0.0_rk,0.0_rk]
    vertices(2,:) = [2.0_rk,0.0_rk,0.0_rk]
    vertices(3,:) = [2.0_rk,2.0_rk,0.0_rk]
    vertices(4,:) = [2.0_rk,2.0_rk,2.0_rk]
    call profile%set([0.0_rk,0.0_rk,0.3_rk,0.7_rk,1.0_rk,1.0_rk],vertices,degree=1)

    rounded = fillet_corner(profile, corner=2, radius=0.25_rk)
    if (.not. rounded%err%ok) error stop 'Fillet did not fit'

    corners = corner_candidates(profile)
    call chamfer_corners_checked(profile, corners, 0.25_rk, beveled, detail, &
                                 distance_out=0.15_rk, trim_points=trims)
    if (.not. beveled%err%ok) error stop detail
end program
```

`corner_candidates` returns one-based control indices on an open, clamped Bézier chain. A degree-one polyline is the simplest such chain. On an existing fillet, select another straight-sided corner using the indices of the returned curve.

Incoming and outgoing setbacks follow the curve’s increasing parameter. Omitting `distance_out` gives equal setbacks. `trims(:,1,i)` and `trims(:,2,i)` contain the incoming and outgoing endpoints for `corners(i)`. Use `fillet_corners_checked` to round several corners with one radius.

The operation returns a new curve on `[0,1]`, with one span per retained segment, arc or bevel. Neighboring edits must leave positive length on their shared segment.
