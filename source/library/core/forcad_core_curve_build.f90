!> Construction bindings share the numerical kernels with parametric regeneration.
submodule (forcad_core_curve) forcad_core_curve_build

    use forcad_core_construction, only: semicircle_net, semicircle_knots, &
        place_profile, circular_arc, corner_candidates, fillet_corners_checked, &
        chamfer_corners_checked

    implicit none(type, external)

contains

    module procedure half_circle
        real(rk) :: points(5, 3), weights(5)

        if (.not. self%err%ok) return
        call semicircle_net(center, [radius], points, weights, self%err, frame)
        if (self%err%ok) call self%define(semicircle_knots, points, weights)
    end procedure half_circle

    module procedure placed_curve
        value = place_profile(self, frame)
    end procedure placed_curve

    module procedure arc_curve
        type(nurbs_curve) :: candidate

        call circular_arc(frame, radius, start, sweep_angle, candidate, error)
        call adopt_curve(self, candidate)
    end procedure arc_curve

    module procedure corners_curve
        value = corner_candidates(self)
    end procedure corners_curve

    module procedure fillet_curve
        type(nurbs_curve) :: candidate

        call fillet_corners_checked(profile, corners, radius, candidate, detail, trim_points)
        call adopt_curve(self, candidate)
    end procedure fillet_curve

    module procedure chamfer_curve
        type(nurbs_curve) :: candidate

        call chamfer_corners_checked(profile, corners, distance, candidate, detail, distance_out, trim_points)
        call adopt_curve(self, candidate)
    end procedure chamfer_curve

    ! Transfer the completed net only after construction has succeeded.
    pure subroutine adopt_curve(self, candidate)
        class(nurbs_curve), intent(inout) :: self
        type(nurbs_curve), intent(inout) :: candidate
        self%err = candidate%err
        if (.not. self%err%ok) return
        self%sample_bound = candidate%sample_bound
        call move_alloc(candidate%controls, self%controls)
        call move_alloc(candidate%sample_points, self%sample_points)
        call move_alloc(candidate%weights, self%weights)
        call move_alloc(candidate%parameter_grid, self%parameter_grid)
        call move_alloc(candidate%knots_u, self%knots_u)
        self%polynomial_degree = candidate%polynomial_degree
        self%control_size = candidate%control_size
        self%sample_size = candidate%sample_size
        self%rational = candidate%rational
        self%wrap_parameters = candidate%wrap_parameters
        call move_alloc(candidate%mapped_cells, self%mapped_cells)
    end subroutine adopt_curve
end submodule forcad_core_curve_build
