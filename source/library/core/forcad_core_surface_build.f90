!> Construction bindings share the numerical kernels with parametric regeneration.
submodule (forcad_core_surface) forcad_core_surface_build

    use forcad_core_construction, only: semicircle_net, semicircle_knots, &
        extrusion_net, revolution_control_net, sweep_net, linear_knot, &
        check_product_net, sweep_follow_checked, loft_checked, select_transport, fill_checked, place_profile

    implicit none(type, external)

contains

    module procedure half_ring
        real(rk) :: points(10, 3), weights(10)

        if (.not. self%err%ok) return
        call semicircle_net(center, [radius1, radius2], points, weights, self%err, frame)
        if (self%err%ok) call self%define(semicircle_knots, linear_knot, points, weights)
    end procedure half_ring

    module procedure placed_surface
        value = place_profile(self, frame)
    end procedure placed_surface

    ! Construct straight into the candidate's buffers. Inherit the profile
    ! directions and transfer ownership only once the new net is valid.
    module procedure extrude_surface
        type(nurbs_surface) :: candidate

        if (.not. profile%err%ok) then
            self%err = profile%err
            return
        end if
        call extrusion_net(profile%control_points(), profile%stored_weights(), vector, candidate%controls, &
            candidate%weights, candidate%err)
        if (candidate%err%ok) candidate%knots_v = linear_knot
        call finish_product(self, profile, candidate, 1, .false.)
    end procedure extrude_surface

    module procedure revolve_surface
        type(nurbs_surface) :: candidate

        if (.not. profile%err%ok) then
            self%err = profile%err
            return
        end if
        call revolution_control_net(profile%control_points(), profile%stored_weights(), pivot, axis, angle, &
            candidate%controls, candidate%weights, candidate%knots_v, candidate%err, single_turn)
        call finish_product(self, profile, candidate, 2, .false.)
    end procedure revolve_surface

    module procedure sweep_surface
        type(nurbs_surface) :: candidate

        logical :: follow

        call select_transport(transport, tolerance, reference, follow, candidate%err, detail)
        if (.not. candidate%err%ok) then
            self%err = candidate%err
            return
        end if
        if (follow) then
            call sweep_follow_checked(profile, path, tolerance, origin, reference, candidate, detail)
            call self%adopt(candidate)
            return
        end if
        if (.not. profile%err%ok) then
            self%err = profile%err
            return
        else if (.not. path%err%ok) then
            self%err = path%err
            return
        end if
        call sweep_net(profile%control_points(), profile%stored_weights(), path%control_points(), &
            path%stored_weights(), origin, candidate%controls, candidate%weights, candidate%err)
        if (candidate%err%ok) candidate%knots_v = path%knots()
        call finish_product(self, profile, candidate, path%degree(), path%parameter_wrapping())
    end procedure sweep_surface

    pure subroutine finish_product(self, profile, candidate, degree, wrap)
        class(nurbs_surface), intent(inout) :: self
        type(nurbs_curve), intent(in) :: profile
        type(nurbs_surface), intent(inout) :: candidate
        integer, intent(in) :: degree
        logical, intent(in) :: wrap

        if (candidate%err%ok) call check_product_net(candidate%controls, candidate%weights, candidate%rational, &
            candidate%err)
        if (.not. candidate%err%ok) then
            self%err = candidate%err
            return
        end if
        candidate%knots_u = profile%knots()
        candidate%control_counts = [profile%control_count(), size(candidate%knots_v) - degree - 1]
        candidate%polynomial_degree = [profile%degree(), degree]
        candidate%wrap_parameters = [profile%parameter_wrapping(), wrap]
        call self%adopt(candidate)
    end subroutine finish_product

    module procedure loft_surface
        type(nurbs_surface) :: candidate

        call loft_checked(sections, parameters, degree, match, axes, candidate, detail)
        call self%adopt(candidate)
    end procedure loft_surface

    module procedure fill_surface
        type(nurbs_surface) :: candidate
        character(:), allocatable :: detail

        call fill_checked(boundaries, candidate, detail, orient, anchor, side_sources, side_axes, match)
        if (present(error)) call move_alloc(detail, error)
        call self%adopt(candidate)
    end procedure fill_surface
end submodule forcad_core_surface_build
