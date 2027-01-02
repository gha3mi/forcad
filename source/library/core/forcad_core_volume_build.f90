!> Construction bindings share the numerical kernels with parametric regeneration.
submodule (forcad_core_volume) forcad_core_volume_build

    use forcad_core_construction, only: semicircle_net, semicircle_knots, &
        extrusion_net, revolution_control_net, sweep_net, linear_knot, &
        check_product_net, sweep_follow_checked, loft_checked, select_transport, fill_checked

    implicit none(type, external)

contains

    module procedure half_ring
        real(rk) :: points(20, 3), weights(20)

        if (.not. self%err%ok) return
        call semicircle_net(center, [radius1, radius2], points, weights, self%err, frame, length)
        if (self%err%ok) call self%define(semicircle_knots, linear_knot, linear_knot, points, weights)
    end procedure half_ring

    ! Construct straight into the candidate's buffers. Inherit the profile
    ! directions and transfer ownership only once the new net is valid.
    module procedure extrude_volume
        type(nurbs_volume) :: candidate

        if (.not. profile%err%ok) then
            self%err = profile%err
            return
        end if
        call extrusion_net(profile%control_points(), profile%stored_weights(), vector, candidate%controls, &
            candidate%weights, candidate%err)
        if (candidate%err%ok) candidate%knots_w = linear_knot
        call finish_product(self, profile, candidate, 1, .false.)
    end procedure extrude_volume

    module procedure revolve_volume
        type(nurbs_volume) :: candidate

        if (.not. profile%err%ok) then
            self%err = profile%err
            return
        end if
        call revolution_control_net(profile%control_points(), profile%stored_weights(), pivot, axis, angle, &
            candidate%controls, candidate%weights, candidate%knots_w, candidate%err, single_turn)
        call finish_product(self, profile, candidate, 2, .false.)
    end procedure revolve_volume

    module procedure sweep_volume
        type(nurbs_volume) :: candidate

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
        if (candidate%err%ok) candidate%knots_w = path%knots()
        call finish_product(self, profile, candidate, path%degree(), path%parameter_wrapping())
    end procedure sweep_volume

    pure subroutine finish_product(self, profile, candidate, degree, wrap)
        class(nurbs_volume), intent(inout) :: self
        type(nurbs_surface), intent(in) :: profile
        type(nurbs_volume), intent(inout) :: candidate
        integer, intent(in) :: degree
        logical, intent(in) :: wrap

        if (candidate%err%ok) call check_product_net(candidate%controls, candidate%weights, candidate%rational, &
            candidate%err)
        if (.not. candidate%err%ok) then
            self%err = candidate%err
            return
        end if
        candidate%knots_u = profile%knots(1)
        candidate%knots_v = profile%knots(2)
        candidate%control_counts = [profile%control_count(), size(candidate%knots_w) - degree - 1]
        candidate%polynomial_degree = [profile%degree(), degree]
        candidate%wrap_parameters = [profile%parameter_wrapping(1), profile%parameter_wrapping(2), wrap]
        call self%adopt(candidate)
    end subroutine finish_product

    module procedure loft_volume
        type(nurbs_volume) :: candidate

        call loft_checked(sections, parameters, degree, match, axes, candidate, detail)
        call self%adopt(candidate)
    end procedure loft_volume

    module procedure fill_volume
        type(nurbs_volume) :: candidate
        character(:), allocatable :: detail

        call fill_checked(boundaries, candidate, detail, orient, anchor, side_sources, side_axes, match)
        if (present(error)) call move_alloc(detail, error)
        call self%adopt(candidate)
    end procedure fill_volume
end submodule forcad_core_volume_build
