!> Trace secondary paths against native scene faces using the same materials as the rasterizer.
submodule (forcad_render_shading) forcad_render_tracing

    use forcad_render_appearance, only: prepare_tangents
    use forcad_render_kinds, only: pi
    use forcad_render_scene, only: resolve_material, map_hit, ray_finish, refract_ray, absorption_factor

    implicit none(type, external)

contains

    ! Trace only on materials which requested scene rays. A hit is shaded once
    ! in linear light. Tone mapping and selection overlays belong to the primary.
    module procedure trace_boundary
        real(dp) :: reflected(3), transmitted(3), exit(3), factor(3), f, mirror, through, value(3), result(3)
        type(visibility_hit) :: boundary
        logical :: tir, ok
        integer :: remaining

        remaining = min(depth, detail%ray_depth)
        if (remaining <= 0 .or. .not. detail%uses_rays()) return
        mirror = detail%reflection
        through = (1 - mirror) * detail%transmission
        result = (1 - mirror - through) * rgb
        if (through > 0) then
            call refract_ray(incident, normal, 1 / detail%ior, transmitted, f, tir)
            exit = origin
            factor = 1
            if (present(source)) boundary = source
            if (detail%boundary == 0) then
                ! Parallel faces of a sheet with negligible thickness. Sum the
                ! repeated internal reflections without tracing two coincident walls.
                transmitted = incident
                f = 2 * f / (1 + f)
            else
                if (kind /= 3 .or. object <= 0) then
                    unsupported = .true.
                    return
                end if
                call leave_volume(light, object, detail, exit, transmitted, factor, ok, stats, boundary)
                if (.not. ok) then
                    unsupported = .true.
                    return
                end if
            end if
            mirror = mirror + through * f
            through = through * (1 - f)
            if (through > 0) then
                if (present(stats)) stats%transmitted = stats%transmitted + 1
                call follow_ray(light, exit, transmitted, remaining - 1, images, value, unsupported, stats = stats, &
                    source = boundary)
                result = result + through * factor * value
            end if
        end if
        if (mirror > 0) then
            reflected = incident - 2 * dot_product(incident, normal) * normal
            if (present(stats)) stats%reflected = stats%reflected + 1
            call follow_ray(light, origin, reflected, remaining - 1, images, value, unsupported, stats = stats, &
                source = source)
            result = result + mirror * value
        end if
        rgb = result
    end procedure trace_boundary

    pure subroutine leave_volume(light, object, detail, point, ray, factor, ok, stats, boundary)
        type(trace_counts), optional, intent(inout) :: stats
        type(visibility_hit), intent(inout) :: boundary
        type(render_context), intent(in) :: light
        integer, intent(in) :: object
        type(surface_detail), intent(in) :: detail
        real(dp), intent(inout) :: point(3), ray(3)
        real(dp), intent(out) :: factor(3)
        logical, intent(out) :: ok
        type(visibility_hit) :: hit
        real(dp) :: outgoing(3), f
        logical :: tir
        integer :: i

        ! A single dielectric medium. Never guess which medium to enter at
        ! intersecting shells, missing exits or coincident boundaries.

        ok = .false.
        factor = 1
        do i = 1, 4 * detail%ray_depth
            if (present(stats)) then
                stats%exits = stats%exits + 1
                call light%visibility%nearest(point, ray, huge(1.0_dp), 7, ray_tolerance(light%camera, point), hit, &
                    stats%rays, stats%work, boundary)
            else
                call light%visibility%nearest(point, ray, huge(1.0_dp), 7, ray_tolerance(light%camera, point), hit, &
                    source = boundary)
            end if
            if (hit%kind /= 3 .or. hit%object /= object .or. hit%ambiguous) return
            if (all(hit%normal == 0)) return
            boundary = hit
            point = hit%point
            factor = factor * absorption_factor(detail%tint, hit%distance, detail%absorption_distance)
            call refract_ray(ray, hit%normal, detail%ior, outgoing, f, tir)
            ray = outgoing
            if (tir) cycle
            factor = factor * (1 - f)
            ok = .true.
            return
        end do
    end subroutine leave_volume

    pure subroutine diffuse_direction(path, normal, ray)
        type(diffuse_path), intent(inout) :: path
        real(dp), intent(in) :: normal(3)
        real(dp), intent(out) :: ray(3)
        real(dp) :: pair(2), axis(3), perpendicular(3), angle

        call path%uniform(pair)
        angle = 2 * pi * pair(2)
        axis = [-normal(2), normal(1), 0.0_dp]
        if (abs(normal(3)) > 0.9_dp) axis = [0.0_dp, -normal(3), normal(2)]
        axis = axis / norm2(axis)
        perpendicular = normal([2, 3, 1]) * axis([3, 1, 2]) - normal([3, 1, 2]) * axis([2, 3, 1])
        ray = sqrt(1 - pair(1)) * normal + sqrt(pair(1)) * (cos(angle) * axis + sin(angle) * perpendicular)
    end subroutine diffuse_direction

    module procedure follow_ray
        type(diffuse_path) :: next
        real(dp) :: indirect(3), outgoing(3)
        type(visibility_hit) :: hit
        type(surface_detail) :: detail
        type(surface_terms) :: terms
        real(dp) :: world(3), normal(3), geometric(3), p(3), albedo(3), emission(3), opacity, behind(3)
        type(ray_finish) :: finish
        logical :: valid

        logical :: blocked
        integer :: leaf

        rgb = 0
        if (present(alpha)) alpha = 0
        if (present(guide)) guide = trace_guide()
        if (present(stats)) then
            call light%visibility%nearest(origin, ray, huge(1.0_dp), 7, ray_tolerance(light%camera, origin), hit, &
                stats%rays, stats%work, source)
        else
            call light%visibility%nearest(origin, ray, huge(1.0_dp), 7, ray_tolerance(light%camera, origin), hit, &
                source = source)
        end if
        if (hit%unresolved) then
            unsupported = .true.
            return
        end if
        if (hit%kind == 0) then
            ! Only camera and straight-through opacity rays carry coverage.
            ! Reflections, refraction and sky lighting retain the environment.
            if (present(alpha)) return
            if (present(path)) then
                ! Sky irradiance is already part of surface_color. A diffuse
                ! miss must not add another copy of that same contribution.
                if (path%primary) rgb = primary_background(light, ray)
                return
            end if
            if (associated(light%environment)) then
                associate (sky => light%environment)
                    if (sky%settings%enabled .and. (sky%settings%specular .or. sky%settings%background)) rgb = &
                        sky%sky(ray)
                end associate
            end if
            return
        end if
        world = hit%point
        normal = hit%normal
        if (dot_product(normal, ray) > 0) normal = -normal
        if (all(normal == 0)) normal = -ray
        geometric = normal
        associate (scene => light%scene)
            call resolve_material(scene, hit, finish, detail, terms%base, valid)
            if (.not. valid) then
                unsupported = .true.
                return
            end if
            terms%roughness = finish%roughness
            terms%metallic = finish%metallic
            call sample_hit(scene, finish, detail, hit, images, normal, terms, albedo, emission, opacity)
            opacity = opacity * finish%opacity
            if (present(stats)) stats%materials = stats%materials + 1
            terms%base = terms%base * albedo
            if (present(guide)) then
                ! Only use opaque diffuse hits for reconstruction. Glass,
                ! emissive texels and specular transport stay independent.
                if (opacity == 1 .and. .not. detail%uses_rays() .and. all(emission == 0) .and. &
                    terms%metallic == 0 .and. terms%roughness >= 0.25_dp .and. detail%clearcoat == 0 .and. &
                    .not. hit%ambiguous) then
                    guide = trace_guide(world, real(normal, real32), real(terms%base, real32), hit%kind, &
                        hit%object, hit%part, hit%face, finish%material)
                end if
            end if
        end associate
        terms%active = .true.
        terms%detailed = .true.
        terms%point = light%point .and. light%intensity > 0
        terms%direction = light%direction
        terms%anisotropy = detail%anisotropy
        terms%coat = detail%clearcoat
        terms%count = 0
        terms%sky_light = .false.
        terms%shadows = .false.
        if (associated(light%environment)) then
            associate (sky => light%environment%settings)
                terms%sky_light = sky%enabled .and. (sky%diffuse .or. sky%specular)
            end associate
        end if
        if (associated(light%sources) .and. hit%kind /= 4) then
            terms%count = light%sources%count()
            terms%shadows = btest(light%sources%receivers, hit%kind - 2)
        end if
        call set_reflectance(terms, light%display_key, .true., detail%specular)
        associate (cam => light%camera)
            p = matmul(cam%basis, world - cam%center)
            if (cam%distance == 0) p(:2) = cam%screen + cam%scale * p(:2)
            terms%tangent = matmul(cam%basis, terms%tangent)
            call surface_color(terms, matmul(cam%basis, normal), p, light, -matmul(cam%basis, ray), rgb, &
                ray_kind = hit%kind, path = path, stats = stats, source = hit)
        end associate
        if (present(path)) then
            next = path
            if (path%occlusion > 0) then
                call diffuse_direction(next, normal, outgoing)
                if (present(stats)) then
                    leaf = 0
                    call light%visibility%trace_shadow(world, outgoing, path%occlusion, 7, ray_tolerance(light%camera, &
                        world), blocked, leaf, stats%rays, stats%work, hit)
                else
                    blocked = light%visibility%is_blocked(world, outgoing, path%occlusion, 7, &
                        ray_tolerance(light%camera, world))
                end if
                if (blocked) then
                    rgb = max(0.0_dp, rgb - terms%ambient)
                end if
            else if (path%remaining > 0 .and. terms%metallic < 1 .and. any(terms%base > 0)) then
                ! Cosine-weighted sampling cancels the Lambertian cosine / pi.
                ! Continue one diffuse path, leaving specular paths bounded by
                ! the existing material depth and never forking both recursively.
                next%remaining = path%remaining - 1
                next%primary = .false.
                call diffuse_direction(next, normal, outgoing)
                if (present(stats)) stats%diffuse = stats%diffuse + 1
                call follow_ray(light, world, outgoing, depth, images, indirect, unsupported, next, stats = stats, &
                    source = hit)
                rgb = rgb + indirect * terms%source_diffuse
            end if
        end if
        if (hit%ambiguous .and. detail%transmission > 0 .and. detail%boundary == 1) then
            unsupported = .true.
        else if (depth > 0 .and. detail%uses_rays()) then
            call trace_boundary(light, detail, world, ray, geometric, hit%kind, hit%object, depth, images, rgb, &
                unsupported, stats, hit)
        end if
        rgb = rgb + emission
        if (opacity < 1 .and. depth > 0) then
            if (present(stats)) stats%transmitted = stats%transmitted + 1
            call follow_ray(light, world, ray, depth - 1, images, behind, unsupported, stats = stats, source = hit, alpha = alpha)
            if (present(alpha)) alpha = opacity + (1 - opacity) * alpha
            rgb = opacity * rgb + (1 - opacity) * behind
        else if (present(alpha)) then
            alpha = opacity
            rgb = opacity * rgb
        end if
    end procedure follow_ray

    ! Both paths sample in world coordinates. Use a local expansion at a CAD
    ! hit and the original grid interpolation for a native face.
    pure subroutine sample_hit(scene, finish, detail, hit, images, normal, terms, albedo, emission, opacity)
        type(visibility_index), intent(in) :: scene
        type(ray_finish), intent(in) :: finish
        type(surface_detail), intent(in) :: detail
        type(visibility_hit), intent(in) :: hit
        type(raster_texture), optional, intent(in) :: images(:)
        real(dp), intent(inout) :: normal(3)
        type(surface_terms), intent(inout) :: terms
        real(dp), intent(out) :: albedo(3), emission(3), opacity
        type(texture_quad) :: pattern
        type(detail_frame) :: frame
        integer :: id
        real(dp) :: uv(2)

        uv = merge(0.0_dp, hit%uv, hit%direct)
        call prepare_tangents(frame, hit%tangent)
        if (present(images) .and. finish%binding > 0) then
            call map_hit(scene, finish, hit, images, pattern, id)
            if (id > 0) then
                call detail%sample(frame, uv, normal, terms%tangent, terms%roughness, terms%metallic, opacity, &
                    emission, albedo, pattern, images(id)%pixels)
                return
            end if
        end if
        call detail%sample(frame, uv, normal, terms%tangent, terms%roughness, terms%metallic, opacity, emission, &
            albedo)
    end subroutine sample_hit
end submodule forcad_render_tracing
