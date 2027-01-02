title: Cameras, scenes and picking

Begin with a geometric question. To identify a mesh cell, build the scene from that mesh. To recover the parameters of an original NURBS face, build it from the patch. Both representations can share one visibility index.

## Build the scene

Enable the [Render feature](../getting-started/build-library.html#headless-rendering) and import `scene`, `material` and `ray_hit` from `forcad_render`. Declare the scene with `target` when a renderer or a draw context will borrow it.

| Input to `model%build` | Visibility geometry | Hit identity |
| --- | --- | --- |
| A Core `surface` or `volume` with a material | Nonempty Bézier spans on the surface or active exterior sides. Wrapped directions contribute no end caps. | Original face coordinates and derivatives, plus UVW for a volume. |
| A Core `mesh` with a material | Bilinear quads or the boundary quads of hexahedra. | Original cell and face IDs, with local UV on the quad. |
| Arrays of meshes and materials | One material per mesh, same array order. | `object` is the one-based mesh index. |
| Allocatable `render_quad` and `render_patch` arrays | A mixed index with caller-supplied identities. | Check `direct` to interpret the coordinates. |

The mesh route takes four-node or eight-node cells. To render a curve as a visible solid, construct a swept surface or volume. Use a line overlay for a guide. The index stores world coordinates, so a camera move can reuse it.

## Pick a native cell

The [warped quad example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_render.f90) uses a single bilinear cell. Run it from the checkout root.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-render
```

Open `build/quad.png`. The same image is available as `quad.hdr` in that directory.

<figure class="doc-figure" markdown="1">

![A blue bilinear quad viewed obliquely to show its four different corner heights](../../media/render/quad.png)

<figcaption>A vertical ray through the center hits cell 1 at UV (0.5, 0.5).</figcaption>
</figure>

Change the corner heights in `points(:, 3)` by a few tenths of a model unit. The camera refits the new bounds. The hit keeps the same UV because the X and Y coordinates stay fixed.

### Pick a hexahedron

A 2 × 3 × 4 box with unit cells has 24 hexes and 52 exterior quads. This program picks the top of the first column. It should report object 1, cell 19, face 6, one model unit from the ray origin.

```fortran
program pick_box
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: rk, volume, mesh, diagnostic
    use forcad_render, only: scene, material, ray_hit
    implicit none(type, external)
    type(volume) :: box
    type(mesh) :: grid
    type(scene), target :: model
    type(ray_hit) :: hit
    type(diagnostic) :: issue
    logical :: ok

    call box%box([2.0_rk, 3.0_rk, 4.0_rk], [2, 2, 2])
    if (.not. box%err%ok) error stop box%err%get_message()
    call grid%generate(box, [3, 4, 5], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call model%build(grid, material(), ok, issue)
    if (.not. ok) error stop issue%get_message()

    call model%pick([0.25_dp, 0.25_dp, 5.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], &
                    9.0_dp, 1.0e-10_dp, hit)
    if (hit%unresolved) error stop "Uncertain intersection"
    if (hit%kind == 0) error stop "Missed the box"
    print *, hit%object, hit%cell, hit%face, hit%distance
end program pick_box
```

Pass a unit world direction, maximum distance and lower distance tolerance. A hit on a warped quad uses its bilinear mapping. Its local `uv` is independent of antialiasing and display resolution.

Adjacent independent hex meshes retain both sides of their shared interface. Join conforming parts in Core before building the scene to keep only the exterior. For two unit hexes sharing a face, expect ten quads and the original owning cell on each outer face.

## Plot a scalar field

Use [a color scale on projected cells](field-visualization.html) to display results with the same camera and depth buffer.

## Project a point and recover its position

This example uses an 800 × 600 viewport, a 36 mm sensor and a 50 mm lens. The printed distance should be close to zero.

```fortran
program camera_point
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_render, only: camera
    implicit none(type, external)

    type(camera) :: cam
    real(dp) :: distance, p(3), screen(3), origin(3), ray(3)
    logical :: ok

    cam%center = [0, 0, 0]
    cam%screen = [400, 300]
    call cam%pose([3,4,12]*1.0_dp, cam%center, [0,0,1]*1.0_dp, cam%basis, distance, ok)
    if (.not. ok) error stop "Invalid camera pose"
    call cam%perspective(distance, 800.0_dp, 36.0_dp, 50.0_dp, ok)
    if (.not. ok) error stop "Invalid lens"

    p = [1, 0, 2]
    screen = cam%project(p)
    if (.not. cam%is_visible(screen(3))) error stop "Behind the near plane"
    call cam%ray(screen(:2), origin, ray)
    print *, norm2(origin + screen(3)*ray - p)
end program camera_point
```

Screen Y increases downward. Depth is measured from the target plane toward the eye in model units. The ray starts on that plane and advances by one depth unit per step. For orthographic projection, set `cam%scale` in pixels per model unit and omit `%perspective`.

For a pointer pick use `call model%pick(cam, xy, hit)`. This overload searches surface and volume kinds. The world-ray overload used in `pick_box` searches all three kinds, including explicit mesh faces. To include those faces at a pixel, form a unit ray with `cam%output_ray` and pass it to the world-ray overload. Here `xy` is the pixel center, `front` bounds the scene toward the viewer and `origin` and `ray` are real64 vectors.

```fortran
front = model%front_distance(cam%center, cam%basis(3,:))
call cam%output_ray(xy, front, [0.0_dp, 0.0_dp], 0.0_dp, origin, ray)
call model%pick(origin, ray, huge(1.0_dp), 0.0_dp, hit)
```

Use `model%nearest(origin, ray, limit, mask, tolerance, hit)` for a restricted search. Add the desired [mask bits](lighting.html#cast-shadows-from-native-quads). Core mesh builds use surface and volume kinds. The explicit mesh bit selects `render_quad` entries with `kind=4`.

## Direct surface queries

Use `surface_query` from `forcad_core` to intersect a ray with a surface in its
original parameter space. An XY surface is embedded at Z = 0 for the query.
The original coordinates remain two-dimensional. A prepared query owns a snapshot of the
nonempty Bézier spans. Reserve one `surface_workspace` per worker and reuse
it across rays. This example has one span.

```fortran
program intersect_plane
    use forcad_core, only: rk, surface, surface_query, surface_workspace, surface_hit, ray_found
    implicit none(type, external)
    type(surface) :: face
    type(surface_query) :: query
    type(surface_workspace) :: work
    type(surface_hit) :: hit
    real(rk), parameter :: eye(3) = [0.25_rk, 0.75_rk, 1.0_rk], down(3) = [0.0_rk, 0.0_rk, -1.0_rk]
    real(rk) :: xyz(4,3)
    logical :: ok

    xyz(:,1) = [0,1,0,1]
    xyz(:,2) = [0,0,1,1]
    xyz(:,3) = 0
    call face%define(counts=[2,2], points=xyz)
    if (.not. face%err%ok) error stop face%err%get_message()
    call query%prepare(face, ok)
    if (.not. ok) error stop "Invalid face"
    call query%reserve(work, ok)
    if (.not. ok) error stop "Insufficient workspace"
    call query%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, hit)
    if (hit%status /= ray_found) error stop "Expected an isolated hit"
    print *, hit%distance, hit%uv  ! 1, 0.25, 0.75
end program intersect_plane
```

- Supply a unit direction and a closed distance interval in model units. `any_hit=.true.` permits early exit. For several spans, use the scene below to find the nearest visible surface.
- `query%count()`, `%bounds(i)` and `%domain(i)` describe the snapshot. `%evaluate(i,uv,work,hit)` returns the point and first derivatives on the chosen side of a knot. For a volume use `%prepare(solid,side,ok)` and read `hit%uvw`. Wrapped directions have no exterior caps.
- After editing, prepare the query again. For a surface, optionally pass `changed=` with **all** changed control or weight indices in U-fastest order. Omitting it is safe for any edit. A failed preparation invalidates the query.
- Only `ray_found` represents an isolated intersection. Check `hit%ambiguous` before using its orientation. `ray_miss` excludes a crossing, `ray_coincident` indicates overlap, `ray_invalid` indicates bad input or missing storage and `ray_unresolved` indicates that the numerical search could not decide or was interrupted. A grazing or singular hit may have no reliable normal.

### Direct CAD in a Render scene

The [barrel roof example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_direct_nurbs.f90) passes an extruded semicircle directly to the renderer. It uses two rational spans and a reusable picking workspace.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-direct-nurbs
```

<figure class="doc-figure" markdown="1">

![Teal barrel roof with a semicircular arch at each end](../../media/render/direct-nurbs.png)

<figcaption>The roof in <code>build/direct-nurbs.png</code> has a radius of 1 m and a length of 2.8 m.</figcaption>
</figure>

At mid-length, two vertical rays check the height \(z = \sqrt{R^2-x^2}\). Expect 0.70711 m at 45° and 0.14107 m near the silhouette at \(x = 0.99R\). Double `radius` and both heights double. The ray offsets scale with the radius, so the reported UV pairs stay fixed.

For a single patch use `call model%build(face, material(), ok, issue)`. In a mixed scene call `patches(i)%prepare(face, object, ok, member=member)` for a surface or `patches(i)%prepare(solid, object, side, ok, member=member)` for an exterior side. Supply world-space quads in perimeter order. A successful `model%build(faces, ok, patches=patches)` takes ownership of the allocatable arrays.

Reserve one `surface_workspace` per concurrent caller with `call model%reserve(work, ok)`. Pass `work=work` to `%pick` for repeated rays. For a second CAD hit behind a layer, save the first distance and call `model%pick(cam, xy, hit, after=previous_distance, work=work)`. Keep the camera and ray fixed across the two picks.

1. Check `hit%unresolved` first. A numerical failure can leave the nearest crossing uncertain.
2. Check `hit%kind` for a miss. A direct hit has `hit%direct` set and does not require a cell ID.
3. Read `hit%point` and `hit%uv`. On a direct volume side the pair is VW, WU or UV according to the fixed axis. Read `hit%uvw` for all three coordinates.
4. Check `hit%ambiguous` before using a normal at a tangent or a shared boundary.

`model%count()` counts native quads plus direct spans. `model%direct_count()` counts just the spans. Compare the [cost and accuracy](../benchmarks/render.html#sampled-and-direct-cad) of the two approaches on the same camera and geometry. Direct intersections still have numerical tolerances. [Sampling](performance.html) still affects edge coverage and lighting.
