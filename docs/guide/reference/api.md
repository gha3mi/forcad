title: Public Fortran API

Import the names your program uses from the [`forcad` module](../../module/forcad.html). Use `real(rk)` for model data and the `_rk` suffix for real literals.

```fortran
use forcad, only: rk, nurbs_curve
```

[TOC]

## Geometry and construction

| Task | Public interface |
| --- | --- |
| Define, evaluate, edit, or measure a patch | [`nurbs_curve`](../../type/nurbs_curve.html), [`nurbs_surface`](../../type/nurbs_surface.html), [`nurbs_volume`](../../type/nurbs_volume.html) |
| Define and align local axes | [`coordinate_frame`](../../type/coordinate_frame.html), [`make_coordinate_frame`](../../proc/make_coordinate_frame.html), [`frame_from_points`](../../proc/frame_from_points.html), [`frame_from_normal`](../../proc/frame_from_normal.html), [`align_frames`](../../proc/align_frames.html) |
| Mirror or repeat geometry | [`geometry_pattern`](../../type/geometry_pattern.html) and [`apply_pattern_placement`](../../proc/apply_pattern_placement.html). [Place copies around a tilted axis](../fortran/transform-a-patch.html#mirror-and-pattern-copies). |
| Construct geometry from existing profiles | [`extrude`](../../interface/extrude.html), [`revolve`](../../interface/revolve.html), [`sweep`](../../interface/sweep.html), [`loft`](../../interface/loft.html) |
| Follow a path or match section orientations | [`sweep_follow_checked`](../../interface/sweep_follow_checked.html), [`loft_matched_checked`](../../interface/loft_matched_checked.html) |
| Round or bevel several corners | [`fillet_corners_checked`](../../proc/fillet_corners_checked.html), [`chamfer_corners_checked`](../../proc/chamfer_corners_checked.html) |
| Match and fill boundary curves or faces | [`fill_matched_checked`](../../interface/fill_matched_checked.html) |
| Group patches and register their interfaces | [`nurbs_multipatch_curve`](../../type/nurbs_multipatch_curve.html), [`nurbs_multipatch_surface`](../../type/nurbs_multipatch_surface.html), [`nurbs_multipatch_volume`](../../type/nurbs_multipatch_volume.html), [`multipatch_connection`](../../type/multipatch_connection.html) |
| Integrate a physical quantity | [Curve length](../../type/nurbs_curve.html#boundprocedure-cmp_length), [surface area](../../type/nurbs_surface.html#boundprocedure-cmp_area), [volume](../../type/nurbs_volume.html#boundprocedure-cmp_volume) |

Call a generic such as `extrude` by its public name. Its reference page lists the argument types for each supported overload.

## Built-in shapes

Choose a constructor on the type of geometry you want. The constructors below accept an optional `frame=`. Circle and ring centers use three coordinates in that frame. Their base lies in its XY plane at the given local Z. Omit the frame for World coordinates. [Construct an inclined rectangle](../how-to/working-frame.html) to see how to set the axes.

| Geometry | Public constructors | Example |
| --- | --- | --- |
| Circular curve | `set_circle`, `set_half_circle`, `set_C` | [Build a circle and extract one arc](../fortran/extract-bezier-element.html) |
| Rectangular or annular surface | `set_tetragon`, `set_ring`, `set_half_ring`, `set_C` | [Extrude a rectangular surface](../fortran/extrude-a-surface.html) |
| Rectangular or annular volume | `set_hexahedron`, `set_ring`, `set_half_ring`, `set_C` | [Build a tube and cut a section](../fortran/slice-a-volume.html) |

For a custom control lattice, use `set` with the coordinates and weights described below. To position the result, [apply a transform about a pivot](../fortran/transform-a-patch.html).

## Multipatch volumes and meshes

| Task | Public interface |
| --- | --- |
| Split touching blocks into matching patches | [`build_block_volume`](../../proc/build_block_volume.html) returns an assembly and optional source block IDs. [Build a stepped solid](../fortran/build-block-volume.html). |
| Construct a solid around an axis | [`build_radial_volume`](../../proc/build_radial_volume.html) takes an array of [`radial_volume_station`](../../type/radial_volume_station.html) values. [Set the radius profile](../fortran/build-radial-volume.html). |
| Mesh a volume assembly | [Call `create` and `get_conforming_mesh`](../fortran/sample-a-multipatch.html) to obtain nodes and hexes with common interface IDs. |
| Join existing structured grids | [`check_volume_mesh_joins`](../../proc/check_volume_mesh_joins.html) checks the interfaces. [`join_volume_mesh`](../../proc/join_volume_mesh.html) assembles the connected mesh. |
| Intersect a hex cell with a plane | [`hex_plane_section`](../../proc/hex_plane_section.html) returns edge endpoints and interpolation fractions in polygon order. |

## Grids and numerical utilities

| Name | Result |
| --- | --- |
| [`ndgrid`](../../interface/ndgrid.html) | Tensor grid coordinates from two or three coordinate vectors |
| [`hexahedron_Xc`](../../proc/hexahedron_xc.html) | Control coordinates for an axis-aligned rectangular volume |
| [`rotation`](../../proc/rotation.html) | A three-dimensional rotation matrix from three angles in degrees |
| [`solve`](../../proc/solve.html) | Solution of a dense square system \(AX=B\) with one or more right-hand sides |
| [`rk`](../../module/forcad_kinds.html#variable-rk) | Working real kind for coordinates, weights, and parameters |

## Patch data and evaluation

Let \(N\) be the total number of control points and \(d\) the number of physical coordinates per point. For a surface with \(n_u\) controls along U and \(n_v\) along V, \(N=n_u n_v\). For a volume, \(N=n_u n_v n_w\).

| Input to `set` | Shape and convention |
| --- | --- |
| Control points, `Xc` | A `real(rk)` array of shape `(N, d)`. Each row is a point. U varies fastest, followed by V, then W. |
| Weights, `Wc` | An optional `real(rk)` vector of length \(N\) in the same order as `Xc`. Each weight must be finite and positive. Omit `Wc` for unit weights. |
| Explicit knots | For \(n\) control points and degree \(p\) in one direction, supply \(n+p+1\) nondecreasing knots. With one-based indexing, the active interval is \([\xi_{p+1},\,\xi_{n+1}]\). |

For a volume control with one-based indices \(i_u,i_v,i_w\), the corresponding row of `Xc` and `Wc` is

\[
i=i_u+n_u(i_v-1)+n_u n_v(i_w-1).
\]

For a surface, omit the last term. For example, the volume control \((2,2,2)\) is row 8 when each direction has two controls. [Move this control in Fortran](../fortran/move-volume-control.html).

A polynomial patch can store its unit weights implicitly. For a valid patch with no stored weights, `get_Wc()` returns an empty array. Studio shows their effective value of one in the control editor.

Use `cmp_Xg` to evaluate positions at specified parameters. Use `create` to retain a sampled grid for `export_Xg`. Both `modify_Xc` and `modify_Wc` accept the optional logical output `changed=` for a single value or a complete array. Call `create()` to refresh an existing grid only when `changed` is true. Rejected and identical edits keep the previous samples. Check `patch%err%has_error()` to distinguish a rejection from an unchanged value.

See [Evaluate a surface point and its tangents](../fortran/evaluate-a-surface.html) for physical derivatives and [Evaluate the rational basis](../fortran/evaluate-rational-basis.html) for the contribution of each control point.

## Point queries, fitting, and analysis

| Public call | What it returns | Worked example |
| --- | --- | --- |
| `nearest_point` / `nearest_point2` | A cached sample index and position / a location on the continuous patch with its parameters | [Compare the two surface queries](../fortran/project-a-point.html), [locate a point in a volume](../fortran/locate-a-point-in-a-volume.html) |
| `lsq_fit_bspline` | Updated controls fitted to physical observations at supplied parameters | [Fit a profile](../fortran/fit-a-curve.html), [fit panel heights on a grid](../fortran/fit-a-surface.html) |
| `lsq_fit_nurbs` | Fitted control positions and weights on the chosen spline space | [Fit a quarter-ring volume and check an independent point](../fortran/fit-a-volume.html) |
| `ansatz_element` | Local basis values, physical gradients and quadrature weights, with optional geometry derivatives | [Integrate a field](../fortran/integrate-a-surface-field.html), [differentiate arc length](../fortran/curve-length-sensitivity.html) |
| `assemble_sensitivities` | Patch-local derivatives combined for independent multipatch controls and log weights | [Length gradient at a shared control](../fortran/shared-control-sensitivity.html), [volume gradients at a shared face](../fortran/shared-face-volume-sensitivity.html) |
| `cmp_elem(shared=.true.)` / `interface_quadrature` | Global element connectivity / paired interface parameters and integration weights | [Solve across two volumes and verify face flux](../iga/solve-two-volumes-poisson.html) |

## Project a point and recover its position

This example uses an 800 × 600 viewport, a 36 mm sensor and a 50 mm lens. The printed distance should be close to zero.

```fortran
program camera_point
    use iso_fortran_env, only: dp => real64
    use forcad_camera, only: viewport_camera, camera_pose, configure_perspective, &
        project_vertex, camera_visible, camera_ray
    implicit none

    type(viewport_camera) :: cam
    real(dp) :: distance, p(3), screen(3), origin(3), ray(3)
    logical :: ok

    cam%center = [0, 0, 0]
    cam%screen = [400, 300]
    call camera_pose([3,4,12]*1.0_dp, cam%center, [0,0,1]*1.0_dp, cam%basis, distance, ok)
    if (.not. ok) error stop "Invalid camera pose"
    call configure_perspective(cam, distance, 800.0_dp, 36.0_dp, 50.0_dp, ok)
    if (.not. ok) error stop "Invalid lens"

    p = [1, 0, 2]
    screen = project_vertex(cam, p)
    if (.not. camera_visible(cam, screen(3))) error stop "Behind the near plane"
    call camera_ray(cam, screen(:2), origin, ray)
    print *, norm2(origin + screen(3)*ray - p)
end program
```

Screen Y increases downward. Depth is measured from the target plane toward the eye in model units. The ray starts on that plane and advances by one depth unit per step. For orthographic projection, set `cam%scale` in pixels per model unit and omit `configure_perspective`.

## Texture a quad grid

`forcad_raster` takes decoded RGB pixels in `(column, row)` order, starting at the top left. Each integer holds `0x00RRGGBB`. Prepare each image once and pass its one-based index to `bind_texture`. Several grids can share the same image array.

This example maps a two-by-two image to a single quad with white vertex colors. The first grid axis varies fastest. UV starts at the lower left, so the second sample on raster row two reads blue.

```fortran
program textured_quad
    use iso_fortran_env, only: int32, real64
    use forcad_raster, only: face_raster, raster_texture, raster_mapping, &
        texture_binding, bind_texture, render_grid
    implicit none
    type(face_raster) :: buffer
    type(raster_texture) :: images(1)
    type(texture_binding) :: binding
    real(real64) :: grid(3,4), colors(3,4)
    integer(int32) :: row(6)
    integer :: status

    allocate(images(1)%pixels(2,2))
    images(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2,2])
    call images(1)%prepare(status)
    if (status /= 0) error stop 'Invalid image'
    call bind_texture(binding, 1, raster_mapping(repeat=.false.), [2,2])

    grid(1,:) = [0,6,0,6]
    grid(2,:) = [0,0,6,6]
    grid(3,:) = 0
    colors = 255
    call buffer%initialize(6, 6, sample_count=1)
    call render_grid(buffer, grid, 2, colors=colors, texture=binding, images=images)
    call buffer%resolve_row(2, row)
    print '(z6.6)', ibits(row(2), 0, 24)  ! 0000FF
end program textured_quad
```

The default is `projection_uv`. To wrap a pipe parallel to Z, import `projection_cylindrical` from `forcad_raster` and replace the binding call with

```fortran
call bind_texture(binding, 1, raster_mapping(projection=projection_cylindrical, &
    scale=[0.25_real64, 20.0_real64]), [2,2])
```

The other choices are `projection_planar`, `projection_spherical`, `projection_box` and `projection_triplanar`. Supply `origin` and orthonormal `x` and `y` axes for a local frame. For perspective, pass the same `camera=cam` to `buffer%initialize`, `bind_texture` and `grid_lighting`. `projection_lengths(projection)` identifies the tile axes measured in model units. See [texture placement](studio.html#map-a-texture) for orientation and scale.

To attach a planar texture to a patch, import `coordinate_frame` from `forcad_utils` and `patch_texture_frame` and `projection_planar` from `forcad_raster`. Declare `type(coordinate_frame) :: placement` and `logical :: ok`. In the quad example above, move the binding call below the grid initialization and replace it with

```fortran
call patch_texture_frame(grid, [2,2,1], placement, ok)
if (.not. ok) error stop 'No independent control directions'
call bind_texture(binding, 1, raster_mapping(projection=projection_planar, &
    patch_local=.true., scale=[6.0_real64, 6.0_real64]), [2,2], attachment=placement)
```

Here the four corners are also the control net. For higher degrees, pass the Cartesian controls in a `(3,n)` array with U varying fastest. The counts are `[nu,nv,1]` for a surface or `[nu,nv,nw]` for a volume. For a moving assembly, compute the frame from one anchor patch and pass the same `attachment=placement` to each member’s `bind_texture` call. Supply each face’s own grid counts. Recompute the frame when the anchor controls change. Reuse the sampled image across frames.

### Use a texture as material data

In the quad example above, import `surface_detail` from `forcad_texture` and `grid_lighting` from `forcad_raster`. Declare `type(surface_detail), target :: detail` and `type(grid_lighting) :: light`. Replace the `render_grid` call with the following code to use green for roughness and blue for metallic, keeping the base color separate.

```fortran
detail%albedo = .false.
detail%channel = [2,3,0,0,0,0]
detail%strength(1) = 0.8_real64
detail%clearcoat = 0.25_real64
if (.not. detail%valid()) error stop 'Invalid finish'
call images(1)%prepare_data(status)
if (status /= 0) error stop 'Could not filter material data'
light = grid_lighting(1.0_real64, colors(:,1), colors(:,1), 0.0_real64, detail=detail)
call render_grid(buffer, grid, 2, lighting=light, texture=binding, images=images)
```

`detail_fields` lists the six properties in order. Select a channel by its index in `channel_names(0:5)` — off, red, green, blue, luminance or RGB. RGB is available for emission and required for normal maps. Specular, anisotropy and clearcoat use fractions from 0 to 1 in Core.

Call `prepare_data` once per packed image after `prepare` to average numeric values without a color conversion. For a grayscale field encoded in sRGB, set `field=.true.` in `bind_texture` and reuse the ordinary filtered levels. Keep the detail target and image storage alive during rendering. See [surface detail](studio.html#adjust-surface-detail) for the map conventions.

## Generate a texture

`sample_field` evaluates a [scalar field](studio.html#generate-a-texture-from-a-formula) at tile pixel centers. Each axis can have 1 to 1024 pixels. Linear intensity becomes a grayscale sRGB value in the same format as `raster_texture%pixels`.

```fortran
program field_tile
    use iso_fortran_env, only: int32
    use forcad_kinds, only: rk
    use forcad_parameters, only: field_input, sample_field
    implicit none
    integer(int32) :: pixels(256,256)
    type(field_input) :: inputs(1)
    integer, allocatable :: used(:)
    character(:), allocatable :: error

    inputs(1) = field_input('Bands', 8.0_rk)
    call sample_field('frac(Bands*u)', pixels, error, inputs=inputs, used=used)
    if (len(error) > 0) error stop error
    print '(z6.6)', pixels(1,1)
end program field_tile
```

Both `inputs` and `used` are optional. Provide finite, unitless values and distinct names (case-insensitive). Check names with `valid_field_name`. On success, `used` lists each referenced input index once, in order of first use. Here `used` is `[1]` because the tile coordinate `u` is built in.

Two routines in `forcad_parameters` work without sampling pixels.

- `field_references(text, inputs, used, error)` checks the syntax and resolves names.
- `rewrite_field(text, inputs, replacements, rewritten, error)` changes only input references. Supply one replacement per input. For this example, `['Count']` renames `Bands` and `['(8)']` fixes its value at eight.

Pass an allocated image's `pixels` array directly to `sample_field`, then call `prepare` on success. Discard the output on error. Keep the image when changing projection or view.

### Use a field on six volume faces

Pass `volume=.true.` to sample the boundary of the normalized parameter cube. Set the image shape to `(6*n,n)`, where `n` is a power of two from 2 to 1024. The six square tiles share one image and include both endpoints of each axis.

```fortran
program volume_field
    use forcad_parameters, only: sample_field
    use forcad_raster, only: raster_texture, raster_mapping, projection_uvw, &
        texture_binding, bind_texture
    implicit none
    type(raster_texture) :: images(1)
    type(texture_binding) :: binding
    integer :: status
    character(:), allocatable :: error

    allocate(images(1)%pixels(6*256,256))
    call sample_field('mix(u,v,w)', images(1)%pixels, error, volume=.true.)
    if (len(error) > 0) error stop error
    call images(1)%prepare(status)
    if (status /= 0) error stop 'Cannot prepare image'

    ! The U-minimum face has a 17 by 33 grid in V and W.
    call bind_texture(binding, 1, raster_mapping(projection=projection_uvw, &
        repeat=.false.), [17,33], face=1)
    print *, binding%image
end program volume_field
```

Reuse the image for each face. Set `face` to match the supplied grid, then pass the binding and images to `render_grid` as in the textured quad example.

| Face | Fixed coordinate | Grid axes |
| --- | --- | --- |
| 1, 2 | U at 0, 1 | V, W |
| 3, 4 | V at 0, 1 | W, U |
| 5, 6 | W at 0, 1 | U, V |

Omitting `face` selects face 5, the surface at `w = 0`. Keep the default scale, offset, rotation and frame. Pass `volume=.true.` to `valid_field_name`, `field_references` and `rewrite_field` for the same name rules.

## Position the key light

Pass `raster_light(point=.true., position=xyz, range=r)` as the `light` argument of `shade_sample_grid` with metallic or roughness set. Use the same coordinates as the projected grid for `xyz` (screen X and Y, model depth Z), a positive distance in model units for `r`, and pixels per model unit for `scale`. The point light has half its initial strength at distance `r`.

## Illuminate a surface with multiple lights

This example lights a 100 mm square with two point sources. The default orthographic camera looks down the Z axis. Its screen Y axis points down, so a world Y of −100 mm projects to row 100. The printed RGB values are linear, before exposure and tone mapping.

```fortran
program light_a_grid
    use iso_fortran_env, only: dp => real64
    use forcad_lights, only: light_source, light_point, prepared_lights, prepare_lights
    use forcad_raster, only: grid_lighting, shade_grid_colors
    implicit none
    type(light_source) :: lamp(2)
    type(prepared_lights), target :: rig
    type(grid_lighting) :: grid
    real(dp) :: points(3,4)
    real(dp), allocatable :: rgb(:,:)
    logical :: ok

    grid%scale = 1
    grid%base = 180
    grid%tint = 0
    grid%amount = 0
    grid%light%hdr = .true.
    points = reshape(real([0,0,0, 100,0,0, 0,100,0, 100,100,0], dp), [3,4])
    lamp(1)%kind = light_point
    lamp(1)%position = [0,0,500]
    lamp(1)%intensity = 2
    lamp(1)%temperature = 3200
    lamp(2) = lamp(1)
    lamp(2)%position = [100,-100,500]
    lamp(2)%temperature = 6500

    call prepare_lights(lamp, grid%camera, 0.001_dp, rig, ok)
    if (.not. ok) error stop "Invalid light"
    grid%sources => rig
    call shade_grid_colors(points, [2,2], grid, rgb)
    print *, rgb(:,1)
end program
```

Pass metres per model unit to `prepare_lights`. Reuse the prepared array for every grid with the same camera pose, sources and model units. Keep the target alive until the last grid is shaded. For positions relative to the camera target, set `camera=.true.`. Positive axes point right, down and toward the eye.

| Source kind | Intensity | Geometry |
| --- | --- | --- |
| `light_directional` | Lux | Direction of emitted rays |
| `light_point` | Candela | Position |
| `light_spot` | Candela | Position, direction and inner and outer half angles in degrees |
| `light_rectangle` | cd/m² | Center, direction, up vector, full width and height |
| `light_disk` | cd/m² | Center, direction and diameter in `width` |

These sources add to the existing key and fill. A positive `cutoff` fades local sources to zero at that radius. Zero keeps inverse-square falloff without a cutoff. A positive `temperature` uses a three-band approximation, neutral at 6500 K. Set it to zero to use linear RGB. Area lights use four samples with shadows off.

### Cast shadows from native quads

Add `use forcad_visibility, only: visibility_index, visibility_quad` to the program above. Declare these variables alongside `lamp`.

```fortran
type(visibility_index), target :: scene
type(visibility_quad), allocatable :: faces(:)
```

Insert the following before `call prepare_lights`. A 20 mm square between the first lamp and the origin blocks that lamp at the first grid point. The second lamp still contributes.

```fortran
allocate(faces(1))
faces(1)%xyz = reshape(real([-10,-10,250, 10,-10,250, 10,10,250, -10,10,250], dp), [3,4])
faces(1)%kind = 2
call scene%build(faces, ok)
if (.not. ok) error stop "Invalid shadow geometry"
grid%visibility => scene
grid%receiver = 2
lamp(1)%shadows = .true.
```

Use `visibility_storage(n)` from `forcad_visibility` to estimate the bytes for `n` quads before allocating. Both the count and the result are `integer(int64)`. For an edit with the same face count, call `index%take_faces(quads)`, edit the coordinates and call `index%refit(quads, ok)`. Queries miss while the faces are detached. Rebuild the index when the topology changes.

Supply corners in perimeter order in world coordinates. Use kind 2 for surfaces, 3 for volume faces and 4 for meshes. A light’s `casters` and `receivers` are independent masks. Add 1 for surfaces, 2 for volumes and 4 for meshes. The default 7 includes all three. For disk or rectangular lights, set `samples` from 1 to 256. Zero `tolerance` chooses an automatic lower bound on intersection distance. Positive values are in model units.

A successful `build` takes ownership of the array. Keep `scene` alive while shading. Reuse it across light and camera changes. For motion, call `scene%refit(faces, ok)` with new coordinates and unchanged kind, object, part, face and cell IDs in the same order. Rebuild if the topology changes. Use `scene%blocked(origin, ray, limit, mask, tolerance)` for a visibility test or `call scene%nearest(origin, ray, limit, mask, tolerance, hit)` to recover a `visibility_hit`. Pass a unit world direction and a positive maximum distance. A miss returns `hit%kind == 0`.

`shade_grid_colors` evaluates vertices. Use `render_grid` for shadows inside coarse quads.

See [Adjust project lighting](studio.html#adjust-project-lighting) for named frames and parameter expressions in ForCAD Studio.

### Reflect another surface

This mirror fills a single pixel. A red quad above it is the only object in the visibility index. The ray from the mirror hits the quad, so red should dominate the resolved pixel.

```fortran
program mirror
    use iso_fortran_env, only: dp => real64, int32
    use forcad_visibility, only: visibility_index, visibility_quad
    use forcad_texture, only: surface_detail
    use forcad_raster, only: face_raster, grid_lighting, ray_scene, render_grid
    implicit none
    type(visibility_index), target :: index
    type(visibility_quad), allocatable :: faces(:)
    type(ray_scene), target :: scene
    type(surface_detail), target :: finish
    type(grid_lighting) :: light
    type(face_raster) :: buffer
    real(dp) :: grid(3,4)
    integer(int32) :: row(1)
    logical :: ok

    allocate(faces(1))
    faces(1)%kind = 2
    faces(1)%object = 1
    faces(1)%xyz = reshape(real([0,-1,2, 1,-1,2, 1,0,2, 0,0,2], dp), [3,4])
    call index%build(faces, ok)
    if (.not. ok) error stop 'Invalid geometry'
    allocate(scene%first(3,1), scene%faces(1))
    scene%first(:,1) = [1,0,0]
    scene%faces(1)%rgb = [255,0,0]

    finish%reflection = 1
    light = grid_lighting(1.0_dp, [0.0_dp,0.0_dp,0.0_dp], [0.0_dp,0.0_dp,0.0_dp], 0.0_dp, &
        visibility=index, scene=scene, detail=finish)
    grid = reshape(real([0,0,0, 1,0,0, 0,1,0, 1,1,0], dp), [3,4])
    call buffer%initialize(1, 1, sample_count=1)
    call render_grid(buffer, grid, 2, lighting=light)
    call buffer%resolve_row(1, row)
    print *, ibits(row(1), [16,8,0], 8)
end program mirror
```

Set `scene%first(kind-1, object)` to the first finish in `scene%faces`. Reserve one entry per surface or mesh and six consecutive entries per volume in face order. Keep the index, scene and finish alive while drawing. Set `finish%ray_depth` from 1 to 8 to limit further hits.

For a thin sheet, set `reflection = 0`, `transmission = 1` and `ior` to the refractive index. For a closed solid, index all six faces, set `light%receiver = 3`, supply its positive `light%object` ID and use `finish%boundary = 1`. The linear RGB `tint` is the fraction left after one `absorption_distance` in model units. Zero distance disables absorption. Check `buffer%unsupported_boundary` after rendering for unresolved crossings. See [Reflect and transmit the scene](studio.html#reflect-and-transmit-the-scene) for the limits.

### Trace a still image

Reuse the [mirror example](#reflect-another-surface) to trace its indexed red quad directly. Only indexed faces participate, so include every visible surface and any offscreen faces that can reflect or emit light. Add these imports before `implicit none` and declare the image after it.

```fortran
use iso_fortran_env, only: int64
use forcad_progressive, only: progressive_image, render_settings
use forcad_rgbe, only: write_rgbe
! Place this declaration after implicit none.
type(progressive_image) :: image
```

Append these calls before `end program mirror`. The output is a 64 × 64 scene-linear image with a 1 MiB buffer budget.

```fortran
light%camera%scale = 64
call image%initialize(render_settings(samples=8, bounces=1), 64, 64, 1048576_int64, ok)
if (.not. ok) error stop 'Invalid settings or insufficient memory'
do while (.not. image%finished)
    call image%advance(light, packet=1024, threads=2, elapsed=0.0_dp)
end do
call write_rgbe('quad.hdr', image%rgb, ok)
if (.not. ok) error stop 'Choose a new, writable file name'
```

Each call processes up to `packet` pixels. Keep the scene fixed between calls and restart with `initialize` after an edit. For a time limit, set `seconds` and supply elapsed wall time in seconds. Wait for `image%passes > 0` before reading the entire image. Set `tolerance` as a fraction of reference white. [ForCAD Studio](studio.html#trace-a-still-image) displays it as a percentage.

## Sample the environment

The [Studio environment](studio.html#light-the-model-with-a-sky) uses world directions. The positive Z axis points up. This example compares the visible sky, the diffuse contribution and a reflection at 40% roughness. All three return linear RGB before exposure.

```fortran
program sample_sky
    use iso_fortran_env, only: dp => real64
    use forcad_environment, only: environment_cache, environment_settings, prepare_environment
    implicit none
    type(environment_settings) :: sky
    type(environment_cache), target :: cache
    real(dp), parameter :: up(3) = [0.0_dp,0.0_dp,1.0_dp]
    logical :: ok

    sky%enabled = .true.
    sky%background = .true.
    sky%diffuse = .true.
    sky%specular = .true.
    sky%horizon = [0.7_dp,0.8_dp,1.0_dp]
    sky%zenith = [0.1_dp,0.3_dp,1.5_dp]
    sky%ground = 0.1_dp
    call prepare_environment(sky, cache, ok)
    if (.not. ok) error stop "Invalid sky"
    print *, cache%sky(up)
    print *, cache%irradiance(up)
    print *, cache%reflection(up, 0.4_dp)
end program sample_sky
```

Supply unit vectors. The diffuse lookup returns irradiance divided by π. The reflection lookup takes the reflected viewing direction and roughness from 0 to 1. The lookups always return the field. The independent switches control which parts appear in the rendered image. Set `grid%environment => cache` in [the lighting example](#illuminate-a-surface-with-multiple-lights) and keep the cache alive while shading.

To use a latitude–longitude [Radiance RGBE](https://radsite.lbl.gov/radiance/refer/Notes/picture_format.html) image, add these imports and declarations to the example.

```fortran
use iso_fortran_env, only: real32, int64
use forcad_rgbe, only: read_rgbe
! Place these declarations after implicit none.
real(real32), allocatable :: pixels(:,:,:)
character(:), allocatable :: error
```

Replace the call to `prepare_environment` with

```fortran
call read_rgbe("scene.hdr", pixels, error)
if (len(error) > 0) error stop error
call prepare_environment(sky, cache, ok, pixels, revision=1_int64)
```

The array has shape `(3, width, height)` in linear RGB. North is at the top. The central meridian is +X and longitude increases toward +Y. Use a unique revision for each image, including edits to the same array. Keep that revision when changing intensity or rotation to reuse filtered levels. Omitting it rebuilds the filters on every call. Pass an optional `integer(int64)` byte budget with `max_work_bytes=`. The filter starts at source resolution and can skip the largest levels to fit. The project keeps the original pixels.

## Redisplay a bright surface

With `hdr=.true.`, `render_grid` accepts scene-linear `colors` instead of 0–255 display codes. A linear intensity of 1 represents reference white. Values above 1 survive texture filtering, blending and antialiasing. When using `lighting=`, set `lighting%light` to the same light as `display=` and supply the material base color in sRGB as usual.

This example recovers a highlight by lowering exposure three stops. Only the display conversion runs a second time.

```fortran
program redisplay
    use iso_fortran_env, only: real64, int32
    use forcad_raster, only: face_raster, raster_light, radiance_pixel, &
        render_grid, display_row, transfer_linear
    implicit none
    type(face_raster) :: buffer
    type(raster_light) :: light
    type(radiance_pixel) :: saved(1)
    real(real64) :: grid(3,4), colors(3,4)
    integer(int32) :: pixel(1)

    grid(1,:) = [0,1,0,1]
    grid(2,:) = [0,0,1,1]
    grid(3,:) = 0
    colors = spread([4,2,1], dim=2, ncopies=4)
    light = raster_light(hdr=.true., transfer=transfer_linear)
    call buffer%initialize(1, 1, display=light)
    call render_grid(buffer, grid, 2, colors=colors)
    call buffer%resolve_row(1, pixel, linear=saved)
    print '(z6.6)', ibits(pixel(1), 0, 24)  ! FFFFFF
    light%exposure = -3
    call display_row(saved, light, pixel)
    print '(z6.6)', ibits(pixel(1), 0, 24)  ! 804020
end program redisplay
```

For linear RGB channel \(L\), white balance gain \(g\), exposure \(e\) in stops and compression \(c\), the display input is \(x = Lg2^e\). The display maps \(x/(1+cx)\) into the unit interval, then applies `transfer_srgb` or `transfer_linear`. Use `display_input` for the exposed values and `display_color` for unrounded output codes. Rebuild the saved rows when the scene, camera or light source changes.

## Diagnostics

Check `patch%err%has_error()` before using a result. A warning can accompany a usable result. The ForDebug flag `%ok` is true only when the diagnostic is empty. Use `%has_warning()` or `%has_info()` to distinguish nonfatal notices. [Recover from a rejected edit](../fortran/handle-errors.html) shows how to reset an object before retrying.

Read the cause with `%get_code()`, `%get_category()`, `%get_location()`, `%get_message()`, `%get_suggestion()` and `%get_severity()`. Use `%format()` for plain text. A parametric model's `%message()` also includes the affected sample and feature when available.

The code identifies the cause across curves, surfaces and volumes. The location identifies the operation that detected it. For example, a failed design sweep can report a geometry or integration code directly.

| Range | Category | Covers |
| --- | --- | --- |
| 1000–1099 | `geometry` | Controls, weights, transformations and deformation |
| 1100–1199 | `parameterization` | Knots, degrees, parameter intervals and evaluation |
| 1200–1299 | `construction` | Profiles, fills and patterns |
| 1300–1399 | `analysis` | Closest points, fitting and integration |
| 1400–1499 | `multipatch` | Members, joins, continuity and shared controls |
| 1500–1599 | `mesh` | Resolution, connectivity and conformity |
| 1600–1699 | `design` | Expressions, feature dependencies and constraints |
| 1700–1799 | `exchange` | File formats and I/O |

Four earlier codes keep their specific meanings. **108** marks a failed quadrature contribution, **109** a nonlinear fit that did not converge, **110** an unsupported IGES volume and **205** incomplete or invalid assembly data. Use the ranges above for other causes. Studio reserves 2000–2099 for `workspace` and 2100–2199 for `assistant`.

### Updating code that used earlier diagnostics

Use `%has_error()` for a general failure check. If a program recovers from a specific cause, match the code at the operation that produced it. Several previous codes covered unrelated causes.

| Previous code | Operation or cause | Current codes |
| --- | --- | --- |
| 100–103 | Controls, dimensions, frames or missing geometry | 1001–1035. For knots and evaluation see [parameter checks](#knot-values-and-parameter-intervals) and [sampling](#evaluation-and-sections). |
| 100, 102, 108 | Constructing profiles, corners or fills | 1201–1282 by operation. Check the originating geometry code if a parent patch failed. |
| 104 | Missing sampled export data | 1701 |
| 105 | Nonfinite or nonpositive weight | 1003 |
| 106 | Fewer samples than control points | 1321 |
| 107 | Parameter, query point or solver inputs | 1163–1174, 1304–1312 or 1327–1329 |
| 108–109 | Numerical failure or iteration limit | 108 for a failed quadrature contribution, 109 for a nonlinear fit that did not converge, 1316 for a projection iteration limit. See [analysis](#projection-fitting-and-integration) for other failures. |
| 201–204 | Connections, splits and constraints | 1417–1424, 1431–1440. For a face extension see [face extension](#face-extension). |
| 205 | Assembly state | 205 for incomplete or invalid data. Specific topology and sensitivity failures use 1441–1476. |
| 206 | Interface sampling and mesh sizing | 1415–1416 and 1501–1506 |
| 207–208 | Transforms, extension, quadrature or sensitivities | 1013–1025, 1407–1408 and 1436–1449 |

### Constructor dimensions

With full knot vectors and `Xc`, `set` can infer the degrees. For a curve, subtract the number of point rows plus one from the knot count. For a surface or volume, ForCAD first tries each leading knot multiplicity minus one. If those degrees do not fit, exactly one valid combination must match the row count. The first parameter direction varies fastest.

For example, two knot vectors of length six with distinct knots and twelve points can define either a \(4 \times 3\) or a \(3 \times 4\) net. Use `call surface%set(u,v,Xc,degree=[1,2])` for the first layout or `degree=[2,1]` for the second. In an Assistant `nurbs` step, the corresponding field is `degrees`.

| Code | Cause | Correction |
| --- | --- | --- |
| 1009–1010 | Missing or nonpositive control counts | Supply a positive count per direction. |
| 1011–1012 | The product of control counts overflows or differs from the point count | Split an oversized net or supply one row per control point. |
| 1138 | Several degree combinations fit | Give the degree in each direction. |
| 1139 | No degree combination fits | Check the knot lengths and the number of point rows. |
| 1140–1141 | Incomplete degree or wrapping array | Supply one value per direction. |
| 1142 | Knot count exceeds the index range | Reduce the number of controls or repeated knots. |
| 1143–1145 | Inconsistent breakpoints or continuities | Supply strictly increasing breakpoints and a continuity from \(-1\) to \(p\) for each one. The value \(p\) omits that breakpoint. |
| 1146 | Precision cannot distinguish the uniform spans | Reduce the span count or increase the real precision. |

The breakpoint constructor also accepts a spline space without `Xc` for fitting. If weights are supplied, their count must still match the control count.

### Evaluation and sections

A surface or volume `slice` returns the diagnostic on the extracted patch. The fixed direction follows the source wrapping policy by default. Use `patch%slice(axis, upper, wrap=.false.)` to take the literal upper trace of a wrapped direction. Retained directions keep their original wrapping.

| Code | Cause | Correction |
| --- | --- | --- |
| 1026–1027 | Invalid frame or embedding | Supply an orthonormal frame and three coordinates per point. |
| 1028–1029 | Incomplete spline or unrepresentable sample | Check the controls, knots and weights. Rescale large coordinates. |
| 1030–1032 | Input or output of `put_to_nurbs` | Supply finite points spanning every parameter direction. |
| 1033–1035 | Grid dimension or extracted controls | Use two or three grid coordinates. Rescale extreme controls and weights before extraction. |
| 1150 | Invalid normalized position | Use a value from zero to one. |
| 1160–1162 | Missing knots, invalid element or unstable Bernstein extraction | Select an active span and check its knot spacing. |
| 1163–1167 | Parameter mapping or slice | Use finite, nonzero intervals and a parameter within the domain for an unwrapped slice. |
| 1168–1172 | Trace, sample grid, parameter or derivative order | Use a trace of −1, 0 or 1. Supply finite coordinates and nonnegative orders for each direction. |
| 1173–1174 | Wrapping or local derivatives exceed precision | Rescale the knot domain. |

### Profile construction

Extrude or revolve a curve to create a surface, or a surface to create a volume. The displacement vector sets the extrusion direction and distance. `revolve` takes a signed angle in radians. Pass `single_turn=.true.` to limit the angle to one turn, as Studio and named features do.

Check the result's `%err` before using the geometry. A rejected input keeps its original diagnostic. For a strict loft, retry with section matching only when the spline spaces differ.

```fortran
! sections contains NURBS curves in their intended order.
type(nurbs_surface) :: skin

skin = loft(sections)
if (skin%err%get_code() == 1237) skin = loft_matched(sections)
if (.not. skin%err%ok) call skin%err%print()
```

Matching adjusts copies of the input sections. It does not choose their order or orientation. Supply signed axis maps when the parameter directions differ.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1147 | Signed parameter axes | Use each direction once. A negative sign reverses it. |
| 1201–1202 | Profile placement or coordinates | Place an XY profile in the working frame. Use one to three coordinates per control point. |
| 1203–1204 | Control count or memory | Reduce the number of controls or split the construction. |
| 1205–1206 | Extrusion displacement | Give a finite, nonzero vector with at least as many components as the profile. |
| 1207–1211 | Revolution axis, angle or arc count | Supply a 3D point, a nonzero axis and a nonzero signed angle within the requested limit. |
| 1212–1214 | Sweep origin, path or tolerance | Check the path and origin. For a following sweep, give a positive absolute tolerance in model units. |
| 1215–1218 | Tangent, reference or attachment | Avoid stationary points and parallel references. Supply a 3D attachment or omit it to use the start of the path. |
| 1219–1221 | Path join or closed seam | Smooth the join or split the path. For a rotational seam, use a fixed reference. |
| 1222–1224 | Sweep resolution | Increase the tolerance or use a shorter path. |
| 1230–1233 | Loft sections, degree or parameters | Use at least two sections, a positive degree below their count and strictly increasing parameters. |
| 1234–1236 | Section axes and control nets | Supply one signed axis per curve or two per surface. Use the same coordinate dimension throughout. |
| 1237 | Incompatible spline spaces | Match the wrapping, then use `loft_matched` to align degrees and knots. |
| 1238–1240 | Loft size, interpolation or weights | Simplify oversized sections. For interpolation failures, improve parameter spacing or try degree one. |
| 1241 | Exterior knots or end multiplicities | Clamp the inputs or match the exterior knots and multiplicities before lofting or filling. |

### Corners and boundary fills

Use [corner candidates](../fortran/round-a-profile-corner.html) to select interior control indices. For two adjacent corners, the outgoing setback of the first and the incoming setback of the second must add up to less than the length of their shared span. On success, `trim_points(:,:,i)` belongs to the **i**th requested corner, even if the indices are out of order.

For a [boundary fill](../fortran/fill-from-boundaries.html), inspect the result's `%err` and the returned `error` text. A rejected input keeps its original diagnostic. The text includes its one-based section number. After arrangement, `side_sources` maps U min, U max, V min, V max and, for volumes, W min and W max back to the inputs. If a shared edge fails, check both sides of that edge.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1242–1248 | Corner selection, size or profile | Select distinct turns between straight spans of an open, clamped Bézier chain. Use positive sizes. |
| 1249–1251 | Radius or setback | Keep each trim point strictly inside its span and distinct from both ends at the working precision. |
| 1252 | Overlapping trims | Reduce the two setbacks on the indicated span. |
| 1254–1258 | Boundaries | Supply four open curves or six open surfaces with compatible coordinate dimensions and clamped knots. |
| 1259–1261 | Anchor and output arrays | Use a valid input position for U min. Reserve one source index and one or two signed axes per side. |
| 1262–1270 | Gaps, duplicate sides or ambiguous orientation | Check that every corner meets two curves or three faces. Check the order of corners on each face. |
| 1271–1278 | Boundary data or basis | Check the controls, weights and knots. Use `fill_matched_checked` to align different degrees or knot vectors. |
| 1279, 1281 | Weight scaling or interior blend | Rescale boundary weights by a common factor per side or adjust boundary geometry to keep interior weights positive. |
| 1280, 1282 | Shared edge or corner | Compare the oriented control points (1280) and relative weights (1282) along the entire shared edge. |

### Mirror and patterns

Pass `diagnostic=issue` to `pattern_placement` or `apply_pattern_placement`, with `type(debug) :: issue` from ForDebug. A failed copy reports the original source or [affine transform](#affine-transforms) error when available. When a specific copy fails, the Assistant returns its one-based `copy_index` separately from the diagnostic.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1283–1285 | Copy index or mirror plane | Count additional copies from one. Mirror produces one copy and needs a nonzero, finite normal. |
| 1286–1289 | Linear spacing | Use a nonzero step or total displacement. Check the first step and the final displacement against the coordinate range. |
| 1290–1291 | Circular spacing | Use `pattern_full` for a complete ring. A step or extent that lands on the source repeats it. |
| 1292–1295 | Operation, placement, source or frame | Select a supported mode, check the source patch and frame, and prepare the placement again. |

See [mirror and pattern copies](../fortran/transform-a-patch.html#mirror-and-pattern-copies) for the single-patch and assembly calls.

### Affine transforms

Use `transform` to move control points and cached samples together. For a multipatch, call it once on the assembly. A failed operation leaves every member unchanged. Read `assembly%err` and reset it before retrying.

```fortran
real(rk), parameter :: identity(3,3) = reshape([1,0,0, 0,1,0, 0,0,1], [3,3])

! Move the assembly by five model units along the frame's local Z axis.
call assembly%transform(identity, translation=5.0_rk*frame%axes(:,3), &
                        spatial=.true., invertible=.true.)
```

`spatial=.true.` accepts a 3D map on planar geometry and adds the missing coordinates only when needed. `invertible=.true.` requires a full-rank 3D map, as in Studio. Reflections are valid. Omit this option for intentional projections.

| Code | Cause | Correction |
| --- | --- | --- |
| 1013–1015 | Wrong matrix, translation or pivot size | Match the coordinate dimension or supply a 3D spatial map. |
| 1016–1019 | Nonfinite matrix entry, displacement, pivot or angle | Supply finite values. Rotation angles are in degrees. |
| 1020–1021 | The offset or a transformed point exceeds the numerical range | Reduce the displacement or scale, or move the pivot closer. |
| 1022–1023 | Cached samples or assembly members use inconsistent dimensions | Rebuild the samples or embed the members in the same space. |
| 1024 | A spatial direction would collapse | Use nonzero factors and independent matrix columns. |
| 1025 | Invalid rotation axis | Supply a finite, nonzero direction. |

### Free-form deformation

Pass `diagnostic=issue` to the control lattice's `fit`, `edit_handle`, `evaluate` or `rebase` method to get the cause alongside the error text.

| Code | Cause | Correction |
| --- | --- | --- |
| 1040–1043, 1045 | Source controls, mask or lattice bounds | Include at least one movable point and at least two handles per direction. |
| 1046–1048 | Invalid handle or displacement | Select an existing handle and provide a position or an offset in the chosen frame. |
| 1049–1054 | Stale binding, pin mask or coordinate range | Match the original controls and pins. Refit after a topology change. |

### Control edits

Curves, surfaces and volumes use the same `geometry` diagnostics. The location identifies `set`, `modify_xc` or `modify_wc`. Control indices start at one.

| Code | Cause | Correction |
| --- | --- | --- |
| 1001 | Weight index out of bounds | Select an existing control point. |
| 1002 | Weight count mismatch | Supply one weight per control point. |
| 1003 | Invalid weight | Use a finite value greater than zero. |
| 1004 | Point index out of bounds | Check the row in the control array. |
| 1005 | Coordinate direction out of bounds | Choose an existing coordinate column. |
| 1006 | Missing coordinates | Initialize the control array with at least one point and one coordinate. |
| 1007 | Nonfinite coordinate | Replace NaN or infinity with a finite coordinate. |
| 1008 | Replacement shape mismatch | Keep the array shape or pass `spatial=.true.` when promoting coordinates to XYZ. |

A shared control edit can also fail while solving for continuity. The optional `diagnostic=` output of `continuity_control_correction` distinguishes incompatible array dimensions or an invalid control map (1409), numerical range (1410), workspace limits (1411), conflicting constraints (1412), nonpositive dependent weights (1413) and malformed equations (1414).

### Knot values and parameter intervals

Use `modify_knots` to move whole interior knot groups. The curve form takes the complete vector. For a surface or volume, pass the direction first (1 for U, 2 for V, 3 for W). Moving knots can change the shape. The control points, weights and active endpoints stay fixed.

```fortran
! Move an existing group at V = 0.5 to 0.4 on a volume.
knots = volume%get_knot(2)
where (knots == 0.5_rk) knots = 0.4_rk
call volume%modify_knots(2, knots, changed)
if (volume%err%has_error()) error stop volume%err%get_message()
if (changed) call volume%create()
```

Declare `knots` as `real(rk), allocatable :: knots(:)` and `changed` as `logical`. An identical vector keeps the current samples. To change the bounds, use `reparameterize`. To change multiplicity, use `insert_knots` or [remove knots](../fortran/remove-a-knot.html). A valid removal can accept fewer copies than requested, including zero. Check `removed` before updating dependent data.

| Code | Cause | Correction |
| --- | --- | --- |
| 1101–1102 | Invalid degree or knot count | Use a degree below the control count and provide control count + degree + 1 knots. |
| 1103–1106 | Nonfinite, decreasing or over-repeated knots, or a zero-length active domain | Use finite nondecreasing groups with at most degree + 1 copies and distinct active endpoints. |
| 1107–1108 | Missing patch data or a changed knot count | Initialize the patch and start from its complete knot vector. |
| 1109–1110 | A fixed knot moved or a group split, crossed or merged | Keep the endpoints and exterior knots fixed. Move repeated values together between adjacent groups. |
| 1111–1112 | Mismatched request lengths or negative counts | Provide one nonnegative count per value. |
| 1113 | Split or linked insertion outside the open interval | Choose a value strictly between the active endpoints. |
| 1114–1116 | Invalid bounds, out-of-domain extraction or loss of distinct knots | Use finite increasing bounds. Keep extractions within the active domain and allow enough precision for each span. |
| 1117–1118 | Insertion outside the domain or above the multiplicity limit | Check the domain and existing copies. Periodic knots allow at most degree copies. |
| 1119–1120 | Unavailable removal or invalid tolerance | Use exact stored interior values, available counts and a finite nonnegative tolerance. |
| 1121 | Invalid knot direction | Choose an axis present on the patch. |

### Degree changes and refinement

Use `refine` to combine exact degree elevation and [span subdivision](../fortran/refine-a-patch.html). For example, `call surface%refine(dir=2, divisions=3, degree_steps=1)` raises the V degree by one and divides each nonempty V span into thirds. Omit `dir` on a curve. The degree increase defaults to zero. A failed operation leaves the original geometry intact.

For [degree reduction](../fortran/reduce-degree.html), check `patch%err` first. Read `reduced` and `error_bound` for the steps accepted within the tolerance. Pass `diagnostic=` with a `type(debug)` variable from `fordebug` to distinguish a warning about the next step from an error. A warning leaves the accepted geometry usable.

| Code | Cause | How to correct it |
| --- | --- | --- |
| 1121–1122 | Unknown direction or invalid source | Check the patch and select one of its parameter directions. |
| 1123–1125 | Index overflow, insufficient workspace or indistinguishable interior knots | Reduce the subdivision count or degree increase. Rescale very narrow intervals. |
| 1126 | Invalid refinement request | Set at least one division and a nonnegative degree increase. |
| 1127–1128 | Invalid elevation or refinement result | Check the degree, active knot interval and control data. |
| 1129–1130 | Error bound or homogeneous coordinates outside the numerical range | Rescale coordinates or reduce the relative weight range. |
| 1131 | Incompatible insertion topology | Check the knot values and multiplicities against the active interval. |
| 1132–1133 | Invalid reduction request | Use a decrement from zero to the current degree and a finite, nonnegative tolerance. |
| 1134 | Periodic degree limit reached | Keep at least degree one in a periodic direction. |
| 1135 | Reduced control net could not be constructed | Check the knots and control net before retrying. |
| 1136–1137 | Another step would exceed the error budget or make weights nonpositive | Keep the accepted steps or adjust the tolerance or weights as appropriate. |

### Multipatch interfaces

Use `check_connection` on a curve, surface or volume assembly to test one join in isolation. A gap elsewhere does not invalidate this result. The call leaves the connections and `group%err` unchanged.

For example, after adding two patches to `group`, test the U maximum of the first against the U minimum of the second. Declare `proposed` as `type(multipatch_connection)` from `forcad` and `issue` as `type(debug)` from `fordebug`.

```fortran
call proposed%set(1, 2, 2, 1, 0)  ! Patch, side, patch, side, continuity order
call group%check_connection(proposed, issue)
if (issue%has_error()) print *, issue%format()
```

To check an existing join, pass its one-based index instead of `proposed`. Use `call group%check_interfaces(issue)` to check the whole assembly. With `selected=[1, 3]` only those two joins are checked, using the assembly’s common origin and weight convention. Both methods accept optional nonnegative `rtol` and `atol`.

| Code | Cause | How to correct it |
| --- | --- | --- |
| 1417–1419 | Invalid patch, side or continuity order | Use the IDs returned by `add_patch` and an order supported by both normal degrees. |
| 1420–1421 | Invalid reparameterization or incompatible trace spaces | Check the derivative mapping and match tangential degrees and knots. Order zero also allows clamped nested traces. |
| 1422–1424 | Interface scaling, weight or coefficient error | Check knot scaling and boundary weights. Read the diagnostic for the failing constraint. |
| 1425–1426 | Invalid connection index or tolerance | Select an existing join and use finite, nonnegative tolerances. |
| 1427–1428 | Inconsistent coordinate dimensions or invalid assembly data | Check each member and its dimension before connecting it. |
| 1429 | Geometry fails continuity | Match the oriented boundary controls and weights, then check derivatives for higher orders. |
| 1430 | Orientation does not apply to this patch kind | Reverse surface edges or swap and flip volume face axes. |
| 1431–1435 | Incompatible member split | Choose an active direction and a cut that preserves joins and wrapped seams. |
| 1436–1440 | Interface quadrature or solver rows | Check the paired rules and the shared field numbering. |
| 1441–1449 | Geometry sensitivities | Match local partials to the control layout and check nested dependencies. |
| 1450–1458 | Block layout | Use finite, positive extents with connected faces and disjoint interiors. |
| 1459–1466 | Radial layout | Check station order, radii and connected sector selections. |
| 1467–1476 | Assembly membership, topology or shared edit | Use distinct members of the same rank. Verify orientations and boundary ownership before editing shared controls. |

### Mesh sizing

[Check cell counts before sampling](../fortran/sample-a-multipatch.html) with `resolve_mesh_cells`. Each entry in `conflicts` identifies the interface, both members and the corresponding axes. With synchronization off, unequal counts are allowed for separate grids.

| Code | Cause | Correction |
| --- | --- | --- |
| 1415 | Connection count outside the supplied array | Pass the number of active connections. |
| 1416 | Invalid connection metadata | Check patch IDs, sides and orientation. |
| 1501 | Node or cell indices would overflow | Reduce the counts or increase the target size. |
| 1502 | Unequal face counts on a conforming mesh | Enable synchronization or match the mapped directions. |
| 1503 | Invalid array shape or nonpositive counts | Supply a positive count for each direction and patch. |
| 1504–1506 | Invalid sizing | Set a positive target size and consistent limits in each direction. |
| 1507–1511 | Mesh dimension, cells or join coordinates | Check the sampled grids, cell nodes and coincident interface points. |

Use `diagnostic=issue` on `get_conforming_mesh`, `check_volume_mesh_joins` or `join_volume_mesh` to inspect a failed join.

### Projection, fitting and integration

For `nearest_point2`, `ansatz`, `ansatz_element` and the measure routines, `err=issue` directs diagnostics to the caller and leaves the patch diagnostic unchanged. A failed integral may include valid contributions from other points. Check the diagnostic before using the total.

| Code | Cause | Correction |
| --- | --- | --- |
| 1302–1303 | Measure overflow or missing geometry | Check the target and the scale of the combined measure. |
| 1304–1312 | Closest-point inputs | Match the physical and parameter dimensions. Use a finite query, a valid seed and nonnegative solver limits. |
| 1313–1318 | Projection failed | Try a closer seed. For 1316 increase the iteration limit. For extreme coordinates rescale the patch. |
| 1320–1323 | Incompatible fitting data or rank deficiency | Provide enough independent samples and check the control count and weights. |
| 1324–1326 | Rational fit failed | Check the initial weights and rescale the samples. |
| 1327–1329 | Solver settings | Use a positive iteration limit and finite, nonnegative tolerances and damping. |
| 1330 | A Gauss point rounds to the span boundary | Increase the knot spacing or use higher precision. |
| 1331–1333 | Invalid Gauss rule or point | Use positive counts and a one-based point index within the rule. |

### Volume orientation

Pass a caller-owned diagnostic to keep a warning separate from the volume's own state. The default integral uses the magnitude of the Jacobian. With `warn_reversed=.true.`, code `1301` means at least one sampled Jacobian had negative orientation. Use `strict=.true.` to reject reversed contributions instead. A quadrature check cannot establish that the map is one-to-one.

```fortran
program check_orientation
    use forcad, only: rk, nurbs_volume
    use fordebug, only: debug
    implicit none
    type(nurbs_volume) :: box, reversed
    type(debug) :: issue
    real(rk) :: volume

    call box%set_hexahedron([2._rk, 3._rk, 4._rk], [2, 2, 2])
    reversed = box%reverse(1)
    call reversed%cmp_volume(volume, err=issue, warn_reversed=.true.)
    if (issue%has_error()) error stop issue%format()
    if (issue%has_warning()) print '(a)', issue%format()
    print '(f6.2)', volume  ! 24.00
end program
```

### Face extension

`extend_face` and `prepare_face_extension` report the same cause. These codes apply to the `extend_face` location in the `multipatch` category. At this location, 201 became 1403–1405, 202 became 1401–1402, 205 became 1406 and 207 became 1407–1408.

| Code | Cause | Correction |
| --- | --- | --- |
| 1401 | Periodic seam | Select a face in an open direction. |
| 1402 | Existing connection | Select an unconnected exterior face. |
| 1403 | Missing member | Check the assembly member index. |
| 1404 | Invalid side | Choose a side from 1 to 6. |
| 1405 | Invalid displacement | Supply three finite components. |
| 1406 | Unsupported embedding | Use a volume with three physical coordinates. |
| 1407 | Singular face centre | Repair the mapping or choose a regular face. |
| 1408 | Zero, tangent or inward displacement | Direct the vector out of the volume. |

### Parametric models

Check `model%err` after regeneration. If an edit fails, the previous definitions and outputs remain available. Use `model%message()` to locate the affected feature, constraint or sample.

| Code | Cause | Correction |
| --- | --- | --- |
| 1055–1058 | Unavailable patch edit | Select an editable feature and an existing control or section. |
| 1601–1619 | Expression syntax, units or arithmetic | Check names, argument counts, dimensions and function domains. |
| 1620–1639 | Dependency or parameter edit | Resolve cycles and references before renaming, removing or changing a driver. |
| 1640–1663 | Feature definition | Match the source kind, frame, shape and number of inputs to the operation. |
| 1664–1673, 1685 | Design sweep or sensitivity | Check driver and response names, sample columns and perturbation steps. |
| 1674–1681, 1686 | Lookup or file operation | Verify the feature type, units, name prefix and data stream. |
| 1682–1684, 1687–1699 | Regeneration or constrained sketch | Check the reported definition, driving dimensions and starting geometry. |

This edit would make `Width` depend on itself through `Length`. ForCAD rejects it with code 1620. After the reset, changing the original driver to 25 mm gives a length of 50 mm.

```fortran
program retry_a_dimension
    use forcad, only: parametric_model, rk
    implicit none
    type(parametric_model) :: model
    real(rk) :: length

    call model%set_parameter('Width', '20 mm')
    call model%set_parameter('Length', '2 * Width')
    if (model%err%has_error()) error stop model%message()

    call model%set_parameter('Width', 'Length / 2')
    if (model%err%get_code() /= 1620) error stop "Expected a cycle"
    print '(a)', model%message()
    print '(a)', trim(model%err%get_suggestion())
    call model%err%reset()

    call model%set_value('Width', 25.0_rk)
    call model%get_parameter('Length', length)
    if (model%err%has_error()) error stop model%message()
    print '(f5.1)', length
end program
```

### File export

Pass `err=issue` to `export_Xth` or `export_vtk_legacy` to catch export failures. The VTK writer validates metadata before opening the destination. For a trivariate volume, extract the required boundary surfaces before writing IGES.

| Code | Cause | Correction |
| --- | --- | --- |
| 1701–1704 | Missing samples, filename or write failure | Generate the samples and check the destination and available space. |
| 1705–1708 | VTK size, encoding or connectivity | Choose ASCII or binary and use supported cells with one-based node IDs. |
| 1709–1710 | VTK field layout | Supply one row per point or cell and one name per field. |
| 1711 | Binary representation unavailable | Select ASCII output. |
| 1750–1755 | Combined visualization data | Check member samples, coordinate dimensions, cell orders and combined size. |
