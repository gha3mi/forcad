title: Lights, shadows and reflections

Run the [torus example](index.html#render-a-first-scene) to see a light, its shadow and a floor reflection together. The smaller programs here isolate each contribution.

## Position the key light

The built-in key is directional. `render_context%direction` points **toward** the source in camera coordinates. An additional `light%direction` follows the **emitted rays**.

For a point key set `grid%point=.true.`, `grid%position=xyz` and `grid%range=r` before calling `buffer%shade_grid_colors` with metallic or roughness set. Use screen X and Y in pixels, model depth Z and a positive `grid%pixels_per_unit`. At distance `r` in model units the point key has half its initial strength.

For physical source units, use `scene%set_lights`. Set `metres_per_unit` to 0.001 for millimetres or 1 for metres. A thousandfold error in this conversion can change the intensity of a point source at a surface by a factor of a million.

## Illuminate a surface with multiple lights

This example lights a 100 mm square with two point sources. The default orthographic camera looks down the Z axis. Its screen Y axis points down, so a world Y of −100 mm projects to row 100. The printed RGB values are linear, before exposure and tone mapping.

```fortran
program light_a_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_render, only: light, light_point, scene, render_context, raster
    implicit none(type, external)
    type(light) :: lamp(2)
    type(scene), target :: rig
    type(raster) :: buffer
    type(render_context) :: grid
    real(dp) :: points(3,4)
    real(dp), allocatable :: rgb(:,:)
    logical :: ok

    grid%pixels_per_unit = 1
    grid%base = 180
    grid%tint = 0
    grid%amount = 0
    grid%hdr = .true.
    points = reshape(real([0,0,0, 100,0,0, 0,100,0, 100,100,0], dp), [3,4])
    lamp(1)%kind = light_point
    lamp(1)%position = [0,0,500]
    lamp(1)%intensity = 2
    lamp(1)%temperature = 3200
    lamp(2) = lamp(1)
    lamp(2)%position = [100,-100,500]
    lamp(2)%temperature = 6500

    call rig%set_lights(lamp, grid%camera, 0.001_dp, ok)
    if (.not. ok) error stop "Invalid light"
    grid%sources => rig%lights
    call buffer%shade_grid_colors(points, [2,2], grid, rgb)
    print *, rgb(:,1)
end program light_a_grid
```

Pass metres per model unit to `%set_lights`. Reuse the prepared array for every grid with the same camera pose, sources and model units. Keep the target alive until the last grid is shaded. For positions relative to the camera target, set `camera=.true.`. Positive axes point right, down and toward the eye.

| Source kind | Intensity | Geometry |
| --- | --- | --- |
| `light_directional` | Lux | Direction of emitted rays |
| `light_point` | Candela | Position |
| `light_spot` | Candela | Position, direction and inner and outer half angles in radians |
| `light_rectangle` | cd/m² | Center, direction, up vector, full width and height |
| `light_disk` | cd/m² | Center, direction and diameter in `width` |

These sources add to the existing key and fill. A positive `cutoff` fades local sources to zero at that radius. Zero keeps inverse-square falloff without a cutoff. A positive `temperature` uses a three-band approximation, neutral at 6500 K. Set it to zero to use linear RGB. Area lights use four samples with shadows off.

### Cast shadows from native quads

Add `use forcad_render, only: render_quad` to the program above. Declare these variables alongside `lamp`.

```fortran
type(render_quad), allocatable :: faces(:)
```

Insert the following before `call rig%set_lights`. A 20 mm square between the first lamp and the origin blocks that lamp at the first grid point. The second lamp still contributes.

```fortran
allocate(faces(1))
faces(1)%xyz = reshape(real([-10,-10,250, 10,-10,250, 10,10,250, -10,10,250], dp), [3,4])
faces(1)%kind = 2
call rig%build(faces, ok)
if (.not. ok) error stop "Invalid shadow geometry"
grid%visibility => rig
grid%receiver = 2
lamp(1)%shadows = .true.
```

Supply four corners in perimeter order in world coordinates. A successful `rig%build(faces, ok)` takes ownership of that array. Keep `rig` alive while drawing. When only the light moves, update the prepared sources. The visibility geometry stays valid.

| Face category | `render_quad%kind` or `grid%receiver` | Bit in `casters` or `receivers` |
| --- | --- | --- |
| Surface | 2 | 1 |
| Volume boundary | 3 | 2 |
| Explicit mesh face | 4 | 4 |

For example, `casters=3` allows surfaces and volumes to block the source. `receivers=4` applies the shadow only to explicit mesh faces. Both default to 7. A Core mesh passed to `scene%build` acquires the kind of its underlying cells, 2 for quads and 3 for hexes.

For disks and rectangles, choose 1 to `max_area_samples` shadow samples. Zero `tolerance` chooses an automatic lower bound on intersection distance. A positive value is in model units. Excessive tolerance can detach a shadow from the casting object. To resolve shadows inside a coarse face use `buffer%draw_grid`. `buffer%shade_grid_colors` evaluates just the vertices.

For a finite segment, call `rig%is_blocked(origin, ray, limit, mask, tolerance)` as a logical function. Give a unit direction and the distance to the light. The endpoints are excluded. Use `%nearest` when you need the [identity of the blocker](camera.html#pick-a-native-cell).

For repeated direct queries use `%trace_shadow` with a worker’s reserved workspace. Start its cached leaf index at zero. `%trace_shadows` tests several directions with the same origin. See [sampling and performance](performance.html) for storage, refits and reuse.

### Reflect another surface

This mirror fills a single pixel. A red quad above it is the only object in the visibility index. The ray from the mirror hits the quad, so red should dominate the resolved pixel.

```fortran
program mirror
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    use forcad_render, only: scene, render_quad, material, render_context, raster
    implicit none(type, external)
    type(render_quad), allocatable :: faces(:)
    type(scene), target :: model
    type(material), target :: finish
    type(render_context) :: light
    type(raster) :: buffer
    real(dp) :: grid(3,4)
    integer(int32) :: row(1)
    logical :: ok

    allocate(faces(1))
    faces(1)%kind = 2
    faces(1)%object = 1
    faces(1)%xyz = reshape(real([0,-1,2, 1,-1,2, 1,0,2, 0,0,2], dp), [3,4])
    call model%build(faces, ok)
    if (.not. ok) error stop "Invalid geometry"
    call model%prepare_materials([2], [1], ok)
    if (.not. ok) error stop "Cannot prepare materials"
    call model%set_material(2, 1, 1, [255.0_dp,0.0_dp,0.0_dp], ok)
    if (.not. ok) error stop "Invalid material"

    finish%reflection = 1
    light = render_context(visibility=model, scene=model, detail=finish)
    grid = reshape(real([0,0,0, 1,0,0, 0,1,0, 1,1,0], dp), [3,4])
    call buffer%initialize(1, 1, sample_count=1)
    call buffer%draw_grid(grid, 2, lighting=light)
    call buffer%resolve_row(1, row)
    print *, ibits(row(1), [16,8,0], 8)
end program mirror
```

Pass matching arrays of patch kinds and object IDs to `%prepare_materials`. This reserves one slot per surface and six per volume. Set each finish by kind, object and side. For a shared detail table, pass an allocated `material` array to `%take_details`, then its one-based indices as `detail=` to `%set_material`. For a textured finish, supply a positive `binding=` slot and call `%bind_texture` after staging the faces. Keep the scene and finish alive while drawing. Set `finish%ray_depth` from 1 to 8 to limit further hits.

Use [material boundaries](materials.html#choose-a-boundary) for sheets and closed volumes. With an explicit raster context, set `light%receiver=3` and supply the positive `light%object` of the closed volume. Check `buffer%unsupported_boundary` for ambiguous crossings. See [Studio lighting](../studio/appearance.html#adjust-project-lighting) for named frames and parameter expressions.
