title: Textures and fields

A texture can supply visible color or values for [material properties](materials.html). A single tile can appear on many surfaces, each with its own mapping.

## Compare UV and planar mapping

Run the [texture example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_texture.f90) and open `build/texture.png`. The program generates one 16 × 16 checkerboard tile, prepares it once and binds it twice.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-texture
```

<figure class="doc-figure" markdown="1">

![Two rectangular checkerboards, one aligned with the panel edges and the other rotated by 30 degrees](../../media/render/texture.png)

<figcaption>Each panel measures 1.5 × 1 m. UV mapping stretches the pattern to fit the left panel. Planar mapping keeps the squares on the right at a fixed size.</figcaption>
</figure>

On the left, a scale of 0.25 along each parameter repeats the tile four times along each axis. On the right, `tile` specifies a repeat length of 0.25 m and `angle` specifies a rotation of π/6 radians. Increase the panel width in `panel_size`, move the previous PNG and rerun. The left panel still shows four tiles across. The right panel now covers more tiles.

In a scene, `material(binding=i, width=counts(1))` selects binding `i` and the number of grid points along U. The grid has two points along U even though the tile contains 16 pixels across. Both bindings here refer to image 1 in the array passed as `images=` to the renderer.

## Texture a quad grid

`forcad_render` takes decoded RGB pixels in `(column, row)` order, starting at the top left. Each integer holds `0x00RRGGBB`. Prepare each image once and pass its one-based index to `%bind`. Several grids can share the same image array.

This example maps a two-by-two image to a single quad with white vertex colors. The first grid axis varies fastest. UV starts at the lower left, so the second sample on raster row two reads blue.

```fortran
program textured_quad
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use forcad_render, only: raster, surface_sample, texture, texture_mapping
    implicit none(type, external)
    type(raster) :: buffer
    type(surface_sample) :: sample
    type(texture) :: images(1)
    real(real64) :: grid(3,4), colors(3,4)
    integer(int32) :: row(6)
    integer :: status

    allocate(images(1)%pixels(2,2))
    images(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2,2])
    call images(1)%prepare(status)
    if (status /= 0) error stop "Invalid image"
    call sample%binding%bind(1, texture_mapping(repeat=.false.), [2,2])

    grid(1,:) = [0,6,0,6]
    grid(2,:) = [0,0,6,6]
    grid(3,:) = 0
    colors = 255
    call buffer%initialize(6, 6, sample_count=1)
    call buffer%draw_grid(grid, 2, colors=colors, texture=sample%binding, images=images)
    call buffer%resolve_row(2, row)
    print "(z6.6)", ibits(row(2), 0, 24)  ! 0000FF
end program textured_quad
```

## Choose a projection

Construct a `texture_mapping` with keywords. `scale` gives the size of one tile. `offset` is measured in tiles and `angle` in radians counterclockwise. Use `repeat=.false.` to extend the edge colors. The default projection is `projection_uv`.

| Projection | Placement | Tile size |
| --- | --- | --- |
| `projection_uv` | Follows the face grid | Fraction of the parameter range along each axis |
| `projection_planar` | Local XY plane | Model lengths |
| `projection_cylindrical` | Around local Z | Turns and axial length |
| `projection_spherical` | Longitude and latitude | Fractions of the angular ranges |
| `projection_box` | Dominant local plane | Model lengths |
| `projection_triplanar` | Blend of local planes | Model lengths |
| `projection_uvw` | [Six tiles of one volume field](#use-a-field-on-six-volume-faces) | Fixed normalized cube |

For example, to wrap a pipe parallel to Z, import `projection_cylindrical` from `forcad_render` and set a quarter turn and a 20-unit length per tile.

```fortran
call sample%binding%bind(1, texture_mapping(projection=projection_cylindrical, &
    scale=[0.25_real64, 20.0_real64]), [2,2])
if (sample%binding%image /= 1) error stop "Invalid mapping"
```

Use the pipe’s actual face counts in place of `[2,2]`. Supply `origin` and orthonormal `x` and `y` axes for a local frame. For perspective rasterization use the same camera in `buffer%initialize`, `%bind` and the lighting context. `mapping%projection_lengths(projection)` identifies which scales use model units. See [texture placement in Studio](../studio/appearance.html#map-a-texture).

### Attach a map to a moving patch

To attach a planar texture to a patch, import `frame` from `forcad_core` and `projection_planar` from `forcad_render`. Declare `type(frame) :: placement`, `type(texture_mapping) :: mapping` and `logical :: ok`. In the quad example above, move the binding call below the grid initialization and replace it with

```fortran
call mapping%patch_frame(grid, [2,2,1], placement, ok)
if (.not. ok) error stop 'No independent control directions'
call sample%binding%bind(1, texture_mapping(projection=projection_planar, &
    patch_local=.true., scale=[6.0_real64, 6.0_real64]), [2,2], attachment=placement)
```

Here the four corners are also the control net. For higher degrees, pass the Cartesian controls in a `(3,n)` array with U varying fastest. The counts are `[nu,nv,1]` for a surface or `[nu,nv,nw]` for a volume. For a moving assembly, compute the frame from one anchor patch and pass the same `attachment=placement` to each member’s `%bind` call. Supply each face’s own grid counts. Recompute the frame when the anchor controls change. Reuse the sampled image across frames.

### Use a texture as material data

In the quad example above, import `material` and `render_context` from `forcad_render`. Declare `type(material), target :: detail` and `type(render_context) :: light`. Replace the `%draw_grid` call with the following code to use green for roughness and blue for metallic, keeping the base color separate.

```fortran
detail%albedo = .false.
detail%channel = [2,3,0,0,0,0]
detail%strength(1) = 0.8_real64
detail%clearcoat = 0.25_real64
if (.not. detail%is_valid()) error stop 'Invalid finish'
call images(1)%prepare_data(status)
if (status /= 0) error stop 'Could not filter material data'
light = render_context(base=colors(:,1), tint=colors(:,1), detail=detail)
call buffer%draw_grid(grid, 2, lighting=light, texture=sample%binding, images=images)
```

Read `detail_fields` in the order shown below. `channel_names(0:5)` assigns 0 to off, 1–3 to red, green and blue, 4 to luminance and 5 to RGB. Each `strength` is a multiplier in the range 0–100.

| Index | Field | Channel and interpretation |
| --- | --- | --- |
| 1 | Roughness | A scalar channel replaces the value, capped at 1. |
| 2 | Metallic | A scalar channel replaces the value, capped at 1. |
| 3 | Opacity | A scalar channel scales the base opacity. |
| 4 | Emission | A scalar channel adds neutral light. RGB adds colored light. |
| 5 | Height | A scalar gradient perturbs the shading normal. |
| 6 | Normal | Use RGB. The value (128, 128, 255) is flat. |

Call `prepare_data` once per packed image after `prepare` to average numeric values without a color conversion. For a grayscale field encoded in sRGB, set `field=.true.` in `%bind` and reuse the ordinary filtered levels. Keep the detail target and image storage alive during rendering. See [surface detail](../studio/appearance.html#adjust-surface-detail) for the map conventions.

## Generate a texture

`texture%sample_field` evaluates a [scalar field](../studio/appearance.html#generate-a-texture-from-a-formula) at tile pixel centers. Each axis can have 1 to 1024 pixels. Linear intensity becomes a grayscale sRGB value in the same format as `texture%pixels`.

```fortran
program field_tile
    use, intrinsic :: iso_fortran_env, only: int32
    use forcad_core, only: rk, field_input
    use forcad_render, only: texture
    implicit none(type, external)
    type(texture) :: tile
    integer(int32) :: pixels(256,256)
    type(field_input) :: inputs(1)
    integer, allocatable :: used(:)
    character(:), allocatable :: error

    inputs(1) = field_input("Bands", 8.0_rk)
    call tile%sample_field("frac(Bands*u)", pixels, error, inputs=inputs, used=used)
    if (len(error) > 0) error stop error
    print "(z6.6)", pixels(1,1)
end program field_tile
```

Both `inputs` and `used` are optional. Provide finite, unitless values and distinct names (case-insensitive). Declare `type(scalar_field) :: field` from `forcad_core` and check names with `field%is_valid_name`. On success, `used` lists each referenced input index once, in order of first use. Here `used` is `[1]` because the tile coordinate `u` is built in.

Two `scalar_field` methods work without sampling pixels.

- `field%references(text, inputs, used, error)` checks the syntax and resolves names.
- `field%rewrite(text, inputs, replacements, rewritten, error)` changes only input references. Supply one replacement per input. For this example, `['Count']` renames `Bands` and `['(8)']` fixes its value at eight.

Pass an allocated image’s `pixels` array directly to `texture%sample_field`, then call `prepare` on success. Discard the output on error. Keep the image when changing projection or view.

### Use a field on six volume faces

Pass `volume=.true.` to sample the boundary of the normalized parameter cube. Set the image shape to `(6*n,n)`, where `n` is a power of two from 2 to 1024. The six square tiles share one image and include both endpoints of each axis.

```fortran
program volume_field
    use forcad_render, only: texture, texture_mapping, projection_uvw, surface_sample
    implicit none(type, external)
    type(texture) :: images(1)
    type(surface_sample) :: sample
    integer :: status
    character(:), allocatable :: error

    allocate(images(1)%pixels(6*256,256))
    call images(1)%sample_field("mix(u,v,w)", images(1)%pixels, error, volume=.true.)
    if (len(error) > 0) error stop error
    call images(1)%prepare(status)
    if (status /= 0) error stop "Cannot prepare image"

    ! The U-minimum face has a 17 by 33 grid in V and W.
    call sample%binding%bind(1, texture_mapping(projection=projection_uvw, &
        repeat=.false.), [17,33], face=1)
    print *, sample%binding%image
end program volume_field
```

Reuse the image for each face. Set `face` to match the supplied grid, then pass the binding and images to `%draw_grid` as in the textured quad example.

| Face | Fixed coordinate | Grid axes |
| --- | --- | --- |
| 1, 2 | U at 0, 1 | V, W |
| 3, 4 | V at 0, 1 | W, U |
| 5, 6 | W at 0, 1 | U, V |

Omitting `face` selects face 5, the surface at `w = 0`. Keep the default scale, offset, rotation and frame. Pass `volume=.true.` to `field%is_valid_name`, `field%references` and `field%rewrite` for the same name rules.
