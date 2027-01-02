title: Plot a scalar field on existing cells

Run the [temperature example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_field_render.f90) without Qt.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-field-render
```

Open `build/temperature.png`. Render maps the [field values](../core/analysis-fields.html) supplied by the host to colors on the existing mesh.

<figure class="doc-figure" markdown="1">

![A rectangular plate with a yellow center fading to green, blue and purple at the boundary](../../media/render/temperature.png)

<figcaption>The center reaches 400 K. All four edges stay at 300 K.</figcaption>
</figure>

Move the PNG, change the palette in `buffer%field_palette` from `"viridis"` to `"plasma"` and run again. The same 512 quadrilaterals use different colors. The program still verifies the range of 300 to 400 K.

## Map values to colors

Use `raster%field` with projected points in perimeter order. Each column holds screen X, screen Y and depth. Supply one scalar for a whole cell or one per vertex. The raster interpolates the scalar before applying the color scale. The colors are independent of material, exposure and lighting.

This quad spans values −1 to 2. Saturating the colors at 0 and 1 still leaves the midpoint at 0.5. Import `raster` and `default_raster` from `forcad_render` and `rk` from `forcad_core`.

```fortran
type(raster) :: buffer
integer :: colors(3,256)
real(rk) :: corners(3,4)
logical :: ok

call default_raster%field_palette('viridis', colors, ok)
if (.not. ok) error stop "Unknown color map"
call buffer%initialize(640, 480, sample_count=1)
corners(1,:) = [0,640,640,0]
corners(2,:) = [0,0,480,480]
corners(3,:) = 0
call buffer%field(corners, [-1,2,2,-1]*1.0_rk, [0.0_rk,1.0_rk], colors)
```

Choose a name from `default_raster%field_palettes()`. Prepare one RGB table per palette and reuse it across cells. Each column contains three integers from 0 to 255. Equal limits use the middle color. Use two columns of projected points for a segment, four for a surface or hex face, or the boundary vertices of a section polygon. For a segment, `width=` sets the stroke in pixels.

For a [Studio result view](../api/viewport.html#display-and-probe-a-result), the viewport handles projection, sections, the legend and picking.
