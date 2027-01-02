title: Render
ordered_subpage: camera.md
ordered_subpage: field-visualization.md
ordered_subpage: materials.md
ordered_subpage: textures.md
ordered_subpage: lighting.md
ordered_subpage: output.md
ordered_subpage: performance.md

Use `forcad_render` to turn Core geometry into a CPU-rendered image or to query which face a ray meets. The same code runs in [Studio](../studio/appearance.html) and in a [Fortran application without Qt](../getting-started/build-library.html#headless-rendering).

## Render a first scene

Run the [lighting example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_lighting.f90) from the checkout root. The Render examples create new files. Move earlier outputs before repeating a run.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-lighting
```

Open `build/lighting.png`. A 58 mm perspective lens looks toward an upright torus illuminated by a disk light and a [parametric sky](output.html#sample-the-environment). The program also saves `build/lighting.hdr`, which retains bright values beyond the display range.

<figure class="doc-figure" markdown="1">

![Orange torus standing on a blue reflective plane under a disk light](../../media/render/lighting.png)

<figcaption>The floor is a single quad. Its shadow and reflection vary across the face. The PNG uses an exposure of −1 stop.</figcaption>
</figure>

Change `finishes(2)%reflection` to zero before `model%build`. Save the original images elsewhere and rerun. The floor should still receive a shadow. For a second experiment restore the reflection and set `lamp%shadows = .false.` before `model%set_lights`.

## From geometry to pixels

| Stage | What to provide | What to check |
| --- | --- | --- |
| [Geometry and visibility](camera.html) | A Core surface, a volume, a quad or hex mesh, or a mix of prepared patches and faces. | Test a known ray before adding lights. Check the original parameters or cell identity. |
| [Camera](camera.html#project-a-point-and-recover-its-position) | A target, viewing direction, up vector and either a scale or a perspective lens. | Project a known point and check the depth and screen coordinates. |
| [Materials](materials.html) and [textures](textures.html) | Base color, optical properties and optional bindings to prepared images or fields. | Test one finish at a time. Keep image storage alive throughout sampling. |
| [Lights and shadows](lighting.html) | Light geometry, intensity and metres per model unit. | Include offscreen objects that can block light or appear in reflections. |
| [Sampling](performance.html) | Output dimensions, samples per pixel, bounce count, worker count and memory budget. | Inspect progress, convergence and unresolved rays. |
| [Image output](output.html) | Linear RGB and display settings for a PNG. | Keep an HDR copy to change the exposure without tracing again. |

## Choose how to draw

Use `renderer%render` for a complete still. For progress updates or cancellation, use `%begin`, `%advance` and `%handoff` on the same renderer. Both routes trace the indexed scene.

Use `raster%draw_grid` to draw a projected grid into a depth buffer. A `render_context` can borrow a scene for shadows and reflections. Studio uses this route for interactive views and can reuse depth for overlays. Use `raster%field` for [scalar results](field-visualization.html) on that same grid. For [cell picking](camera.html#pick-a-native-cell), query the geometry directly.

The [Render examples](../examples/index.html#render-programs) include a warped quad, a material comparison and a progressive render. The [Render benchmark](../benchmarks/render.html) separates index construction, ray queries and sampling.
