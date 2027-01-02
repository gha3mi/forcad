title: Progressive rendering and image output

Trace a [scene](camera.html) into a linear RGB image, then choose the exposure for display. Reuse the radiance for multiple exports. For the corresponding controls in Studio see [Trace a still image](../studio/output.html#trace-a-still-image).

## Trace a still image

Run the [progressive example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_progressive.f90) to render a hollow tube. The program cancels a first view after one packet, rotates the camera and starts a fresh job.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-progressive
```

<figure class="doc-figure" markdown="1">

![A hollow bronze-colored tube seen from above with light bouncing inside the bore](../../media/render/progressive.png)

<figcaption>After eight progress updates the renderer transfers the image buffers to the caller. The program saves <code>build/progressive.hdr</code> and <code>build/progressive.png</code>.</figcaption>
</figure>

Move both output files and increase `samples` from 8 to 16. The job reports 16 updates in steps of 6.25 percentage points. Compare the noise inside the bore.

For a single uninterrupted call, keep the camera rotation and replace the second `%begin` through the handoff check with the following code.

```fortran
call job%render(model, lens, output, settings, &
                width, height, budget, threads=1, ok=ok, diagnostic=issue)
if (.not. ok) error stop issue%get_message()
```

For progress, scheduling or cancellation, keep the example’s packet loop. The `renderer` borrows the scene for each call and waits for workers to finish before returning.

1. Start with `job%begin(model, lens, settings, width, height, budget, ok, issue)`. Supply a [byte budget](performance.html#budget-memory) as `integer(int64)`.
2. While the job is active, call `job%advance(model, packet, threads, elapsed, ok, issue)`. Each call processes up to `packet` pixels in one pass. Pass elapsed wall time in seconds. Use the same scene instance and supply the same `images=` array for textured draws.
3. After each packet, check `ok` and the diagnostic. Use `job%progress()` as a fraction and `job%image%ready_rows()` for publishable rows. `job%image%is_estimating()` marks a pilot pass.
4. To pause, set `job%paused` and stop submitting packets until resumed. On cancellation call `job%cancel()` and leave the loop immediately. Begin a fresh job after editing the scene or images.
5. When `job%is_finished()` is true, use `job%handoff(output, ok, issue)` once. It moves the image buffers into `output`. The renderer can then start a new job.

## Check the result

Check `output%is_complete()` before using a frame as a reference. A time limit can end a job mid-pass. `output%passes` counts retained full passes and `output%samples_taken` includes the pilot work. For a noise estimate use `output%error` with [error-based sampling](performance.html#set-a-stopping-rule).

| Signal | Interpretation and action |
| --- | --- |
| `output%unsupported` | At least one boundary or CAD intersection was uncertain. Inspect the warning from the affected packet. |
| Warning 2475 | A transmissive boundary was ambiguous. Check for open, overlapping or nested shells. |
| Warning 2476 or positive `output%unresolved` | The direct solver could not decide a ray, possibly a shadow ray. Check singularities and coincident surfaces. |
| Error 2472 | Image buffers or CAD worker scratch exceed the budget. Recheck dimensions and worker count. |
| Error 2482 during `%advance` | The job is stale, paused, cancelled or has an invalid worker count. Check scene identity and revision before restarting. |

For a one-based pixel, `output%sample_target(x,y)` gives its planned retained count after the pilot. `output%uncertainty(x,y)` estimates the RMS standard error. It returns zero outside the image, without variance storage or with fewer than two retained samples. Check those conditions before interpreting zero as convergence.

## Save both formats

`output%rgb` is a `real(real32)` array shaped (3, width, height) at the final scaled dimensions. Keep its values linear until display. In the example, declare `type(render_settings) :: display` and replace the save step with the following. Choose fresh paths in a writable directory.

```fortran
call output%save("tube.hdr", ok, issue)
if (.not. ok) error stop issue%get_message()
display = render_settings(exposure=-1.0_dp, compression=0.5_dp)
call output%save("tube.png", ok, issue, display=display)
if (.not. ok) error stop issue%get_message()
```

The HDR file uses Radiance RGBE. PNG applies the supplied display transform one row at a time. To export a separate linear array such as a reconstruction, call `output%write_hdr(path, pixels, ok, issue)`.

## Transparent PNG

Set `settings%transparent_background = .true.` before starting the render. Camera rays that miss the model contribute zero coverage. The environment still lights the model and appears in reflections. The renderer allocates an extra four bytes per pixel for `output%alpha` and accumulates premultiplied linear color in `output%rgb`. Saving to PNG converts this to straight RGBA. RGBE has no alpha channel.

The [logo example](https://github.com/gha3mi/forcad/blob/main/examples/studio/forcad_logo.f90) writes horizontal and square PNGs alongside their editable Studio projects in `build/`. Both layouts use the same letter outlines. The square version scales each row uniformly and centers the lettering on a transparent canvas.

```sh
pixi run -e gnu fpm run --features example-studio,release --example forcad_logo
```

In Studio, change `Height`, `Depth` or `Gap` to adjust the lettering. The gap separates the two groups horizontally or the rows vertically. Hide the C control net to see the machined surface. Change `MeshPitch` and update the mesh to adjust the A.

Each project embeds the generated lighting environment, four area lights and the brushed titanium texture. The PNG renderer adds rounded grooves along the exposed edges of the A mesh. This leaves the editable hexahedra unchanged. To regenerate the PNGs, adjust the dimensions at the top of the example and move existing outputs before rerunning it.

## Detach textures for a worker

If the application must edit the source textures during a job, first give the worker a stable copy. A `texture_transfer` copies only referenced images and their filtered levels. Set `stage%remaining` to the byte budget. Call `stage%advance(model, images, ok)` once and repeat while `ok` and `stage%pending()`. The optional `packet_bytes=` controls work per call, with one row as the minimum. Keep the scene and source textures fixed until transfer completes. Move `stage%images` to the worker before starting its render.

## Reuse a scene across frames

Camera motion can reuse the world-space visibility index. Recompute the prepared lights for the new camera. For a rigid object, apply `plan%face_at(original, frame, moved, ok)` to the original quads and [refit the index](performance.html#reuse-work-after-an-edit). Using an absolute transform prevents drift.

A `frame_plan` uses zero-based frame indices, a frame rate of `numerator / denominator`, a translation and a signed rotation in radians about an axis through a pivot. Use `plan%seconds(frame)` and `plan%pose(frame, matrix, shift, ok)` for absolute time and pose. Set `include_endpoint=.false.` for a loop without a duplicate endpoint.

For ordinary camera changes, obtain each camera with `plan%camera_at(base, frame, lens, ok)` and start a render as above. If you manage source revisions yourself, set `job%base`, `%motion`, `%frame`, `%revision` and `%stamp` and call `job%begin_frame(settings, width, height, budget, revision, stamp, ok)`. This lower-level route prepares `job%camera` and `job%image`. Supply the camera, scene and visibility index through a `render_context` and advance `job%image` directly. Check `job%is_current(revision, stamp)` and the pause flag before each packet and before publishing.

### Reconstruct an image

Enable `guides=.true.` before tracing. Once the image is complete, call `output%reconstruct(lens, filtered, ok)` with an allocatable rank-three real32 array. The operation filters into separate storage and preserves the raw samples.

To reuse the previous raw image, pass `previous=`, `prior_camera=` and `same_scene=.true.` only when geometry, materials and lighting are unchanged. Supply `used_history=` to check whether the prior frame qualified. Each pixel still undergoes surface and visibility checks.

## Sample the environment

The [Studio environment](../studio/appearance.html#light-the-model-with-a-sky) uses world directions. The positive Z axis points up. This example compares the visible sky, the diffuse contribution and a reflection at 40% roughness. All three return linear RGB before exposure.

```fortran
program sample_sky
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_render, only: scene, environment
    implicit none(type, external)
    type(environment) :: sky
    type(scene), target :: model
    real(dp), parameter :: up(3) = [0.0_dp,0.0_dp,1.0_dp]
    logical :: ok

    sky%enabled = .true.
    sky%background = .true.
    sky%diffuse = .true.
    sky%specular = .true.
    sky%horizon = [0.7_dp,0.8_dp,1.0_dp]
    sky%zenith = [0.1_dp,0.3_dp,1.5_dp]
    sky%ground = 0.1_dp
    call model%set_environment(sky, ok)
    if (.not. ok) error stop "Invalid sky"
    print *, model%sky%sky(up)
    print *, model%sky%irradiance(up)
    print *, model%sky%reflection(up, 0.4_dp)
end program sample_sky
```

Supply unit vectors. The diffuse lookup returns irradiance divided by π. The reflection lookup takes the reflected viewing direction and roughness from 0 to 1. The lookups always return the field. The independent switches control which parts appear in the rendered image. Set `grid%environment => model%sky` in [the lighting example](lighting.html#illuminate-a-surface-with-multiple-lights) and keep the cache alive while shading.

To use a latitude–longitude [Radiance RGBE](https://radsite.lbl.gov/radiance/refer/Notes/picture_format.html) image, add these imports and declarations to the example.

```fortran
use iso_fortran_env, only: real32, int64
use forcad_render, only: image
! Place these declarations after implicit none.
type(image) :: panorama
real(real32), allocatable :: pixels(:,:,:)
character(:), allocatable :: error
```

Replace the call to `%set_environment` with

```fortran
call panorama%read_hdr("scene.hdr", pixels, error)
if (len(error) > 0) error stop error
call model%set_environment(sky, ok, pixels, revision=1_int64)
```

The array has shape `(3, width, height)` in linear RGB. North is at the top. The central meridian is +X and longitude increases toward +Y. Use a unique revision for each image, including edits to the same array. Keep that revision when changing intensity or rotation to reuse filtered levels. Omitting it rebuilds the filters on every call. Pass an optional `integer(int64)` byte budget with `max_work_bytes=`. The filter starts at source resolution and can skip the largest levels to fit. The project keeps the original pixels.

## Redisplay a bright surface

With `hdr=.true.`, `%draw_grid` accepts scene-linear `colors` instead of 0–255 display codes. A linear intensity of 1 represents reference white. Values above 1 survive texture filtering, blending and antialiasing. When using `lighting=`, use `call lighting%set_display(display)` to copy the display controls and supply the material base color in sRGB as usual.

This example recovers a highlight by lowering exposure three stops. Only the display conversion runs a second time.

```fortran
program redisplay
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use forcad_render, only: raster, render_settings, transfer_linear
    implicit none(type, external)
    type(raster) :: buffer, work
    type(render_settings) :: light
    real(real64) :: grid(3,4), colors(3,4)
    integer(int32) :: pixel(1)

    grid(1,:) = [0,1,0,1]
    grid(2,:) = [0,0,1,1]
    grid(3,:) = 0
    colors = spread([4,2,1], dim=2, ncopies=4)
    light = render_settings(hdr=.true., transfer=transfer_linear)
    call buffer%initialize(1, 1, display=light)
    call buffer%draw_grid(grid, 2, colors=colors)
    allocate(work%pixels(1,1))
    call buffer%resolve_row(1, pixel, linear=work%pixels(:,1))
    print "(z6.6)", ibits(pixel(1), 0, 24)  ! FFFFFF
    light%exposure = -3
    call buffer%display_row(work%pixels(:,1), light, pixel)
    print "(z6.6)", ibits(pixel(1), 0, 24)  ! 804020
end program redisplay
```

For linear RGB channel \(L\), white balance gain \(g\), exposure \(e\) in stops and compression \(c\), the display input is \(x = Lg2^e\). The display maps \(x/(1+cx)\) into the unit interval, then applies `transfer_srgb` or `transfer_linear`. Use `buffer%display_input` for the exposed values and `buffer%display_color` for unrounded output codes. Rebuild the saved rows when the scene, camera or light source changes.
