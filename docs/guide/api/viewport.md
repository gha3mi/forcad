title: Control the Studio viewport
category: Reference

An [application](../../type/application.html) owns its viewport. Obtain it from
`app%view` after initialization. Refresh the application after document
edits. Query the current tab each time you switch projects. View changes
leave the geometry and its Undo history alone.

## Read and restore settings

Use a getter and its matching setter for each group. Omitted values remain
unchanged. Check `view%err%ok` before issuing another command.

| Methods | Meaning |
| --- | --- |
| `navigation` and `set_navigation` | Camera angles in radians, zoom factor and pan in logical pixels. Use `fit()` for the normal fit or `fit(around_panels=.true.)` to account for panels. |
| `options` and `set_options` | Names and numeric values from View options. Colors are packed 24-bit sRGB. Mesh color −1 selects automatic contrast. Invalid names, duplicate keys and out-of-range values reject the whole group. |
| `sampling` and `set_sampling` | Requested spacing and tolerance in pixels, sample counts, adaptive sampling, Auto FPS and its target. `samples()` reports the effective count. Pass `refinement_mib=256` for a 256 MiB adaptive grid budget, or zero for automatic sizing. Available memory can reduce the effective point limit. `sampling(nurbs=enabled)` reports the Direct NURBS request. Change it with `set_nurbs`. |
| `layers()` and `set_layers` | Geometry, meshes, rendering and control points, in that order. |
| `guides` and `set_guides` | Wireframe, edges, face grid, control net, parameter lines, physical knot lines, grid, basis legend, derivative plot and probe guide. |
| `interaction` and `set_interaction` | Plane 1, 2 or 3 for XY, XZ or YZ, grid spacing, snap mode, drag constraint and World or working reference. Normal to grid uses the working reference. |
| `parameter_view` and `set_parameter_view` | Domain zoom, pan, angles in degrees, knot axis and fixed volume axis. Direction 1 is U, 2 is V and 3 is W. Fixing V leaves U and W on the section. |
| `probe` and `set_probe` | One normalized coordinate per parameter direction. Keep the same U, V, W order when changing the fixed axis. |

Use `sampling(rendered_samples=n,raster_step=step,nurbs_state=state)` to
inspect the most recent raster frame and the current exact-pick index. A
step of 1 means full resolution. `state` is an allocatable string. It is
`off` when direct queries are disabled, `inactive` for hidden geometry or
wireframe, `pending` during preparation, `ready` for a current index or
`unavailable` after a preparation error. An unresolved query is never a
confirmed miss. The Assistant reports these as `rendered_samples_per_pixel`,
`raster_step` and `nurbs_state` in `inspect_view`.

Set `refinement_mib` to a positive per-view ceiling in MiB or zero for
automatic budgeting. Available memory can further reduce the budget.
Read `refinement_mib` and `refinement_point_limit` with `sampling` to compare
the request and the current display limit.

For a temporary change, keep just the values you need. A settings restore
does not copy render buffers, callback state or timers.

```fortran
character(:), allocatable :: keys(:)
real(rk), allocatable :: saved(:)
call app%view%options(keys,saved)
call app%view%set_options([character(12)::'mesh_color','snap_px'],[-1.0_rk,8.0_rk])
! Inspect the scene, then restore the saved group.
call app%view%set_options(keys,saved)
```

## Inspect volume cells

Use `set_mesh_view(mode='layer',axis=2,layer=3)` to show the third V layer
of a visible volume mesh. For a plane use `section='grid'` with a signed
`distance` in model units or a fractional location given by `percent`.
An explicit `point` and `normal` define a fixed plane. Use `section='face'`
for the selected plane face. To switch sides without moving the cut, set
only `positive`. Read the resulting plane with `mesh_view`. Turn off the cut
with `section='off'`. See [mesh and section controls](../studio/controls.html).

Use logical pixel coordinates on the full canvas. Wait for `settled()`,
then call `pick` for geometry, `pick_cell` for cells or `pick_control` for
controls. Recheck identities after regeneration. A hex hit face identifies
the cell boundary, independently of any CAD face. The [Render API](../render/camera.html)
describes the camera and geometric ray queries.

## Display and probe a result

Choose a field already attached to a mesh, patch or multipatch. Here `grid`
is a mesh target with a nodal temperature and a displacement vector. The
displacement changes only the display. `pick_cell` still reports the source
cell. Use `rk` from `forcad_core` for `x`, `y` and `value`.

```fortran
call app%view%set_field_view(grid, 'Temperature', palette='viridis', &
    deformation='Displacement', scale=10.0_rk)
if (.not. app%view%err%ok) error stop app%view%err%get_message()
call app%view%draw()
! After the viewport has settled, probe in logical canvas pixels.
call app%view%probe_field(x, y, value, hit)
if (hit) print *, value
```

- A scalar defaults to component 1. For a vector, use `component=0` for
  magnitude or a one-based component number. The default is magnitude.
- Omit both scale limits for the displayed range, or give increasing
  `lower` and `upper` values. [Color clipping](../render/field-visualization.html)
  leaves probe values unchanged.
- For an IGA result pass the patch or multipatch target and use `mesh=grid`
  to identify an existing discretization. Coefficients are evaluated at its
  nodes and element results at cell centers. The probe samples this
  displayed field, including on section cuts.
- Query `field_view(name=name, units=units, automatic=automatic)` with
  allocatable strings and a logical flag. A missing or stale field returns
  an empty name. Use `set_field_view(grid, '')` to clear the display.

## Navigate a recorded field

```fortran
call app%view%set_field_view(grid, 'Temperature', global_range=.true.)
call app%view%set_step(1)
call app%view%play(speed=0.5_rk, loop=.true., interpolate=.true.)
! During the Qt event loop, query the playhead or pause and seek.
call app%view%playback(step=i, time=t, steps=n, playing=active)
call app%view%pause()
call app%view%set_time(0.25_rk)
```

Steps are one-based. Time is in seconds and speed is a positive multiplier.
A seek pauses playback. The physical clock can skip late presentations.
Use `set_step` for deterministic frame-by-frame export. Playback changes the
display and its probes without creating edits or altering the source mesh.
For [live data](document.html#follow-a-live-producer), use
`follow_results(.false.)` to hold the display and `follow_results(.true.)`
to resume. Query `playback(live=connected)` and check `view%err` for asynchronous errors.

## Plan a CPU render

Enable Geometry and Render in shaded mode. With `render_settings` and
`frame_plan` from `forcad_render`, configure a sequence without writing files.

```fortran
type(render_settings) :: settings
type(frame_plan) :: orbit
integer(int64) :: bytes

settings = render_settings(samples=8,bounces=1)
orbit = frame_plan(frames=120,numerator=30000,denominator=1001, &
    rotation=2*acos(-1.0_rk),include_endpoint=.false., &
    axis=[0.0_rk,0.0_rk,1.0_rk],pivot=[1.0_rk,0.0_rk,0.0_rk])
call app%view%set_output(settings,orbit,bytes,filter=2)
if (.not.app%view%err%ok) error stop app%view%err%get_message()
call app%view%start_render(settings,orbit,'frames',filter=2)
```

Import `int64` from `iso_fortran_env` and `rk` from `forcad_core`.
Choose an existing parent directory. Studio reserves a fresh child for
each sequence. The byte estimate includes frame storage and an allowance
for metadata. Check free disk space separately. For a still, omit the plan
and folder. The filter is 0 for raw, 1 for spatial or 2 for temporal.
Temporal reconstruction needs a sequence. Its first frame has no history.
Filtering and frame output require a zero time limit. Apertures need perspective.

The plan rotates around the given World axis through the pivot. Use
`translation` for the total World displacement in model units. Rotation
uses radians. `include_endpoint=.false.` avoids duplicating the first
frame of a full turn. Studio uses the same absolute pose as
`frame_plan%camera_at` for each frame.

Use `output(filter=requested,applied_filter=actual)` with allocatable
strings to inspect the requested reconstruction and the current image.
A temporal request uses spatial filtering on the first frame and when
history is unavailable. Before reconstruction the image is raw.
Use `render_state()` for progress, `pause_render` and `resume_render` for
a running sequence, and `stop_render` before configuring a new job.
A completed frame has a CSV record beside its HDR image. Cancellation
leaves completed frames in place and releases empty reservations. See [camera controls](../studio/controls.html)
and [material and light settings](../studio/appearance.html).

For an [Assistant](../assistant/review-edits.html) export, first configure
the camera and output. Send `export_file` a new project-relative directory
such as `orbit.frames` with integer `frames` and `fps`, `rotation_degrees`
and optionally `filter` set to `raw`, `spatial` or `temporal`. For a
fractional rate give `fps` as the numerator and add `fps_denominator`.
Read the resulting frames per second in `camera.effective_fps`.
Supply `axis` and `pivot` together to override camera up and target.
Optional `translation` and `include_endpoint` work as in the Fortran plan.
Pass motion fields alone to `set_camera` for configuration without writing.
Only `export_file` starts the sequence. Poll `inspect_view` for
`camera.trace_state`, `camera.trace_filter` and `camera.applied_filter`.
Use `set_camera` with a single `trace` action of `pause`, `resume` or `stop`.
