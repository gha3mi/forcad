title: Edit a Studio project from Fortran
category: Projects

Use the `studio` feature when you need project files, undo history, or a native Qt window.
The `forcad_studio` module exports five types. A `document` can operate without a window.
An `application` owns the native window and its `viewport`. A `target` identifies one object
or subfeature, and a `selection` stores ordered targets.

The [runnable Studio examples](../examples/index.html#studio-programs) show how to build a gallery project, save a meshed plate, edit a formula with Undo and Redo, and capture the native viewport. Each program runs independently.

## Create and save a plate

Run [example-document](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_document.f90) from the checkout root. The program builds a Core rectangle, extrudes it through the document, assigns a Render material and generates a mesh. No window opens.

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-document
```

Open `build/document.fcad` in Studio. The 20 × 40 × 5 mm solid has volume 4,000 mm³ and a 4 × 8 × 1 mesh of 32 cells. The [Base set](../studio/named-sets.html) contains 45 bottom nodes. The [Temperature field](../studio/display-fields.html) covers all 90 nodes. The original profile stays hidden. The example reopens the file and writes [a Core program](../studio/export-fortran.html) next to it.

Use the target returned by each edit. IDs can have gaps. `project%count(3)` gives the number
of live volumes. For a patch, record `stamp = project%revision(plate)` in an `integer(int64)`
from `iso_fortran_env`. Check `project%exists(plate, stamp)` before reusing a result computed
from that patch. Reacquire targets after loading a file or changing tabs.

| Task | Document methods |
|---|---|
| Start, load and save | `initialize`, `open`, `save`, `path`, `name`, `modified` |
| Exchange files | `import` for FCAD and IGES, `export` for a supported patch, multipatch or mesh, `export_fortran` for the whole project |
| Manage patches | `add`, `replace`, `duplicate`, `rename`, `remove`, `inspect`, `geometry`, `measure` |
| [Constrain a sketch](../studio/sketch-a-profile.html) | `sketch`, `sketch_data`, `sketch_edge` |
| Build from profiles | `extrude`, `revolve`, `sweep`, `loft`, `fillet`, `chamfer` |
| Fill boundaries or build a solid | `fill_surface`, `fill_volume`, [`radial`](../studio/build-from-data.html#build-a-radial-solid) |
| [Fit sampled data](../studio/build-from-data.html#fit-a-sample-grid) | `fit_bspline`, `fit_nurbs` |
| Transform or extract | `transform`, `pattern`, `split`, `extract`, `extract_edge`, `bezier` |
| Edit controls and knots | `control`, `set_control`, `insert_knots`, [`remove_knots`](../studio/remove-knot.html), `set_knots`, `reparameterize`, `reverse`, `refine` |
| Deform | `fit_lattice` and `deform` with a Core `lattice` fitted to the same unchanged controls |
| Manage a multipatch | `join`, `member_count`, `member`, `set_members`, `extend_face` |
| Inspect or edit interfaces | `connection_count`, `connection`, `add_connection`, `set_connection`, `disconnect`, `validate`, `continuity` |
| Define parameters | `add_parameter` creates a named input. `set_expression` edits its expression by ID and regenerates dependents. `dimension` and `dependencies` read the result. |
| Mesh | `generate_mesh`, `update_meshes`, `mesh_count`, `exists(mesh)`, `mesh_source(mesh)` for the source patch or multipatch |
| [Read solver data](#read-solver-inputs) | `visit_mesh`, `visit_geometry`, `visit_analysis`, `analysis` |
| [Named sets](../studio/named-sets.html) | `add_set`, `get_set`, `update_set`, `rename_set`, `remove_set`, `set_revision` |
| [Results](../studio/display-fields.html) | `add_field`, `get_field`, `update_field`, `rename_field`, `remove_field`, `probe_field`, `set_series`, `set_field_view`, `set_time` |
| Appearance | `set_visibility`, `set_material`, `assign_material`, `reset_material`, `set_texture`, `remove_texture`, `set_light`, `remove_light`, `set_environment` |
| History | `can_undo`, `undo`, `can_redo`, `redo` |

`inspect` returns parameter bounds. Distances use project units and `revolve` takes radians.
Use `geometry` for an independent Core curve, surface or volume. For a fit, pass one parameter row per measured point and one count per parameter direction. Keep U varying fastest. The optional `residual` gives the largest point error in model units.

For [shared controls](../studio/edit-shared-control.html), read `revision=` from `control` and pass it back to `set_control` so that a later edit cannot reuse a stale index. Use `connection` with `checked=` and `valid=` to read cached interface status. If the check is missing or stale, call `validate` before relying on the result.

Supply one sizing method to `generate_mesh`. Use `cell_counts=[4,8]` for 32 cells on a rectangular patch, `patch_cells(direction,member)` for a multipatch in member order, or `target_size` for a length in model units. Core `mesh%generate` takes sample counts, so the same rectangular grid uses `[5,9]`.

```fortran
call project%generate_mesh(plate, mesh=grid, target_size=5.0_rk)
```

Pass an existing mesh as the first argument to replace it. A successful change takes one Undo.

Use `set_material(item, value, name)` for a shared finish or omit `name` for
local properties. Assign an existing finish with `assign_material(item, name)`.
Use `reset_material(item)` to restore the default appearance.
All three methods also accept a `selection` of patches and multipatches.
`set_visibility` accepts a single target or a selection that can also include meshes.
A change to the whole selection takes one Undo.

Pass a Core `transform` or `pattern` for transformations and copies, and Render values for
appearance and lighting. Use `remove` for a mesh just as for other objects.
Read `%err` immediately after the operation that produced it.

## Share nodes and check cells

For a checked multipatch use `conforming=.true.` to share nodes across [explicit joins](../studio/mesh-a-multipatch.html).
Two joined curves can have different segment counts. On quads and hexes, exact counts stay literal by default. A target size starts with matching enabled.
Use `synchronize` to override the choice. Remeshing with the same method keeps the saved choice.
Read both arrays with `project%mesh_sizing(grid, requested, resolved)`. The first index selects U, V or W and the second selects the member.
The node IDs survive save, reopen and VTK export. Remeshing assigns new cell identities.

```fortran
call project%mesh_quality(grid, scanned, total, inverted, near_degenerate, &
    findings, cells, metrics, next_finding_offset, revision, offset=0, threshold=0.02_rk)
```

The offset counts cells already skipped. Add `scanned` to it for disjoint totals. Each page covers at most 8,192 cells and returns up to 16 details. A nonnegative `next_finding_offset` resumes omitted details within a page. Do not count the overlapping cells twice. Each column of `metrics` gives the scaled Jacobian and edge ratio of a finding. `cells` holds global one-based IDs. The corresponding `target` in `findings` gives the member and member-local cell. Retain the mesh revision with the result.

For nonoverlapping detail pages, pass `stop_on_full=.true.`, `patch_ids=ids` and `next_offset=next`.
The scan stops after 16 findings or at the end of the requested range. Each entry in `ids` identifies the original patch.
Continue with `offset=next` and `expected_revision=revision` until `next == total`. Use a separate variable for the new offset.
A changed mesh or a true result from the optional logical function `cancelled()` stops the call without publishing partial counts.
Check `project%err` before using any returned arrays.

## Inspect materials and lighting

Readbacks return copies and leave Undo and Redo unchanged. Check `project%err` after each operation. Names and IDs are parallel arrays. Deleting a definition can leave a gap in its IDs.

| Call | Result |
| --- | --- |
| `project%materials(names, ids)` | Shared material names and project IDs, including unassigned definitions. |
| `project%material(name, paint, id, channels, bindings)` | A Render `material` with resolved values. Each channel binding is a parameter ID or zero for a literal. RGB and opacity are stored as bytes. Metallic and roughness are stored as integer percentages. The returned opacity, metallic and roughness are fractions. |
| `project%material(item, paint, name, id, inherited, mixed)` | Effective finish. ID zero identifies a local or default finish. `inherited` identifies the default or a face using the volume finish. If members differ, request `mixed` to read the first member and inspect the others separately. |
| `project%rename_material(name, new_name)` | Rename a shared definition in one edit. All assignments retain their IDs. |
| `project%texture(name, mapping, source, pixels, field, anchor, channels, albedo)` | Render `texture_mapping`, source kind, pixel dimensions, field expression, anchor target and channel routing. Source is `none`, `image`, `field`, `baked` or `missing`. No file paths or pixels are returned. Rotation is in radians. UV scales are parametric and spatial tile lengths use model units. |
| `project%lights(names, ids, enabled)` | Project light identities and visibility. |
| `project%light(name, lamp, id, frame, world, fields, expressions)` | Editable Render `light`, frame index and evaluated placement. Positive frame IDs use named frames. World is zero. Camera-relative lights retain camera coordinates and frame −1. Expressions are paired with field names. |
| `project%environment(sky, image, pixels, fields, expressions)` | Render `environment` and active panorama ID and dimensions. Zero indicates the procedural sky. |
| `project%lighting(display)` | Project `render_settings`, including exposure in stops, highlight compression and output transfer. Capture jobs have separate settings. |

To override one volume face, call `face%face(3, solid%id, side)`, then `project%assign_material(face, name)`. Use a named finish for an override. Reversing U, V or W moves it with the physical face. `project%reset_material(face)` restores inheritance from the volume.

## Publish a linked design

Use `project%add(design, names, added)` to bring selected outputs of a Core `model` into an initialized Studio document in one Undo step. The example creates two sections and a loft. Only the sections are named in the input array. Studio retains their driving parameter.

```fortran
use forcad_core, only: model
use forcad_studio, only: document, selection, target
implicit none
type(document) :: project
type(model) :: design
type(selection) :: added
type(target) :: body

call project%initialize()
call project%set_units(model="mm")
call design%set_parameter("Rise", "5 mm")
call design%rectangle("Base", 20, 40)
call design%move("Top", "Base", [character(4) :: "0", "0", "Rise"])
call project%add(design, [character(4) :: "Base", "Top"], added)
if (.not. project%err%ok) error stop project%err%get_message()
call project%loft(added%items(), body, "Slab")
if (.not. project%err%ok) error stop project%err%get_message()
```

Choose distinct named curves, surfaces or volumes with the same model units as the project. The returned selection follows the requested order, even across ranks. Name collisions reject the whole operation. Upstream geometry omitted from the selection stays private. Studio owns a copy of the reachable definitions. Use **Model → Parameters** or `set_expression` on the document to change them. Changing `Rise` to 7 mm gives a volume of 5,600 mm³.

Sweep and Loft keep their links when all operands are whole linked patches in their native placement. A sweep records its attachment at the supplied point or the initial path start. A loft records its degree and matching option. Picking a subentity, supplying a new profile placement, loft axis maps or spacing, or a sweep reference vector produces independent geometry. The same rules apply to the canvas and Assistant construction commands. Check **Scene → Features** or call `project%feature` to see which outputs are linked.

A parameter edit checks affected multipatch joins before publishing the updated members. A failed join leaves the previous geometry and its Undo history intact. [Export Fortran](../studio/export-fortran.html) to regenerate the linked geometry with Core alone.

## Edit a parameter

Run [example-parametric-project](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_parametric_project.f90) to build a flange with eight washers. The program changes `Thickness` from 12 to 16 mm. It probes the seat of every washer after the edit, Undo and Redo, then updates the flange mesh.

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-parametric-project
```

Open `build/parametric-project.fcad` and choose **Model → Parameters**. Change `OuterRadius` from 80 to 90 mm. The linked `PitchRadius` increases from 64 to 74 mm, keeping the washer centers 16 mm from the rim.

## Work in a Qt window

The [application example](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_application.f90) opens the bundled `examples/studio/robot.fcad`, shows both geometry and meshes, and fits the view. You can run it without creating either project above.

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-application
```

The program captures `build/application.png` and opens the interactive viewport. Set `QT_QPA_PLATFORM=offscreen` before running to exit after the capture.

![Robotic arm with the hexahedral mesh visible on its base bearing](../../media/studio/application.png)

Call window and viewport methods on the Qt GUI thread. Studio can borrow a host
`QApplication`. Use one Studio application and open additional projects with `open`
or `new_project`. Use `activate_project` to switch tabs. When the host owns the event
loop, process Qt events in the host and call `studio%close()` before destroying Qt.

`type(document), pointer :: active` can borrow the active project with
`active => studio%document()`. Check `associated(active)` before editing.
Call `studio%refresh()` after direct edits. Release the pointer with `nullify(active)`
before switching tabs, replacing the project or closing the window. Keep owners alive
during use. Never deallocate the borrowed document.

Use `studio%view%camera()` to read the Render camera. `pick`, `pick_cell`, `pick_control`
and `region` use logical canvas pixels. Pass two columns to `region` for a box and three
or more for a lasso. Create targets with `patch`, `face`, `edge`, `vertex`, `control`, `multipatch`,
`shared_control`, `mesh` or `cell`. Whole-object edits require whole targets.
Use `replace`, `add`, `toggle`, `remove` and `clear` on a selection variable,
then pass it to `studio%view%select`. Read one target with `at(i)` or request
a separate array with `items()`. Use `move_to` to transfer ownership without copying.
The active view also
supports `set_sampling`, `set_camera`, `orbit`, `pan`, `zoom`, `capture` and progressive
`start_render` / `stop_render`. The Fortran `set_camera(fov=...)` argument takes a horizontal angle in **radians**, matching Render's `camera%field_of_view`. Studio's lens editor and the Assistant's `fov_degrees` use degrees.

The GUI and Assistant keep using the shared command registry, validation, approval and
history services. The Fortran objects are for trusted application code.

## Read solver inputs

| Task | Entry point |
| --- | --- |
| Read a mesh or spline during a callback | `project%visit_mesh` or `project%visit_geometry` |
| Publish an existing recording | `project%set_series` |
| Receive samples from a running producer | [`app%connect_results`](#follow-a-live-producer) |
| Let Studio request a new calculation after an edit | [`app%connect_simulation`](#register-a-simulation) |

Use `project%visit_mesh(grid,reader)` to read native points and connectivity without assembling another mesh. A conforming mesh calls the reader once with zero offsets. A disjoint mesh calls it once per part. Coordinates keep their native dimension. Connectivity is one-based and local to the part.

For the plate above, fill a preallocated nodal array in document order. The host supplies `temperature` and an `integer(int64)` variable named `revision`.

```fortran
call project%visit_mesh(grid, sample)
if (.not. project%err%ok) error stop project%err%get_message()
call project%update_field(grid, "Temperature", temperature, revision)
if (.not. project%err%ok) error stop project%err%get_message()
call project%set_field_view(grid, "Temperature", palette="viridis")
if (.not. project%err%ok) error stop project%err%get_message()
```

```fortran
subroutine sample(points, cells, node_offset, cell_offset, stamp)
    real(rk), intent(in) :: points(:,:)
    integer, intent(in) :: cells(:,:), node_offset, cell_offset
    integer(int64), intent(in) :: stamp

    revision = stamp
    temperature(node_offset+1:node_offset+size(points,1)) = 300.0_rk + 2.0_rk*points(:,3)
    ! Cell j has ID cell_offset+j and uses global nodes node_offset+cells(j,:).
end subroutine sample
```

Use all borrowed arrays only during their callback. Finish reading before editing the document. Copy just the rows your solver needs to retain.

For a new result call `project%add_field(grid,"U","node",displacement,"mm",revision)`. Pass `revision` whenever results can arrive after an edit. A different mesh with the same counts can still have different IDs. Reacquire its arrays before solving again.

For IGA, use `project%visit_geometry(item,reader)` to borrow a spline or validated multipatch. The reader receives `class(*), intent(in) :: owner` and `integer(int64), intent(in) :: revision`. Use `select type` to call the matching Core operations. Track `project%set_revision(item)` separately if the solver also consumes named sets. Recheck explicit IDs after remeshing.

Use `project%visit_analysis(item,reader)` to inspect the stored [Core analysis data](../core/analysis-fields.html) in place. The reader takes `type(analysis_data), intent(in) :: data` and `integer(int64), intent(in) :: revision`. It can call `data%visit_set` and `data%visit_field` or read the time axis. A source without analysis records supplies its numbering only.

For independent storage, `project%analysis(item,data,revision)` includes the full catalog and history. Pass `fields=["T"]` for one current field or `fields=[character(1) ::]` for numbering alone. Both selections omit sets and history. Studio uses shared coefficient numbering on splines. Convert displacement to model units before displaying it.

To install a [Core recording](../core/time-series.html), start with `project%analysis(item,data,revision,snapshot=.true.)`, add or update the fields, and append the samples. Call `project%set_series(item,data,revision)` once. It consumes the recording on success as one undoable edit. Preserve the existing locations, units and component counts. Replace the complete series to edit recorded fields.

## Follow a live producer

Use `app%connect_results` when an external process or queue already produces samples. Start with a displayed field and a current mesh or spline revision. In the host program, connect a module procedure before entering the Qt event loop.

```fortran
call app%connect_results(grid,read_results,revision,capacity=120,interval=50,stride=2)
if (.not. app%err%ok) error stop app%err%get_message()
call app%run()
```

The callback has the following signature. The host supplies `poll`, which reads a ready sample from its own solver or queue.

```fortran
subroutine read_results(fields,time,available,finished)
    use forcad_core, only: analysis_data, rk
    type(analysis_data), intent(inout) :: fields
    real(rk), intent(out) :: time
    logical, intent(out) :: available,finished

    call poll(fields,time,available,finished)
end subroutine
```

The reader runs on a worker with private current field values and owner numbering. Read any needed sets before connecting. The worker records selected times independently of how often the GUI displays a sample. Keep the callback and its data alive until disconnection. Return promptly, use thread-safe solver access and keep all Qt and document calls on the GUI thread. Update the supplied fields in place. Set `available` only for complete samples with increasing finite times. Set `finished` to end the connection, optionally with a final sample.

Here the worker polls at 50 ms intervals and retains up to 120 samples, starting with the first and recording every second sample. Omitting `capacity` gives a display-only stream. **Follow** controls presentation independently of recording. On completion or `app%disconnect_results()`, the retained history replaces the previous recording in one edit. Use `discard=.true.` to stop without installing it. A changed source, invalid sample or closed workspace discards unfinished work.

## Register a simulation

The host connects a [Core simulation](../core/simulation.html) to the active project. Choose a mesh for FEM or a patch or validated multipatch for IGA. Keep callbacks and their host state alive until disconnection.

```fortran
call solver%connect(start, read_sample)
if (.not. solver%err%ok) error stop solver%err%get_message()
call app%connect_simulation(item, solver, prepare, policy="manual", capacity=41)
if (.not. app%err%ok) error stop app%err%get_message()
call app%simulation("run")
if (.not. app%err%ok) error stop app%err%get_message()
```

Registration transfers an idle connection to Studio. The host can register one solver or one live reader at a time. Registration alone does not start a run.

The optional `prepare(project,item,inputs)` runs before each solve on the document thread. It takes a `document` with the `target` attribute and an `analysis_data` buffer, both with `intent(inout)` and a `target` with `intent(in)` for the middle argument. Use [read-only visitors](#read-solver-inputs) to prepare just the data the solver needs. Define fields in `inputs` when you need a specific result layout. Keep preparation short and make no document edits. The worker calls `start` and `read_sample` on a private buffer. Keep callbacks bounded so cancellation can complete between calls.

| Optional argument | Meaning |
| --- | --- |
| `policy` | `"manual"` by default, `"automatic"` or `"deferred"`. Use `"project"` to opt into the saved choice. |
| `capacity` | Positive maximum number of retained samples. The default of one keeps the latest result. |
| `dependencies` | Array of additional `target` objects whose changes invalidate this run. |
| `allow_assistant` | Explicitly permit Assistant control of this connection, subject to Studio approvals. Off by default. |

Use `app%simulation_status()` to monitor the run. When a fresh run reaches `"Current"`, call `app%simulation("accept")` once to store its samples as one edit. Check `app%err`. The status can remain `"Current"` after acceptance. Track successful acceptance separately.

Use `app%simulation("stop")` to cancel or `app%simulation("invalidate")` when host inputs such as loads change. End the connection with `app%disconnect_simulation()`. See the [interactive workflow](../studio/simulation.html).
