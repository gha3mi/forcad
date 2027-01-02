title: Record and sample a time series
category: Meshing

Use one synchronized timeline per mesh, patch or multipatch. Keep the same numbering, field locations, components and units throughout. For an [existing nodal field](analysis-fields.html#use-a-mesh-in-memory) `T` and a prescribed spatial distribution `initial`, record three nonuniform samples in seconds.

```fortran
real(rk), allocatable :: values(:,:), times(:), temperatures(:)
type(diagnostic) :: issue

call data%update_field("T",initial)
if (.not. data%err%ok) error stop data%err%get_message()
call data%append_step(0.0_rk,fields=["T"])
if (.not. data%err%ok) error stop data%err%get_message()
call data%update_field("T",initial+10.0_rk)
if (.not. data%err%ok) error stop data%err%get_message()
call data%append_step(0.5_rk)
if (.not. data%err%ok) error stop data%err%get_message()
call data%update_field("T",initial+40.0_rk)
if (.not. data%err%ok) error stop data%err%get_message()
call data%append_step(2.0_rk)
if (.not. data%err%ok) error stop data%err%get_message()
call data%get_field("T",values,time=1.0_rk,interpolate=.true.)
if (.not. data%err%ok) error stop data%err%get_message()
call data%history("T",1,times,temperatures,component=1,err=issue)
if (.not. issue%ok) error stop issue%get_message()
```

The example interpolates to `initial + 20`. Without interpolation, the sample at 0.5 s is held. Extrapolation is rejected. Times must be finite and strictly increasing. Omit `fields` on the first append to track every field. Fields outside the list stay static. To retain only the latest *n* samples, supply `capacity=n` on the first append.

## Seek and reuse storage

- `step_count()`, `step_time(i)` and `step_index(t)` use chronological, one-based indices. A time outside the interval returns index zero.
- `select_step(i)` and `set_time(t,interpolate)` update the current values. For independent evaluation, start with an empty `analysis_data` and call `data%read_step(frame,step=i)`. The first seek initializes the numbering and static values. Later seeks reuse the arrays. Check `frame%err` before reading. An existing destination must contain all recorded fields.
- `get_field` accepts one of `step` and `time`, plus an optional `row`. Use `history` for one entity over inclusive `first` and `last` steps. Pass an allocatable vector for each of the times and values, and a `diagnostic` for `err`.
- `series_range(id,component,lo,hi,err)` covers recorded samples. For component zero, the norm is taken after interpolating vector components when querying a time. A norm between samples can be smaller than either recorded norm.
- `clear_steps()` keeps current values. To append to an indexed recording, first use `materialize(issue)` and check its diagnostic. This loads the entire series.

To inspect the samples in Studio, [publish the series](../api/document.html#read-solver-inputs) and [play the recording](../studio/playback.html).
