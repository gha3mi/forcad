title: Connect an external solver
category: Meshing

Import `simulation` from `forcad_core` to drive a host solver without Qt. The solver owns its equations and workspace. ForCAD passes the same initialized `analysis_data` to each callback.

## Check the connection

Run the [rod example](https://github.com/gha3mi/forcad/blob/main/examples/core/example_solver_interface.f90) from the checkout root.

```sh
pixi run -e gnu fpm run --features example-core,release --example example-solver-interface
```

The host prescribes a linear temperature profile along a rod. Expect 300 K and 400 K at the ends and 350 K at the middle node.

## Drive a run

Start with a populated mesh or spline named `owner` and two host procedures. Use [the owner's numbering](analysis-fields.html#choose-a-numbering) throughout the run.

```fortran
type(simulation) :: solver
type(analysis_data) :: data
real(rk) :: time, progress
logical :: available, finished

call owner%analysis(data)
if (.not. data%err%ok) error stop data%err%get_message()
call solver%connect(start, read_sample)
if (.not. solver%err%ok) error stop solver%err%get_message()
call solver%update(data)
if (.not. solver%err%ok) error stop solver%err%get_message()
do while (solver%running())
    call solver%poll(data, time, available, finished, progress)
    if (.not. solver%err%ok) error stop solver%err%get_message()
    if (available) then
        call data%append_step(time)
        if (.not. data%err%ok) error stop data%err%get_message()
    end if
end do
call solver%disconnect()
```

- `start(fields)` runs once per update. It can define output fields. Both callbacks take `type(analysis_data), intent(inout) :: fields` and report errors through `fields%err`.
- `read_sample(fields,time,available,finished,progress)` fills existing fields and sets all four outputs. The two reals use `rk`. Supply progress between zero and one or −1 for unknown duration. Set the logical `available` only for complete samples with strictly increasing finite times in seconds. A single static result can set both logicals true.
- The loop [records each sample](time-series.html), including one returned together with `finished`. To display just the latest result, consume the current fields instead of calling `append_step`. For a producer that can be idle, poll only when the host is ready.

## Stop or transfer a connection

Pass optional no-argument procedures as `cancel=` and `release=` in `connect`. Before replacing solver inputs, use `solver%cancel()` to end an active run while keeping the connection. Call `solver%disconnect()` to end the connection and release resources. Keep callbacks alive until then. Use `move_to` to transfer an idle connection to a disconnected owner. To run under Qt, [register the connection in Studio](../api/document.html#register-a-simulation).
