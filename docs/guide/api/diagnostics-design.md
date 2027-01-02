title: Parametric design and export diagnostics

Inspect the driver, feature or export destination named in the diagnostic. See also [ForCAD diagnostic codes](diagnostics.html).

## Parametric models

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
    use forcad_core, only: model, rk
    implicit none(type, external)
    type(model) :: design
    real(rk) :: length

    call design%set_parameter("Width", "20 mm")
    call design%set_parameter("Length", "2 * Width")
    if (design%err%has_error()) error stop design%message()

    call design%set_parameter("Width", "Length / 2")
    if (design%err%get_code() /= 1620) error stop "Expected a cycle"
    print "(a)", design%message()
    print "(a)", trim(design%err%get_suggestion())
    call design%err%reset()

    call design%set_value("Width", 25.0_rk)
    call design%parameter("Length", length)
    if (design%err%has_error()) error stop design%message()
    print "(f5.1)", length
end program retry_a_dimension
```

## File export

Pass `err=issue` to `export_parameters` or `topology%export_vtk` to catch export failures. The VTK writer validates metadata before opening the destination. For a trivariate volume, extract the required boundary surfaces before writing IGES.

| Code | Cause | Correction |
| --- | --- | --- |
| 1701–1704 | Missing samples, filename or write failure | Generate the samples and check the destination and available space. |
| 1705–1708 | VTK size, encoding or connectivity | Choose ASCII or binary and use supported cells with one-based node IDs. |
| 1709–1710 | VTK field layout | Supply one row per point or cell and one name per field. |
| 1711 | Binary representation unavailable | Select ASCII output. |
| 1750–1755 | Combined visualization data | Check member samples, coordinate dimensions, cell orders and combined size. |
