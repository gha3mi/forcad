title: Parametric models in Fortran
category: Projects

Build an ordered feature graph and inspect how a parameter affects its outputs. See also [Public Fortran API](../api/operations.html).

## Parametric models and feature inspection

Use a `model` to keep relationships between named features. Setters accept
default integers, `real(rk)` values and character expressions. A successful
edit rebuilds dependent features. A rejected edit preserves the last valid
revision. Read `design%message()` before resetting `design%err`.

```fortran
program inspect_loft
    use forcad_core, only: model, feature
    implicit none(type, external)
    type(model) :: design
    type(feature) :: recipe

    call design%set_parameter("Radius", "2 mm")
    call design%circle("A", "Radius")
    call design%move("B", "A", [0, 0, 2])
    call design%loft("Wall", ["A", "B", "A"], degree=1, match=.false.)
    if (.not. design%err%ok) error stop design%message()

    call design%feature(design%id("Wall"), recipe)
    print *, recipe%operation(), recipe%sources()  ! loft, 2 3 2
end program inspect_loft
```

A `feature` is an independent snapshot. Its `%sources()` preserves repeated
operands in construction order. Use `design%dependencies(name,inputs=ids)`
for unique dependencies including parameters and frames. The first source
is `%source()`, or zero when absent. Check `%frame_id()` separately. An
invalid or retired ID yields an empty operation. Index inputs from one
through `%input_count()`. Use `%has_expression(i)` to choose between
`%input_expression(i)` and `%input_value(i)`.

Read normalized point coordinates with `%parameters()`, joins with
`%connections()`, and sketch constraints with
`%sketch_data(dimension,closed,constraints)`. Check `%has_pattern()` before
reading `%pattern()`. A detached feature reports `%is_detached()`. Request
its geometry explicitly with `call design%feature(id,recipe,snapshot)`,
where `snapshot` is a `class(*), allocatable` variable.

Model lofts match sections by default. Model fills default to both matching
and orientation. Set `match=` and `orient=` independently for a fill. A sweep
uses `fixed_orientation` unless you request `transport=minimum_twist` and
supply `tolerance=` in model units. Inspect the settings with `%matches()`,
`%orients()` and `%transport()`.

Use `response('Tip',coordinate=3)` for the world Z coordinate in a design
study. Add `vertex=` for a local sketch coordinate. Set `quadrature_order=`
for a fixed order per span when measuring lengths, areas or volumes.
By default these measurements use degree plus one Gauss points in each
direction, with a minimum of 12 where control weights vary. This resolves
the rational 120° arcs of the [annulus reference](../benchmarks/index.html#geometry-and-analysis-references)
to better than 10⁻¹² relative error without increasing the order in linear
extrusions. For other geometries, compare increasing orders to check
convergence. Basis integration for analysis keeps its own quadrature rule.

### Standalone expressions

Bind each name once per batch. A repeated name returns the same one-based
slot. An invalid name returns zero. Each compilation replaces the current
formula and reuses the bindings. The scale is metres per model length unit.

```fortran
program evaluate_dimension
    use forcad_core, only: expression, quantity, rk
    implicit none(type, external)
    type(expression) :: formula
    type(quantity) :: values(1), result
    integer :: slot
    integer, allocatable :: references(:)
    character(:), allocatable :: error

    call formula%bind("Width", slot)
    values(slot) = quantity(20.0_rk, [1, 0])
    call formula%compile("2 * Width + 5 mm", formula%length_scale("mm"), references, error)
    if (len(error) > 0) error stop error
    call formula%evaluate(values, result, error)
    if (len(error) > 0) error stop error
    print *, result%value, result%powers  ! 45 mm, length exponent 1, angle exponent 0
end program evaluate_dimension
```

Read the available functions with `formula%functions()`. To rewrite bound
tokens, use `call formula%remap(slot,new_name,ok)` or bind names on a
second expression in the same order and call `formula%remap(target,ok)`.
Read the result with `formula%text()`. Both forms preserve the original
bindings for the next compilation.
