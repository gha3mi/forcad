title: Study a parametric design
category: Projects

A plate measures 20 × 40 × 5 mm. How fast does its volume change? The answer depends on which dimension drives the design and which other dimensions follow it.

## Link the width and height in Core

Run the [parametric example](https://github.com/gha3mi/forcad/blob/main/examples/core/example_parametric_design.f90) from the checkout root. It uses only `forcad_core`.

```sh
pixi run -e gnu fpm run --features example-core,release --example example-parametric-design
```

The program defines a `model` named `design`, a width driver `Width`, a rectangular `Profile` with height `2 * Width` and a `Plate` extruded by 5 mm. The dimension expressions keep both sides of the profile linked across the sweep.

| Width \(W\) (mm) | Height (mm) | Volume (mm³) |
| ---: | ---: | ---: |
| 10 | 20 | 1,000 |
| 20 | 40 | 4,000 |
| 30 | 60 | 9,000 |

At fixed thickness \(t\), the volume is \(V=2tW^2\). The derivative \(dV/dW=4tW\) is **400 mm²** at the original design. `design%design_sweep` leaves the original driver at 20 mm, so `design%sensitivity` evaluates the derivative there.

## Build the reference solid

Now fix the footprint and vary thickness instead. Here \(dV/dt=20\times40\), or **800 mm²**. The project stores a tilted frame to make the distinction between local and world coordinates visible. A rigid change of frame preserves both volume and this sensitivity.

Use the [Studio module](../api/document.html) with the `studio` feature. This program
needs no window. The frame columns are unit vectors in World coordinates.

```fortran
program study_box
    use forcad_core, only: rk, frame, feature, response
    use forcad_studio, only: document, target
    implicit none(type, external)

    type(document), target :: project
    type(target) :: body
    type(frame) :: tilted
    type(feature) :: rule
    character(:), allocatable :: label
    real(rk), allocatable :: values(:,:)
    real(rk) :: samples(3,1)
    integer :: driver

    call project%initialize(".")
    call project%set_units(model="mm",display="same")
    call check()
    tilted%origin = [4,5,7]
    tilted%axes(:,2) = [0.0_rk,0.8_rk,0.6_rk]
    tilted%axes(:,3) = [0.0_rk,-0.6_rk,0.8_rk]
    call project%add_frame("Fixture",tilted)
    call check()
    call project%add_parameter("Thickness","5 mm","length",driver)
    call check()
    call project%add_feature("box",[character(12)::"20 mm","40 mm","Thickness"],body,"Fixture body")
    call check()
    call project%feature(body,rule,label)
    call check()

    samples(:,1) = [5,5,7]
    call project%design_sweep(["Thickness"],samples,[response(label)],values)
    call check()
    print *, values(:,1)
    call project%sensitivity(["Thickness"],[response(label)],values,steps=[0.125_rk])
    call check()
    print *, values(1,1)
contains
    subroutine check()
        if (.not. project%err%ok) error stop project%err%get_message()
    end subroutine check
end program study_box
```

Expect volumes of 4,000, 4,000 and 5,600 mm³, then a derivative of 800 mm².
The original thickness remains 5 mm. A repeated row reuses the preceding result.
A failed or cancelled table leaves no partial array or new Undo step.

## Choose a response

Each sample row supplies one value per driver in the order given. Use model
lengths, radians for angles and plain numbers for dimensionless quantities.
Each output column corresponds to one `response`. Its default measure is
length for a curve, area for a surface or volume for a solid. Sensitivity
returns a matrix with one row per response and one column per driver.
The optional `steps` vector gives a positive half-width per continuous driver.
The optional logical function `cancelled()` runs between trials.

`%add_feature` links dimensions for `line`, `circle`, `arc`, `rectangle`,
`box`, `cylinder` and `tube`. Query the link with `%feature`. Its optional
`id` is a persistent design identifier. An unlinked patch has no such ID.
Use `%rename_parameter`, `%duplicate_parameter` and `%delete_parameter`
with the parameter identifier. Remove dependencies before deleting a driver.

## Check the same model in Studio

Open the linked feature in [Parameters](../studio/project-parameters.html).
Select the driving thickness, enter `5 5 7` and choose **Sweep**.
For the derivative enter `0.125` and choose **d/dx**. The
[Assistant](../assistant/linked-dimensions.html) can run the same study.

With the Fixture frame active, `%measure_vertices` on vertices 1 and 5 gives
a distance of 5 mm and displacement (0, 0, 5) mm. Reversing the vertices
reverses the displacement. `%probe` at normalized (0.5, 0.5, 0.4) gives
(10, 20, 2) mm in this frame. For that point `%closest_point` with
`interior=.true.` gives zero distance. With `interior=.false.` the nearest
boundary lies 2 mm below it. A translated frame changes positions while
derivatives and displacements depend only on its axes.

For [meshing](../studio/mesh-a-multipatch.html), use one sizing rule per
request. `cell_expressions` links integer counts to drivers and
`target_expression` links a length. `%mesh_sizing` reports requested and
resolved cell counts by direction and member, plus optional freshness and
expressions. Use `reuse=.true.` when exactly one saved rule applies.
