title: Patch editing commands
category: Patch editing

Select a curve, surface, or volume in **Scene**, then open **Patch**.

<figure class="doc-figure" markdown="1">

<a href="../../media/patch-ribbon.webp">
  <picture>
    <source media="(max-width: 32rem)" srcset="../../media/patch-ribbon-detail.webp" width="270" height="80">
    <img src="../../media/patch-ribbon.webp" width="498" height="80" alt="Controls and Domain groups on the Patch ribbon, with Points + weights, Set domain and Domain plots">
  </picture>
</a>

<figcaption>Choose <strong>Points + weights</strong> to edit the control lattice or <strong>Domain plots</strong> to inspect the knots and basis functions.</figcaption>
</figure>

## Set a control point or weight

In **Points + weights**, [move a control point](change-control-point.html) or [change its weight](change-weight.html).

## Edit a shared control

Select the assembly under **Scene → Multipatches**, then [edit its shared control](edit-shared-control.html) to preview dependent changes at \(G^1\) joins.

## Refine or reparameterize

- **Domain** — [Set the domain](set-domain.html) to change the bounds of one parameter direction.
- **Knots** — [Insert a knot](insert-knot.html) or [remove a knot](remove-knot.html). To move an existing interior group, open **Knot values**, choose a direction and edit its value in the table.
- **Refinement** — [Elevate the degree](elevate-degree.html), [reduce the degree](reduce-degree.html), or [subdivide the spans](refine-patch.html).
- **Topology** — [Split the patch](split-a-patch.html) at an interior parameter value or choose **Reverse**. A curve reverses immediately. For surfaces and volumes, select the direction to reverse from the menu.
- **Extract** — Keep a [range](extract-range.html) as a separate patch or take a [section](extract-section.html) or [boundary face](extract-face.html).
