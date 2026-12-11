title: Loft between two sections
category: Construction

Connect two circles of different radii to make a tapered surface. The order of the circles determines which end is the start of the loft.

1. Create two circles. For exact placement choose **Create → Circle → Options…**. Name the first **Base**, with center `(0, 0, 0)` and radius `2`. Name the second **Rim**, with center `(0, 0, 3)` and radius `1`.
2. Clear the selection and choose **Create → Loft**. Pick **Base**, then **Rim** in the viewport. The surface appears when both sections are selected.
3. Choose **Finish** to keep the surface. To reorder a section, set its orientation or enter a specific loft degree, use **Options…**.

The new surface meets both circles. At half its height, the radius is 1.5 units.

In **Options…**, select a section in **Order** to adjust its **Section axes**. Reverse a curve or swap and reverse the U/V directions of a surface to control which corners correspond. **Match section degrees and knots** prepares copies of the input sections for lofting. Clear it to require the original degrees and knot vectors to match.

Leave **Section spacing** at **Uniform** for evenly spaced section parameters. Choose **Custom** to enter one strictly increasing parameter in each row. For example, `0, 0.25, 1` places the middle section at one quarter of the loft parameter range.

<figure class="doc-figure" markdown="1">

[![Loft dialog showing Base as section 1, Rim as section 2, and Loft degree 0 for automatic](../../media/loft-section-order.webp)](../../media/loft-section-order.webp)

<figcaption>With Base first and Rim second, the surface starts on the larger circle and ends on the smaller one.</figcaption>
</figure>

<span id="in-fortran"></span>
**Fortran equivalent.** [Loft a surface between two curves](../fortran/loft-sections.html).
