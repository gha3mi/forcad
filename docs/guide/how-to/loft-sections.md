title: Loft between two sections
category: Construction

Connect two circles of different radii to make a tapered surface. The order of the circles determines which end is the start of the loft.

1. Use **Create → Circle** twice. Name the first circle **Base**, set **Center** to `(0, 0, 0)` and **Radius** to `2`. Name the second **Rim**, set **Center** to `(0, 0, 3)` and **Radius** to `1`.
2. Choose **Create → From profiles → Loft** and select **Curve** as the **Input type**. Choose a circle in **Section** and click **Add**. Repeat for any circle missing from **Order**. Studio already lists the curve selected when you opened the dialog.
3. Use **Move up** or **Move down** to put **Base** first and **Rim** second. Leave **Loft degree** at `0` (Automatic) and choose **Loft**.

The new surface meets both circles. At half its height, the radius is 1.5 units.

Select a section in **Order** to adjust its **Section axes**. Reverse a curve or swap and reverse the U/V directions of a surface to control which corners correspond. **Match section degrees and knots** prepares copies of the input sections for lofting. Clear it to require the original degrees and knot vectors to match.

<figure class="doc-figure" markdown="1">

[![Loft dialog showing Base as section 1, Rim as section 2, and Loft degree 0 for automatic](../../media/loft-section-order.webp)](../../media/loft-section-order.webp)

<figcaption>With Base first and Rim second, the surface starts on the larger circle and ends on the smaller one.</figcaption>
</figure>

<span id="in-fortran"></span>
**Fortran equivalent.** [Loft a surface between two curves](../fortran/loft-sections.html).

## Keep the result linked

To keep a loft linked, use compatible whole profiles, turn off **Match section degrees and knots**, then select **Keep linked to the source profiles** before previewing and applying. The linked result keeps the section order. Source control edits rebuild affected results; you can see link status by right-clicking a result. Linked projects use a newer project-file format, while the current Studio can still open existing projects.
