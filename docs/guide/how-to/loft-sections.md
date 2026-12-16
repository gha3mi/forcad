title: Loft between two sections
category: Construction

Connect two circles of different radii to make a tapered surface. The order of the circles determines which end is the start of the loft.

1. Create two circles. For exact placement choose **Create → Circle**. Name the first **Base**, with center `(0, 0, 0)` and radius `2`. Name the second **Rim**, with center `(0, 0, 3)` and radius `1`.
2. Clear the selection and choose **Create → Loft**. Pick **Base**, then **Rim** in the viewport or choose each name from **Add section**. The surface appears when both sections are selected.
3. Leave **Degree** on **Auto** or enter a degree. To change the order, use the **Clear picks** icon and pick the sections again. Click empty space in the viewport or press **Enter** to finish.

<figure class="doc-figure">
  <a href="../../media/loft-section-order.webp"><img src="../../media/loft-section-order.webp" width="1156" height="40" alt="The Loft bar shows Rim as the second section, automatic degree and matching knots and degrees."></a>
</figure>

The new surface meets both circles. At half its height, the radius is 1.5 units.

In the bar above the viewport, select a section by name and set its axes. Reverse a curve or swap and reverse the U/V directions of a surface to control which corners correspond. **Match knots** makes the knot vectors and degrees compatible on copies of the input sections. Clear it to require the original degrees and knot vectors to match.

Sections use evenly spaced parameters by default. Enable **Set t**, select each section and enter its value. Use strictly increasing values. For example, `0, 0.25, 1` places the middle section at one quarter of the loft parameter range.

<span id="in-fortran"></span>
**Fortran equivalent.** [Loft a surface between two curves](../fortran/loft-sections.html).
