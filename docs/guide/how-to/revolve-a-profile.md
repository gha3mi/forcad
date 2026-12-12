title: Revolve a profile
category: Construction

Make a quarter-cylinder wall by revolving a vertical line about the Z axis. The line is 2 units from the axis and 3 units long.

1. Choose **Create → Line**. Name it **Upright** and choose **End point**. Set **Start** to `(2, 0, 0)` and **End X**, **End Y**, **End Z** to `2`, `0`, `3`. Press **Enter**.
2. Activate the world frame. Choose **Create → Revolve** and pick **Upright** if it is not already selected.
3. Drag the angle dial and release, or enter **90** degrees and press **Enter**. The axis passes through the frame origin along its Z direction.

The new surface spans a quarter turn from +X toward +Y. Its upper edge ends at `(0, 2, 3)`. The original line remains in **Scene**.

To use an existing axis, choose **Pick edge** or **Two points** in the bar. The direction runs from the first vertex to the second. Positive angles follow the right-hand rule.

For a parallel axis, choose **X axis**, **Y axis** or **Z axis** and enter the point it passes **Through**. These coordinates use the working frame. With a local frame active, **Place in frame** maps the original XY profile onto that frame before revolving it.

<figure class="doc-figure" markdown="1">

[![The selected quarter-cylinder wall with two straight vertical sides and curved upper and lower edges](../../media/revolve-quarter-wall.webp)](../../media/revolve-quarter-wall.webp)

<figcaption>The straight sides are the initial and final positions of the line. The curved edges trace the paths of its endpoints.</figcaption>
</figure>

<span id="in-fortran"></span>
**Fortran equivalent.** [Revolve a curve into a surface](../fortran/revolve-a-profile.html).
