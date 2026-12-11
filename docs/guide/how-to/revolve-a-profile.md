title: Revolve a profile
category: Construction

Make a quarter-cylinder wall by revolving a vertical line about the Z axis. The line is 2 units from the axis and 3 units long.

1. Choose **Create → Line → Options…**. Name it **Upright**. Set **Start** to `(2, 0, 0)` and **End X**, **End Y**, **End Z** to `2`, `0`, `3`. Choose **Create**.
2. Activate the world frame. Choose **Create → Revolve** and pick **Upright** if it is not already selected.
3. Drag the angle dial and release, or enter **90** degrees and press **Enter**. The axis passes through the frame origin along its Z direction.

The new surface spans a quarter turn from +X toward +Y. Its upper edge ends at `(0, 2, 3)`. The original line remains in **Scene**.

To use existing geometry as the axis, select a straight edge or two vertices in the viewport before opening **Revolve**. Choose **Options…**, then select the profile and the edge or vertex pair under **Direction**. The direction runs from the first vertex to the second; the signed angle follows the right-hand rule.

For an axis parallel to the working frame, choose **Frame X**, **Frame Y** or **Frame Z** and enter **Axis point** in that frame. A zero axis point places the axis through the frame origin. **Place XY profile on the working plane** places a copy of an XY profile before revolving it.

<figure class="doc-figure" markdown="1">

[![The selected quarter-cylinder wall with two straight vertical sides and curved upper and lower edges](../../media/revolve-quarter-wall.webp)](../../media/revolve-quarter-wall.webp)

<figcaption>The straight sides are the initial and final positions of the line. The curved edges trace the paths of its endpoints.</figcaption>
</figure>

<span id="in-fortran"></span>
**Fortran equivalent.** [Revolve a curve into a surface](../fortran/revolve-a-profile.html).
