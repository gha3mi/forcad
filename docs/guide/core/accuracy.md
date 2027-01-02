title: Accuracy and error bounds
category: Geometry fundamentals

Choose a check in the units of the engineering question. A small residual at a probe, a small change in an integral and a bound on a geometry edit provide different evidence.

| Question | Quantity to inspect | Units |
| --- | --- | --- |
| Did the geometry change? | Distance between corresponding points or a reported edit bound | Length |
| How well does the fit reproduce the data? | Root mean square (RMS) distance at the supplied parameters | Length |
| Did an inverse query find this point? | Distance from the query to the evaluated result | Length |
| Has an integral converged? | Change under increased quadrature order | Units of the integral |
| Is the derivative plausible? | Change in response per change in driver | Response units divided by driver units |

## Distinguish a probe from a bound

For an arc of radius \(r\) and angle \(0<\theta\le\pi\), the chord agrees with the arc at both ends. At the middle, its distance to the arc is

\[
d=r\left(1-\cos(\theta/2)\right)=2r\sin^2(\theta/4).
\]

A single chord across a unit quarter circle misses the arc by about 0.293. Four equal-angle chords reduce the largest deviation to about 0.0192. The second formula also avoids cancellation for small angles. Equal increments of a NURBS parameter need not give equal angles.

[Knot insertion](insert-a-knot.html) and [degree elevation](elevate-degree.html) preserve shape in exact arithmetic. A few corresponding evaluations make good regression checks. They say little about the largest deviation between probes.

For approximate [knot removal](remove-a-knot.html) or [degree reduction](reduce-degree.html), request `error_bound` and compare it with `tolerance` in model units. Check the diagnostic first, then `removed` or `reduced`. A valid operation may accept only part of the request. When several edits bound the displacement of corresponding points, their bounds add by the triangle inequality.

## Interpret distances

Given measured positions \(\mathbf y_i\) at supplied parameters \(\boldsymbol\xi_i\), the [curve fitting example](fit-a-curve.html) reports

\[
d_\mathrm{RMS}=\sqrt{\frac{1}{N}\sum_{i=1}^{N}
\|\mathbf x(\boldsymbol\xi_i)-\mathbf y_i\|_2^2}.
\]

The divisor is the number of points. A small average may hide an isolated large error. Check individual distances if a manufacturing tolerance applies at every station.

For a [closest-point query](project-a-point.html), the parameters are themselves unknown. Verify `norm2(query - position)` in physical space. If the goal is to [invert a volume map](locate-a-point-in-a-volume.html), a small residual confirms a match. A large one can also arise from convergence to a different local minimum. Try another initial parameter estimate on folded geometry.

## Validate a map and its integrals

For a 3D volume, check the sign and magnitude of the determinant of the Jacobian \(J=\partial\mathbf x/\partial\boldsymbol\xi\). A zero determinant signals a singular map. A negative determinant reverses orientation. Ask `%volume` or `%ansatz_element` for `strict=.true.` when a positive orientation is required. The check covers the evaluation points. A small inverted region between them can still escape detection.

A Gauss rule with \(q\) points integrates polynomials up to degree \(2q-1\) exactly on an interval, apart from roundoff. Apply that rule per direction on each knot span. Rational weights, curved geometry and the physical field can make the integrand nonpolynomial. Recompute the [integral](integrate-a-surface-field.html) at increasing orders and track changes. A useful stopping test is

\[
|I_\mathrm{new}-I_\mathrm{old}|\le a+b\,|I_\mathrm{new}|.
\]

Choose an absolute allowance \(a\) in the units of the integral and a dimensionless relative allowance \(b\). The absolute term matters near zero. This comparison tests stability under refinement, without providing a rigorous bound on the remaining error.

## Check a sensitivity

For a smooth response \(f\) and a continuous driver \(x\), compare the reported derivative with

\[
D_h=\frac{f(x+h)-f(x-h)}{2h}.
\]

Repeat with \(h/2\). The leading truncation error normally falls by a factor of four until roundoff or solver error dominates. Use a step that keeps both trials feasible and preserves the same feature topology. For a [plate of fixed footprint](study-design.html), differentiating volume with respect to thickness should recover the footprint area.
