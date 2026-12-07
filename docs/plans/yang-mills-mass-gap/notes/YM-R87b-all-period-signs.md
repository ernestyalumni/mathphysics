# YM-R87b. Two sign changes under temporal doubling on finite Wilson boxes

## Result

Consider the four-dimensional periodic isotropic $\mathbb Z_2$ Wilson action with positive-to-negative plaquette weight ratio $s=e^{2\beta}$. Let $B=(1,2,2)$ and $C=(2,2,2)$ be the spatial slices and $m$ the number of time slices. For the full gauge-invariant transfer $T_X$ define $Z_X(m)=\operatorname{Tr}T_X^m$, $H_X(m)=\log[Z_X(m)^2/Z_X(2m)]$, and $D_m=H_C(m)-2H_B(m)$. The table gives the signs at **every** positive integer period. Interval endpoints are included.

| $s$ | $D_1$ (for orientation) | All periods with $D_m>0$ | All periods with $D_m<0$ |
| ---: | ---: | --- | --- |
| 2 | −0.188353 | none | all |
| 3 | −1.773219 | 4–16 | 1–3 and 17 onward |
| 4 | −2.679963 | 7–75 | 1–6 and 76 onward |
| 5 | −2.694249 | 12–200 | 1–11 and 201 onward |
| 8 | −2.406053 | 35–1375 | 1–34 and 1376 onward |

In particular, the two changes for $s=4$ occur with the same action, spatial lattices, transfer spectra, and boundary conditions. Observing an intermediate positive comparison can give the wrong prediction for its eventual sign. A positive or negative sign at one temporal aspect cannot be transferred to every aspect by reflection positivity alone.

## Labels

**Reproduced by code.** Two coordinate systems reproduce all 20 integer traces at periods one and two. Exact one-sided spectral and arithmetic enclosures classify all positive integer periods. **Conjectured** under the program's proof convention for the interpretation and calculations pending independent review.

## Evidence

The transfer and geometry are defined in YM-R87. Its eigenvalues are strictly positive, its vacuum is simple, and a common positive scalar on each transfer cancels from $H_X$. Normalize each transfer by its own ground eigenvalue and write $S_X(m)=1+u_X(m)$, with $u_X(m)=\sum_{j>0}r_{Xj}^m$. The seven nonzero electric-flux sectors each contribute one positive Perron eigenvalue. On the cube they fall into three permutation classes of multiplicities 3, 3 and 1. Other excitations, including neutral ones, stay in the trace.

### Exact second trace

In the electric cycle group, write $A=KM$ where $K$ is diagonal, $M_{xy}=M_{x+y,0}$, and $M_{z,0}$ vanishes outside the neutral cycles. Then
$$
\operatorname{Tr} A^2 = \sum_{z} M_{z,0}^2\sum_x K_x K_{x+z}.
$$
An integer Walsh transform gives the autocorrelation in the inner sum. Both Walsh transforms in the certificate are unnormalized, so the inverse divides by the cycle group order. The Rust checker verifies each division it uses. At $m=1$ cross multiplication decides the sign using $Z_C(1)^2 Z_B(2)^2$ and $Z_C(2) Z_B(1)^4$.

The second checker uses the ordinary configuration quotient, fixes the links of a spanning tree, sums the temporal Wilson factor over vertex gauge transformations modulo the common constant, and autocorrelates the spatial magnetic weight. The ratios use the same integer-scaled transfer as YM-R87. The programs agree exactly for both boxes and both periods at five couplings. Exchange of spatial and temporal directions also gives $Z_B(2)=Z_C(1)$ in these conventions.

### Finite interval and infinite tail

Write $a_i$ for the seven selected ratios on each box. Use the YM-R87 positive-vector quotient bounds and outward rounding to enclose each $a_i$ and the vacuum. Define $R$ as an upper bound on the aggregate second moment of the remaining excitations. The certificate subtracts the sum of the squared lower bounds for $a_i$ from the upper bound on $Z(2)/\lambda_0^2-1$. Every remaining ratio is at most $\rho=\min(1,\sqrt R)$. In particular, for $m\ge2$,
$$
1+\sum_i a_i^m \ \le\ S(m)\ \le\ 1+\sum_i a_i^m +R\rho^{m-2}.
$$
The lower side uses downward-rounded powers, the upper side upward-rounded powers. The Python checker uses integer square roots, directed integer rounding, and scale $10^{40}$. With $L,U$ bounding the two traces, strict positivity follows when
$$
L_C(m)^2 L_B(2m)^2 > U_C(2m)U_B(m)^4.
$$
For strict negativity exchange $L$ and $U$ and reverse the inequality. The code compensates for the different numbers of fixed-point factors on the two sides.

For the infinite tail, $H_B(m)\ge\log[1+r_B^m]$ by $u_B(2m)\le u_B(m)$, while $H_C(m)\le2\log[1+u_C(m)]$. For $k=1,2$ and $m\ge k$ one has $u_C(m)\le u_C(k)\overline r_C^{m-k}$. Thus $\underline r_B^m>u_C(k)\overline r_C^{m-k}$ suffices, with the upper bound for the **full** excited radius of $C$ from YM-R87. Since $\underline r_B>\overline r_C$, the inequality persists. Its integer-checked thresholds for $k=2$ are 2, 39, 205, 563, and 3940 in table order. A floating-point logarithm only proposes the integer at which to start searching. Every period between 2 and the applicable threshold is checked by the two-sided bound. No sign remains unresolved.

Run from the YM-R87b evidence directory. Place BUILD on a suitable volume.

~~~sh
cargo run --locked --offline --release --target-dir "$BUILD" > "$BUILD/exact.txt"
diff exact.txt "$BUILD/exact.txt"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 orbit_moments.py "$BUILD/exact.txt" > "$BUILD/orbits.txt"
diff orbits.txt "$BUILD/orbits.txt"
python3 all_periods.py "$BUILD/exact.txt" "$BUILD/orbits.txt" > "$BUILD/signs.txt"
diff signs.txt "$BUILD/signs.txt"
~~~

## Not done / not checked

One spatial direction on $B$ has length one. The group is finite, the two spatial volumes are fixed, and the classifications apply to the five registered weights. This result supplies no compact SU(2) bound along the tuned continuum trajectory.

## Resume here

Any proposed monotonicity in the temporal aspect of this mixed difference must accommodate the exact transitions above. The remaining program question concerns growth of the physical SU(2) spatial boxes along a tuned trajectory.
