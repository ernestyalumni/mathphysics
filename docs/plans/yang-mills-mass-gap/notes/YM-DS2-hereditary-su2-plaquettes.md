# YM-DS2 — Hereditary SU(2) plaquette response

**Candidate paper result and exact arithmetic.** For conventional nonnegative Wilson coupling β (the source's internal coupling is β/4), the weighted hereditary Dobrushin–Shlosman plaquette condition of YM-DS1 holds at β=6/25 for *any* pattern of fixed links and any further frozen subset, using unit weights. For the fixed period-two marking G116, the weighted condition holds at β=1/4. For the W4F fixed-link specification, it holds at β=31/100. The first two points exceed 2/9, and the W4F point exceeds its own weighted single-link sufficient range; the present W4F weights do not establish a point above the prescribed class ceiling 49/155.

This is a sufficient bound on block responses in the SU(2) model, derived using the vMF estimates in Hexagon v7. Results are subject to independent-family review. The comparison to (F), (D) and the averaged split is a separate proof target. The W4F tree gauge dictionary also remains open. The point is at fixed strong coupling.

## 1. The hereditary conditional law

Work on a four-dimensional torus of side at least four, or a finite specification in the lattice. Use chordal distance on the unit quaternions. Let B be the nonfixed links of a plaquette p before the further freezing P, and Q=B\P. All fixed and frozen links have specified values. After inverting appropriate variables and absorbing fixed quaternion factors into the active variables by left or right multiplication, the conditional law on Q has the form
```
μ_b(dy) ∝ exp[Σ_{i=1}^m <b_i,y_i> + β Re(y_1 ... y_m)] ∏ Haar(dy_i),
m=|Q|,   |b_i|≤5β.
```
All coordinate transformations are Haar-preserving chordal isometries, depend only on the frozen links of p, and are unchanged when the boundary link k is outside B and not globally fixed. Indeed such k is outside p. Distinct plaquettes sharing an active edge of p share no other edge of p, so the other five plaquettes of each active link contribute single-site fields. Each unit staple is changed by an isometric copy of the displacement of k when it includes k. For two configurations differing only at k, each field has
```
|b_i-b_i'| ≤ β a_i δ(k,k'),   a_i=1 if i and k are partners, 0 otherwise.
```
Each pair of distinct edges shares at most one plaquette on this fitting torus. This bound and |b_i|≤5β are independent of frozen values and m. For m=1 the central term is also a fixed unit field, and the external link k outside p does not change it. Empty blocks contribute zero.

The same calculation applies to arbitrary truncations of a plaquette in any fixed-link gauge. No assumption of compatible, independently optimizable external fields is used for a *lower* bound. The upper bound will deliberately allow all fields inside their norm balls.

## 2. Extending the source's one-site elimination

Use the source's Hexagon v7 appendix lemma q-lem:vmf, Theorem q-thm:quarter and Lemmas tilt, onesite, vmfconst in main.tex:2660–2878. Let g(c)=log ∫ exp(<c,y>)dy. Write τ=1/4 and let λ_*≤eig Hess g≤τ and ||D³g||≤M on |c|≤6β, and |∇g(c)|≤A on |c|≤5β. Put
```
ω=β²(τ−λ_*)/2,
s=1/4+(exp(ω)−1)exp(ω)√(τ/3),
C=β s A +(5/3)β³ M exp(ω),
t=β/4.
```
The source's sharp-quarter law compares two vMF fields with Lipschitz coefficient 1/4; its chordal Lipschitz functions also have variance at most 1/3 by the stated vMF Poincaré inequality. The constants just displayed are exactly the source ones rewritten in β_W units.

For m≥2, to bound the response to b_i, eliminate a site j≠i. Given remaining variables, y_j is vMF with parameter b_j+β times a unit quaternion product of all the remaining variables. Its W_1 response to a displacement of any one remaining variable is at most t times that displacement. By integrating out y_j the marginal of the other m−1 sites has the log-density
```
Σ_{h≠j}<b_h,y_h> + g(b_j+β overline(product cyclically starting after j)).
```
Condition this marginal on all its coordinates except x=y_h. The product within g is L x R for fixed unit L,R. Since g is radial, multiply its argument on the left by R and right by L, obtaining g(c_0+β conjugate(x)) with c_0=R b_j L and |c_0|=|b_j|. If one other remaining coordinate is changed, the new c_0' has the same norm and differs by at most |b_j| times that chordal change. This uses only the isometries of multiplication and conjugation, and holds for either cyclic position. Thus the source onesite argument (which only involves x) applies with |c_0|≤5β and |b_h|≤5β for all m≤4.

For clarity, Taylor expansion at c_0 gives the linear field b_h+β overline(∇g(c_0)) and an exponent remainder with oscillation ≤ω, since |x|=1. The source tilt bound therefore gives W_1 response ≤s|db_h| to the external field b_h. When c_0 changes to c_0' of equal norm, interpolate the two exponents. The linear parts differ in norm by β A |c_0-c_0'|/|b_j| (zero if |b_j|=0). The difference of remainders has Lipschitz constant at most β² M |c_0-c_0'| by the integral formula for its derivative. Under the interpolating tilted vMF law the variance of a 1-Lipschitz f is at most e^ω/3 and the variance of a Lipschitz remainder with constant L is at most e^ω L²/3. Cauchy–Schwarz thus bounds the covariance with the remainder by e^ω L/3. With the one-coordinate displacement of a remaining coordinate, the total coefficient becomes ≤β s A+5β³ M e^ω/3=C. This derivation includes arbitrary external quaternion fields and every frozen pattern.

## 3. Weighted influence coefficient

Let d_h be the expected chordal mismatch under a coupling of the two marginals (eliminated j), chosen to minimize the sum of mismatches. Resample the hth coordinate pair using an optimal coupling of their conditional laws. Minimality and the bounds in Section 2 imply, when b,b' differ only at i,
```
d_h ≤ s |b_i-b_i'| 1_{h=i} + C Σ_{l≠h,j} d_l.
```
The same argument works for any fixed positive weights because updating one coordinate keeps all other contributions to the cost unchanged. The laws are on a compact space, the optimal couplings exist, and the measurable-kernel step is as in source Lemma blockK (approximate measurable couplings also suffice).

If (m−2)C<1, the complete-graph matrix on m−1 coordinates has inverse
```
(I-C(J-I))^{-1}= (1+C)^{-1}[I + C/(1-(m−2)C) J].
```
This inverse is entrywise nonnegative. Couple the eliminated y_j conditional on the resulting marginal pair with expected mismatch ≤t Σ_{h≠j}d_h. Consequently, for any prescribed positive link weights w_h, W_1 in the metric Σ_h w_h δ_h is bounded by K_{i,j}|b_i-b_i'|, with
```
d = C/(1-(m−2)C), T_h=w_h+t w_j,
K_{i,j}= s/(1+C) [T_i+d Σ_{h≠j} T_h].                       (1)
```
We may minimize (1) over j≠i independently for each field perturbation. For m=1 the sharp-quarter bound is K_i=w_i/4; for m=0 it is zero. For m=2, (1) reduces to s(w_i+t w_j), since the remaining marginal has no further interactions.

Interpolate boundary changes one field at a time, within |b_h|≤5β. For an external link k not in B, the hereditary response is therefore bounded by
```
C^w(B,k) ≤ (β/w_k) max_{Q⊆B} Σ_{i∈Q} a_i K_i(Q),
K_i(Q)=min_{j∈Q\{i}} K_{i,j} (m≥2).
```
For all frozen subsets P, take Q=B\P in this bound. The independent blockwise maximization is a sufficient condition for each actual P. Each free k belongs to exactly six plaquettes (including after truncation by P not containing k), so its Dobrushin–Shlosman row charge is the sum of these upper coefficients over plaquettes not containing k divided by six.

## 4. Universal point β=6/25

For unit weights and m≥2 equation (1) gives K_i=s(1+t)/(1−(m−2)C), bounded by its m=4 value. The m=1 value 1/4 is also smaller. Every k has 18 partners, and every partner belongs to just five plaquettes not containing k; total at most 90 incidences, even without any fixed links. Thus the hereditary row is universally at most
```
α=15β s(1+t)/(1−2C).                                    (2)
```
No periodicity or forest property is needed for this bound.

The source Bessel derivative lemma and its proof use
u=1+√(κ²+9), v=3/2+√(κ²+25/4), and bounds
eig Hess g≥(8−u)/u², |∇g|≤κ/u, ||D³g||≤max(κ/24,G(κ)),
G(κ)=κ(5v+8)/((v+1)v³).
The proof establishes monotonicity of G up to κ=2.088. At 6β=1.44, u<4.328, v between 4.385 and 4.386, giving λ_*>.19 and M<.1 by rational comparison. At 5β=1.2, A<.285. Use these three constants uniformly for β≤.24, all relevant balls. We may replace e^ω by 1+ω+ω² (valid for 0≤ω≤1) and √(τ/3) by 289/1000. At β=.24 these yield
```
s < .25051,    C < .01945,
α < 15 · .24 · .25051 · 1.06 / (1−.03890) < .995 < 1.
```
The last comparisons are rational. With the unrounded rational input the registered exact arithmetic gives α≤0.994586297746249. Using the same λ_*,M,A over the whole interval makes every expression in (2) nondecreasing, so the universal hereditary sufficient condition holds for all β∈[0,.24]. This extends the 2/9 single-link endpoint.

## 5. Period-two weighted checks

The registered independent script uses rational square-root bounds and the displayed source formulas with all denominators bounded outward, then exact integer products. It constructs a side-four plaquette stencil with coordinates reduced modulo two for classes, enumerates every candidate block adjacent to a free k by its partners, and checks the W4F histogram and 2,604 block-boundary incidences from DS1. G116 has 60 free classes and 3,792 incidences. All positive weights used in the rounded partner-Perron choice are printed in output.txt; no accuracy claim about the weight-generation iteration is needed for the sufficient test.

The weighted calculation can avoid explicitly forming the inverse matrix for every subset. With W=Σ_{h∈Q}w_h, (1) equals
```
s/(1+C) · [w_i + d W + (t+d((m−1)t−1)) w_j].
```
For each nonempty subset and each perturbed i, minimize the last term over j≠i. After multiplying by β, each block maximum is rounded upward at 10^-12 before summation and division by 6w_k. The exact upper fractions are in the output. Rounding up makes a reported α<1 a sufficient certificate for the paper estimate.

Selected results:

| Gauge | β | Unit-weight upper | Rounded-Perron upper | Sufficient condition |
|---|---:|---:|---:|---|
| G116 | .24 | .993961 | .943230 | passes |
| G116 | .25 | 1.041821 | .988455 | passes weighted |
| W4F | .30 | 1.054029 | .951793 | passes weighted |
| W4F | .31 | 1.095490 | .989401 | passes weighted |
| W4F | .315 | 1.116450 | 1.008419 | no pass |
| W4F | .3162 | 1.121504 | 1.013006 | no pass |
| W4F | .32 | 1.137567 | 1.027584 | no pass |

The G116 result at 1/4 uses the exact upper fraction 6790683293244359/6870000000000000 from the output. W4F at 31/100 uses 32887678611405341/33240000000000000. The source-derived analytic bound at each registered point is conservative. At higher tested W4F couplings it does not attain the strict criterion; that does not decide the true coefficient or exclude another choice of weights. The periodic fixed-link pattern is part of these two weighted assertions.

Evidence: ledger/evidence/YM-DS2/{registration.md,bound.py,output.txt}. Registered before computation at 819b72a02, frozen e79cfaeb1, evidence dd78512fe. The small registered CPU calculation completed. This note awaits a cross-family review of the analytic elimination, independent field perturbation, stencil and exact arithmetic.
