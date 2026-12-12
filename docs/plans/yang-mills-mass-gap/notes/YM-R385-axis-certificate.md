# YM-R385 | A finite Wilson length controls the part paid at each spatial enlargement

## Result

Let \(G\) be a Gauge as in the pinned YM-R134L sources, a closed image subgroup of a unitary matrix group, and let \(\beta\ge0\). Use \(g=\log Z\) for the Wilson integral of those sources, and positive integer \(b\). Define
\[
 \begin{aligned}
 K(h;x,y,z)&=2g(h,x,y,z)-g(2h,x,y,z),\qquad K_b=K(b;2b,2b,2b),\\
 F(j)&=g(j,b,2b,2b),\qquad Z_l=F(2b)-(2b/l)F(l),\\
 Z_*&=\sup_{l\ge2b} Z_l,\qquad
 P=(x/b-1)(y/b-1)(z/b-1).
 \end{aligned}
\]
Here \(Z_l\) is the retained logarithmic term, distinct from the Wilson integral \(Z\). For any \(l\ge2b,\ h\ge b,\ x,y,z\ge2b\),
\[
  0\le Z_l\le K_b,\qquad 0\le Z_*\le K_b,\qquad
  0\le K(h;x,y,z)\le c+P(K_b-c)\quad(c\le Z_*).                     \tag{1}
\]
The finite variant states the upper bound directly with \(c=Z_l\). The inclusion \(Z_l\le Z_*\) also follows on paper by the defining supremum and the proved bound, but is not a separately reported declaration here. No divisibility relation is required between the comparison length and the target lengths. In particular any of these lengths may be odd. For the even cubic spatial sides only, at fixed \(h\ge b,\ n\ge b\), the price per unit of spatial volume is bounded by
\[
    0\le\frac{K(h;2n,2n,2n)}{(2n)^3}
       \le\frac{c}{(2n)^3}+\frac{K_b-c}{b^3}.                       \tag{2}
\]
The final price theorem allows two real numbers \(p,D\) with the explicit premises \(K_b\le p+D\) and \(p-D\le Z_*\). In this case the upper bound becomes
\[
                     \frac{p-D}{(2n)^3}+\frac{2D}{b^3}.              \tag{3}
\]

## Labels

**kernel-checked** for the displayed consequences of the pinned finite Wilson definitions and the explicit assumptions on the real parameters. **conjectured** for the analytic size estimates proposed elsewhere. This packet contains no measurement. YM-R385r is assigned a separate fresh build and a statement review.

## Evidence

### 1. Proof structure

The four additions in ledger/evidence/YM-R385 use namespace YMR385. The paper comparisons are YM-R370 and YM-R372. The code uses only the pinned definitions and proofs through YM-R168. The cap and rectangle comparison at the abstract level need only a positive comparison length. Nonnegativity of its retained term uses the stronger lower bound by twice the base width. Monotonicity in that length is a declaration on the abstract box log.

* RateAxis.lean subtracts a linear volume term from the box log. Its slope is the pressure per site at the finite reference \((l,b,2b,2b)\). For an axis log \(f\), the increment at \(j\) is at most the increment at \(\max(j,l)\), hence at most \(f(l)/l\) by the decreasing ratio. Thus reference subtraction controls increments even beyond \(l\). The doubling cost is unchanged.
* Propagate.lean bounds the subtracted log at time \(b\) by \(Z_l\). The deficit from that level at time \(2b\) starts at \(K_b-Z_l\). Convexity in one spatial coordinate extending from \(b,2b\) to \(x\) multiplies the upper bound on the deficit by \(x/b-1\). Applying the three comparisons in turn and using time monotonicity gives rectangle_finite.
* TraceLimit.lean proves boundedness of the retained terms and monotonicity in the finite length. Since \(P\ge1\), the right side decreases as \(c\) increases. At \(P=1\) it is constant. For \(P>1\) the common upper bound on the retained terms obtained by solving the inequality also bounds their supremum. No maximizing integer or trace convergence rate is used. For (2) one uses \(0\le P\le(2n/b)^3\) and \(K_b-c\ge0\).
* WilsonStretch.lean instantiates the abstract moment and symmetry hypotheses by wilson_axes and wilson_symmetry. The reported declarations are wilson_finite, wilson_common_bounds, wilson_common, wilson_density and wilson_price. In the last one set \(c=p-D\) and use the upper estimate for \(K_b\). The difference bound \(2D\) includes both errors.

The identification of \(Z_*\) with a particular transfer trace under a spectral representation is a separate paper step. The formal statement defines it entirely by finite Wilson integrals. It does not use the stochastic heat inequality, an asymptotic expansion or a hypothesis about the gap.

### 2. Reproduction

The protocol was registered at 5aeb37e7 and the ordered additions and negative controls frozen at 1653760a. Use the YM-R134L source stage at October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464 and the combined evidence tree named by check.sh. Run in the offline pinned Lean 4.35.0 mathlib image with a fresh temporary directory, one CPU and 6 GiB. The release manifest lists the exact input digests. The full transcript is lean-audit.txt. Supply the combined tree, the source stage and the transcript in that order to verify.py.

The clean run compiled 41 sources and matched 148 dependency reports. Restoring the 37-module footer to the initial segment with 123 reports reproduces SHA-256 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. All 25 new reports have only propext, Classical.choice and Quot.sound. The 232-line transcript has SHA-256 f5a47175eabe55c5d06435991a64a92eb66abae4e6628e8ef4a43c3329aa42d4. The verifier rejected all six separate alterations in release.md. This tests the data checks as well as providing the result of an actual clean compilation.

## Not done / not checked

GAP: No analytic claim of the form \(K_b\le p+D\) or \(Z_*\ge p-D\) was proved by the formal check. A small density can coexist with a large total cost on a physical box. No physical seed, continuum limit or mass gap follows here.

## Resume here

Seek a matched pair of analytic estimates with the same normalization and with control of \(D\) as the reference width grows. Check the total cost after multiplying a density estimate by the actual spatial volume.
