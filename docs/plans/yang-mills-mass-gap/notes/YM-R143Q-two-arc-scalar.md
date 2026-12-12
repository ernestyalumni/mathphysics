# YM-R143Q. The six-percent scalar implication

## Result

The real inequalities through section 4 of `YM-R143-two-arc-quaternion-test.md` yield the strict cap with the small margin retained. The conclusion checked in Lean is
\[
 w\le c(R)<3/5,\qquad
 c(R)=(R-1)/3+\sqrt{[1+(R-1)^2(R+1/R)]/3}.
\]
This is an implication for eight real numbers. In the proposed application \(X=Z_\beta(m,2m,2m,2m)\) is the partition function of a **rectangular** torus and \(Y=Z_\beta(2m,2m,2m,2m)\) is that of the long cube. The exact strip convention is \(50X^2\le53Y\). The rectangular **loop** of sides \(2m,m\) is evaluated entirely on the long cube. Applying it to Wilson integrals still requires the separate midpoint-law, Gram and temporal-arc arguments in the paper.

## Labels

**Kernel-checked.** The exact real implications and controls named below, in `ledger/evidence/YM-R143Q/Scalar.lean`. **Conjectured** for the identification with finite Wilson moments in the two-color addendum, under the program's paper standard.

## Evidence

### Complete interface

For reals \(R,S,P,A,u,K,D,w\), `YMR143Q.two_arc` assumes exactly
\[
 \begin{gathered}
 1\le R\le 53/50,\qquad S,P\ge0,\qquad 0\le A\le1,\qquad u\ge0,\\
 3S+5P/2\le R-1,\qquad 1-A\le R(1-u),\qquad K\le Ru^2,\\
 D=1-2A+K,\qquad w\le S+\sqrt{(1+2A)(D+2P)/3}.
 \end{gathered}
\]
It proves \(w\le c(R)\) and \(c(R)<3/5\). `YMR143Q.strict_trace` takes those same inputs and returns \(w<3/5\). The real square root in Lean is total, and the proof does not need to impose a separate nonnegativity assumption on the displayed radicand. In the intended application \(D\) is a mean of products of squared lengths.

| Symbol | Intended paper meaning |
|---|---|
| \(R\) | \(X^2/Y\) with a short time period \(m\), long time period \(2m\), all three spatial periods \(2m\) and common coupling |
| \(w\) | Real normalized trace expectation \(W(2m,m)\) on the long cube |
| \(S,P\) | Long midpoint correlations of the scalar quaternion part and of the pairwise imaginary dot product |
| \(A,u\) | Mean squared scalar part under the long and short laws, respectively |
| \(K,D\) | Long means of \(a_i^2 c_i^2\) and \((1-a_i^2)(1-c_i^2)\), with \(D=D_0\) in the paper |

The lower ratio bound is from the two-point minor in section 1 of the two-color paper. The signs of \(S,P\) and the bound on \(3S+5P/2\) use the raw positive product and ordered-pair count in section 2, including the four retained pairs with differing bits 1 and 3. Section 3 supplies the square-root estimate from the two arcs, using one common \(A\) for all four axes on the long cube. In section 4 the lower-slice test \(1-a_i^2\) bounds \(u\) from above, and the two-slice test \(a_i^2 c_i^2\) bounds \(K\). An independent source review found the hypothesis directions consistent with these steps.

### Proof and controls

The file uses namespace `YMR143Q`. `moment` eliminates \(u,K\). Writing \(r=R-1\), `complete_square` uses the exact nonnegative remainder
\[
 \frac{(A-R(r+2P))^2+2(1-A)A^2}{R}.
\]
The lemma `tangent` bounds the root shift by \(5P/6\) by comparing squares. The estimate \(3S+5P/2\le r\) then removes both \(S\) and \(P\). The final strict inequality is `cap_lt`.

The controls `fragile_six` and `fragile_seven` prove
\[
   599/1000<c(53/50)<3/5,\qquad 3/5<c(107/100).
\]
These compare the **formula** at two arguments. At \(53/50\) the margin below \(3/5\) is approximately \(0.00057\). No law attaining either value is asserted.

A separate **paper** control also tests the seven-percent version of the hypotheses themselves. If the upper ratio cutoff alone is changed to \(107/100\), take
\[
 R=107/100,\quad P=0,\quad S=7/300,\quad A=1/40,\quad u=19/214,\quad
 K=361/42800,\quad D=41021/42800,\quad w=301/500.
\]
Both moment tests and the Gram budget are equalities. The arc test holds since
\[
 (w-S)^2=(217/375)^2 < 287147/856000=(1+2A)D/3 .
\]
Thus even the scalar inputs at the larger cutoff permit \(w>3/5\). This rational example concerns the real constraints alone. It is separate from the two kernel-checked comparisons of \(c\).

### Replay

Use the approved offline Lean 4.35.0 image with the evidence directory mounted read-only. Invoke the pinned driver inside the container with an absolute path to the directory containing `Scalar.lean`. The driver uses a fresh temporary directory and one low-priority thread. It checks that an object file was produced and matches all eight axiom reports.

```sh
sh "$EVIDENCE/check.sh" "$EVIDENCE"
```

The recorded run used Lean commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. The source, driver and complete transcript are covered by `SHA256SUMS`. The SHA-256 digest of the manifest is `649cc2db72a7740ca0c9ca59e1cc1ee44d91d8e2727c9ec5b2b68ef28f35d89c`, and the transcript digest is `9d091a669a93e16c6dd69763c87fe2a6d4954ab9e05d5167746a6942d328769b`. The transcript includes theorem signatures and eight reports listing only `propext`, `Classical.choice` and `Quot.sound`.

## Not done / not checked

No part of the gauge measure, positivity, two-arc geometry, use of both seam and time symmetries, or identification of the real inputs with matrix moments is encoded here. In particular the strip \(50X^2\le53Y\) is an assumption in the paper application. Any conversion of \(w<3/5\) to a lower bound on plaquette price additionally needs the charged-transfer inequality for a full spatial period. There is no conclusion about physical scaling, the continuum limit or a spectral gap.

## Resume here

For a short read-only audit run `sha256sum -c SHA256SUMS` in the packet evidence directory. Then compare the printed signatures of `two_arc` and `strict_trace` against the preceding input list and the signs of the two moment tests in the paper. The digest check verifies the files supplied and cannot substitute for a kernel replay.
