# YM-R264r | A short list of pressure comparisons and one moving feature

## Result

Independent readers recover the normalized feature, the trace dichotomy and the heat dissipation test. The covariance and fractional-motion hypotheses are alternative sufficient conditions. Constant precision is enough for each length bit. The local derivative version instead pays the size-dependent factor in (6). The review led to explicit finite thresholds for both forms of the motion criterion.

## Labels

**conjectured**. Mathematical review of YM-R264 at 523c5124. Clarifications and the finite threshold calculation at 933ae336 checked against the reports. The insertion estimates use YM-R263, reviewed separately in YM-R263r. The heat estimate uses the stated YM-R254 input. No new data or formal proof.

## Evidence

The unit rows live in \(L^2(\mu_m)\). The pointwise square of \(A\) gives the joint density, its operator square gives the Gram kernel \(F\). The top norm gives \(b\le1/S_m\). Weighted Cauchy on \(\int AF\) with nonnegative weight \(F\) gives \(bc\ge({\rm Tr}\,A^3)^2=e^{-2D_h}/S_m\). Thus \(1-c\le 2D_h\). Using Haar for either row normalization after the conjugation could invalidate the variance computation.

If the trace test fails, \(p=1-1/S_m>1/41\). By bounding each \(\alpha_i^m\) for \(i>0\) by \(S_m-1\), one has \(1-e^{-D_h}\ge p(1-\sqrt{p/(1-p)})\). Its right-hand side is concave on \((0,1)\) and exceeds \(1/50\) at \(1/41\) and \(9/20\). Thus \(D_h\le1/50\) forces \(v\ge p>9/20\) on a failure. The covariance exceeds \(9/20-2/50=41/100\). The lost fraction is strictly less than \(4/45\). These implications do not identify the covariance test with the fractional one.

For the finite pressure comparison the dyadic weights add to \(1-r/Q\). The unconditional remainder is at most \(24rtV/Q\), including the case of an empty sum. This proves \(3/160+1/800=1/50\) as an upper bound with the prescribed choices. The length-bit estimate follows from \(B\le8I\) in the small range. For the alternative with \(16\mid m\) the shifted arguments are even, and \(1/18\le h/n'\le1/4\) since \(r\le q\). The reports flagged a missing part of the supplied insertion excerpt. YM-R263 (8) and (11) give the needed conversion. The squared length is at most \(ChVR\le1/5120\) using the bound (6). The chord identity gives \(B(n',h)\le1/2560\), so all sixteen contributions sum to at most \(1/160\).

At the time \(m^2/(600t)\), the exponent in (7) is at most \(1/2\) at \(\kappa=10/m,\ m\ge16\). Thus the ratio on failure is less than \(4/45+1/50<1/8\). The resolvent direction follows from \(1-e^{-x}\ge x/(1+x)\). The time average comparison uses \(3/4+4/45<7/8\) after the nonconstant temporal projection is charged. In the longer-time version (9), on a failure \(48zD_h/v<\delta/2\) for \(D_h\le9\delta/(1920z)\) when \(D_h>0\). At zero the term vanishes. The second term is \(<\delta/2\) for the prescribed choice of \(z\). This proves the finite version without interchanging the heat and mesh limits.

The two-sign example with a ratio approaching one faster than \(1/m\) shows that small \(D_h\) alone is insufficient. Conversely choose the excited ratio to satisfy \(\alpha^m=1/2\). Then \(K_m=\log(9/5)\), \(b=2/3\) and \(c-b=2\sqrt{1/2}(1/2)/(1+1/2)^2<2/5\). Motion alone fails too. Neither example is a Wilson counterexample.

The table records both mathematical packets and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R264 | Kimi K3.1 Pro | c48ccb7f2d71dbe3bf9ee9155b27e824cd77626f167c9dfdef3fd9b24b8267de | 0c2c237a3e6f22b7b766036f15048d5618503677801391c5b040eccf3784fa0d |
| R264 | Opus 5.5 | c48ccb7f2d71dbe3bf9ee9155b27e824cd77626f167c9dfdef3fd9b24b8267de | 55ad2030aa3a13e0cf5334d2765f16f92181b310d6107f218d2b29ecd40f2c27 |

## Not done / not checked

GAP: both physical estimates must hold along arbitrarily fine meshes at the same multiplier. An unrelated favorable subsequence for each test does not suffice. No statement about convergence, uniqueness or the physical spectrum follows.

## Resume here

Seek an estimate specific to the normalized row, or a variational description of the obstruction to its motion. Work with the actual time-zero marginal and the full-field gauge convention.
