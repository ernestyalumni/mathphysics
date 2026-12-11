# YM-R120. Costs off the dyadic grid

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R120.md](../tasks/YM-R120.md). Status: an unreviewed draft. This note does not edit YM-R112, YM-R114, YM-R114b, YM-R119, or the review. A statement that assumes the seed says so in its first sentence. Nothing here proves the seed, and nothing here is a mass gap. No step is true for \(SU(2)\) and false for \(U(1)\).

## Result

Items 1–3 answer the first question of the packet: the cost of doubling one side, for boxes that need not lie on the dyadic grid. Item 4 is a counter-model to one reading of the undecided factor in item 3. Item 5 is a partial answer to the second question. Items 6 and 7 answer the third question. Item 6 keeps the reference scale \(n_k\). Item 7 does not give a Wilson loop on a torus \(L_1\times L_2\). Item 8 is a counter-model, outside the cost hypothesis of item 6, to the flux coefficient with that hypothesis removed. Item 9 is a paper proof of the pure factor for one family of ordinary traces. Item 10 is a paper proof for a second family, the six pair powers. Item 11 is a paper proof for a third family, the summed triple powers. Item 12 is a counterexample: an ordinary trace in every direction, not permutation invariant, meets \(\kappa(1)<1/80\) and breaks \(\ell/L\) on boxes whose sides are at least \(2\). Item 13 is a paper proof of the factor for three permutation-invariant gas families, including parameters with \(\kappa(1)<1/80\). Item 14 is a paper proof that \(\kappa(t)\le 1/80\) forces the dominant eigenvalue on the seed box, in the short direction, to be simple. It does not decide the factor. Item 15 is a paper proof for the family \(R^V+\sum_i K^{x_i}\). Item 16 is a paper proof for the family \(R^V+K^{x_1+x_2+x_3+x_4}\). The factor for every permutation-invariant ordinary trace stays open.

1. **Monotonicity fails under a small seed.** Let the class be the permutation-invariant ordinary traces on the positive integer 4-tuples. In that class \(p_1\) is neither nondecreasing nor nonincreasing in a transverse side, even after imposing \(\kappa(t)<1/80\). The gas at \(u=1/1280\) and \(t=1\) is strictly increasing and has \(\kappa(1)<1/80\). The trace \(Z=1+2^{-V}\) is strictly decreasing in a transverse side and satisfies \(0<\kappa(t)<1/128<1/80\) for every integer \(t\ge 1\). These models are not the Wilson theory.

2. **No factor smaller than \(\ell/L\) is uniform under that seed.** The same gas satisfies \(p_1(X_\ell)=(\ell/L)\,p_1(X)\) whenever one transverse side is changed from \(L\) to \(\ell\). Every coefficient strictly smaller than \(\ell/L\) fails on this model, and the model has \(\kappa(1)<1/80\). The four-power sum that breaks \(\ell/L\) without a seed does not meet \(\kappa(t)\le 1/80\): for \(K=2\) and every integer \(t\ge 1\), the cube cost is strictly greater than \(\log 2\), hence strictly greater than \(1/80\).

3. **One transverse side, conditional on the seed.** Assume (P), nonnegative doubling costs, (M), and (S), as in Section 1 of YM-R112, and assume \(\kappa(t)\le\kappa_0\le 1/80\). Put \(\theta=40\kappa_0\) and \(n=2^kt\). Let \(L=2^ct\) and \(M=2^dt\) with integers \(c\ge 1\) and \(d\ge 1\), and let \(\ell\) be an integer with \(L\le\ell\le 2L\). Assume \(Z\) is an ordinary trace in side 3 on the box \(X=(n,2n,L,M)\) and on \(D_1X\). Then
$$
p_1(n,2n,\ell,M)\le\frac{\ell}{L}\left(p_1(n,2n,L,M)+\frac12(2^{k+1}-1)^2\left(\frac{M}{t}-1\right)\kappa(t)\right),
$$
and, by Lemma 2 of YM-R112,
$$
p_1(n,2n,L,M)\le\max\left\{1,\frac{L}{n}-1\right\}\max\left\{1,\frac{M}{n}-1\right\}\frac{\theta^{2^k}}{40}.
$$
The one-side form of Lemma 1 and the statement of Lemma 2 are used as written in that note and are not re-derived. The factor \(1/2\) is the repaired bound in Section 5 of YM-R114b. For \(k\ge 1\) the extra term is larger than the dyadic cost by a factor that grows with \(2^k\) and with \(M/t\). The bound does not put the off-grid cost under \(1/19\).

The comparison \(p_1(X_\ell)\le(\ell/L)\,p_1(X)\) for every ordinary trace, on boxes whose four sides are at least \(2t\), is false: item 12 gives a counterexample with \(\kappa(1)<1/80\). The same comparison for every permutation-invariant ordinary trace is not decided. Item 13 is a paper proof for three gas families. Item 9 is a paper proof for the family \(R^V+\sum_i K^{V/x_i}\). Item 10 is a paper proof for \(R^V+\sum_{i<j}K^{x_ix_j}\). Item 11 is a paper proof for \(R^V+K^{\sum_i V/x_i}\). Item 15 is a paper proof for \(R^V+\sum_i K^{x_i}\). Item 16 is a paper proof for \(R^V+K^{x_1+x_2+x_3+x_4}\). Item 4 shows that a seed at one scale does not restore the factor on every smaller box. Section 8 records fourteen boxes, all of whose sides are at least \(2t\), on which the factor holds for two ordinary traces. Those boxes are not counterexamples. A bound with both transverse sides off the grid at once is not proved. A bound on the doubling cost for a plane other than \((n,2n)\), and a bound on that cost for a box whose four sides are arbitrary integers at least \(2t\), are not proved. Item 6 is a flux bound on a larger plane, not a bound on this cost. The thresholds \(1/45\) and \(1/19\) are not used in the seed hypothesis of item 3.

4. **A seed at one scale does not restore the factor on every box.** The partition function \(Z=2^V+\sum_{i=1}^4 3^{V/x_i}\) is a permutation-invariant ordinary trace. It satisfies \(\kappa(2)<1/80\), and
$$
p_1(1,2,2,3)>\frac32\,p_1(1,2,2,2).
$$
The box \((1,2,2,2)\) has a side shorter than the seed scale \(2\). The model is not the Wilson theory. No step distinguishes \(SU(2)\) from \(U(1)\).

5. **One side off the grid, at bounded aspect ratio, conditional on the seed.** Assume the seed at \(t\), in the form \(\kappa(t)\le\kappa_0\le 1/80\), and put \(\theta=40\kappa_0\le 1/2\). Assume that the transfer operator in the direction being varied is nonnegative and trace class, and that its kernel is pointwise positive, as used in Lemma 1 of YM-R119. Let \(L=2^qt\) with an integer \(q\ge 5\), so \(L\ge 32t\). Let \(a,b,c\) be dyadic multiples of \(t\) with \(32t\le a,b,c\le 2L\), and let \(\ell\) be an integer with \(L\le\ell\le 2L\). Put \(m=\min(a,b,c,L)\). Then for every local observable whose support has extent at most \(m/2\) in every direction,
$$
\big|\langle f\rangle_{(a,b,c,\ell)}-\omega(f)\big|
\le 24\,\|f\|\,\theta^{m/(2t)}+\frac{27}{8}\,\|f\|\,\theta^{L/(2t)},
$$
where \(\omega\) is the dyadic limit in Theorem 3 of YM-R119. Since \(L\ge m\) and \(\theta\le 1/2\), the same difference is at most \((219/8)\,\|f\|\,\theta^{m/(2t)}\). Along this class, the periodic states converge to the same \(\omega\) as \(m\to\infty\). Lemma 2 and Theorem 3 of YM-R119 are used as stated and are not re-derived. The estimate for a general period in the proof of Lemma 1 of YM-R119 is used as written and is not re-derived.

The same conclusion is not proved when two sides leave the dyadic grid, nor when one side exceeds \(2L\). The thresholds \(1/45\) and \(1/19\) are not the seed threshold.

6. **Planes that dominate \((n_k,2n_k)\), conditional on the seed.** Assume the seed at \(t\), in the form \(\kappa(t)\le\kappa_0\le 1/80\). Assume the transfer identifications, the symmetry of the plane, and the positive sectors used in Section 6 of the review. Assume that each sector, at those fixed transverse sides, is an ordinary trace in each plane side, and that the vacuum free energy satisfies `TwoDir`, including the contraction at cost at most \(1/9\), as `area_law_at` requires. That contraction is not re-derived. For an integer \(k\ge 0\) let \(n_k=2^{k+3}t\), and let \(a,b\) belong to the grid \(I_k\) of Theorem 2 of YM-R118. Let \(x_1,x_2\) be positive integers with \(\min(x_1,x_2)\ge n_k\) and \(\max(x_1,x_2)\ge 2n_k\). Then on the box \((x_1,x_2,a,b)\),
$$
-\log\rho\ >\ \frac{\log 100}{128}\,\frac{x_1x_2}{t^2}\ >\ \frac{x_1x_2}{28\,t^2}.
$$
The non-strict form of the first comparison is display (C) in Section 6 of the review. Theorem 2 and the cost bound (C1) of YM-R118, inequality (2) in Step 1 of Theorem 1 of YM-R107b, and display (A) of the review are used as stated and are not re-derived. The statement `area_law_at` was read and was not built. The scale \(n_k\) is a hypothesis: one fixed multiple of \(t\), independent of \(a\) and \(b\), is not obtained. The transverse sides stay in \(I_k\). The thresholds \(1/45\) and \(1/19\) are not the seed threshold. No step distinguishes \(SU(2)\) from \(U(1)\).

7. **The written Wilson bound stays on the square.** Theorem 2 of YM-R107b, as written, bounds a rectangular Wilson loop on the lattice \(L\times L\times\ell_3\times\ell_4\), with \(L=2^{m+1}n\), \(1\le T\le L\), and \(1\le R\le L/2\). Step 1 uses the exponent \(T/L\). Step 2 uses that same length both as the spatial circle and as the time extent. The flux it inserts is \(\rho(B_m)\) on the rectangle \(B_m=(2^mn,2^{m+1}n)\), whose aspect ratio is \(2\). The same text does not give a torus \(L_1\times L_2\). Theorem 3 (c) of YM-R118 is that square bound, applied with \(n=n_k\) and \(m=0\). The missing step is a rewrite of those two steps with two lengths. Item 6 does not supply it.

8. **The flux coefficient needs a small vacuum cost.** The symmetric ordinary traces \(A_0=2^{x_1}+2^{x_2}\) and \(A_1=1\) satisfy \(\rho(8,16)<1/300\) and \(h>\log 2>1/200\). At \(t=1\), the coefficient \(-\log\rho>(\log 100)\,x_1x_2/128\) holds at \((8,16)\) and fails at \((20,40)\). The plane \((20,40)\) dominates \((8,16)\). Item 6 is not claimed for this pair. The pair is not a Wilson pair. No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not used.

9. **One power-sum family cannot meet a small seed and break the factor.** Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(Z=R^V+\sum_{i=1}^4 K^{V/x_i}\). If \(K\ge R^t\), then \(\kappa(t)>\log 2>1/2>1/80\). If \(R\ge 2\) and \(K\le R^t-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side, so \(p_1(X_\ell)<(\ell/L)\,p_1(X)\) whenever \(L<\ell\le 2L\). Thus \(\kappa(t)\le 1/80\) puts the trace in the second case. The converse is false: \(R=20\), \(K=19\), \(t=1\) has \(K=R^t-1\) and \(\kappa(1)>\log 2\). The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). Item 12 shows that the factor fails for an ordinary trace that is not permutation invariant. The factor for a permutation-invariant ordinary trace remains open.

10. **The six pair powers split at \(R^{2t^2}\).** Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(Z=R^V+\sum_{i<j}K^{x_ix_j}\). If \(K\ge R^{2t^2}\), then \(\kappa(t)>\log 2>1/2>1/80\). If \(R\ge 2\) and \(K\le R^{2t^2}-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. Whenever \(L<\ell\) and both boxes have all four sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
Thus \(\kappa(t)\le 1/80\) puts the trace in the second case. The converse is false. At \(R=2\), \(K=3\), and \(t=1\), one has \(K=R^{2t^2}-1\) and \(\kappa(1)>\log 2\). At \(R=2\), \(K=2\), and \(t=1\), the same inequality \(K\le R^{2t^2}-1\) holds, \(\kappa(1)<\log 2\), and \(\kappa(1)>1/80\). The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). Item 12 shows that the factor fails for an ordinary trace that is not permutation invariant. The factor for a permutation-invariant ordinary trace remains open.

11. **The summed triple powers split at \(K^{20t^3}\) against \(R^{8t^4}\).** Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(Z=R^V+K^{\sum_i V/x_i}\). If \(K^{20t^3}\ge R^{8t^4}\), then \(\kappa(t)>\log 2>1/2>1/80\). If \(K^{20t^3}<R^{8t^4}\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. Whenever \(L<\ell\) and both boxes have all four sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
Thus \(\kappa(t)\le 1/80\) puts the trace in the second case. The converse is false. At \(R=10\), \(K=2\), and \(t=1\), one has \(K^{20}<R^8\) and \(\kappa(1)>1/80\). At \(R=11\), \(K=2\), and \(t=1\), the same inequality \(K^{20}<R^8\) holds and \(\kappa(1)<1/80\). Strict decrease does not characterize the cut: at \(R=4\), \(K=2\), and \(t=1\), one has \(K^{20}>R^8\) and the cube step from transverse side \(2\) to \(3\) still decreases, while at \(R=2\), \(K=2\), and \(t=1\) that step increases. The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). Item 12 shows that the factor fails for an ordinary trace that is not permutation invariant. The factor for a permutation-invariant ordinary trace remains open.

12. **The pure factor fails for an ordinary trace with small seed cost.** Let \(R=2^{16}\) and
$$
Z=R^{x_1}+\sum_{i=1}^4 2^{V/x_i}.
$$
This partition function is an ordinary trace in every direction. It is not permutation invariant. At \(t=1\),
$$
\kappa(1)<\frac1{80},
$$
and, with every side of the three boxes an integer at least \(2\),
$$
p_1(4,8,3,8)>\frac32\,p_1(4,8,2,8),\qquad p_1(4,8,4,8)>2\,p_1(4,8,2,8).
$$
The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). Item 13 gives the factor for three permutation-invariant gas families. The comparison for every permutation-invariant ordinary trace remains open. Items 9, 10, 11, 15, and 16 are not counterexamples to that comparison, and neither is item 13.

13. **Three permutation-invariant gases obey the factor.** Let \(0<u<1\). The pair gas
$$
Z=\prod_{1\le i<j\le 4}\big(1+u^{x_ix_j}\big)^{x_ax_b},
$$
with \(\{a,b\}=\{1,2,3,4\}\setminus\{i,j\}\), is a permutation-invariant ordinary trace. If one transverse side changes from \(L\) to \(\ell>L\), then on every positive integer box
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
The restrictions \(\ell\le 2L\) and sides at least \(2t\) are not used. At \(u=1/64\) and \(t=1\), one has \(0<\kappa(1)<1/80\). The triple gas \(Z=\prod_{m=1}^4\big(1+u^{V/x_m}\big)^{x_m}\) is a permutation-invariant ordinary trace with the same strict factor on every positive integer box. At \(u=1/8\) and \(t=1\), one has \(0<\kappa(1)<1/80\). The product of the ordinary gas of Section 1 at parameter \(1/4096\), the pair gas at parameter \(1/128\), and the triple gas at parameter \(1/16\) is a permutation-invariant ordinary trace. It satisfies \(0<\kappa(1)<1/80\), and the factor is strict on every positive integer box. These three families are not the comparison for every permutation-invariant ordinary trace. They are not the families of items 9, 10, and 11, and they are not the trace of item 12. The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\).

14. **A seed cost at most \(1/80\) forces a simple dominant eigenvalue.** Let \(Z(t)=\sum_i m_i\lambda_i^t\) be an ordinary trace in the side \(t\), with integers \(m_i\ge 1\) and \(\lambda_i\ge 0\), not all zero, and let \(m\) be the total multiplicity of the largest eigenvalue. For every positive integer \(s\), \(Z(s)^2\ge m\,Z(2s)\), with equality if and only if every positive eigenvalue equals that largest value. If \(m\ge 2\), the doubling cost is at least \(\log 2\). Equality holds for a pure spectrum of multiplicity \(2\), so a strict excess over \(\log 2\) is not claimed. Section 2 gives \(\log 2>1/2>1/80\), hence \(m\ge 2\) forces the cost above \(1/80\). Therefore \(\kappa(t)\le 1/80\) forces the dominant eigenvalue on the seed box \((t,2t,2t,2t)\), in direction \(1\), to be simple. The same conclusion is not claimed on any other box. The pure factor is not a consequence. The symmetric sum \(\sum_j R^{x_j}+\sum_i 2^{V/x_i}\) has seed cost above \(\log 2\) at \(R=2\) and at \(R=2^{16}\), and it is not charged. The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\).

15. **Four single powers split at \(R^{4t^3}\).** Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(Z=R^V+\sum_{i=1}^4 K^{x_i}\). If \(K\ge R^{4t^3}\), then \(\kappa(t)>\log 2>1/2>1/80\). If \(R\ge 2\) and \(K\le R^{4t^3}-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. Whenever \(L<\ell\) and both boxes have all four sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
The restriction \(\ell\le 2L\) is not used. Thus \(\kappa(t)\le 1/80\) puts the trace in the second case. The converse is false. At \(R=2\), \(K=15\), and \(t=1\), one has \(K=R^{4t^3}-1\) and \(\kappa(1)>\log 2\). Strict decrease does not characterize the cut. At \(R=2\), \(K=16\), and \(t=1\), one has \(K=R^{4t^3}\) and \(\kappa(1)>\log 2\), while the step from transverse side \(2\) to \(3\) on \((2,2,2,2)\) still decreases. At \(R=3\), \(K=2\), and \(t=1\), one has \(K\le R^{4t^3}-1\) and \(\kappa(1)<1/80\). At \(R=2\), \(K=2\), and \(t=2\), one has \(K\le R^{4\cdot 8}-1\) and \(\kappa(2)<1/80\). The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). This family is not the comparison for every permutation-invariant ordinary trace. It is not the family of item 9, item 10, item 11, or item 13, and it is not the trace of item 12.

16. **One power of the sum of the sides splits at \(R^{2t^3}\).** Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(Z=R^V+K^{x_1+x_2+x_3+x_4}\). If \(K\ge R^{2t^3}\), then \(\kappa(t)>\log 2>1/2>1/80\). If \(R\ge 2\) and \(K\le R^{2t^3}-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. Whenever \(L<\ell\) and both boxes have all four sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
The restriction \(\ell\le 2L\) is not used. Thus \(\kappa(t)\le 1/80\) puts the trace in the second case. The converse is false. At \(R=2\), \(K=3\), and \(t=1\), one has \(K=R^{2t^3}-1\) and \(\kappa(1)>\log 2\). Strict decrease does not characterize the cut. At \(R=2\), \(K=4\), and \(t=1\), one has \(K=R^{2t^3}\) and \(\kappa(1)>\log 2\), while the step from transverse side \(2\) to \(3\) on \((2,2,2,2)\) still decreases. At \(R=4\), \(K=2\), and \(t=1\), one has \(K\le R^{2t^3}-1\) and \(\kappa(1)<1/80\). At \(R=3\), \(K=2\), and \(t=1\), the seed cost is below \(\log 2\) and above the screen \(80Z^2<81Z_d\), so a cost below \(\log 2\) is not a cost below \(1/80\). At \(R=2\), \(K=2\), and \(t=2\), one has \(K\le R^{2\cdot 8}-1\) and \(\kappa(2)<1/80\). The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). This family is not the comparison for every permutation-invariant ordinary trace. It is not the family of item 9, item 10, item 11, item 13, or item 15, and it is not the trace of item 12.

## Labels

| Statement | Label |
|---|---|
| The gas at \(u=1/1280\) and \(Z=1+2^{-V}\) meet \(\kappa<1/80\) and have opposite monotonicity | **conjectured** for the trace identities, which are those of Section 5 of YM-R114b; the integer comparisons are **reproduced** by `seed_monotone.rs` |
| The gas saturates \(\ell/L\), and the \(K=2\) cube cost exceeds \(\log 2\) | **conjectured**: a paper proof in Section 2. The integers \(361>8\) and \(80>2\) are **reproduced** |
| The one-side bound in item 3 | **conjectured**: a paper proof in Section 3. Lemma 1 and Lemma 2 of YM-R112 are not re-derived |
| The comparisons \(p_3(2,2,2,2)\le\kappa(1)\) for \(K=2\) and for \(K=3\) | **reproduced** by `seed_monotone.rs`. These are the case \(k=0\), \(M=2t\) only |
| Item 4: \(\kappa(2)<1/80\) and the failure of the factor \(3/2\) | **conjectured**: a paper proof in Section 4. The integers are **reproduced** by `offgrid_period.rs` |
| Item 5, one side off the grid at bounded aspect ratio | **conjectured**: a paper proof in Section 5, conditional on the seed. Lemma 1, Lemma 2, and Theorem 3 of YM-R119 are not re-derived. The constants are **reproduced** by `offgrid_period.rs` |
| Item 6, planes that dominate \((n_k,2n_k)\) | **conjectured**: a paper argument in Section 6, conditional on the seed. Theorem 2, (C1), inequality (2), display (A), and `area_law_at` are not re-derived. The integers are **reproduced** by `plane_coeff.rs` |
| Removing the scale \(n_k\); a Wilson loop on \(L_1\times L_2\) | not claimed |
| Item 7, the square restriction in the written Wilson bound | a reading of Theorem 2 of YM-R107b and of Theorem 3 (c) of YM-R118. It is not a new bound |
| The fourteen pure-factor comparisons of Section 8, and the repaired and seeded bounds on those boxes | **reproduced** by `positive_traces.rs`. The pure factor is not claimed in general |
| The period comparison on the two matrices of Section 8 | **reproduced** by `positive_traces.rs`. It is not a Wilson observable and not the constant \(219/8\) |
| Item 8, the flux coefficient without a small vacuum cost | **conjectured**: a paper proof in Section 8. The integers are **reproduced** by `positive_traces.rs` |
| Item 9, the pure factor for \(R^V+\sum_i K^{V/x_i}\) | **conjectured**: a paper proof in Section 9. It is not the general factor. The integers are **reproduced** by `pure_factor_family.rs` |
| Item 10, the pure factor for \(R^V+\sum_{i<j}K^{x_ix_j}\) | **conjectured**: a paper proof in Section 10. It is not the general factor. The integers are **reproduced** by `pure_factor_pairs.rs` |
| Item 11, the pure factor for \(R^V+K^{\sum_i V/x_i}\) | **conjectured**: a paper proof in Section 11. It is not the general factor. The integers are **reproduced** by `pure_factor_triples.rs` |
| Item 12, \(\kappa(1)<1/80\) and the failure of \(\ell/L\) for \(R^{x_1}+\sum_i 2^{V/x_i}\) | **conjectured**: a paper proof in Section 12. The integers are **reproduced** by `pure_factor_counter.rs`. The permutation-invariant case is not claimed |
| Item 13, the factor for the pair gas, the triple gas, and their product with the ordinary gas | **conjectured**: a paper proof in Section 13. It is not the factor for every permutation-invariant trace. The integers are **reproduced** by `pure_factor_sym.rs` |
| Item 14, \(m\ge 2\) forces the doubling cost to be at least \(\log 2\), hence above \(1/80\) | **conjectured**: a paper proof in Section 14. Equality holds for a pure spectrum of multiplicity \(2\). The integers are **reproduced** by `dominant_mult.rs`. The pure factor is not claimed |
| Item 15, the pure factor for \(R^V+\sum_i K^{x_i}\) | **conjectured**: a paper proof in Section 15. It is not the general factor. The integers are **reproduced** by `pure_factor_singles.rs` |
| Item 16, the pure factor for \(R^V+K^{x_1+x_2+x_3+x_4}\) | **conjectured**: a paper proof in Section 16. It is not the general factor. The integers are **reproduced** by `pure_factor_sumexp.rs` |
| The coefficient of item 6 on the sampled planes of Section 8, for the two sector traces | **conjectured** for every dominating plane of \(S_b\), and for every plane of \(S_a\): a paper proof in Section 8. The sampled planes are **reproduced** |
| Convergence along every integer box; both transverse sides off the grid | not claimed |
| The seed for the Wilson theory | not claimed |

## 1. Both directions, with room to spare under \(1/80\)

An ordinary trace, in one side, is a finite sum \(\sum_i m_i\lambda_i^t\) with integers \(m_i\ge 1\) and \(\lambda_i\ge 0\). Section 5 of YM-R114b records two permutation-invariant examples.

**Increase.** For \(0<u<1\) and \(V=x_1x_2x_3x_4\),
$$
p_1(x)=x_2x_3x_4\,\pi(x_1),\qquad\pi(t)=\log\frac{(1+u^t)^2}{1+u^{2t}}.
$$
The same section records that this \(p_1\) comes from an ordinary trace and that \(\pi(t)>0\). Thus \(p_1\) is strictly increasing in each transverse side, and changing one transverse side from \(L\) to \(\ell\) multiplies \(p_1\) by \(\ell/L\).

The series for \(e^y\) exceeds \(1+y\) when \(y>0\), so \(y<e^y-1\). With \(q=u^t\),
$$
e^{\pi(t)}-1=\frac{2q}{1+q^2}<2q=2u^t,
$$
because the denominator is strictly greater than \(1\). Hence \(\pi(t)<2u^t\). At the seed box \((t,2t,2t,2t)\),
$$
\kappa(t)=(2t)^3\pi(t)=8t^3\pi(t)<16t^3 u^t.
$$
At \(t=1\) and \(u=1/1280\), the right-hand side is \(16/1280=1/80\), so \(\kappa(1)<1/80\). The transcript checks \(16\cdot 80=1280\). At the second value \(u=1/2048\), which was not used to choose the factor \(16\), the same bound is \(16/2048=1/128\). The transcript checks \(16\cdot 128=2048\) and \(80<128\), so this second gas also satisfies \(\kappa(1)<1/80\), and it is still strictly increasing.

**Decrease.** Section 5 of YM-R114b shows that \(Z=1+2^{-V}\) is an ordinary trace, that
$$
p_1=\log\frac{(1+2^{-V})^2}{1+2^{-2V}}
$$
is strictly decreasing in each transverse side, and that the cost stays positive. For the seed, put \(q=2^{-V}\). Then
$$
e^{p_1}-1=\frac{2q}{1+q^2}<2q,
$$
so \(0<p_1<2q\). On \((t,2t,2t,2t)\) one has \(V=8t^4\). For every integer \(t\ge 1\), \(V\ge 8\) and \(2q\le 2^{1-8}=1/128\). The transcript checks \(2^7=128\) and \(80<128\), so \(0<\kappa(t)<1/128<1/80\).

The two models use no fact that fails for \(U(1)\). They do not show that a Wilson partition function is monotone in either direction.

## 2. The factor \(\ell/L\), and the sum that does not meet the seed

Item 1 gives a model with \(\kappa(1)<1/80\) on which \(p_1(X_\ell)=(\ell/L)\,p_1(X)\). A uniform coefficient strictly smaller than \(\ell/L\) would fail on that model. The seed inequality does not restore a smaller factor.

Section 5 of YM-R114b shows that \(Z=\sum_{i=1}^4 K^{V/x_i}\), for an integer \(K\ge 2\), is an ordinary trace, and that no finite factor of the two lengths bounds the cost at transverse length \(3\) by the cost at transverse length \(2\). That family is not a counter-model under the seed. For \(K=2\) and the cube \((t,2t,2t,2t)\), the volume is \(8t^4\). The partition function is \(2^{8t^3}+3\cdot 2^{4t^3}\), and doubling the first side produces \(4\cdot 2^{8t^3}\). With \(w=2^{4t^3}\),
$$
e^{\kappa(t)}=\frac{(w+3)^2}{4}.
$$
For \(t\ge 1\), \(w\ge 16\), so \(e^{\kappa(t)}\ge 361/4\). The transcript checks \(19^2=361\) and \(361>8\), hence \(361/4>2\). The tail of the series for \(e\), from degree \(2\) on, is strictly less than \(\sum_{j\ge 1}2^{-j}=1\), because \(1/k!\le 2^{1-k}\) for \(k\ge 2\), with equality only at \(k=2\), and every later degree is present. Thus \(e<1+1+1=3<4\), so \(\log 2>1/2\). The transcript checks \(80>2\), hence \(1/2>1/80\). Therefore \(\kappa(t)>\log 2>1/80\). The four-power sum at \(K=2\) lies outside the seed hypothesis. Section 4 gives a different ordinary trace that meets \(\kappa(2)<1/80\) and still breaks \(\ell/L\), on a box shorter than that scale. Section 12 breaks the factor on boxes whose sides are all at least \(2t\), for a trace that is not permutation invariant.

## 3. One integer between two dyadic lengths

Conditional on the seed, in the form \(\kappa(t)\le\kappa_0\le 1/80\). The hypotheses (P), nonnegative costs, (M), and (S) are those of Section 1 of YM-R112. The one-side form of Lemma 1, including the fourth-side sentence at line 64 of that note, and Lemma 2 at lines 79–80, are used as stated. They are not re-derived here.

Let \(n=2^kt\), \(L=2^ct\) with \(c\ge 1\), and \(M=2^dt\) with \(d\ge 1\). Write \(X=(n,2n,L,M)\) and \(D_1X=(2n,2n,L,M)\). The claim is
$$
p_3(D_1X)\le(2^{k+1}-1)^2\left(\frac{M}{t}-1\right)\kappa(t).
$$

By (M), applied \(c\) times on side 3, the cost at side \(L\) is at most the cost at side \(t\):
$$
p_3(2n,2n,L,M)\le p_3(2n,2n,t,M).
$$
Swap coordinates 1 and 3. By (P),
$$
p_3(2n,2n,t,M)=p_1(t,2n,2n,M).
$$
The one-side form, with base side \(t\) and with the third side grown from \(2t\) to \(2^{k+1}t\), has factor \(2^{k+1}-1\). The second side \(2n\) and the fourth side \(M\) are the arbitrary sides in that statement. Thus
$$
p_1(t,2n,2^{k+1}t,M)\le(2^{k+1}-1)\,p_1(t,2n,2t,M).
$$
Swap coordinates 2 and 3. Side 1 is fixed, so
$$
p_1(t,2n,2t,M)=p_1(t,2t,2n,M).
$$
Grow the third side from \(2t\) to \(2^{k+1}t\) again:
$$
p_1(t,2t,2n,M)\le(2^{k+1}-1)\,p_1(t,2t,2t,M).
$$
The fourth-side form grows \(M=2^dt\) from \(2t\). The factor is \(2^d-1=M/t-1\), and the right-hand box is the seed box. Therefore
$$
p_1(t,2t,2t,M)\le\left(\frac{M}{t}-1\right)\kappa(t).
$$
The three displayed factors multiply. This is the claim on \(p_3(D_1X)\).

Section 5 of YM-R114b, under the ordinary-trace hypothesis in the side that moves, gives
$$
p_1(n,2n,\ell,M)\le\frac{\ell}{L}\left(p_1(X)+\frac12 p_3(D_1X)\right)
$$
for \(L\le\ell\le 2L\). Substitute the bound on \(p_3(D_1X)\). Lemma 2 supplies the second display in the Result, because \(L\) and \(M\) are dyadic multiples of \(t\) and both are at least \(2t\).

The extra term carries \(\kappa(t)\), not \(\theta^{2^k}/40\). For \(k\ge 1\) it is the leading term. The product of that term with \(\ell/L\) is not shown to be at most \(1/19\).

The transcript checks the integer \((2^{2}-1)^2(2-1)=9\) and the integer \((2^{1}-1)^2(2-1)=1\). Those are counts of the factors, not costs. It also checks \(p_3(2,2,2,2)\le\kappa(1)\) for the four-power sums at \(K=2\) and at \(K=3\). That box is the case \(k=0\), \(n=t=1\), \(L=M=2\), in which every factor equals \(1\), so the inequality is \(p_3(D_1X)\le\kappa(t)\). Neither value of \(K\) was used to choose the factors. The case \(k\ge 1\) is not in the transcript.

## 4. A seed at one scale, and a shorter box

Let \(V=x_1x_2x_3x_4\) and
$$
Z(x)=2^V+\sum_{i=1}^4 3^{V/x_i}.
$$
In direction 1 the five terms are an ordinary trace: the eigenvalue \(2^{x_2x_3x_4}\) has multiplicity 1, the eigenvalue 1 has multiplicity \(3^{x_2x_3x_4}\), and for each \(j\in\{2,3,4\}\) the eigenvalue \(3^{V/(x_1x_j)}\) has multiplicity 1. Each multiplicity is an integer at least 1. The same list is available after any permutation of the sides, so the trace is permutation invariant. It is not a Wilson partition function.

On \((2,4,4,4)\) the volume is \(128\), and \(Z=2^{128}+3^{64}+3^{33}\). On \((4,4,4,4)\) the volume is \(256\), and \(Z=2^{256}+4\cdot 3^{64}\). The comparison \(3^5=243<256=2^8\) gives \(3^{60}<(2^8)^{12}=2^{96}\), hence \(3^{64}=81\cdot 3^{60}<81\cdot 2^{96}\). Since \(81<128=2^7\), one has \(3^{64}<2^{103}\). Likewise \(3^{33}=27\cdot(3^5)^6<27\cdot 2^{48}\), and \(27<32=2^5\), so \(3^{33}<2^{53}\). Therefore
$$
Z(2,4,4,4)<2^{128}+2^{103}+2^{53}<2^{128}+2^{104}.
$$
The square of the last integer is \(2^{256}+2^{233}+2^{208}\). Eighty times that square is strictly less than \(81\cdot 2^{256}\), because
$$
2^{256}-80\cdot 2^{233}-80\cdot 2^{208}=2^{208}\big(2^{48}-5\cdot 2^{29}-80\big)
$$
and \(2^{48}-5\cdot 2^{29}=2^{29}(2^{19}-5)>80\). The doubled partition function is strictly larger than \(2^{256}\), so
$$
80\,Z(2,4,4,4)^2<81\cdot 2^{256}<81\,Z(4,4,4,4).
$$
Hence \(e^{\kappa(2)}<81/80\). The series \(e^y>1+y\) for \(y>0\) gives \(\log(81/80)<1/80\), and therefore \(\kappa(2)<1/80\). The transcript checks \(3^5=243\), \(243<256\), \(81<128\), \(27<32\), and \(2^{29}(2^{19}-5)>80\).

At the pair \((1,2,2,2)\) and \((1,2,2,3)\),
\begin{align*}
Z(1,2,2,2)&=2^8+3^8+3\cdot 3^4=7060,\\
Z(2,2,2,2)&=2^{16}+4\cdot 3^8=91780,\\
Z(1,2,2,3)&=2^{12}+3^{12}+2\cdot 3^6+3^4=537076,\\
Z(2,2,2,3)&=2^{24}+3\cdot 3^{12}+3^8=18378100.
\end{align*}
The inequality \(p_1(1,2,2,3)\le(3/2)\,p_1(1,2,2,2)\) clears to
$$
Z(1,2,2,3)^4\cdot Z(2,2,2,2)^3\le Z(2,2,2,3)^2\cdot Z(1,2,2,2)^6.
$$
Both sides are integers below \(2^{128}\). The transcript evaluates them and finds the left side larger, so the factor \(3/2\) fails. The side of length \(1\) is shorter than the seed scale \(2\). The same trace was not shown to break the factor on a box whose four sides are at least \(4\).

## 5. One period off the grid

Conditional on the seed at \(t\). The transfer hypotheses are those of Lemma 1 of YM-R119: the operator in the direction being varied is nonnegative and trace class, and its kernel is pointwise positive. They are not re-derived.

The proof of that lemma states, for every period \(k\ge s+h\),
$$
\big|\langle f\rangle_k-\bar f\big|\le 2\|f\|\,\epsilon(h),
$$
with one and the same \(\bar f\), before it specializes to the periods \(\ell\) and \(2\ell\). Here \(\epsilon(h)\le p/(1-p)\), and the same proof records \(4p/(1-p)\le 5p\) whenever \(p\le 1/5\). Any two periods at least \(s+h\) therefore differ by at most \(5p\|f\|\). This reading is the sentence in that proof. It is not a new estimate.

Let \(a,b,c,L,\ell,m\) and the integer \(q\ge 5\) be those of item 5, and put \(h=L/2\), so \(h=2^{q-1}t\ge 16t\). Both \(L\) and \(\ell\) are at least \(2h\). The support has extent at most \(m/2\), and \(m\le L\), so the extent in the fourth direction is at most \(h\). The box \((a,b,c,h)\) is dyadic. Its fourth side is at least \(t\), and the other three sides lie between \(2t\) and \(4h\). Lemma 2 of YM-R119, used as stated, gives
$$
p_4(a,b,c,h)\le\frac{27}{40}\,\theta^{h/t}=\frac{27}{40}\,\theta^{L/(2t)}.
$$
For \(\theta\le 1/2\) and \(h/t\ge 16\) the right side is at most \((27/40)\,2^{-16}\). The transcript checks \(27\cdot 5<40\cdot 2^{16}\), so this is strictly less than \(1/5\), and the period comparison applies. The two expectations differ by at most
$$
5\cdot\frac{27}{40}\,\|f\|\,\theta^{L/(2t)}=\frac{27}{8}\,\|f\|\,\theta^{L/(2t)}.
$$
The transcript checks \(5\cdot 27=135\) and \(135\cdot 8=40\cdot 27\). Theorem 3 of YM-R119, applied to the dyadic box \((a,b,c,L)\) and used as stated, supplies the term \(24\|f\|\,\theta^{m/(2t)}\).

Since \(L\ge m\) and \(0<\theta\le 1/2\), one has \(\theta^{L/(2t)}\le\theta^{m/(2t)}\). The sum of the two terms is at most \((219/8)\,\|f\|\,\theta^{m/(2t)}\). The transcript checks \(24\cdot 8+27=219\). As \(m\to\infty\) through this class, the bound tends to \(0\).

The restriction \(a,b,c\le 2L\) is the hypothesis \(4h\) in Lemma 2. Item 3 does not remove it. At \(\kappa(t)=1/80\), \(k\ge 2\), and \(M=2t\), the extra term in item 3 is at least
$$
\frac12(2^{3}-1)^2\cdot\frac1{80}=\frac{49}{160}.
$$
The transcript checks \(2^3-1=7\), \(7^2=49\), \(2\cdot 80=160\), and \(49>32\), so \(49/160>1/5\). A bound larger than \(1/5\) does not open Lemma 1. The missing step for one off-grid side and an arbitrary aspect ratio is a substitute for Lemma 2 when a transverse side lies in an interval \([L,2L]\) and another side is longer than \(4h\).

Two sides off the grid make the half-period box fail to be dyadic, so Lemma 2 does not apply. Item 3 bounds only the plane \((n,2n)\), and its extra term need not lie under \(1/5\).

## 6. Planes that dominate the reference rectangle

Conditional on the seed at \(t\). The transfer identifications, the symmetry of the plane, and the positive sectors are those assumed in Section 6 of the review. They are not re-derived. Each sector is assumed to be an ordinary trace in each plane side, at the transverse sides under consideration, so that the normalized free energies \(H_e=F_e/(x_1x_2)\) are nonincreasing in each plane side. That monotonicity is the argument in Section 1 of the review. It is not re-derived, and it is not a monotonicity of \(\rho\).

For \(k\ge 0\) put \(n_k=2^{k+3}t\) and
$$
I_k=\{2^jt:1\le j\le 2k+6\},
$$
as in Theorem 2 of YM-R118. The largest element is \(W_k=2^{2k+6}t\). In that note \(w_k=2^{2k+5}t\), so \(2w_k=W_k\) and the two descriptions of the grid agree. The transcript checks \(2\cdot 2^{2k+5}=2^{2k+6}\) for \(0\le k\le 10\).

Let \(a,b\in I_k\), and let \(x_1,x_2\) be positive integers with \(\min(x_1,x_2)\ge n_k\) and \(\max(x_1,x_2)\ge 2n_k\). Write \(B=(n_k,2n_k)\) and \(d=2n_k^2\). Theorem 2 gives \(\rho(B)\le R_k=\frac13\,100^{-4^k}\). The two expressions for this ratio agree on the nose: if \(Z=A_0+A_1\) and \(Z^v=A_0-A_1\), then \((Z-Z^v)/(Z+Z^v)=A_1/A_0\). The positive-sector hypothesis makes \(0<\rho\), so \(U(B)=-\log\rho(B)\) is finite and
$$
U(B)\ge\log 3+4^k\log 100.
$$
On the reference rectangle this is stronger than the coefficient in item 6. The area of \(B\) is \(d=128\cdot 4^k t^2\), so \((\log 100)/128\cdot d/t^2=4^k\log 100\), and Theorem 2 still has the extra \(\log 3\).

(C1) gives \(p_1(\log Z;B)\le 1/200\). The transcript checks \(200>19\), so this cost is at most \(1/19\), the hypothesis of Theorem 1 of YM-R107b. Inequality (2) of that theorem is \(\kappa^{(0)}\le\kappa\) at the same rectangle, hence the vacuum cost \(h=p_1(F_0;B)\) satisfies \(0\le h\le 1/200\). The lower bound is the nonnegativity of a vacuum doubling cost. The last step of the proof of (2) is \(e^{-\kappa}(2+\rho)\ge\rho\). Here \(0<\rho\le R_k\le 1/3\). The transcript checks \(1/3<1\). For \(0<y<2/3\),
$$
\sum_{m\ge 2}\frac{y^m}{m!}\ <\ \sum_{m\ge 2}\frac{y^m}{2}\ =\ \frac{y^2}{2(1-y)}\ <\ y,
$$
because \(m!\ge 2\) for \(m\ge 2\), the degree \(m=3\) has \(3!=6>2\), and \(y<2(1-y)\). Thus \(e^y<1+2y\). The transcript checks \(2!=2\), \(3!=6\), and \(3!>2\). At \(y=1/200\) one has \(2y=1/100\), and the transcript checks \(1/200<1/2\), \(1/200<2/3\), and \(2/200=1/100\). For \(0<\kappa\le 1/200\), \(e^\kappa-1<1/100\), so \(2/(e^\kappa-1)>200>1>\rho\). At \(\kappa=0\) the step is \(2+\rho\ge\rho\).

Display (A) is the subtraction in Section 1 of the review, after an appeal to `area_law_at` with the second function identically zero, with \(k=0\), with \(q=12h/5\), and with floor \(v=F_0(B)\). The statement of `area_law_at`, at lines 269–274 of `ledger/evidence/YM-R107/TwoDirectionAt.lean`, assumes `TwoDir` for both functions, \(\kappa(F_0)\le 1/19\), \((12/5)\kappa(F_0)\le q\le 12/95\), and a floor \(v\) at one rectangle \((2^k n,2^{k+1}n)\). It concludes a lower bound on the difference of the two functions on the dilated rectangles of aspect ratio \(2\). The proof of that statement was not checked, and the file was not built. The zero function meets `TwoDir` as defined at lines 42–47 of the same file: every doubling cost is zero, hence nonnegative, and the quadratic bound holds because both sides are zero. That reading is not a kernel check.

With \(q=12h/5\) and with the scale index \(k=0\), the error term in the conclusion is \((17/60)q=(17/25)h\). The transcript checks \(17\cdot 12=204\), \(60\cdot 5=300\), and both \(204\cdot 25\) and \(300\cdot 17\) equal \(5100\). The hypothesis \(q\le 12/95\) is \(h\le 1/19\), because \((12/5)\cdot(1/19)=12/95\), and the transcript checks \(5\cdot 19=95\). Dividing the resulting bound by the area \(4^j\cdot d\) of the dilated rectangle gives
$$
H_0(B_j)\ge\frac{F_0(B)-(17/25)h}{d}.
$$
Since \(4^j=2^{2j}\), the area divided by \(n^2\) is \(2\cdot 4^j\). The transcript checks that ratio for \(0\le j\le 4\). Symmetry of \(F_0\) lets the longer side of \(B_j\) be placed on either coordinate, so for every finite plane some dilated rectangle dominates it. Since \(H_0\) is nonincreasing, \(H_0\) on that plane is at least \(H_0(B_j)\). If the ordered plane dominates \(B\), the same monotonicity gives \(H_1\le H_1(B)\). Subtraction is display (A), with the actual value of \(U(B)\). The sharp numerator \(-\log r_*\) is not used. The hypothesis \(\min(x_1,x_2)\ge n_k\) and \(\max(x_1,x_2)\ge 2n_k\) is exactly that domination. A square of side \(n_k\) fails the second inequality and is not included.

Now \((17/25)h\le 17/5000\). The transcript checks \(25\cdot 200=5000\). Put \(y=17/5000\). The transcript checks \(17/5000<1/2\) and \(17/5000<2/3\). The series bound gives \(e^y<1+2y=5034/5000\). The transcript checks \(5000+34=5034\) and \(5034<10000\), so \(1+2y<2<3\). Therefore \(\log 3>y\), and
$$
U(B)-\frac{17}{25}h\ >\ 4^k\log 100.
$$
Display (A) yields \(U(x_1,x_2)/(x_1x_2)>4^k\log 100/d\). The identity \(d=2n_k^2=128\cdot 4^k t^2\) cancels \(4^k\). The transcript checks it for \(0\le k\le 10\). Hence
$$
-\log\rho\ >\ \frac{\log 100}{128}\,\frac{x_1x_2}{t^2}.
$$
The review writes the non-strict comparison. It follows from the strict one.

The comparison with \(1/28\) is \(e^{32/7}<100\). It is not read off the decimal in the proof of Theorem 3 of YM-R118. Let \(S=\sum_{m=0}^{15}4^m/m!\). The remainder satisfies \(e^4-S<4^{15}/(3\cdot 15!)\), because \((15+j)!/15!\ge 16^j\), with equality only at \(j=1\), and \(\sum_{j\ge 1}(1/4)^j=1/3\). The transcript checks \(16\cdot 17=272>256=16^2\) and \(4-1=3\). Therefore
$$
3\cdot 15!\cdot e^4\ <\ 3\sum_{m=0}^{15}4^m\cdot\frac{15!}{m!}+4^{15}.
$$
The transcript evaluates the right-hand side as \(214189829810176\) and \(55\cdot 3\cdot 15!\) as \(215766270720000\), and finds the first smaller. Thus \(e^4<55\). The same transcript checks \(20^7=1280000000>1071794405=55\cdot 11^7\), so \((20/11)^7>55\). Combining these, \(e^4<(20/11)^7\), hence \(e^{4/7}<20/11\), and
$$
e^{32/7}=e^4\cdot e^{4/7}\ <\ 55\cdot\frac{20}{11}\ =\ 100.
$$
The last equality is \(55\cdot 20=11\cdot 100\), both of which the transcript checks equal \(1100\). Therefore \((\log 100)/128>1/28\).

The coefficient uses the factor \(4^k\) in \(U(B)\) and the same factor in \(2n_k^2\). The grid \(I_k\) grows with \(k\). Replacing \(n_k\) by one fixed multiple of \(t\), with no reference to \(a\) and \(b\), removes the cancellation. Arbitrary positive integers that dominate \((n_k,2n_k)\) at that same \(k\) are included. An arbitrary pair above one fixed multiple of \(t\), with no reference scale, is not.

The paragraph of the review that adds one further transverse doubling, with a factor \(P\le 2\), was read. Its constants were not checked, and it is not used. The transverse sides in item 6 stay in \(I_k\).

No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not discharged.

## 7. The square Wilson bound

Theorem 2 of YM-R107b is stated for the periodic expectation on \(L\times L\times\ell_3\times\ell_4\). Step 1 quotes a Hölder bound from Theorem 10 of YM-R107, with exponent \(T/L\). That step is not rewritten here. The same proof says that a sign on plaquettes containing a time link of the slicing would need a new argument. Step 2 takes one plane direction as time. The slice is a circle of length \(L\), the range of \(R\) is \(1\le R\le L/2\), and the powers are \(2R/L\). The flux inserted there is \(\rho(B_m)\) on a rectangle of aspect ratio exactly \(2\). Theorem 1 (a) of that note already supplies \(-\log\rho(B_m)\ge 4^m c(\kappa)\) on those rectangles. Nothing in the written steps replaces the one length \(L\) by a pair \(L_1,L_2\).

Theorem 3 (c) of YM-R118 applies this statement with \(n=n_k\) and \(m=0\), on \(L\times L\times a\times b\), and it invokes \(p_1\le 1/19\) from (C1). It is a square bound. Item 6 bounds the flux ratio on a plane that need not be the reference rectangle. It does not bound a Wilson loop on a torus whose two plane sides differ.

The missing step is a rewrite of Step 1 and Step 2 with two lengths. This note does not supply that rewrite.

## 8. Tests on two traces, and the cost witness

The positive statements were checked on models that were not used to choose their constants. No model is a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed stays open. A binary meets \(\kappa(2)<1/80\) when \(80Z(2,4,4,4)^2<81Z(4,4,4,4)\), because that forces \(e^\kappa<81/80\) and Section 2 records \(\log(1+y)<y\).

**The witness of item 8.** In the side \(x_1\), \(2^{x_1}\) is one eigenvalue and \(2^{x_2}\) is the multiplicity of the eigenvalue \(1\). The same holds with the sides exchanged. Thus both functions are ordinary traces, and \(A_0(8,16)=2^8+2^{16}=65792\). Since \(65792>300\), one has \(\rho<1/300\). Doubling the first side produces \(A_0(16,16)=2^{17}\). With \(65792=2^8\cdot 257\),
$$
e^h=\frac{65792^2}{2^{17}}=\frac{257^2}{2}.
$$
The square is \(257^2=66049>4\), so \(e^h>2\) and \(h>\log 2\). Section 2 records \(e<3\). The transcript checks \(2^{11}=2048>3\) and \(11<200\), so \(\log 2>1/11>1/200\).

At area \(128\), the coefficient of item 6 is \(\log 100\). It holds because \(65792>100\). At \((20,40)\) the area is \(800\) and \(A_0=2^{40}+2^{20}<2^{41}\), so \(A_0^{128}<2^{5248}\). The powers \(5^2=25\), \(5^4=625\), \(5^8=390625\), and \(5^{10}=9765625\) give \(5^{10}>2^{23}=8388608\). Therefore
$$
5^{1600}=(5^{10})^{160}>2^{3680},\qquad 100^{800}=2^{1600}\cdot 5^{1600}>2^{5280}.
$$
Hence \(100^{800}>A_0^{128}\). The cleared form of \(-\log\rho>(\log 100)\cdot 800/128\) fails. The minimum of the sides is \(20\ge 8\) and the maximum is \(40\ge 16\), so the plane dominates \((8,16)\). The failure is outside item 6 because \(h>1/200\).

**Two four-dimensional traces.** For an integer \(R\ge 2\),
$$
Z=R^V+\sum_{i=1}^4 3^{V/x_i}
$$
is a permutation-invariant ordinary trace by the same listing as in Section 4. The program uses \(R=2\), which is the trace of that section, and \(R=4\), which is not. Both satisfy \(\kappa(2)<1/80\). The boxes are \((n,2n,\ell,M)\) with \(t=2\), \(n=2^kt\), \(L=4\), and \(\ell\) between \(L\) and \(2L\). The three families are \(k=1\), \(M=4\), \(\ell\in\{5,6,7,8\}\); \(k=1\), \(M=8\), \(\ell\in\{5,8\}\); and \(k=2\), \(M=4\), \(\ell=5\). Every side is at least \(4=2t\). The factor in front of \(\kappa(2)\) is \(9\), \(27\), or \(49\), which is \((2^{k+1}-1)^2(M/t-1)\).

On all fourteen boxes, both traces satisfy \(p_3(D_1X)\le C\kappa(2)\), the repaired bound with that actual transverse cost, and the seeded bound of item 3. The pure factor \(\ell/L\) also holds on all fourteen. The same program reproduces the known failure of the factor \(3/2\) at \((1,2,2,3)\) and the success of the repaired bound there, so the direction of the cleared comparison is the one in Section 4. The pure factor on boxes of sides at least \(2t\) is not decided by fourteen boxes. Item 12 decides it for a trace that is not permutation invariant. Monotonicity (M) was not rechecked on these traces.

**The period comparison.** Let \(T\) be one of the matrices \(\begin{pmatrix}4&1\\1&2\end{pmatrix}\) and \(\begin{pmatrix}5&2\\1&3\end{pmatrix}\). Every entry is positive. The trace and the determinant are positive, and the square of the trace exceeds four times the determinant, so both eigenvalues are positive. Let \(f\) be the observable that reads the first basis vector. Then \(\|f\|=1\) and \(\langle f\rangle_k=(T^k)_{11}/\operatorname{Tr} T^k\). This observable depends on the state of one slice. It is not a Wilson plaquette.

For both matrices, \(h=3\) is the smallest integer from \(1\) to \(12\) with \(p<1/5\). The certificate is a partial sum of \(e^{1/5}\) above \(Z(h)^2/Z(2h)\). On the period pairs \((3,6)\), \((3,4)\), and \((5,6)\), the absolute difference of the expectations is at most \(5p\), and also at most \(4p/(1-p)\). The certificate is a Taylor majorant of the exponential, strict for a positive argument below \(1\). This is the comparison quoted in Section 5. The constant \(219/8\) was not tested on a local observable of a four-dimensional box.

**Two sector traces inside the numerical hypotheses.** Write \(S_a\) for \(A_0=2^{x_1x_2}+3^{x_1}+3^{x_2}\) and \(A_1=1\), and \(S_b\) for \(A_0=2^{x_1x_2}\) and \(A_1=3^{x_1}+3^{x_2}\). Each function is an ordinary trace in each plane side. At \((8,16)\), both vacuum costs satisfy \(200A^2<201A(16,16)\), so \(e^h<201/200\) and \(h<1/200\). Both flux ratios satisfy \(300A_1<A_0\), so \(\rho<1/300\). The reference rectangle is \((n_0,2n_0)\) at \(t=1\).

For \(S_a\), \(A_0>2^{x_1x_2}\). The identity \(100=2^2\cdot 5^2\) and the comparison \(2^6=64>5\) give \(2^{63}>5\), hence \(2^{128\,x_1x_2}>100^{x_1x_2}\). The coefficient holds on every positive integer plane.

For \(S_b\), take a plane that dominates \((8,16)\) and order the sides so that \(x_2\ge x_1\). Then \(x_1\ge 8\) and \(x_2\ge 16\), and \(A_1\le 2\cdot 3^{x_2}\). Since \(3^5=243<256=2^8\) and \(27<32\),
$$
3^{128x_2}=(3^5)^{25x_2}\cdot 3^{3x_2}<2^{200x_2}\cdot 2^{5x_2}=2^{205x_2}.
$$
Since \(100<2^7\), the product \((2\cdot 3^{x_2})^{128}\,100^{x_1x_2}\) is strictly less than \(2^{128+205x_2+7x_1x_2}\). That exponent is strictly smaller than \(128\,x_1x_2\): the inequality \(128+205x_2+7x_1x_2<128x_1x_2\) is \(205x_2+128<121x_1x_2\), and \(x_1x_2\ge 8x_2\) gives \(121x_1x_2\ge 968x_2\), while
$$
968x_2-(205x_2+128)=763x_2-128\ge 763\cdot 16-128=12080>0.
$$
Therefore \(A_1^{128}\,100^{x_1x_2}<2^{128x_1x_2}\). The coefficient holds on every such plane. The inequalities \(3^5<2^8\), \(27<32\), and \(100<2^7\) are strict, including when \(A_1=2\cdot 3^{x_2}\).

The transcript checks the cleared inequality on \((8,16)\), \((8,17)\), \((9,16)\), \((15,16)\), \((8,20)\), and \((20,40)\), and also on \((8,8)\) and \((8,15)\), which do not dominate \((8,16)\). The coefficient holds on those two planes as well. That does not remove the domination hypothesis from item 6. On the three enlargements of \((8,16)\), \(H_0\) for \(S_a\) and \(H_1\) for \(S_b\) decrease, while \(H_0\) for \(S_b\) is constant. The direction is locked by \(36^8>90^6\), the same comparison at \((2,3)\) and \((2,4)\).

These two sector traces do not stress the subtraction of \((17/25)h\). For \(S_a\) the gap is already the comparison of \(\log 2\) with \((\log 100)/128\). The witness above is the ordinary trace on which the coefficient fails, and its vacuum cost is large.

## 9. The power sum splits at \(R^t\)

Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(V=x_1x_2x_3x_4\). The partition function
$$
Z(x)=R^V+\sum_{i=1}^4 K^{V/x_i}
$$
is a permutation-invariant ordinary trace by the same listing as in Section 4. The eigenvalue \(R^{x_2x_3x_4}\) has multiplicity \(1\), the eigenvalue \(1\) has multiplicity \(K^{x_2x_3x_4}\), and each of the other three directions contributes one eigenvalue. Coinciding bases merge terms. This trace is not a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not used.

If \(K\ge R^t\), then \(\kappa(t)>\log 2\). If \(R\ge 2\) and \(K\le R^t-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side, and \(L<\ell\le 2L\) gives
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
Section 2 records \(e<3<4\), hence \(\log 2>1/2\), and \(1/2>1/80\). A trace in this family with \(\kappa(t)\le 1/80\) is therefore in the second case, and the pure factor holds on every box whose four sides are at least \(2t\).

The converse of the split is false. At \(R=20\), \(K=19\), and \(t=1\), one has \(K=R^t-1\) and \(Z(1,2,2,2)^2>2\,Z(2,2,2,2)\), so \(\kappa(1)>\log 2\). The factor still holds on the long boxes of that parameter in the transcript. A small seed cost is not the reason the factor holds.

**The large-cost half.** Let \(V=8t^4\), \(W=R^V\), and \(S=K^{8t^3}\). The hypothesis \(K\ge R^t\) is \(S\ge W\).

If \(R=1\), then \(S=K^{8t^3}\ge 2^8=256\). The doubled cube is \(Z_d=1+4S<5S\), and the seed satisfies \(Z_s\ge S\), so
$$
e^{\kappa(t)}=\frac{Z_s^2}{Z_d}>\frac{S}{5}\ge\frac{256}{5}.
$$
The transcript checks \(256>10\), hence \(256/5>2\).

If \(R\ge 2\), the seed is at least \(W+S\) and the doubled cube is exactly \(W^2+4S\). Then
\begin{align*}
Z_s^2-2Z_d
&\ge(W+S)^2-2(W^2+4S)\\
&=(S-W)(S+W)+2S(W-4).
\end{align*}
Here \(W=R^{8t^4}\ge 2^8=256>4\) and \(S\ge W\), so the second summand is positive. In both cases \(e^{\kappa(t)}>2\).

**The decreasing half.** Assume \(R\ge 2\) and \(K\le R^t-1\), and let every side of \(x\) be at least \(2t\). Write \(U=R^V\) and \(\theta_i=K^{V/x_i}/U\), so \(Z=U(1+\Sigma)\) with \(\Sigma=\sum_i\theta_i\).

Since \(x_i\ge 2t\), one has \(R^{x_i}\ge R^{2t}=(R^t)^2\ge(K+1)^2\), and therefore \(K/R^{x_i}\le K/(K+1)^2\). The identity \((K+1)^2-4K=(K-1)^2\) gives the bound \(1/4\). For \(K\ge 2\) the sharper bound is \(2/9\):
$$
2(K+1)^2-9K=2K^2-5K+2=(2K-1)(K-2)\ge 0,
$$
with equality only at \(K=2\). The exponent \(V/x_i\) is at least \((2t)^3\ge 8\), so \(\theta_i\le(2/9)^8\) and
$$
\Sigma\le 4\Big(\frac{2}{9}\Big)^8=\frac{1024}{9^8}.
$$
The transcript checks \(9^2=81\), \(9^4=6561\), \(9^8=43046721\), and \(1024\cdot 40000<43046721\). Thus \(\Sigma<1/40000\).

The vacuum is at least \(3^{16}\). For \(t=1\) the inequality \(K\le R-1\) forces \(R\ge 3\), and the cube of side \(2\) has volume \(16\). For \(t\ge 2\) every side is at least \(4\), so the vacuum is at least \(2^{256}\). In every case \(U\ge 3^{16}=43046721\). The transcript checks \(3^8=6561\) and \(6561^2=43046721\).

Doubling side \(1\) replaces the relative surface by
$$
\eta=\frac{\theta_1}{U}+\sum_{i\ne 1}\theta_i^2\le\frac{\Sigma}{U}+\Sigma^2<\Sigma\Big(\frac{1}{43046721}+\frac{1}{40000}\Big).
$$
The sum of the two fractions is \(43086721/(43046721\cdot 40000)\), and \(43046721+40000=43086721\). The transcript checks \(43086721\cdot 30000<43046721\cdot 40000\), so \(\eta<\Sigma/30000\).

Let \(y=e^{p_1}-1\). The numerator \(2\Sigma+\Sigma^2-\eta\) is strictly larger than \(2\Sigma-\eta\), and \((2\Sigma-\eta)/(1+\eta)\) decreases as \(\eta\) increases. Since \(\eta<\Sigma/30000\),
$$
y>\frac{2\Sigma-\Sigma/30000}{1+\Sigma/30000}=\Sigma\cdot\frac{59999}{30001}.
$$
The transcript checks \(59999\cdot 100>30001\cdot 199\), so \(y>1.99\,\Sigma\). In the other direction, dropping the positive \(-\eta\) from the numerator and using the denominator \(1+\eta\ge 1\) gives \(y\le 2\Sigma+\Sigma^2<\Sigma(2+1/40000)\).

Increase one transverse side by one, and write \(\Sigma'\) and \(y'\) for the new box. A surface term whose own side is not the side being increased has base at most \(2/9\), and its exponent grows by a product of two sides, each at least \(2\). That term is multiplied by at most \((2/9)^4=16/6561\). The term of the side being increased is multiplied by \(R\) to the power \(-abd\), where \(a,b,d\) are the other three sides. Their product is at least \(8\). A side equal to \(2\) occurs only for \(t=1\), hence only for \(R\ge 3\), and the factor is then at most \(3^{-8}=1/6561\). For \(R=2\) every side is at least \(4\), and the factor is at most \(2^{-64}\). The transcript checks \(16\cdot 400<6561\), so \(16/6561<1/400\). Every \(\theta_i\) is positive, and the increased side is multiplied by a strictly smaller factor than \(16/6561\), so \(\Sigma'<\Sigma/400\).

The upper bound above gives \(y'<\Sigma'(2+1/40000)<(\Sigma/400)(2+1/40000)\). The transcript checks \(80001\cdot 100<199\cdot 16000000\), hence \(y'<1.99\,\Sigma<y\). Therefore \(e^{p_1}\) strictly decreases, and so does \(p_1\).

Each one-step decrease may be repeated. If \(L<\ell\le 2L\), then \(p_1(X_\ell)<p_1(X)\). Since \(\ell/L>1\) and \(p_1(X)>0\), the pure factor holds strictly.

**What the sample adds.** The program checks \(26\) parameter triples. Every triple with \(K\ge R^t\), and every triple with \(R=1\), satisfies \(Z_s^2>2Z_d\). There are \(14\) such triples. On the \(83\) comparisons with \(R\ge 2\), \(K\le R^t-1\), and every side at least \(2t\), the pure factor and the one-step decrease are strict. The volume of a tested box is at most \(1024\). The parameter \(R=20\), \(K=19\), \(t=1\) is one of them. The pure sum at \(K=2\), with no vacuum, still breaks the factor at \((4,8,3,8)\). The trace \(R=2\), \(K=3\) still breaks the factor \(3/2\) at \((1,2,2,3)\).

The same program tested \(Z=R^V+\sum_{i<j}K^{x_ix_j}\) and \(Z=R^V+K^{x_1x_2x_3+x_1x_2x_4+x_1x_3x_4+x_2x_3x_4}\) on \(36\) boxes at \(t=1\), retaining a parameter only when \(80Z_s^2<81Z_d\). No retained box broke the factor. Six pair parameters and one triple parameter met the screen. The screen is sufficient for \(\kappa<1/80\) and is not necessary. The pair-face family is decided in Section 10, by a different argument. The summed-triple family is decided in Section 11, by a different argument. The gas of Section 1 is not in the power-sum family. It still meets \(\ell/L\) exactly, so the coefficient is not improved.

## 10. The six pair powers split at \(R^{2t^2}\)

Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let
$$
Z(x)=R^V+\sum_{1\le i<j\le 4}K^{x_ix_j}.
$$
Fix \(x_2,x_3,x_4\). As a function of \(x_1\), the vacuum is \((R^{x_2x_3x_4})^{x_1}\). Each pair that meets side \(1\) is \((K^{x_j})^{x_1}\). Each of the other three pairs is independent of \(x_1\), so it is the eigenvalue \(1\) with multiplicity \(K^{x_ax_b}\). Coinciding bases merge. The same listing applies in every direction. This is a permutation-invariant ordinary trace. It is not a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not used.

If \(K\ge R^{2t^2}\), then \(\kappa(t)>\log 2\). If \(R\ge 2\) and \(K\le R^{2t^2}-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. For \(L<\ell\), with both boxes of sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
Section 2 records \(\log 2>1/2>1/80\). A trace in this family with \(\kappa(t)\le 1/80\) is therefore in the second case. For \(R=1\), one has \(R^{2t^2}=1\), so every such trace is in the first case.

The converse is false. At \(R=2\), \(K=3\), and \(t=1\), one has \(K=4-1\) and \(Z(1,2,2,2)=526\), \(Z(2,2,2,2)=66022\), with \(526^2>2\cdot 66022\), so \(\kappa(1)>\log 2\). At \(R=2\), \(K=2\), and \(t=1\), one has \(K\le 3\), \(Z(1,2,2,2)=316\), and \(Z(2,2,2,2)=65632\), with \(316^2<2\cdot 65632\), so \(\kappa(1)<\log 2\). The same pair satisfies \(159\cdot 316^2>161\cdot 65632\). The bound \(e^{1/80}<161/159\), derived below, then gives \(\kappa(1)>1/80\). A place on the decreasing side is not a small seed cost.

**The large-cost half.** Let \(P=K^{4t^2}\) and \(W=R^{8t^4}\). The hypothesis \(K\ge R^{2t^2}\) is \(P\ge W\). On the seed \((t,2t,2t,2t)\) the three pairs among the long sides are each \(P\). The vacuum and the three pairs that meet the short side are nonnegative, so \(Z_s\ge 3P\). The doubled cube is \(Z_d=W^2+6P\le P^2+6P\). Then
$$
Z_s^2-2Z_d\ge 9P^2-2(P^2+6P)=P(7P-12).
$$
Here \(P\ge 2^4=16\), and \(7\cdot 16-12=100>0\). Thus \(e^{\kappa(t)}>2\).

**The decreasing half.** Assume \(R\ge 2\) and \(K\le R^{2t^2}-1\), and let every side be at least \(2t\). Write \(U=R^V\), \(\varphi_{ab}=K^{x_ax_b}/U\), and \(\Sigma=\sum_{a<b}\varphi_{ab}\), so \(Z=U(1+\Sigma)\). Let \(m=R^{2t^2}\). Then \(m\ge 4\). For the pair \(\{a,b\}\), with complementary sides \(c,d\),
$$
\varphi_{ab}=\Bigl(\frac{K}{R^{x_cx_d}}\Bigr)^{x_ax_b}\le\Bigl(\frac{m-1}{m^2}\Bigr)^{x_ax_b},
$$
because \(x_cx_d\ge 4t^2\). The quadratic \(3m^2-16m+16=(3m-4)(m-4)\) is nonnegative for every integer \(m\ge 4\), and it vanishes only at \(m=4\). Thus \((m-1)/m^2\le 3/16\). The pair product \(x_ax_b\) is at least \(4\), and the base is at most \(3/16<1\), so \(\varphi_{ab}\le(3/16)^4=81/65536\). Hence
$$
\Sigma\le\frac{6\cdot 81}{65536}=\frac{243}{32768}.
$$
The transcript checks \(243<256\), so \(\Sigma<1/128\). The vacuum is at least \(2^{16}=65536\).

Doubling side \(1\) replaces the relative pairs by
$$
\eta=\varphi_{12}^2+\varphi_{13}^2+\varphi_{14}^2+\frac{\varphi_{23}+\varphi_{24}+\varphi_{34}}{U}.
$$
Each square is at most \((81/65536)\) times its root, and \(1/U\le 1/65536\), so \(\eta\le(82/65536)\Sigma=(41/32768)\Sigma\). Let \(\delta=41/32768\) and \(\Sigma_*=243/32768\). Let \(y=e^{p_1}-1\). Then
$$
y=\frac{2\Sigma+\Sigma^2-\eta}{1+\eta}.
$$
The numerator is strictly larger than \(2\Sigma-\eta\) because \(\Sigma^2>0\), and \((2\Sigma-\eta)/(1+\eta)\) decreases as \(\eta\) increases. Since \(\eta\le\delta\Sigma\) and \(\Sigma\le\Sigma_*\),
$$
y>\Sigma\cdot\frac{2-\delta}{1+\delta\Sigma_*}=\Sigma\cdot\frac{65495\cdot 32768}{32768^2+9963}.
$$
Here \(2-\delta=(65536-41)/32768\) and \(\delta\Sigma_*=9963/32768^2\). The transcript checks \(41\cdot 243=9963\).

Increase one transverse side by one, and write \(\Sigma'\) and \(y'\) for the new box. A pair that meets the increased side is multiplied by \((K/R^{x_cx_d})^{x_b}\), where \(x_b\ge 2\) is its other side and the complementary product is at least \(4t^2\). That factor is at most \((3/16)^2=9/256\). A pair that avoids the increased side keeps its exponent and is divided by \(R\) to the product of the other three sides, which is at least \(8\), so the factor is at most \(2^{-8}=1/256\). All six weights are positive, and \(1/256<9/256\), so \(\Sigma'<(9/256)\Sigma\). The new box still has all sides at least \(2t\), and \(\Sigma'<(9/256)\Sigma_*<1/128\). Its own \(\eta'\) is positive, so
$$
y'<\Sigma'\Bigl(2+\Sigma'\Bigr)<\Sigma'\cdot\frac{257}{128}<\Sigma\cdot\frac{9\cdot 257}{256\cdot 128}=\Sigma\cdot\frac{2313}{32768}.
$$
The transcript checks \(9\cdot 257=2313\), \(256\cdot 128=32768\), and
$$
2313\,(32768^2+9963)<65495\cdot 32768^2.
$$
Therefore \(y'<y\). Hence \(e^{p_1}\) strictly decreases, and so does \(p_1\).

Each one-step decrease may be repeated. If \(L<\ell\) and every intermediate box has sides at least \(2t\), then \(p_1(X_\ell)<p_1(X)\). Since \(\ell/L>1\) and \(p_1(X)>0\), the pure factor holds strictly. The restriction \(\ell\le 2L\) is not required.

**The comparison \(e^{1/80}<161/159\).** For every integer \(k\ge 1\), \(k!\ge 2^{k-1}\). The case \(k=1\) is equality. If \((k-1)!\ge 2^{k-2}\) and \(k\ge 2\), then \(k!=k(k-1)!\ge 2\cdot 2^{k-2}=2^{k-1}\). At \(k=3\), \(6>4\). For \(0<y<2\), the term of degree \(3\) is therefore strictly smaller than \(y^3/2^{2}\), and every other term is at most its own geometric term. Hence
$$
\sum_{k\ge 2}\frac{y^k}{k!}<\sum_{k\ge 2}\frac{y^k}{2^{k-1}}=\frac{y^2}{2-y}.
$$
Thus \(e^y<1+y+y^2/(2-y)\). At \(y=1/80\), the last term is \(1/12720\), and
$$
e^{1/80}<1+\frac{1}{80}+\frac{1}{12720}=\frac{12880}{12720}=\frac{161}{159}.
$$
The transcript checks \(80\cdot 159=12720\), \(6400\cdot 159=80\cdot 12720\), and \(12720+159+1=12880\). A ratio of partition functions strictly above \(161/159\) is therefore a seed cost strictly above \(1/80\).

**What the sample adds.** The program checks \(16\) parameter triples. Every triple with \(K\ge R^{2t^2}\) satisfies \(Z_s^2>2Z_d\). On the triples with \(R\ge 2\) and \(K\le R^{2t^2}-1\), the pure factor and the one-step decrease are strict on \(21171\) comparisons. For \(t=1\) the volume is at most \(400\). For \(t=2\) the only sampled parameter is \(R=2\), \(K=2\), and the volume is at most \(625\). The parameter \(R=4\), \(K=2\), \(t=1\) meets \(80Z_s^2<81Z_d\). The parameter \(R=4\), \(K=15\), \(t=1\) lies on the decreasing side and has seed cost above \(\log 2\). These volumes are not the range of the argument. The pure sum at \(K=2\), with no vacuum, still breaks the factor at \((4,8,3,8)\). The gas at \(M=2\) still meets the factor exactly on the tested step from \((2,2,2,3)\) to \((2,2,2,4)\). The gas is not in this family, so the coefficient \(\ell/L\) is not improved.

## 11. The summed triple powers split at \(K^{20t^3}\) against \(R^{8t^4}\)

Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let
$$
Z(x)=R^V+K^{T},\qquad T=\sum_{i=1}^4\frac{V}{x_i}.
$$
The exponent \(T\) is the sum of the four triple products. Fix \(x_2,x_3,x_4\). As a function of \(x_1\), the vacuum term is \((R^{x_2x_3x_4})^{x_1}\). The second term is \(K^{x_2x_3x_4}(K^{x_2x_3+x_2x_4+x_3x_4})^{x_1}\). These are two eigenvalues, the second with multiplicity \(K^{x_2x_3x_4}\). Coinciding bases merge. The same listing applies in every direction, because \(V\) and \(T\) are symmetric. This is a permutation-invariant ordinary trace. It is not a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not used.

If \(K^{20t^3}\ge R^{8t^4}\), then \(\kappa(t)>\log 2\). If \(K^{20t^3}<R^{8t^4}\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. For \(L<\ell\), with both boxes of sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
Section 2 records \(\log 2>1/2>1/80\). A trace in this family with \(\kappa(t)\le 1/80\) is therefore in the second case.

The converse is false. At \(R=10\), \(K=2\), and \(t=1\), one has \(K^{20}<R^8\), so the factor holds, and \(159\,Z(1,2,2,2)^2>161\,Z(2,2,2,2)\). Section 10 proves \(e^{1/80}<161/159\), so \(\kappa(1)>1/80\). The second case also meets the seed screen. At \(R=11\), \(K=2\), and \(t=1\), one has \(K^{20}<R^8\) and \(80\,Z_s^2<81\,Z_d\). The exponential series gives \(e^y>1+y\) for every \(y>0\), because every term of degree at least \(2\) is positive. Thus \(\log(81/80)<1/80\), and \(\kappa(1)<1/80\).

Strict decrease does not characterize the cut. At \(R=4\), \(K=2\), and \(t=1\), one has \(K^{20}>R^8\) and the step from transverse side \(2\) to \(3\) on the cube \((2,2,2,2)\) still decreases. At \(R=2\), \(K=2\), and \(t=1\), the same step increases \(p_1\), while the factor \(\ell/L\) still holds on that step and on the step from \(2\) to \(4\). Those parameters are outside the proof of the factor below. Item 12 shows that the factor fails for an ordinary trace that is not permutation invariant. The factor for a permutation-invariant ordinary trace remains open.

**The large-cost half.** Let \(Q=K^{4t^3}\) and \(W=R^{8t^4}\). Then \(Q\ge 2^4=16\). The hypothesis \(K^{20t^3}\ge R^{8t^4}\) is \(Q^5\ge W\). On the seed box, \(T=20t^3\) and the doubled cube has triple exponent \(32t^3\), so \(Z_s=W+Q^5\) and \(Z_d=W^2+Q^8\). Expanding both sides gives
$$
Z_s^2-2Z_d=Q^{10}+2WQ^5-W^2-2Q^8=Q^8(Q^2-2)+W(2Q^5-W).
$$
Since \(Q\ge 16\), one has \(Q^2-2\ge 254>0\). Since \(1\le W\le Q^5\), one has \(2Q^5-W\ge Q^5\ge 1\). Both terms are positive, so \(e^{\kappa(t)}>2\).

**The decreasing half.** Assume \(K^{20t^3}<R^{8t^4}\). Then \(R\ge 2\). The case \(R=1\) gives \(R^{8t^4}=1\) and \(K^{20t^3}\ge 2^{20}>1\), which is the first case. Write \(U=R^V\) and \(\theta=K^T/U\), so \(Z=U(1+\theta)\). Let the sides be \(a,b,c,d\), and let side \(a\) be the side that is doubled. Put \(M=K^{bcd}\). Doubling side \(a\) replaces the triple exponent \(T\) by \(2T-bcd\), so
$$
Z(D_ax)=U^2+\frac{(K^T)^2}{M}=U^2\Bigl(1+\frac{\theta^2}{M}\Bigr).
$$
Hence
$$
y:=e^{p_1}-1=\frac{2\theta+\theta^2(1-1/M)}{1+\theta^2/M}.
$$
Every side is at least \(2t\), so \(bcd\ge(2t)^3=8t^3\) and \(M\ge 2^{8t^3}\ge 256\).

The weight \(\theta\) is strictly less than \(1/8\). The map \(u\mapsto u^\gamma\) is strictly increasing on the positive reals for every \(\gamma>0\). With \(\gamma=T/(4t^3)\),
$$
K^{5T}=(K^{20t^3})^{T/(4t^3)}<(R^{8t^4})^{T/(4t^3)}=R^{2tT},
$$
so \(\theta^5<R^{2tT-5V}\). The exponent is an integer, because each \(V/x_i\) is a product of three sides:
$$
2tT-5V=V\Bigl(2t\sum_i\frac{1}{x_i}-5\Bigr).
$$
Each side is at least \(2t\), so the sum of reciprocals is at most \(2/t\) and the parenthesis is at most \(-1\). Therefore \(2tT-5V\le -V\le -(2t)^4=-16t^4\). Hence
$$
\theta^5<R^{2tT-5V}\le R^{-16t^4}\le 2^{-16}=\frac{1}{65536}<\frac{1}{32768}=\Bigl(\frac18\Bigr)^5.
$$
If \(\theta\ge 1/8\), then \(\theta^5\ge 1/32768\). Thus \(\theta<1/8\).

Increase the transverse side \(b\) by one, and write \(\theta'\) for the new weight. The multiplier is
$$
\mu=\frac{K^{a(c+d)+cd}}{R^{acd}},\qquad \theta'=\mu\theta.
$$
The same comparison, raised to the power \((a(c+d)+cd)/(4t^3)\), gives \(\mu^5<R^\varepsilon\) with
$$
\varepsilon=2t\bigl(a(c+d)+cd\bigr)-5acd.
$$
Write \(a=2t+r\), \(c=2t+p\), and \(d=2t+q\) with integers \(p,q,r\ge 0\). Then \(c+d=4t+p+q\) and \(cd=4t^2+2t(p+q)+pq\), so
\begin{align*}
a(c+d)+cd
&=(2t+r)(4t+p+q)+4t^2+2t(p+q)+pq\\
&=12t^2+4t(p+q+r)+r(p+q)+pq.
\end{align*}
Twice \(t\) times that polynomial is \(24t^3+8t^2(p+q+r)+2tr(p+q)+2tpq\). The same splitting gives
\begin{align*}
5acd
&=5(2t+r)\bigl(4t^2+2t(p+q)+pq\bigr)\\
&=40t^3+20t^2(p+q+r)+10tr(p+q)+10tpq+5rpq.
\end{align*}
Subtracting produces
$$
\varepsilon=-16t^3-12t^2(p+q+r)-8tr(p+q)-8tpq-5rpq.
$$
Every term after the first is nonpositive, so \(\varepsilon\le -16t^3\), with equality only at \(p=q=r=0\). Thus
$$
\mu^5<R^\varepsilon\le R^{-16t^3}\le 2^{-16}<\Bigl(\frac18\Bigr)^5,
$$
so \(\mu<1/8\) and \(\theta'<\theta/8\).

Let \(y'\) be the value of \(e^{p_1}-1\) on the new box. The numerator of \(y\) is strictly larger than \(2\theta\), and the denominator is at most \(1+\theta^2/256\), so
$$
y>\frac{2\theta}{1+\theta^2/256}.
$$
On the new box the denominator is greater than \(1\) and the numerator is strictly less than \(2\theta'+(\theta')^2\), so \(y'<2\theta'+(\theta')^2\). Combined with \(\theta'<\theta/8\),
$$
y'<\frac{\theta}{4}+\frac{\theta^2}{64}.
$$
For \(0<\theta<1/8\),
$$
\frac14+\frac{\theta}{64}<\frac14+\frac{1}{512}=\frac{129}{512}
$$
and
$$
\frac{2}{1+\theta^2/256}>\frac{2}{1+(1/64)/256}=\frac{2}{1+1/16384}=\frac{32768}{16385}.
$$
The transcript checks \(64\cdot 256=16384\) and \(129\cdot 16385<512\cdot 32768\). Multiplying the comparison of those two fractions by \(\theta\) gives
$$
\frac{\theta}{4}+\frac{\theta^2}{64}<\frac{2\theta}{1+\theta^2/256}<y.
$$
The first inequality is strict because \(\theta<1/8\), and the second is the lower bound already obtained. Therefore \(y'<y\). Hence \(e^{p_1}\) strictly decreases, and so does \(p_1\).

Each one-step decrease may be repeated. If \(L<\ell\) and every intermediate box has sides at least \(2t\), then \(p_1(X_\ell)<p_1(X)\). Since \(\ell/L>1\) and \(p_1(X)>0\), the pure factor holds strictly. The restriction \(\ell\le 2L\) is not required. Positivity of \(p_1\) is \(y>0\), which follows from \(\theta>0\).

**What the sample adds.** The program checks the integers used above: \(8^5=32768<65536=2^{16}\), \(129\cdot 16385<512\cdot 32768\), \(80\cdot 159=12720\), and \(12880\cdot 159=12720\cdot 161\). It checks \(Z_s^2-2Z_d>0\) from the displayed identity at five pairs \((Q,W)\) with \(1\le W\le Q^5\), including \(Q=16\) and \(W=Q^5\). It checks the expansion of \(\varepsilon\) for every \(t\le 4\) and every shift at most \(5\), with no mismatch. The eigenvalue listing was checked at \((2,3,4,5)\) for \(R=11\) and \(K=2\): the closed form equals \(\lambda_0^2+2^{60}\lambda_1^2\), with \(\lambda_0=11^{60}\) and \(\lambda_1=2^{47}\).

The direction of the cleared factor was locked on the pure sum at \((4,8,3,8)\) before any triple box was accepted. The pure triple term \(K^T\), with no vacuum, meets the factor with equality on the step from \((2,2,2,2)\) to \((2,2,3,2)\) and has seed cost above \(\log 2\). It is not in the second case, so the coefficient \(\ell/L\) is not improved.

On the second case the program checks \(6912\) one-step comparisons, with \(t=1\), \(K=2\), \(R\) from \(6\) to \(14\), and every side from \(2\) to \(5\). None fails. Sixteen further steps at \(R=10\) and at \(R=11\), four steps at \(t=2\), \(R=6\), \(K=2\), and eight steps at \(R=16\), \(K=3\), \(t=1\), also decrease. These volumes are not the range of the argument.

On the first case, all \(30\) sampled parameters have seed cost above \(\log 2\). Sixteen of them increase the cube cost on the step from side \(2\) to \(3\). The other fourteen decrease on that step, including \(R=4\), \(K=2\). None of the thirty breaks the one-step factor. That sample does not extend the proof to the first case.

## 12. A trace that meets the seed and breaks the factor

Let \(R=2^{16}\) and
$$
Z(x)=R^{x_1}+\sum_{i=1}^4 2^{V/x_i}.
$$
The claim is item 12. The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\). The model is not a Wilson partition function, and it is not permutation invariant.

**The trace in each direction.** As a function of \(x_1\), the summand \(R^{x_1}\) is the eigenvalue \(R\) with multiplicity \(1\). The summand \(2^{x_2x_3x_4}\) is the eigenvalue \(1\) with multiplicity \(2^{x_2x_3x_4}\). For each \(j\in\{2,3,4\}\) the summand \(2^{V/x_j}\) is one eigenvalue \(2^{V/(x_1x_j)}\). Equal eigenvalues are collected, and the collected multiplicities remain positive integers. At \((4,8,2,8)\) the three eigenvalues \(R\), \(2^{x_3x_4}\), and \(2^{x_2x_3}\) are the same power \(2^{16}\), so they form one eigenvalue of multiplicity \(3\). The value is still \(3\cdot 2^{64}\) after that collection, which is the closed form below.

In direction \(2\), both \(R^{x_1}\) and \(2^{x_1x_3x_4}\) are independent of \(x_2\). They contribute to the eigenvalue \(1\), with multiplicity \(R^{x_1}+2^{x_1x_3x_4}\). Each of the other three summands is a pure exponential in \(x_2\), of multiplicity \(1\). The same listing, with side \(1\) held fixed, applies in directions \(3\) and \(4\). Thus \(Z\) is an ordinary trace in every direction. A transposition of sides \(1\) and \(2\) changes the formula, so the trace is not permutation invariant.

**The seed.** On \((1,2,2,2)\) one has \(Z=R+2^8+3\cdot 2^4=R+304\). Doubling side \(1\) produces \(R^2+4\cdot 2^8=R^2+1024\). Therefore
$$
e^{\kappa(1)}-1=\frac{608R+91392}{R^2+1024}.
$$
The numerator is \(2\cdot 304\cdot R+304^2-1024\). The denominator is strictly larger than \(R^2\). The transcript checks \(304^2=92416\), \(92416-1024=91392\), and \(80(608R+91392)<R^2\). The displayed ratio is therefore strictly less than \(1/80\). For every \(y>0\), the series of \(e^y\) from degree \(2\) on is positive, so \(e^y>1+y\) and \(\log(1+y)<y\). The numerator is positive, so \(0<\kappa(1)<1/80\).

**Width \(2\).** Write \(A=(4,8,2,8)\) and \(DA=(8,8,2,8)\). The closed forms are
$$
Z(A)=2^{256}+2^{128}+3\cdot 2^{64},\qquad Z(DA)=2^{512}+2^{130}.
$$
Expanding the square gives
$$
Z(A)^2=2^{512}+2^{385}+3\cdot 2^{321}+2^{256}+6\cdot 2^{192}+9\cdot 2^{128}.
$$
Subtracting \(Z(DA)\) leaves
$$
2^{385}+3\cdot 2^{321}+2^{256}+6\cdot 2^{192}+5\cdot 2^{128},
$$
because \(9\cdot 2^{128}-2^{130}=5\cdot 2^{128}\). The coefficients satisfy \(3<4\), \(6<8\), and \(5<8\), so the difference is strictly less than
$$
2^{385}+2^{323}+2^{256}+2^{195}+2^{131}.
$$
The last three terms are strictly less than \(3\cdot 2^{256}<2^{258}\). Adding \(2^{323}\) gives a quantity strictly less than \(2^{324}\). The difference is therefore strictly less than
$$
2^{385}+2^{324}=2^{385}\bigl(1+2^{-61}\bigr)<2^{386}.
$$
Since \(Z(DA)>2^{512}\),
$$
e^{p_1(A)}-1<2^{-126}.
$$
The inequality \(\log(1+y)<y\) for \(y>0\) gives \(p_1(A)<2^{-126}\), and
$$
\frac32\,p_1(A)<3\cdot 2^{-127}.
$$

**Width \(3\).** Write \(A_3=(4,8,3,8)\) and \(DA_3=(8,8,3,8)\). The closed forms are
$$
Z(A_3)=2^{256}+2^{192}+2^{97}+2^{64},\qquad Z(DA_3)=2^{512}+3\cdot 2^{192}+2^{128}.
$$
The partial sum \(2^{256}+2^{192}\) has square \(2^{512}+2^{449}+2^{384}\). The actual partition function is strictly larger. Also \(2^{384}>3\cdot 2^{192}+2^{128}\), so
$$
Z(A_3)^2-Z(DA_3)>2^{449}.
$$
The same subtraction in the denominator satisfies \(3\cdot 2^{192}+2^{128}<2^{194}\), because \(2^{194}-3\cdot 2^{192}=2^{192}\). Thus \(Z(DA_3)<2^{512}+2^{194}\). The comparison \(2^{513}>2^{512}+2^{194}\) gives
$$
e^{p_1(A_3)}-1>2^{-64}.
$$
In the other direction, \(2^{97}+2^{64}<2^{98}\) and \(2^{192}+2^{98}<2^{193}\), so \(Z(A_3)<2^{256}(1+2^{-63})\). Squaring produces
$$
Z(A_3)^2<2^{512}\bigl(1+2^{-62}+2^{-126}\bigr)<2^{512}\bigl(1+2^{-61}\bigr).
$$
Subtracting \(2^{512}\) and using \(Z(DA_3)>2^{512}\) gives \(e^{p_1(A_3)}-1<2^{-61}<1\).

Let \(y=e^{p_1(A_3)}-1\). The function \((1+y)\log(1+y)-y\) vanishes at \(0\) and has derivative \(\log(1+y)>0\) for \(y>0\), so \(\log(1+y)>y/(1+y)\). Since \(0<y<1\),
$$
p_1(A_3)>\frac{y}{2}>2^{-65}.
$$
Here \(2^{-65}=2^{62}\cdot 2^{-127}\) and \(2^{62}>3\), so \(p_1(A_3)>3\cdot 2^{-127}\). Combined with the bound at width \(2\),
$$
p_1(A_3)>\frac32\,p_1(A).
$$
Every side of \(A\) and of \(A_3\) is an integer at least \(2\).

**Width \(4\).** Write \(A_4=(4,8,4,8)\) and \(DA_4=(8,8,4,8)\). The closed forms are
$$
Z(A_4)=2^{257}+2^{129}+2^{64},\qquad Z(DA_4)=2^{512}+3\cdot 2^{256}+2^{128}.
$$
The partial sum \(2^{257}+2^{129}\) has square \(2^{514}+2^{387}+2^{258}\), so \(Z(A_4)^2>2^{514}\). Twice the doubled value is
$$
2Z(DA_4)=2^{513}+3\cdot 2^{257}+2^{129}.
$$
The last two terms are strictly less than \(2^{260}\), and \(2^{513}+2^{260}<2^{514}\). Therefore \(Z(A_4)^2>2Z(DA_4)\), which is \(e^{p_1(A_4)}>2\) and \(p_1(A_4)>\log 2\). Section 2 records \(\log 2>1/2\). From the width-\(2\) bound, \(2p_1(A)<2^{-125}<1/2\). Hence
$$
p_1(A_4)>2\,p_1(A).
$$
Every side of \(A_4\) is an integer at least \(2\), and the new width is exactly twice the old width.

**What the transcript adds.** The program checks the integer steps above, including \(80(608R+91392)<R^2\), the four closed forms, the square at width \(2\), \(Z(A)^2-Z(DA)<2^{386}\), \(Z(A_3)^2-Z(DA_3)>2^{449}\), \(Z(A_3)^2-Z(DA_3)<2^{451}\), and \(Z(A_4)^2>2Z(DA_4)\). It also compares the costs directly: \((e^{p_1(A_3)})^2>(e^{p_1(A)})^3\) and \((e^{p_1(A_4)})^2>(e^{p_1(A)})^4\).

Two locks are run before those comparisons are accepted. A pure volume has equal costs, so the cleared comparison returns equality. The pure sum \(\sum_i 2^{V/x_i}\), with no factor \(R^{x_1}\), breaks the factor \(3/2\) on the same pair and has seed cost above \(\log 2\). That pure sum is not charged against item 12. The parameter \(R=2^{15}\) satisfies \(159Z_s^2>161Z_d\). Section 10 proves \(e^{1/80}<161/159\), so this parameter has seed cost above \(1/80\). It is not a counterexample. The parameter \(R=2^{20}\) satisfies \(80Z_s^2<81Z_d\), hence \(\kappa(1)<\log(81/80)<1/80\), and it breaks the factor \(3/2\) on the same pair. It was not used to choose the exponent \(16\).

The fourteen boxes of Section 8 are not this trace. Items 9, 10, and 11 do not contain a summand \(R^{x_1}\) whose base is independent of the other three sides. The repaired bound of item 3 keeps the transverse cost, and this section does not test that bound. The factor for every permutation-invariant ordinary trace is not decided. Section 13 treats three gas families.

## 13. Three permutation-invariant gases

Let \(0<u<1\) and write \(\pi(s)=\log\big((1+u^s)^2/(1+u^{2s})\big)\) for \(s>0\). The same function appears in Section 1. For \(q=u^s\) one has \(0<q<1\) and
$$
e^{\pi(s)}-1=\frac{2q}{1+q^2}<2q,
$$
so \(\pi(s)<2u^s\), because \(\log(1+y)<y\) for every \(y>0\). The inequality is strict because the denominator is strictly larger than \(1\).

**The comparison of \(\pi\).** Let \(0<q<r<1\). Then
$$
(1+r)^2(1+q^2)-(1+q)^2(1+r^2)=2(r-q)(1-qr).
$$
The right-hand side is positive. Thus \((1+r)^2/(1+r^2)>(1+q)^2/(1+q^2)\). If \(1\le\alpha<\beta\), then \(\log\beta-\log\alpha=\log(\beta/\alpha)>0\), because \(\beta/\alpha>1\) and \(\log(1+y)>0\) for \(y>0\), which follows from \(e^y>1+y>1\). Therefore \(\pi\) is strictly increasing in the base \(u^s\), and strictly decreasing in the exponent \(s\).

**The pair gas.** Let \(\{a,b\}=\{1,2,3,4\}\setminus\{i,j\}\) and
$$
Z(x)=\prod_{1\le i<j\le 4}\big(1+u^{x_ix_j}\big)^{x_ax_b}.
$$
Fix direction \(1\). For a pair \((1,j)\), the exponent \(x_ax_b\) does not depend on \(x_1\), and
$$
\big(1+u^{x_1x_j}\big)^{x_ax_b}=\sum_{k=0}^{x_ax_b}\binom{x_ax_b}{k}\big(u^{kx_j}\big)^{x_1}.
$$
Each binomial coefficient is a positive integer. For a pair of two sides among \(\{2,3,4\}\), the exponent is \(x_1\) times the remaining side, so the factor is one positive eigenvalue raised to \(x_1\), with multiplicity \(1\). A product of ordinary traces is an ordinary trace: eigenvalues multiply and multiplicities convolve. The same listing applies in every direction. The formula is symmetric, so the trace is permutation invariant. It is not a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not used.

This is not the family of item 10. There the summands are integer powers \(K^{x_ix_j}\) with \(K\ge 2\). Here every excited eigenvalue is a positive power of \(u<1\).

Write \(F=\log Z\). Doubling side \(1\) doubles \(V\). Each pair that meets side \(1\) keeps its exponent and replaces \(u^{x_1x_j}\) by \(u^{2x_1x_j}\). Each pair that misses side \(1\) doubles its exponent and keeps its base, so those terms cancel in \(2F-F(D_1x)\). Therefore
$$
p_1(x)=x_3x_4\,\pi(x_1x_2)+x_2x_4\,\pi(x_1x_3)+x_2x_3\,\pi(x_1x_4).
$$
Increase side \(3\) from \(L\) to \(\ell>L\). The terms that contain \(x_3\) only as a coefficient scale by \(\ell/L\). The remaining term does not:
$$
p_1(X_\ell)-\frac{\ell}{L}\,p_1(X)=x_2x_4\Big(\pi(x_1\ell)-\frac{\ell}{L}\,\pi(x_1L)\Big).
$$
Here \(x_1\ell\ge x_1L+1\), so \(\pi(x_1\ell)<\pi(x_1L)\). Also \(\pi(x_1L)>0\) and \(\ell/L>1\), hence \(\pi(x_1\ell)<(\ell/L)\pi(x_1L)\). The coefficient \(x_2x_4\) is a positive integer. The difference is strictly negative. The restriction \(\ell\le 2L\) is not required, and the sides need not be at least \(2t\).

On the seed box \((t,2t,2t,2t)\) the three exponents \(x_1x_j\) are equal to \(2t^2\), and
$$
\kappa(t)=12t^2\,\pi(2t^2)<24t^2\,u^{2t^2}.
$$
At \(t=1\) and \(u=1/64\), the bound is \(24/4096\). The transcript checks \(64^2=4096\) and \(80\cdot 24<4096\), so \(24/4096<1/80\). Thus \(0<\kappa(1)<1/80\), and the pure factor holds on every positive integer box.

**The triple gas.** Let
$$
Z(x)=\prod_{m=1}^4\big(1+u^{V/x_m}\big)^{x_m}.
$$
Fix direction \(1\). The factor \(m=1\) is \(\lambda^{x_1}\) with \(\lambda=1+u^{V/x_1}>1\) independent of \(x_1\), so it is one eigenvalue of multiplicity \(1\). For \(m\ne 1\), write \(V/x_m=x_1P\) with \(P\) independent of \(x_1\). Then
$$
\big(1+u^{x_1P}\big)^{x_m}=\sum_{k=0}^{x_m}\binom{x_m}{k}\big(u^{kP}\big)^{x_1}.
$$
The product over \(m\) is an ordinary trace. The same listing applies in every direction, and the formula is symmetric. This is not the summed triple of item 11: there the second term is an integer \(K\) raised to the sum of the four triple products.

Doubling side \(1\) leaves \(V/x_1\) unchanged, so the factor \(m=1\) contributes nothing to \(p_1\). Each other factor keeps its exponent \(x_m\) and doubles the exponent inside \(u\). Therefore
$$
p_1(x)=x_2\,\pi(V/x_2)+x_3\,\pi(V/x_3)+x_4\,\pi(V/x_4).
$$
Increase side \(3\) from \(L\) to \(\ell>L\). The argument \(V/x_3=x_1x_2x_4\) does not depend on side \(3\), so that term scales by \(\ell/L\). The other two arguments strictly increase. The difference is
$$
p_1(X_\ell)-\frac{\ell}{L}\,p_1(X)
=x_2\Big(\pi(x_1\ell x_4)-\frac{\ell}{L}\,\pi(x_1Lx_4)\Big)
+x_4\Big(\pi(x_1x_2\ell)-\frac{\ell}{L}\,\pi(x_1x_2L)\Big).
$$
In each parenthesis the exponent on the left is strictly larger, so that value of \(\pi\) is strictly smaller, and it is then compared with a positive multiple \(\ell/L>1\) of the original value. Both parentheses are strictly negative, and \(x_2\) and \(x_4\) are positive integers. The difference is strictly negative. The restriction \(\ell\le 2L\) is not required.

On \((t,2t,2t,2t)\) one has \(V/x_2=4t^3\), and the three transverse sides agree, so \(\kappa(t)=6t\,\pi(4t^3)<12t\,u^{4t^3}\). At \(t=1\) and \(u=1/8\), the bound is \(12/4096\). The transcript checks \(8^4=4096\) and \(80\cdot 12<4096\). Thus \(0<\kappa(1)<1/80\), and the pure factor holds on every positive integer box.

**The product of the three gases.** Let \(Z\) be the product of the ordinary gas of Section 1 at parameter \(1/4096\), the pair gas at parameter \(1/128\), and the triple gas at parameter \(1/16\). A product of permutation-invariant ordinary traces is again one. Free energies add, so the doubling costs add. Section 1 gives \(p_1=x_2x_3x_4\,\pi(x_1)\) for the ordinary factor, which scales by exactly \(\ell/L\). Each of the other two costs is strictly below its scaled value. The sum is therefore strictly below \((\ell/L)\) times the cost on the shorter box.

Section 1 also gives \(\kappa(t)<16t^3u^t\) for the ordinary gas. At \(t=1\) the three bounds are \(16/4096\), \(24/16384\), and \(12/65536\). These are \(64/16384\), \(24/16384\), and \(3/16384\). The transcript checks \(16\cdot 256=4096\), \(4096\cdot 4=16384\), \(16\cdot 4=64\), \(128^2=16384\), \(65536=16384\cdot 4\), and \(12/4=3\). The sum of the bounds is \(91/16384\). The transcript checks \(64+24+3=91\) and \(80\cdot 91<16384\). Each gas cost is strictly below its bound, so the product satisfies \(0<\kappa(1)<1/80\). The pure factor holds strictly on every positive integer box. The Wilson seed is not used. No step distinguishes \(SU(2)\) from \(U(1)\).

These three families do not decide the factor for every permutation-invariant ordinary trace. Items 9, 10, 11, and 12 are not instances of them.

**What the transcript adds.** The program checks the integers named above. It checks that the cleared comparison is strict, returning Less, for the pair gas at base \(64\) on \((2,2,2,2)\) against sides \(3\) and \(4\) and on \((2,4,2,4)\) against side \(3\), and for the triple gas at base \(8\) on those boxes. The pair gas at base \(64\), the triple gas at base \(8\), and the product meet \(80Z_s^2<81Z_d\). Since \(\log(1+y)<y\), this screen is \(\kappa(1)<\log(81/80)<1/80\). It agrees with the series bounds and was not used to choose the bases. The program also returns Less for the pair gas at base \(2\) and the triple gas at base \(2\) on \((4,8,2,8)\) against side \(3\), and for the product on \((2,2,2,2)\) against sides \(3\) and \(4\) and on \((2,4,2,4)\) against side \(3\). The base-\(2\) rows are not the seed screen.

Two locks precede those rows. A pure volume returns Equal, and the ordinary gas at bases \(2\) and \(4096\) returns Equal. The pure sum at \(K=2\) returns Greater and has seed cost above \(\log 2\). The trace of Section 12 returns Greater and meets the screen. The direction Less is the opposite of those two failures.

The sum of the four factors \((1+u^{x_i})^{V/x_i}\), rather than their product, has seed cost above \(\log 2\) at bases \(2\) and \(64\). It was not charged against item 13. The program compares \(312\) sums on \((2,2,2,2)\), \((2,4,2,4)\), and \((2,2,2,4)\), with side \(3\) moving from \(2\) to \(3\) and from \(2\) to \(4\). The sums are: an ordinary gas plus a pair gas, an ordinary gas plus a triple gas, and a pair gas plus a triple gas, with each base in \(\{2,4,8\}\); two ordinary gases with bases \(2\le a<b\le 6\); an ordinary gas or a pair gas plus a pure volume \(R^V\) with \(R\in\{2,3\}\) and gas base in \(\{2,4,8\}\); and the four-factor sum at bases \(2\), \(8\), and \(64\). None of the \(312\) returns Greater with seed cost at most \(\log 2\). None meets the screen and breaks the factor. That sample is not a proof, and it was not used to choose the bases in the series bounds.

## 14. A small seed forces a simple dominant eigenvalue

Let \(s\) be a positive integer and let
$$
Z(t)=\sum_{i=1}^N m_i\lambda_i^t
$$
with integers \(m_i\ge 1\) and real numbers \(\lambda_i\ge 0\), not all zero. This is an ordinary trace in the side \(t\). The eigenvalues need not be integers, and the trace need not be permutation invariant. Let \(\lambda=\max_i\lambda_i\), so \(\lambda>0\), and let \(m\) be the sum of those \(m_i\) for which \(\lambda_i=\lambda\). Set
$$
A=\sum_{\lambda_i<\lambda}m_i\lambda_i^s,\qquad B=\sum_{\lambda_i<\lambda}m_i\lambda_i^{2s}.
$$
A zero eigenvalue contributes nothing at a positive exponent. Then \(Z(s)=m\lambda^s+A\) and \(Z(2s)=m\lambda^{2s}+B\), and
$$
Z(s)^2-m\,Z(2s)=2m\lambda^s A+A^2-m B.
$$
If \(A=0\), every positive eigenvalue equals \(\lambda\), and the difference is zero, so \(Z(s)^2=m\,Z(2s)\). If \(A>0\), every index in those sums has \(0\le\lambda_i<\lambda\). A zero eigenvalue contributes \(0\) to both \(A\) and \(B\). Every positive \(\lambda_i<\lambda\) has \(r_i=\lambda_i/\lambda\in(0,1)\) and \(\lambda_i^{2s}=\lambda_i^s\cdot\lambda^s\cdot r_i^s<\lambda_i^s\cdot\lambda^s\). At least one such index has \(m_i\ge 1\), so \(B<\lambda^s A\). Therefore
$$
2m\lambda^s A+A^2-m B>m\lambda^s A+A^2>0.
$$
In every case \(Z(s)^2\ge m\,Z(2s)\), with equality if and only if every positive eigenvalue equals \(\lambda\).

The doubling cost is \(p=\log(Z(s)^2/Z(2s))\). If \(m\ge 2\), then \(Z(s)^2\ge 2\,Z(2s)\), so \(p\ge\log 2\). A pure spectrum of multiplicity \(2\) gives equality: \(p=\log 2\), and not a larger number. Section 2 records \(\log 2>1/2>1/80\). Hence \(m\ge 2\) forces \(p>1/80\).

On the seed box \((t,2t,2t,2t)\), the cost \(\kappa(t)\) is this doubling cost in direction \(1\). If \(\kappa(t)\le 1/80\), the dominant eigenvalue in that direction is simple. The same conclusion is not claimed on any other box. In item 12 the seed value \(R+304\), with \(R=2^{16}\), has largest eigenvalue \(R\) of multiplicity \(1\). The three eigenvalues equal to \(2^{16}\) at \((4,8,2,8)\) are subdominant: the largest term there is \(2^{256}\). The lemma does not forbid that coincidence, and it does not imply the pure factor. A simple dominant eigenvalue can have small cost, and the comparison \(Z(s)^2<2Z(2s)\) is weaker than the screen \(\kappa\le 1/80\).

**The symmetric one-side sum is not a small seed.** Replacing the summand \(R^{x_1}\) of item 12 by \(\sum_{j=1}^4 R^{x_j}\) gives
$$
Z=\sum_{j=1}^4 R^{x_j}+\sum_{i=1}^4 2^{V/x_i}
$$
with an integer \(R\ge 2\). In direction \(1\), \(R^{x_1}\) is the eigenvalue \(R\) with multiplicity \(1\). The three remaining powers of \(R\), together with \(2^{x_2x_3x_4}\), contribute to the eigenvalue \(1\). Each of the other three face powers is one eigenvalue \(2^{V/(x_1x_j)}\). Equal eigenvalues are collected, and the collected multiplicities remain positive integers. The same listing applies in every direction, and the formula is symmetric. This is not the trace of item 12.

On \((1,2,2,2)\) one has \(Z=R+3R^2+304\). Doubling side \(1\) produces \(4R^2+1024\). At \(R=2\) the two values are \(318\) and \(1040\), and \(318^2=101124>2080=2\cdot 1040\), so the seed cost is above \(\log 2\). At \(R=2^{16}\) the same comparison \(Z^2>2Z_d\) holds. Neither parameter meets \(\kappa(1)\le 1/80\). The pure factor was not tested on this trace, and the trace is not charged against that hypothesis.

**What the transcript adds.** The program checks the integer identities above. For the pure double, \(2\cdot 3^2=18\), \(2\cdot 3^4=162\), and \(18^2=2\cdot 162\). For the pure triple, \(3\cdot 2=6\), \(3\cdot 4=12\), and \(6^2=3\cdot 12>2\cdot 12\). For eigenvalues \(3,3,1\) at side \(2\), the values are \(19\) and \(163\), and \(19^2=361>326=2\cdot 163\). The normalized comparison at those values is \(361\cdot 162>163\cdot 324\), with \(9\cdot 18=162\) and \(1<9\). The simple trace \(1000^s+1\) at \(s=1\) satisfies \(1001^2=1002001\), \(1001^2<2(1000^2+1)\), and \(80\cdot 1001^2<81(1000^2+1)\). Since \(\log(1+y)<y\), the last screen is a cost below \(\log(81/80)<1/80\). It was not used to infer the pure factor. The trace \(100^s+1\) satisfies \(101^2<2\cdot 10001\) and misses the screen \(80Z^2<81Z_d\). The pure double misses that screen by \(80\cdot 4>81\cdot 2\). The symmetric sum is checked at \(R=2\) by \(318^2>2\cdot 1040\), and at \(R=2^{16}\) by the same cleared comparison. These witnesses fit in \(128\)-bit integers.

## 15. Four single powers split at \(R^{4t^3}\)

Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(V=x_1x_2x_3x_4\). The partition function
$$
Z(x)=R^V+\sum_{i=1}^4 K^{x_i}
$$
is symmetric in the four sides. In direction \(1\), the term \(R^V\) is the eigenvalue \(R^{x_2x_3x_4}\) with multiplicity \(1\), the term \(K^{x_1}\) is the eigenvalue \(K\) with multiplicity \(1\), and each of the other three powers is a contribution to the eigenvalue \(1\), with multiplicities \(K^{x_2}\), \(K^{x_3}\), and \(K^{x_4}\). Since \(K\ge 2\), the eigenvalue \(K\) is not \(1\). Equal eigenvalues are collected, and the collected multiplicities remain positive integers. The same listing applies in every direction. This is a permutation-invariant ordinary trace. It is not a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not used.

If \(K\ge R^{4t^3}\), then \(\kappa(t)>\log 2\). If \(R\ge 2\) and \(K\le R^{4t^3}-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. Whenever \(L<\ell\) and both boxes have all four sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
The restriction \(\ell\le 2L\) is not used. Section 2 records \(\log 2>1/2>1/80\). A trace in this family with \(\kappa(t)\le 1/80\) is therefore in the second case, and the pure factor holds on every box whose four sides are at least \(2t\).

The converse of the split is false. At \(R=2\), \(K=15\), and \(t=1\), one has \(K=R^{4t^3}-1\) and \(Z(1,2,2,2)^2>2\,Z(2,2,2,2)\), so \(\kappa(1)>\log 2\). The factor still holds on the long boxes of that parameter in the transcript. A small seed cost is not the reason the factor holds. Strict decrease does not characterize the cut. At \(R=2\), \(K=16\), and \(t=1\), one has \(K=R^{4t^3}\) and \(\kappa(1)>\log 2\), while \(p_1\) still decreases when the third side of \((2,2,2,2)\) grows from \(2\) to \(3\).

**The large-cost half.** Let \(S=K^{2t}\) and \(U=R^{8t^4}\). The hypothesis \(K\ge R^{4t^3}\) is \(S\ge U\), because \((R^{4t^3})^{2t}=R^{8t^4}\). The seed box is \((t,2t,2t,2t)\), so
$$
Z_s=U+K^t+3S,\qquad Z_d=U^2+4S.
$$
The second value is the doubled cube \((2t,2t,2t,2t)\). Since \(K\ge 2\) and \(t\ge 1\), one has \(S\ge 4\).

If \(S>U\), then \(Z_d<S^2+4S\), so \(2Z_d<2S^2+8S\). Also \(Z_s\ge 3S\), so \(Z_s^2\ge 9S^2\). The gap is
$$
9S^2-(2S^2+8S)=S(7S-8).
$$
The transcript checks \(7\cdot 4>8\) and \(4(7\cdot 4-8)=80\). For every integer \(S\ge 4\), one has \(7S-8\ge 20\), so the gap \(S(7S-8)\) is at least \(80\). Both comparisons \(9S^2>2S^2+8S\) and \(2S^2+8S>2Z_d\) are strict. Hence \(Z_s^2>2Z_d\).

If \(S=U\), then \(Z_s=4S+K^t>4S\) and \(Z_d=S^2+4S\), so \(2Z_d=2S^2+8S\). The transcript checks \(14\cdot 4>8\). For every integer \(S\ge 4\), one has \(14S>8\), hence \(14S^2>8S\) and \(16S^2>2S^2+8S\). Therefore \(Z_s^2>16S^2>2Z_d\).

In both cases \(e^{\kappa(t)}>2\). The three long singles do not produce this inequality through item 14. Each is independent of the short side, so in direction \(1\) it contributes to the eigenvalue \(1\), with multiplicity \(K^{2t}\), and not to an eigenvalue \(K^{2t}\). At \(R=2\), \(K=16\), and \(t=1\), the eigenvalue \(R^8=256\) is simple and strictly larger than \(K=16\), while the three constant terms sum to \(768\). The values are \(Z_s=1040\) and \(Z_d=66560\), and \(1040^2=1081600>133120=2\cdot 66560\).

**The decreasing half.** Assume \(R\ge 2\) and \(K\le R^{4t^3}-1\), and let every side of \(x\) be at least \(2t\). Write \(U=R^V\) and \(\theta_i=K^{x_i}/U\), so \(Z=U(1+\Sigma)\) with \(\Sigma=\sum_i\theta_i\). Let \(P_i\) be the product of the three sides other than \(x_i\). Then \(P_i\ge(2t)^3=8t^3\) and \(x_i\ge 2t\), so
$$
\theta_i<\frac{(R^{4t^3})^{x_i}}{R^{x_i P_i}}=R^{x_i(4t^3-P_i)}\le R^{-4t^3 x_i}\le R^{-8t^4}\le 2^{-8}=\frac1{256}.
$$
The first comparison is strict because \(K\le R^{4t^3}-1\). Thus \(\Sigma<4/256=1/64\). The vacuum has \(V\ge(2t)^4=16t^4\), so \(U\ge 2^{16}=65536\).

Doubling side \(1\) replaces the relative sum by
$$
\eta=\theta_1^2+\sum_{j\ne 1}\frac{\theta_j}{U}.
$$
Each \(\theta_i<1/256\), so \(\theta_1^2<\theta_1/256\). Each remaining term satisfies \(\theta_j/U<\theta_j/256\). Hence \(\eta<\Sigma/256\). Let \(y=e^{p_1}-1\). The numerator \(2\Sigma+\Sigma^2-\eta\) is strictly larger than \(2\Sigma-\eta\), and \((2\Sigma-\eta)/(1+\eta)\) decreases as \(\eta\) increases. Since \(\eta<\Sigma/256\),
$$
y>\frac{2\Sigma-\Sigma/256}{1+\Sigma/256}=\Sigma\cdot\frac{511}{256+\Sigma}.
$$
The hypothesis \(\Sigma<1/64\) gives \(1+\Sigma/256<1+1/16384=16385/16384\). The numerator \(2\Sigma-\Sigma/256\) is positive, so the smaller denominator makes the preceding lower bound strictly larger than the next one. Therefore
$$
y>\frac{2\Sigma-\Sigma/256}{16385/16384}=\Sigma\cdot\frac{511}{256}\cdot\frac{16384}{16385}=\Sigma\cdot\frac{32704}{16385}.
$$
Both steps are strict. The transcript checks \(511\cdot 64=32704\) and \(32704\cdot 10>16385\cdot 19\), so \(y>(19/10)\Sigma\). Every \(\theta_i\) is positive, so \(\Sigma>0\) and \(y>0\).

Increase one transverse side, say side \(3\), by a positive integer \(\Delta\), and write \(\Sigma'\) and \(y'\) for the new box. Let \(P\) be the product of the other three sides, so \(P\ge 8t^3\) and the volume grows by \(P\Delta\ge 8t^3\). Each single whose own side is not side \(3\) is multiplied by at most \(R^{-8t^3}\le 1/256\). The single of side \(3\) is multiplied by \((K/R^P)^\Delta\). Here \(K/R^P<R^{4t^3-P}\le R^{-4t^3}\le 1/16\), so that single is multiplied by a number strictly smaller than \(1/16\). The other three singles are positive, and
$$
\frac1{16}-\frac1{256}=\frac{15}{256},
$$
so \(\Sigma'<\Sigma/16\). The new contamination is positive. Dropping it from the numerator and using the denominator at least \(1\) gives \(y'<2\Sigma'+(\Sigma')^2\). The quadratic \(2z+z^2\) is strictly increasing for \(z\ge 0\), so
$$
y'<\frac{\Sigma}{8}+\frac{\Sigma^2}{256}.
$$
Since \(0<\Sigma<1/64\), one has \(\Sigma^2<\Sigma/64\) and \(\Sigma^2/256<\Sigma/16384\). Therefore
$$
y'<\Sigma\Big(\frac18+\frac1{16384}\Big)=\Sigma\cdot\frac{2049}{16384}.
$$
The transcript checks \(2049\cdot 16385<32704\cdot 16384\), so \(2049/16384<32704/16385\). Hence \(y'<y\). The cost \(p_1\) strictly decreases.

The same bound uses only \(\Delta\ge 1\). It does not require the new side to be at most twice the old side. If \(L<\ell\) and both boxes have all four sides at least \(2t\), then \(p_1(X_\ell)<p_1(X)\). Since \(\ell/L>1\) and \(p_1(X)>0\), the pure factor holds strictly.

**What the transcript adds.** The program checks the integer comparisons named above. At \(R=2\), \(K=16\), and \(t=1\), the seed values are \(1040\) and \(66560\), with \(1040^2>2\cdot 66560\), and the row misses \(80Z^2<81Z_d\). The step from transverse side \(2\) to \(3\) on \((2,2,2,2)\) returns Less. At \(R=2\), \(K=15\), and \(t=1\), the seed values are \(946\) and \(66436\), with \(946^2=894916>132872=2\cdot 66436\), and the row misses the same screen. On boxes of sides at least \(2\), the factor returns Less for side \(3\) of \((2,2,2,2)\) at lengths \(3\) and \(4\), for side \(2\) of \((2,2,2,4)\) at length \(5\), and for side \(3\) of \((2,4,2,4)\) at length \(6\). At \(R=3\), \(K=2\), and \(t=1\), the seed values are \(6575=3^8+2+3\cdot 4\) and \(43046737=3^{16}+4\cdot 4\), and \(80Z^2<81Z_d\). Since \(\log(1+y)<y\), this screen is \(\kappa(1)<\log(81/80)<1/80\). The volume term \(6561\) exceeds the sum \(14\) of the four singles. The factor returns Less for side \(3\) of \((2,2,2,2)\) at lengths \(3\) and \(4\), and the cost decreases when side \(4\) of \((2,4,2,4)\) grows from \(4\) to \(5\). At \(R=2\), \(K=2\), and \(t=2\), the cut is \(2^{32}\) and \(K=2\) lies below it. The seed \((2,4,4,4)\) meets \(80Z^2<81Z_d\), so \(\kappa(2)<1/80\) by the same use of \(\log(1+y)<y\). The factor returns Less on \((4,4,4,4)\) for side \(3\) at lengths \(5\) and \(8\).

Two locks precede those rows. A pure volume returns Equal, and the pure face sum at base \(2\) returns Greater on \((4,8,3,8)\) against \((4,8,2,8)\). The direction Less is the opposite of that failure. The pure volume is not a member of the family, because the family has \(K\ge 2\). The face sum is the trace of Section 2, not this one. Neither lock was used to choose the cut \(R^{4t^3}\). That cut is the seed identity \((R^{4t^3})^{2t}=R^{8t^4}\).

This family does not decide the factor for every permutation-invariant ordinary trace. Items 9, 10, 11, 12, and 13 are not instances of it.

## 16. One power of the sum of the sides splits at \(R^{2t^3}\)

Let \(R\ge 1\), \(K\ge 2\), and \(t\ge 1\) be integers, and let \(s=x_1+x_2+x_3+x_4\) and \(V=x_1x_2x_3x_4\). The partition function
$$
Z(x)=R^V+K^s
$$
is symmetric in the four sides. In direction \(1\), \(R^V\) is the eigenvalue \(R^{x_2x_3x_4}\) with multiplicity \(1\), and \(K^s\) is the eigenvalue \(K\) with multiplicity \(K^{x_2+x_3+x_4}\). Equal eigenvalues are collected, and the collected multiplicities remain positive integers. The same listing applies in every direction. This is a permutation-invariant ordinary trace. It is not the sum of four separate powers in Section 15. It is not a Wilson partition function. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not used.

If \(K\ge R^{2t^3}\), then \(\kappa(t)>\log 2\). If \(R\ge 2\) and \(K\le R^{2t^3}-1\), then on every box whose four sides are at least \(2t\), \(p_1\) is strictly decreasing in each transverse side. Whenever \(L<\ell\) and both boxes have all four sides at least \(2t\),
$$
p_1(X_\ell)<\frac{\ell}{L}\,p_1(X).
$$
The restriction \(\ell\le 2L\) is not used. Section 2 records \(\log 2>1/2>1/80\). A trace in this family with \(\kappa(t)\le 1/80\) is therefore in the second case, and the pure factor holds on every box whose four sides are at least \(2t\).

The converse of the split is false. At \(R=2\), \(K=3\), and \(t=1\), one has \(K=R^{2t^3}-1\) and \(Z(1,2,2,2)^2>2\,Z(2,2,2,2)\), so \(\kappa(1)>\log 2\). The factor still holds on the long boxes of that parameter in the transcript. A small seed cost is not the reason the factor holds. Strict decrease does not characterize the cut. At \(R=2\), \(K=4\), and \(t=1\), one has \(K=R^{2t^3}\) and \(\kappa(1)>\log 2\), while \(p_1\) still decreases when the third side of \((2,2,2,2)\) grows from \(2\) to \(3\). A cost below \(\log 2\) is not a cost below \(1/80\): at \(R=3\), \(K=2\), and \(t=1\), the seed satisfies \(Z_s^2<2Z_d\) and misses \(80Z_s^2<81Z_d\).

**The large-cost half.** Let \(M=K^t\) and \(U=R^{8t^4}\). The hypothesis \(K\ge R^{2t^3}\) is \(M^4\ge U\), because \((R^{2t^3})^{4t}=R^{8t^4}\). The seed sum of sides is \(7t\) and the doubled cube has sum \(8t\), so
$$
Z_s=U+M^7,\qquad Z_d=U^2+M^8.
$$
Since \(K\ge 2\) and \(t\ge 1\), one has \(M\ge 2\) and \(M^6\ge 64\). The transcript checks \(64>4\).

If \(M^4>U\), then \(U^2<M^8\), so \(Z_d<2M^8\) and \(2Z_d<4M^8\). Also \(Z_s\ge M^7\), so \(Z_s^2\ge M^{14}=M^8\cdot M^6>4M^8\). Hence \(Z_s^2>2Z_d\).

If \(M^4=U\), then \(Z_d=2M^8\) and \(Z_s=M^4+M^7>M^7\), so \(Z_s^2>M^{14}>4M^8=2Z_d\).

In both cases \(e^{\kappa(t)}>2\). Item 14 does not produce this inequality. At \(R=2\), \(K=4\), and \(t=1\), the eigenvalue \(R^8=256\) is simple and strictly larger than \(K=4\), while the second term equals \(4^7=16384\). That term is the eigenvalue \(4\) with multiplicity \(4^6\), not four copies of a large eigenvalue. The values are \(Z_s=16640\) and \(Z_d=131072\), and \(16640^2>2\cdot 131072\).

**The decreasing half.** Assume \(R\ge 2\) and \(K\le R^{2t^3}-1\), and let every side of \(x\) be at least \(2t\). Write \(U=R^V\) and \(\theta=K^s/U\), so \(Z=U(1+\theta)\). Set \(a_i=x_i/(2t)\), so each \(a_i\ge 1\), and
$$
V-2t^3 s=4t^4\big(4a_1a_2a_3a_4-(a_1+a_2+a_3+a_4)\big).
$$
The partial derivative in \(a_4\) is \(4a_1a_2a_3-1\ge 3>0\), and likewise in each variable. The expression in parentheses therefore increases on \([1,\infty)^4\), and it equals \(0\) at \((1,1,1,1)\). It is nonnegative, and it vanishes only when every side equals \(2t\). Thus
$$
\theta<\frac{(R^{2t^3})^s}{R^V}=R^{2t^3 s-V}\le 1.
$$
The first comparison is strict because \(K\le R^{2t^3}-1\). Hence \(0<\theta<1\).

Doubling side \(1\) replaces the relative term by \(\eta=\theta\,K^{x_1}/U\). The product of the other three sides is at least \(8t^3\), and \(x_1\ge 2t\), so
$$
\frac{K^{x_1}}{U}<R^{x_1(2t^3-8t^3)}\le R^{-12t^4}\le 2^{-12}=\frac1{4096}.
$$
The first comparison is strict. Hence \(\eta<\theta/4096\). Let \(y=e^{p_1}-1\). The numerator \(2\theta+\theta^2-\eta\) is strictly larger than \(2\theta-\eta\), and \((2\theta-\eta)/(1+\eta)\) decreases as \(\eta\) increases, because the numerator of its derivative is \(-1-2\theta<0\). Since \(\eta<\theta/4096\),
$$
y>\frac{2\theta-\theta/4096}{1+\theta/4096}=\theta\cdot\frac{8191}{4096+\theta}.
$$
The hypothesis \(\theta<1\) gives \(1+\theta/4096<4097/4096\). The numerator \(2\theta-\theta/4096\) is positive, so the smaller denominator makes this lower bound strictly larger than the next one. Therefore
$$
y>\frac{2\theta-\theta/4096}{4097/4096}=\theta\cdot\frac{8191}{4097}.
$$
The transcript checks \(8191\cdot 100>4097\cdot 199\), so \(y>(199/100)\theta\). In particular \(y>0\).

Increase one transverse side, say side \(3\), by a positive integer \(\Delta\), and write \(\theta'\) and \(y'\) for the new box. Let \(P\) be the product of the other three sides, so \(P\ge 8t^3\). Then \(\theta'=\theta(K/R^P)^\Delta\) and
$$
\frac{K}{R^P}<R^{2t^3-P}\le R^{-6t^3}\le\frac1{64}.
$$
Thus \(\theta'<\theta/64\). The new contamination is positive, so \(y'<2\theta'+(\theta')^2\). The quadratic \(2z+z^2\) is strictly increasing for \(z\ge 0\), and \(0<\theta<1\) gives \(\theta^2<\theta\), so
$$
y'<\frac{\theta}{32}+\frac{\theta^2}{4096}<\frac{\theta}{32}+\frac{\theta}{4096}=\theta\cdot\frac{129}{4096}.
$$
The transcript checks \(129\cdot 4097<8191\cdot 4096\), so \(129/4096<8191/4097\). Hence \(y'<y\). The cost \(p_1\) strictly decreases.

The same bound uses only \(\Delta\ge 1\). It does not require the new side to be at most twice the old side. If \(L<\ell\) and both boxes have all four sides at least \(2t\), then \(p_1(X_\ell)<p_1(X)\). Since \(\ell/L>1\) and \(p_1(X)>0\), the pure factor holds strictly.

**What the transcript adds.** The program checks the integer comparisons named above. At \(R=2\), \(K=4\), and \(t=1\), the seed values are \(16640=2^8+4^7\) and \(131072=2^{16}+4^8\), with the square above twice the doubled value, and the row misses \(80Z^2<81Z_d\). The step from transverse side \(2\) to \(3\) on \((2,2,2,2)\) returns Less. At \(R=2\), \(K=3\), and \(t=1\), the seed values are \(2443\) and \(72097\), with \(2443^2=5968249>144194=2\cdot 72097\), and the row misses the same screen. The factor returns Less for side \(3\) of \((2,2,2,2)\) at lengths \(3\) and \(4\), and for side \(3\) of \((2,4,2,4)\) at length \(6\). At \(R=3\), \(K=2\), and \(t=1\), the seed values are \(6689\) and \(43046977\). The square is below twice the doubled value, and the row misses \(80Z^2<81Z_d\). At \(R=4\), \(K=2\), and \(t=1\), the seed values are \(65664\) and \(4294967552\), and \(80Z^2<81Z_d\). Since \(\log(1+y)<y\), this screen is \(\kappa(1)<\log(81/80)<1/80\). The factor returns Less for side \(3\) of \((2,2,2,2)\) at lengths \(3\) and \(4\), and the cost decreases when side \(4\) of \((2,4,2,4)\) grows from \(4\) to \(5\). At \(R=2\), \(K=2\), and \(t=2\), the cut is \(2^{16}\) and \(K=2\) lies below it. The seed \((2,4,4,4)\) meets \(80Z^2<81Z_d\), so \(\kappa(2)<1/80\) by the same use of \(\log(1+y)<y\). The factor returns Less on \((4,4,4,4)\) for side \(3\) at lengths \(5\) and \(8\).

Two locks precede those rows. A pure volume returns Equal, and the pure face sum at base \(2\) returns Greater on \((4,8,3,8)\) against \((4,8,2,8)\). The direction Less is the opposite of that failure. Neither lock was used to choose the cut \(R^{2t^3}\). That cut is the seed identity \((R^{2t^3})^{4t}=R^{8t^4}\).

This family does not decide the factor for every permutation-invariant ordinary trace. Items 9, 10, 11, 12, 13, and 15 are not instances of it.

## Evidence

The twelve programs use the standard library only. Each was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. Each was run with `nice -n 19`, in one thread. The transcripts `ledger/evidence/YM-R120/seed_monotone.txt`, `ledger/evidence/YM-R120/offgrid_period.txt`, `ledger/evidence/YM-R120/plane_coeff.txt`, `ledger/evidence/YM-R120/positive_traces.txt`, `ledger/evidence/YM-R120/pure_factor_family.txt`, `ledger/evidence/YM-R120/pure_factor_pairs.txt`, `ledger/evidence/YM-R120/pure_factor_triples.txt`, `ledger/evidence/YM-R120/pure_factor_counter.txt`, `ledger/evidence/YM-R120/pure_factor_sym.txt`, `ledger/evidence/YM-R120/dominant_mult.txt`, `ledger/evidence/YM-R120/pure_factor_singles.txt`, and `ledger/evidence/YM-R120/pure_factor_sumexp.txt` end with `ALL CHECKS PASSED`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/seed_monotone.rs -o build/seed_monotone
nice -n 19 build/seed_monotone
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/offgrid_period.rs -o build/offgrid_period
nice -n 19 build/offgrid_period
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/plane_coeff.rs -o build/plane_coeff
nice -n 19 build/plane_coeff
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/positive_traces.rs -o build/positive_traces
nice -n 19 build/positive_traces
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_family.rs -o build/pure_factor_family
nice -n 19 build/pure_factor_family
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_pairs.rs -o build/pure_factor_pairs
nice -n 19 build/pure_factor_pairs
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_triples.rs -o build/pure_factor_triples
nice -n 19 build/pure_factor_triples
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_counter.rs -o build/pure_factor_counter
nice -n 19 build/pure_factor_counter
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_sym.rs -o build/pure_factor_sym
nice -n 19 build/pure_factor_sym
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/dominant_mult.rs -o build/dominant_mult
nice -n 19 build/dominant_mult
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_singles.rs -o build/pure_factor_singles
nice -n 19 build/pure_factor_singles
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_sumexp.rs -o build/pure_factor_sumexp
nice -n 19 build/pure_factor_sumexp
```

## Not done, not checked

- Whether \(p_1(X_\ell)\le(\ell/L)\,p_1(X)\) holds for every permutation-invariant ordinary trace with \(\kappa(t)\le 1/80\), on boxes whose four sides are at least \(2t\). Item 12 settles the comparison without permutation invariance: it is false. Item 13 is a paper proof of the factor for the pair gas, the triple gas, and the product of those two with the ordinary gas of Section 1. Those three families are not the general comparison. Item 14 forces the dominant eigenvalue on the seed box, in direction 1, to be simple whenever \(\kappa(t)\le 1/80\). A pure spectrum of multiplicity \(2\) has cost exactly \(\log 2\), so a strict excess over \(\log 2\) is not claimed. The lemma does not decide the factor, and it is not claimed on any box other than the seed box. The symmetric sum \(\sum_j R^{x_j}+\sum_i 2^{V/x_i}\) has seed cost above \(\log 2\) and was not charged. A sum of two of the gases is not covered by that proof. The \(312\) sums in Section 13 are a sample, not a classification. Item 4 breaks the factor only on a box with a side shorter than the seed scale. Section 8 finds no failure on fourteen such boxes. Section 9 gives a paper proof for \(Z=R^V+\sum_i K^{V/x_i}\), Section 10 gives a paper proof for \(Z=R^V+\sum_{i<j}K^{x_ix_j}\), and Section 11 gives a paper proof for \(Z=R^V+K^{\sum_i V/x_i}\). In each family, either \(\kappa(t)>\log 2\), or the cost is strictly decreasing in each transverse side on boxes of sides at least \(2t\). For the summed triples the cut is \(K^{20t^3}\) against \(R^{8t^4}\), and strict decrease does not characterize that cut. Section 15 gives a paper proof for \(Z=R^V+\sum_i K^{x_i}\), with cut \(K\) against \(R^{4t^3}\). Strict decrease does not characterize that cut either. Section 16 gives a paper proof for \(Z=R^V+K^{x_1+x_2+x_3+x_4}\), with cut \(K\) against \(R^{2t^3}\). Strict decrease does not characterize that cut either. Neither family is the general comparison. The families of items 9, 10, and 11 are permutation invariant, and none is the counterexample of item 12. The \(K=2\) sum with no vacuum has cube cost greater than \(1/80\).
- Both transverse sides off the grid at once. A doubling cost on a plane other than \((n,2n)\). A doubling cost on a box whose four sides are arbitrary integers at least \(2t\). The factor \((2^{k+1}-1)^2\) was evaluated only at \(k=1\) and \(k=2\), on the boxes of Section 8. Item 6 does not close these.
- Convergence along every integer box whose smallest side tends to infinity. Item 5 stops when two sides leave the grid, and when one side exceeds \(2L\). The missing cost bound is named in Section 5.
- A single reference length in place of \(n_k=2^{k+3}t\). Item 6 includes every positive integer plane that dominates \((n_k,2n_k)\) at one \(k\), and it does not include an arbitrary plane above one fixed multiple of \(t\). The transverse sides in that item stay inside \(I_k\).
- The paragraph in Section 6 of the review that adds one further transverse doubling, with a factor \(P\le 2\). It was read. Its constants were not checked.
- A Wilson loop on \(L_1\times L_2\). The missing step is named in Section 7. Step 1 of Theorem 2 of YM-R107b was not rewritten, and the constant \(c(1/19)>3.57\) was not recomputed.
- The proof of `area_law_at` was not checked, and the file was not built. The contraction (S) was not rebuilt. Lemma 1 and Lemma 2 of YM-R112 were not re-derived. Lemma 1, Lemma 2, and Theorem 3 of YM-R119 were not re-derived. The thresholds \(1/45\) and \(1/19\) are not the seed threshold in items 3, 5, and 6. The seed stays open. The constant \(219/8\) was not tested on a local observable of a four-dimensional box. No ordinary trace with vacuum cost at most \(1/200\) was found on which the flux coefficient fails.

## Questions for a reviewer

The fourth-side step in Section 3 cites the sentence "likewise" at line 64 of YM-R112, not a second display of the factor. The count \(2^{k+1}-1\) should be checked against \(2^{a+1}t\) with \(a=k\). The factor \((2^{k+1}-1)^2(M/t-1)\) may be larger than the cost it bounds. The committed trace test in `seed_monotone.rs` sees only the case in which that factor equals \(1\).

In Section 5, the general period is the sentence of the proof of Lemma 1 of YM-R119 that precedes the specialization to \(\ell\) and \(2\ell\). The factor \(4h\) is what forces \(a,b,c\le 2L\). The trace of Section 4 meets the seed at scale \(2\) and breaks the factor on a shorter box; it was not shown to break the factor above that scale.

In Section 6, display (A) is applied to the value of \(U(B)\) from Theorem 2, not to the sharp numerator \(-\log r_*\). The appeal to `area_law_at` uses the zero function as its second argument. The body of that declaration was not checked. The degree \(15\) and the ceiling \(55\) were not taken from a Wilson quantity. A square of side \(n_k\) is outside the hypothesis.

In Section 8, the witness fails the coefficient only after its vacuum cost has left the hypothesis \(h\le 1/200\). The sector traces meet the coefficient with room coming from \(\log 2\), not from the subtraction \((17/25)h\). The matrix test uses a slice observable of a \(2\times 2\) transfer matrix. The value \(h=3\) is the first integer the program found, not a closed form.

In Section 9, the split is \(K\ge R^t\) against \(K\le R^t-1\). A side of length \(2\) is allowed only when \(t=1\), which forces \(R\ge 3\) in the decreasing half. The factor \(16/6561\) is not attained by every term at once, because the side being increased is multiplied by at most \(1/6561\). The sample volume \(1024\) is not the range of the proof. The summed-triple sample in that section is not the proof of item 11. Section 10 and Section 11 are separate arguments.

In Section 10, the split is \(K\ge R^{2t^2}\) against \(K\le R^{2t^2}-1\). The quadratic \((3m-4)(m-4)\) is the reason the base is at most \(3/16\), with equality only at \(m=4\). The factor \(9/256\) is not attained by every pair at once: the three pairs that avoid the increased side are multiplied by at most \(1/256\). The bound \(e^{1/80}<161/159\) is used only to place \(R=2\), \(K=2\), \(t=1\) strictly above \(1/80\). The sample volumes \(400\) and \(625\) are not the range of the proof.

In Section 11, the cut is \(K^{20t^3}\) against \(R^{8t^4}\), not a comparison of \(K\) with a pure power of \(R\). The real powers are the strictly increasing map \(u\mapsto u^\gamma\) on the positive reals. They are not integer identities. The bound \(\theta<1/8\) is strict, and the comparison at \(1/8\) was not applied to a weight equal to \(1/8\). The multiplicity \(M=256\) is attained when \(K=2\) and the three transverse sides equal \(2\); the extra numerator term \(\theta^2(1-1/M)\) stays positive there. The fourteen first-case parameters that still decrease, and the thirty one-step factors that still hold, are not an extension of the proof. The grid sides stop at \(5\).

In Section 12, the counterexample is not permutation invariant. The three families of items 9, 10, and 11 are not instances of it. The pure sum with no factor \(R^{x_1}\) has seed cost above \(\log 2\) and was not charged against the seed hypothesis. The parameter \(R=2^{15}\) lies above \(1/80\) and was not charged either. The exponent \(16\) was not chosen by testing \(R=2^{20}\).

In Section 13, the pair gas is not the integer pair sum of item 10, and the triple gas is not the summed triple of item 11. The factor is strict for every positive integer box, not only for sides at least \(2t\), and the restriction \(\ell\le 2L\) is not used. The bases \(64\), \(8\), \(4096\), \(128\), and \(16\) were chosen so that the series bounds lie under \(1/80\). They were not chosen by the \(312\)-sum scan, and that scan is not a proof. The sum of the four ordinary-gas factors, as opposed to their product, was not charged against the seed hypothesis.

In Section 14, the inequality is \(p\ge\log 2\) when the dominant multiplicity is at least \(2\), with equality for a pure spectrum of multiplicity \(2\). A strict excess over \(\log 2\) is not claimed. The comparison \(\log 2>1/2>1/80\) is the one already recorded in Section 2. The screen \(80Z^2<81Z_d\) was used only to place one simple trace below \(1/80\), and that trace was not used as evidence for the pure factor. The lemma is not claimed on \((4,8,2,8)\). The symmetric one-side sum was not charged against \(\kappa\le 1/80\).

In Section 15, the cut is \(K\ge R^{4t^3}\) against \(K\le R^{4t^3}-1\). The exponent \(4t^3\) is the seed identity \((R^{4t^3})^{2t}=R^{8t^4}\). It was not chosen by the rows that return Less. The bound \(\theta<1/256\) uses a transverse product at least \(8t^3\), so it was not applied on the seed box, whose long-side product is \(4t^3\). The parameter \(R=2\), \(K=15\), \(t=1\) lies in the decreasing half and has seed cost above \(\log 2\). It was not required to satisfy \(\kappa\le 1/80\). The parameter \(R=2\), \(K=16\), \(t=1\) lies in the large-cost half and still decreases on one cube step, so decrease was not used as a test of the cut. A long single is a contribution to the eigenvalue \(1\) in the short direction, not an eigenvalue \(K^{2t}\). Item 14 was not used to place that half above \(\log 2\). The screen \(80Z^2<81Z_d\) was used only to place \(R=3\), \(K=2\), \(t=1\) and \(R=2\), \(K=2\), \(t=2\) under \(1/80\). The inequality \(\log(1+y)<y\) was used only as an upper bound of \(\log(81/80)\). The comparison Greater was locked on the pure face sum, and Equal was locked on a pure volume, before a row with Less was accepted. The fractions \(1/256\) and \(1/64\) were not attained. The restriction \(\ell\le 2L\) was not used.

In Section 16, the cut is \(K\ge R^{2t^3}\) against \(K\le R^{2t^3}-1\). The exponent \(2t^3\) is the seed identity \((R^{2t^3})^{4t}=R^{8t^4}\). It was not chosen by the rows that return Less. The sign of \(4a_1a_2a_3a_4-(a_1+a_2+a_3+a_4)\) uses the partial derivative on \([1,\infty)^4\), and equality holds only on the cube of side \(2t\). The bound \(\theta<1\) is strict and was not replaced by \(\theta\le 1\). The parameter \(R=2\), \(K=3\), \(t=1\) lies in the decreasing half and has seed cost above \(\log 2\). It was not required to satisfy \(\kappa\le 1/80\). The parameter \(R=2\), \(K=4\), \(t=1\) lies in the large-cost half and still decreases on one cube step, so decrease was not used as a test of the cut. At that parameter the dominant eigenvalue on the seed is \(256\), with multiplicity \(1\), and the second term is \(16384\). Item 14 was not used to place that half above \(\log 2\). The parameter \(R=3\), \(K=2\), \(t=1\) lies below \(\log 2\) and misses \(80Z^2<81Z_d\), so a cost below \(\log 2\) was not treated as a cost below \(1/80\). The screen was used only to place \(R=4\), \(K=2\), \(t=1\) and \(R=2\), \(K=2\), \(t=2\) under \(1/80\). This family is one power of a sum, not the sum of four powers in Section 15. The restriction \(\ell\le 2L\) was not used.

## Self-review

The gas was not used as a counter-model to the upper bound by \(\ell/L\). It saturates that factor, and the saturation is what excludes every smaller coefficient. The decrease model makes the cost smaller, so it does not break \(\ell/L\). The four-power sum was tested against the seed hypothesis before it was used as a seed counter-model. Its cube cost is greater than \(\log 2\), so it was not charged against item 2.

The cross-multiplication that would turn \(1/2>1/80\) into \(2\cdot 80>1\) is false: that product is \(160>1\), which is a different comparison. The transcript checks \(80>2\). The second gas parameter \(1/2048\) was not used to choose the factor \(16\). The values \(K=2\) and \(K=3\) were not used to choose the factors in Section 3. They were compared only at \((2,2,2,2)\), where the new factor equals \(1\).

The trace of Section 4 was not used to choose the factor \(3/2\): that factor is \(\ell/L\) on the pair that was tested. The seed comparison uses \(81/80\), which is stronger than \(e^{1/80}\) only because \(\log(1+y)<y\). The failure box has a side \(1<2\), so it was not charged against the factor on boxes of sides at least \(2t\). The gas and the decrease model were not used as counter-models to item 5: both have doubling costs that become small when the doubled side is the long one and the other sides are at most four times that side. Item 5 does not claim those models.

The series majorant for \(e^4\) is an upper bound. It was not used as a lower bound. The comparison \(e^{32/7}<100\) is the direction that puts \((\log 100)/128\) above \(1/28\). The reverse comparison would not support item 6. The absorption subtracts the largest allowed vacuum cost, \(h=1/200\), not a smaller one. A square of side \(n_k\) fails \(\max\ge 2n_k\) and was not put inside the claim. The gas of Section 1 and the trace of Section 4 were not charged against item 6: that item is a lower bound on \(-\log\rho\) under Theorem 2, not a statement about those partition functions. The further-doubling paragraph of the review was not used to enlarge \(I_k\). No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not discharged.

The cleared form of the pure factor was locked on \((1,2,2,3)\) before it was used on the fourteen boxes: the left side is larger there, as in Section 4, and the repaired bound goes the other way. The same direction was locked again on the pure sum at \((4,8,3,8)\) before the safe power-sum boxes were accepted. A first screen asked every trace with \(K\le R^t-1\) to satisfy \(\kappa\le 1/80\). The parameter \(R=20\), \(K=19\), \(t=1\) has seed cost above \(\log 2\) and still lies on the decreasing side of the split, so that screen was not used in item 9. The boundary \(K=R^t\) was not charged against the factor under \(\kappa\le 1/80\). The flux coefficient is the opposite comparison, \(A_0^{128}\) against \(A_1^{128}\,100^{x_1x_2}\). A first draft of the program required that product to dominate \(A_0^{128}\). The lock \(4^{128}>100^2\), and the lock \(36^8>90^6\) for a drop of \(H\), were added before the transcript was accepted. The witness was not charged against item 6. Its cost is larger than \(\log 2\), and the coefficient is still a lower bound at \((8,16)\). The failure at \((20,40)\) uses \(A_0<2^{41}\) and \(5^{10}>2^{23}\), both strict. The sector trace \(S_a\) beats the coefficient by \(2^{63}>5\), on every plane, so it was not used as evidence that domination is necessary. The Taylor majorant was used only as an upper bound of the exponential. The partial sum of \(e^{1/5}\) was used only as a lower bound, to place \(p\) under \(1/5\).

The pair split was not given the screen that failed for the power sum. The parameter \(R=2\), \(K=3\), \(t=1\) lies on the decreasing side and has seed cost above \(\log 2\), and \(R=2\), \(K=2\), \(t=1\) lies on that side with seed cost below \(\log 2\) and above \(1/80\). Neither was required to satisfy \(\kappa\le 1/80\). The boundary \(K=R^{2t^2}\) was not charged against the factor under \(\kappa\le 1/80\). The comparison \(e^{1/80}<161/159\) is an upper bound of the exponential, used only to place one seed above \(1/80\). It was not used as a lower bound, and it was not used to accept a box. The direction of the cleared factor was locked on the pure sum at \((4,8,3,8)\), and the gas equality was locked on one step, before the safe pair boxes were accepted. The factor \(9/256\) was not treated as a multiplier of every pair. The volumes \(400\) and \(625\) were not treated as the range of Section 10.

The single-power split was not given the screen that failed for the power sum. The parameter \(R=2\), \(K=15\), \(t=1\) lies in the decreasing half and has seed cost above \(\log 2\), and it was not required to satisfy \(\kappa\le 1/80\). The parameter \(R=2\), \(K=16\), \(t=1\) lies on the large-cost side of the cut and still decreases on one cube step, so decrease was not used as a test of the cut, and that step was not moved into the decreasing half. The three long singles were not read as three copies of an eigenvalue \(K^{2t}\) in the short direction. Each is a contribution to the eigenvalue \(1\). At \(R=2\), \(K=16\), \(t=1\) the eigenvalue \(256\) is simple, the three constants sum to \(768\), and item 14 was not used to obtain \(1040^2>2\cdot 66560\). The bound \(\theta<1/256\) was not applied on the seed box. The screen \(80Z^2<81Z_d\) was not used as a lower bound, and it was not used to prove the decrease. The inequality \(\log(1+y)<y\) was used only as an upper bound of \(\log(81/80)\). The comparison Greater was locked on the pure face sum, and Equal was locked on a pure volume, before a row with Less was accepted. The cross-multiplication \(2049\cdot 16385<32704\cdot 16384\) compares the two rational bounds. It was not used as a lower bound of a cost. The fractions \(1/256\) and \(1/64\) were not attained. The restriction \(\ell\le 2L\) was not used: the factor \(2\) on \((2,2,2,2)\) lengthens a side from \(2\) to \(4\). Item 15 does not claim the factor for every permutation-invariant trace. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not discharged.

The sum-exponent split was not given the screen that failed for the power sum. The parameter \(R=2\), \(K=3\), \(t=1\) lies in the decreasing half and has seed cost above \(\log 2\), and it was not required to satisfy \(\kappa\le 1/80\). The parameter \(R=2\), \(K=4\), \(t=1\) lies on the large-cost side of the cut and still decreases on one cube step, so decrease was not used as a test of the cut, and that step was not moved into the decreasing half. At that parameter the eigenvalue \(256\) is simple and the second term is \(16384\), so item 14 was not used to obtain the seed comparison. The parameter \(R=3\), \(K=2\), \(t=1\) lies below \(\log 2\) and misses \(80Z^2<81Z_d\), so a cost below \(\log 2\) was not treated as a cost below \(1/80\). The bound \(\theta<1\) was not replaced by \(\theta\le 1\), and \(\theta^2<\theta\) uses that strict inequality. The partial derivative was used only for sides at least \(2t\). The screen \(80Z^2<81Z_d\) was not used to prove the decrease. The inequality \(\log(1+y)<y\) was used only as an upper bound of \(\log(81/80)\). The comparison Greater was locked on the pure face sum, and Equal was locked on a pure volume, before a row with Less was accepted. The cross-multiplication \(129\cdot 4097<8191\cdot 4096\) compares the two rational bounds. It was not used as a lower bound of a cost. The fractions \(1/4096\) and \(1/64\) were not attained. The restriction \(\ell\le 2L\) was not used. Item 16 is not the sum of four powers in item 15, and it does not claim the factor for every permutation-invariant trace. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not discharged.

The pure double spectrum was locked at \(e^p=2\) before the perturbed double was accepted as a strict excess. The inequality \(p>\log 2\) was not written for every multiplicity at least \(2\). The chain \(\log 2>1/2>1/80\) was not recomputed; it is the comparison in Section 2. The screen \(80Z^2<81Z_d\) was not used as a lower bound, and the simple trace that meets it was not used as evidence for the pure factor. The trace \(100^s+1\) lies below \(\log 2\) and misses \(80Z^2<81Z_d\), so a cost below \(\log 2\) was not treated as a cost below \(1/80\). The symmetric one-side sum was not charged against the seed hypothesis, and the pure factor was not tested on it. The lemma was not applied on \((4,8,2,8)\), where the threefold coincidence is subdominant. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not discharged.

The gases of Section 13 were not used to choose the factor \(\ell/L\): that factor is the ratio of the two lengths. The algebraic comparison \((1+r)^2(1+q^2)-(1+q)^2(1+r^2)=2(r-q)(1-qr)\) was used only for \(0<q<r<1\). It was not applied at \(q=1\), and it was not replaced by a derivative. The inequality \(\log(1+y)<y\) was used only as an upper bound of \(\pi(s)\) and of \(\log(81/80)\). The comparison Greater was locked on the pure sum and on the trace of Section 12, and the comparison Equal was locked on a pure volume and on the ordinary gas, before a row with Less was accepted. The sum of the four factors \((1+u^{x_i})^{V/x_i}\) has seed cost above \(\log 2\) at bases \(2\) and \(64\) and was not charged against item 13. The \(312\) sums are not the range of the proof, and they were not used to choose the bases. Item 13 does not claim the factor for every permutation-invariant trace. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not discharged.

The counterexample of Section 12 was not used to choose the factor \(3/2\): that factor is \(\ell/L\) on the pair \((4,8,2,8)\) and \((4,8,3,8)\). The comparison Greater was locked on the pure sum, where the left side is larger, and the comparison Equal was locked on a pure volume, before the trace \(R^{x_1}+\sum_i 2^{V/x_i}\) was accepted. The parameter \(R=2^{15}\) satisfies \(159Z_s^2>161Z_d\) and was not placed under \(1/80\). The pure sum with no factor \(R^{x_1}\) has seed cost above \(\log 2\) and was not charged against item 12. The inequality \(\log(1+y)<y\) was used only as an upper bound of \(\kappa(1)\) and of \(p_1(4,8,2,8)\). The inequality \(\log(1+y)>y/(1+y)\) was used only as a lower bound of \(p_1(4,8,3,8)\). The factor \(1/2\) in that lower bound uses \(y<1\), which was proved, and was not applied at \(y=1\). The three coinciding eigenvalues \(2^{16}\) at width \(2\) were collected into the coefficient \(3\), not dropped. The trace was not charged against items 9, 10, or 11. The repaired bound of item 3 was not tested on it and was not claimed to fail. Permutation invariance was not assumed. The parameter \(R=2^{20}\) was not used to choose the exponent \(16\). No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not discharged.

The triple cut was not given the screen that failed for the power sum. The parameter \(R=10\), \(K=2\), \(t=1\) lies in the decreasing half and has seed cost above \(1/80\). The parameter \(R=4\), \(K=2\), \(t=1\) lies in the large-cost half and still decreases on one cube step, so decrease was not used as a test of the cut. The parameter \(R=2\), \(K=2\), \(t=1\) increases on that step and still meets \(\ell/L\) there; it was not used as a counterexample to the factor, and it was not placed in the second case. The pure triple term meets the factor with equality and has seed cost above \(\log 2\), so it was not charged against item 11, and the coefficient was not improved. The bound \(1/65536<1/32768\) is the comparison \(2^{16}>2^{15}\). It was not used as a lower bound of a cost. The endpoint fraction \(129/512\) is an upper bound of \(1/4+\theta/64\) for \(\theta<1/8\). It was not attained. The direction of the cleared factor was locked on the pure sum at \((4,8,3,8)\) before the triple boxes were accepted. The volumes in the grid are not the range of Section 11. No step distinguishes \(SU(2)\) from \(U(1)\). The Wilson seed is not discharged.
