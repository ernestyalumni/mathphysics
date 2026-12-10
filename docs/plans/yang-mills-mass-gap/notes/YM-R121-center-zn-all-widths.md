# YM-R121. Charged flux ratios for a center of order \(N\)

Grok 4.7 (unattended session), December 10, 2026. This note is an unreviewed draft. Items 1 through 5, item 7, and item 9 do not use the four-dimensional seed. Items 6, 8, and 10 do, and the first sentence of each says so. Item 9 is a finite computation, labeled reproduced. Nothing in this note is a mass gap. The thresholds \(\frac1{80}\), \(\frac1{45}\), and \(\frac1{19}\) are not interchangeable. Packet: [tasks/YM-R121.md](../tasks/YM-R121.md). The note [YM-R117](YM-R117-center-zn.md) is brought unchanged. The review on the branch `ym/YM-R117r-codex-review` was read and is not edited. A sketch in that review is not a theorem of this note. The statements in items 1 through 8 and item 10 are paper proofs, labeled conjectured.

## Result

Let \(N\ge 2\) and \(\omega=\exp(2\pi i/N)\). At one rectangle write \(a_e\ge 0\) for \(e\in\mathbb Z/N\mathbb Z\), \(Z_a=\sum_e a_e\), and \(Z^{(k)}=\sum_e\omega^{ke}a_e\). Charge conjugation \(a_e=a_{-e}\) makes each \(Z^{(k)}\) real. The same letters with \(b_e\) denote the rectangle after one side has been doubled. Assume \(b_e\ge 0\) and \(b_e\le a_e^2\), and \(Z_a>0\), \(Z_b>0\). The cost of that doubling is the real \(\kappa\) with \(e^{-\kappa}=Z_b/Z_a^2\). Write \(u=e^{-\kappa}\), \(y=e^\kappa-1\), \(\rho_e=a_e/a_0\) when \(a_0>0\), and \(S=\sum_{e\ne 0}\rho_e\).

1. **Rectangle bound, charged sectors only.** Assume \(0\le\kappa\le\frac1{19}\) and \(Z^{(1)}\ge 0\). Then \(a_0>0\). If \(\kappa=0\), then \(S=0\) and \(b_0=a_0^2\). If \(0<\kappa\le\frac1{19}\), then every charged ratio satisfies
   $$\rho_e\le S\le s_-(y)\le\frac y2(1+y^2)<\frac1{18},\qquad e\ne 0,$$
   where \(s_-(y)=y/(1+\sqrt{1-y^2})\), and the vacuum weight satisfies \(b_0/a_0^2\ge e^{-\kappa}\). The ratio \(\rho_0\) is \(1\), and it is not claimed to obey the same upper bound. For odd \(N\) the sign hypothesis \(Z^{(1)}\ge 0\) may be omitted. This is a paper proof. It does not assume the seed.
2. **Plane step.** Let \(A_e(x,y)\) be nonnegative sector weights on positive integers, with the doubling bound \(A_e(D_ix,y)\le A_e(x,y)^2\) and \(A_e(x,D_iy)\le A_e(x,y)^2\) for every charged sector. Let \(F_0=\log A_0\) satisfy `TwoDir` in `ledger/evidence/YM-R107/TwoDirectionAt.lean` (symmetry, nonnegative costs, and the contraction by \(\frac{29}{50}\) when a cost is at most \(\frac19\)). Assume item 1 at the rectangle \((n,2n)\), with that doubling along the first side. Write \(\kappa^{(0)}(n)\) for the direction-1 cost of \(F_0\) on that rectangle, and assume \(\kappa^{(0)}(n)\le\kappa\le\frac1{19}\). Then, for \(B_m=(2^mn,2^{m+1}n)\) and every \(e\ne 0\),
   $$S(B_m)\le\exp\Big(-4^m c(\kappa)\Big),\qquad \rho_e(B_m)\le S(B_m),$$
   when \(\kappa>0\), with \(c(\kappa)=\log(2/y)-\log(1+y^2)-\frac{17}{25}\kappa\), and both sides are \(0\) when \(\kappa=0\). In particular \(c(\frac1{19})>\frac{357}{100}\) and \(c(\frac1{45})>\frac{447}{100}\). One step is
   $$S(2n,4n)\le\exp\Big(\frac{51}{25}\kappa\Big)\,S(n,2n)^4,$$
   and the same bound holds with \(S\) replaced by any single charged ratio. The loss \(\frac{51}{25}\) is smaller than the loss \(\frac{68}{25}\) in (F) of [YM-R118](YM-R118-wide-tori-area-law.md), line 62. This is a paper proof. The vacuum iteration it quotes was not rebuilt. It does not assume the seed.
3. **Small-cost numerical form of (B) and (F).** If the rectangle cost is at most \(\frac1{200}\), then \(S\le\frac y2(1+y^2)<\frac1{300}\). If \(S(n,2n)>0\), then \(S(2n,4n)<\frac{51}{50}S(n,2n)^4\). If \(S(n,2n)=0\), then \(S(2n,4n)=0\). The strict fourth-power comparison is false when \(S(n,2n)=0\), because both sides of the one-step bound are then zero. This is a paper proof, under the hypotheses of items 1 and 2. It does not assume the seed.
4. **Twist deficits and the charged sum.** Keep nonnegative charge-conjugate weights and \(a_0>0\). For every \(k\in\mathbb Z/N\mathbb Z\),
   $$d_k=1-\frac{Z^{(k)}}{Z}=\frac{\sum_{e\ne 0}\big(1-\cos\frac{2\pi ke}{N}\big)\rho_e}{1+S},\qquad 0\le d_k\le\frac{2S}{1+S}.$$
   The average of \(d_k\) over all \(N\) twists, including \(k=0\), is \(\bar d=S/(1+S)\). If \(S<1\), every \(Z^{(k)}\) is positive, \(\delta_k=-\log(1-d_k)\) satisfies \(\max_k\delta_k\le 2S/(1-S)\) and \(\bar\delta\le S/(1-S)\), and \(\bar\delta\le E<1\) implies \(S\le E/(1-E)\). The binary bounds \(\rho\le\delta/2\) and \(\delta\le\frac{201}{100}\rho\) are not used. This is a paper proof. It does not assume the seed.
5. **One twist.** Fix \(k\) and \(j\in\{3,4\}\). Suppose that on every box \(D_j^{\,m}x\) with \(m\ge 0\), both the untwisted and the twisted partition functions are positive, the untwisted cost \(p_j\) is nonnegative, and the twisted cost \(p_j^{(k)}\) is nonnegative. Suppose \(\delta_k(x)\ge 0\), and suppose that a twisted cost at most \(\frac19\) doubles to at most \(\frac{29}{50}\) times its square. If \(Q:=p_j(x)+\delta_k(D_jx)\le\frac19\), then for every integer \(i\ge 1\)
   $$\delta_k(D_j^{\,i}x)\le 2^{\,i-1}\Big(\delta_k(D_jx)+\frac3{10}Q^2\Big).$$
   This is a paper proof. It does not assume the seed. The sign \(\delta_k(x)\ge 0\) is a hypothesis. Dropping it makes the starting twisted cost larger than \(Q\).
6. **The grid, conditional on the seed.** Conditional on the seed \(\kappa(t)\le\frac1{80}\). Let \(n_k=2^{k+3}t\), \(w_k=2^{2k+5}t\), \(R_k=\frac13\,100^{-4^k}\), and let \(I_k\) be the dyadic multiples of \(t\) from \(2t\) through \(2w_k\). Suppose the untwisted free energy satisfies permutation symmetry, estimate (S), and \((\star)\) of [YM-R112](YM-R112-seed-area-law-all-sides.md), Lemma 2, and that every untwisted doubling cost to which (S) is applied in Section 9, including each intermediate doubling, and every untwisted doubling cost on a box named in Section 10, is nonnegative. Suppose that on every box named in Section 10 the sector weights are nonnegative and charge-conjugate. For the doubling of the first side of each rectangle \((n_k,2n_k,a,b)\) with \(a,b\in I_k\), every sector, including the vacuum, obeys \(b_e\le a_e^2\). Every charged sector obeys both plane doubling bounds of item 2 on the boxes used in that step. As a function of the two plane sides, at each transverse pair named in Section 10, the vacuum free energy \(F_0\) satisfies `TwoDir`. When \(N\) is even, \(Z^{(1)}\ge 0\) on each of those rectangles. Under these hypotheses, items 1 through 4 apply to that first-side doubling once its total cost is at most \(\frac1{19}\). Suppose that each twisted cost in directions 3 and 4 is nonnegative and obeys the sharp estimate: a twisted cost at most \(\frac19\) doubles to at most \(\frac{29}{50}\) times its square. Section 10 obtains \(\delta_k\ge 0\), and positivity of \(Z\) and of every \(Z^{(k)}\), at the box where item 5 is started, from item 4 once \(S<1\). Positivity of both partition functions along the rest of each such orbit, including the widths \(4w_k\) and \(8w_k\), is a hypothesis. Then for every integer \(k\ge 0\) and all \(a,b\in I_k\),
   $$S(n_k,2n_k,a,b)\le R_k,$$
   and every charged ratio on that box obeys the same bound. The sequence satisfies \(R_k\le\frac1{300}\). Under the cost bounds of Section 9, if \(S\le R_k\) on \(I_k^2\), the mean deficit on \(I_{k+1}^2\) is at most \(23R_k^4\) and \(S\le 24R_k^4\le 27R_k^4=R_{k+1}\). The transverse costs in Section 9 are at most \(R_k^2\), and that square is the one used in the step. The same ceilings, applied to the maximum deficit instead of the mean, exceed \(27R_k^4\). This is a paper proof. It does not show that a Wilson theory meets \((\star)\), (S), the square bounds, `TwoDir`, the sign \(Z^{(1)}\ge 0\), or the sharp twisted cost, and it is not a Wilson-loop bound.

7. **One square, without the seed.** Let \(L=2n\), \(t=n\), and \(0<\kappa\le\frac1{19}\). Suppose item 1 applies to the rectangle \((n,2n)\) by doubling its first side, of length \(n\), at this cost, and \(S\le\exp(-c(\kappa))\) with \(c\) as in item 2. Suppose each sector weight is the trace of the powers of a nonnegative trace-class operator in that first direction, the blocks are orthogonal, and the vacuum block has norm \(\lambda_0>0\). Then every charged flux energy on the spatial torus of length \(L\) satisfies \(\epsilon_e(L)\ge(c(\kappa)-\kappa)L/(2n^2)\). Suppose in addition that a fundamental Polyakov line of operator norm at most \(1\) shifts the sector by \(1\), and that the rectangular loop satisfies the trace identities and the Schatten bound in Section 12, with \(B^*B=NI\). Then for \(1\le T\le L\) and \(1\le R\le L/2\),
   $$\langle W(R\times T)\rangle\le C(\kappa)^{T/L}S^{2RT/L^2},\qquad C(\kappa)=N^2e^{\kappa}(1+e^{\kappa}).$$
   In particular \(C(\frac1{19})<9N^2/4\). If \(S=0\) and \(R\ge 1\), the same loop has expectation \(0\). This is a paper proof of those comparisons. It does not derive the operator identities from the action.
8. **Loops on the grid, conditional on the seed.** Conditional on the seed \(\kappa(t)\le\frac1{80}\) and on the hypotheses of item 6. Suppose that on each box \((n_k,2n_k,a,b)\) with \(a,b\in I_k\) the operator hypotheses of item 7 hold, including the trace representation in the first direction, and that the total cost of doubling the first side is at most \(\frac1{19}\). The sign \(Z^{(1)}\ge 0\) for even \(N\), the square bounds, and `TwoDir` for \(F_0\) are the hypotheses of item 6 on that rectangle. Then on \(L\times L\times a\times b\), with \(L=2n_k\), every fundamental rectangle parallel to the plane \((1,2)\) satisfies
   $$\langle W(R\times T)\rangle\le C_N^{T/L}\exp\Big(-\frac{RT}{28t^2}\Big),\qquad C_N=N^2e^{1/19}(1+e^{1/19})<\frac{9N^2}4,$$
   for \(1\le T\le L\) and \(1\le R\le L/2\), and every charged flux energy satisfies \(\epsilon_e(L)\ge L/(28t^2)\). The same loop bound, with \(N^2\) replaced by \(d^2\), holds for a unitary representation of dimension \(d\) and \(N\)-ality \(q\not\equiv 0\pmod N\), once that line shifts the sector by \(q\) and the trace identities are those of Section 12 with \(d\) in place of \(N\). A representation of \(N\)-ality \(0\) is not bounded by a power of \(S\). On the cube \(L^4\), the same fundamental bound holds in every coordinate plane once the package is assumed after each permutation of the axes. This is a paper proof. It does not show that a Wilson theory has the package.
9. **A three-dimensional \(\mathbb Z_3\) test.** This is a computation on a finite abelian gauge theory. It does not use the seed. The gauge group is \(\mathbb Z/3\mathbb Z\) on a periodic torus. A plaquette of holonomy \(0\) has weight \(w_0\), and a plaquette of holonomy \(\pm 1\) has weight \(w_1\). The twist \(k\in\{0,1,2\}\) adds \(k\) to the holonomy of every \(XT\) plaquette at \(x=0\) and \(t=0\), at every \(y\). Section 14 lists the boxes and the eight pairs \((w_0,w_1)\). On every listed box other than \(2\times 4\times 2\), the time transfer and the transverse transfer return the same integer. The box \(2\times 4\times 2\) is a length-\(4\) power of the transverse transfer, taken after the length-\(2\) value of that axis matches the common integer. Where the torus has at most \(12\) links, that integer equals the sum over all link configurations. Charge conjugation holds on both ends of every listed doubling: \(Z^{(1)}=Z^{(2)}\). The total weight satisfies \(Z_{\mathrm{large}}\le Z_{\mathrm{small}}^2\) on every listed doubling. The twisted weight \(Z^{(1)}\) satisfies the same bound except on the two time doublings from \(2\times 2\times 1\) to \(2\times 2\times 2\) at weights \((5,1)\) and \((8,1)\). On those two rows the larger value exceeds the square, by the excesses in the transcript, and the untwisted cost lies outside the gate \(\frac1{19}\). For \(N=3\) the inversion in the program is \(Z^{(1)}=A_0-A_1\). The charged weights satisfy \(A_e(\mathrm{large})\le A_e(\mathrm{small})^2\) for \(e\in\{0,1\}\) on every time doubling in the list. They fail on the transverse doublings named in Section 14. Each of those rows lies outside the gate \(\frac1{19}\), so the hypothesis \(b_e\le a_e^2\) of item 1 is false there and item 1 is not applied. The only rows inside the gate are the four doublings at equal weights \((1,1)\). On those rows \(\kappa=0\), \(S=0\), and \(b_0=a_0^2\). No unequal-weight doubling in the list lies inside the gate, so the positive-cost bound of item 1 is not tested. The two rows on which \(Z^{(1)}\) exceeds its square do not meet the nonnegative twisted cost in item 5. Agreement of the two transfers on this model is not the operator package of Section 12 and is not the sharp twisted cost. The same shape of transfer is available for a finite abelian group and does not distinguish \(SU(2)\) from \(U(1)\). Nothing in this item is a mass gap or a proof of the seed.

10. **Beyond \(2w_k\), conditional on the seed.** Conditional on the seed \(\kappa(t)\le\frac1{80}\) and on the hypotheses of item 6. Suppose in addition that for every twist and every pair of dyadic transverse sides at least \(2t\), the twisted partition function is positive, its free energy is symmetric in those two sides, and its costs in those two directions are nonnegative and obey the sharp estimate. Suppose that on every such pair the untwisted costs in those two directions are nonnegative. Suppose also that the preamble's sector decomposition holds on every such pair: the weights are nonnegative and charge-conjugate, \(a_0>0\), and each \(Z^{(m)}\) is their Fourier transform, so that \(S\) is defined. Write
   $$\mu(a,b)=\max\Big\{1,\frac{a}{2w_k}\Big\}\max\Big\{1,\frac{b}{2w_k}\Big\}\cdot\frac{51}{25}R_k.$$
   Then for every integer \(k\ge 0\) and all dyadic multiples \(a,b\ge 2t\) of \(t\),
   $$\max_m\delta_m(n_k,2n_k,a,b)\le\mu(a,b).$$
   For every such pair,
   $$S\le\frac{(N-1)\big(1-e^{-\mu(a,b)}\big)}{1+(N-1)e^{-\mu(a,b)}}.$$
   If \(\mu(a,b)<1\), then \(S\le\mu(a,b)/(1-\mu(a,b))\). If \(\mu(a,b)\le\frac12\), then
   $$S\le\max\Big\{1,\frac{a}{2w_k}\Big\}\max\Big\{1,\frac{b}{2w_k}\Big\}\cdot\frac{102}{25}R_k.$$
   The inequality \(S\le\mu(a,b)\) for every \(N\) and every size is false. Equal nonnegative charge-conjugate weights with \(N=6\), vacuum weight \(5\), and every charged weight \(4\) have \(S=4\) and every nontrivial deficit equal to \(\log 25\), and the partial sum of \(e^4\) exceeds \(25\). The fraction \(\frac{51}{25}\) is the constant \(2.04\) of Proposition 5 of [YM-R118](YM-R118-wide-tori-area-law.md). It is not the one-step loss of item 2. This is a paper proof. It does not discharge the sharp twisted cost on boxes larger than the grid of item 6.

Nothing here is a mass gap or a proof of the seed. The operator package in items 7 and 8 is a hypothesis. Item 9 does not discharge it. Item 10 does not discharge the sharp twisted cost.

## Labels

| Statement | Label |
|---|---|
| Item 1, the charged rectangle bound, including the case \(\kappa=0\) | **conjectured**: a paper proof in Section 2. The equality case \(S=\frac1{10}\), \(y=\frac{20}{101}\) is an integer identity in the transcript |
| Item 2, the plane step and the floor \(c(\kappa)\). The symbol \(\kappa^{(0)}(n)\) is the direction-1 cost of \(F_0\) | **conjectured**: a paper proof in Section 3. `square_cost_le` and `iterate` were read and not rebuilt |
| `square_cost_le`, `iterate`, `box_step`, `kappa_le_of_iter` | read at the lines cited in Section 3. Not rebuilt in this session. The kernel-checked label is the one already recorded for that file |
| Item 3, the bounds at cost \(\frac1{200}\), with the fourth-power bound strict only when \(S(n,2n)>0\) | **conjectured**: a paper proof in Section 4. The two integer comparisons are in the transcript |
| Item 4, the deficit identities and the two conversions | **conjectured**: a paper proof in Section 5 |
| Item 5, the doubling bound for one twist, given positivity and nonnegative costs on the forward orbit, \(\delta_k(x)\ge 0\), and the sharp twisted cost | **conjectured**: a paper proof in Section 8. The identities \(\frac{15}{50}=\frac3{10}\), \(\frac{841}{202500}<\frac1{15}\), and \(\frac{29}{4050}<\frac19\) are **reproduced** |
| Item 6, the grid bound for \(S\), conditional on the seed, on \((\star)\), on (S), on nonnegative untwisted costs, including each intermediate doubling in Section 9, on `TwoDir` for \(F_0\), on the square bounds, on \(Z^{(1)}\ge 0\) when \(N\) is even, and on the sharp twisted cost | **conjectured**: a paper proof in Sections 9 and 10. The integer comparisons are **reproduced** by `grid_closure.rs`. The sign \(\delta_k\ge 0\) is obtained from item 4 once \(S<1\). Positivity on each later transverse orbit, including the widths \(4w_k\) and \(8w_k\), is a hypothesis |
| The ceilings \(23r^4\) and \(24r^4\), and \(4\cdot\frac{941}{100}>27\) | **reproduced** by `grid_closure.rs`. The inequality \(4\cdot\frac{941}{100}>27\) is the failure of the maximum route under these ceilings |
| Item 7, the flux energy and the fundamental loop on one square, under the operator package | **conjectured**: a paper proof in Section 12. It does not assume the seed. The comparison \(e^{1/19}(1+e^{1/19})<\frac94\) is **reproduced** by `wilson_const.rs` |
| Item 8, loops on the grid and nonzero \(N\)-ality, conditional on the seed and on the package | **conjectured**: a paper proof in Section 13. The comparison \(\exp(32/7)<100\), which is \(\log 100/128>\frac1{28}\), is **reproduced** by `wilson_const.rs` |
| Theorems 3 and 5 of YM-R119, read as not using the center | **conjectured**: a reading of the cited lines in Section 13. The transfer package of that note is not proved here |
| \(c(\frac1{19})>\frac{357}{100}\) and \(c(\frac1{45})>\frac{447}{100}\) | **reproduced** by `charged_floor.rs`. The comparison is an upper bound of \(\exp(c_{\mathrm{target}})\,y(1+y^2)\) against \(2\) |
| The three \(\mathbb Z_3\) doublings against the gate \(\frac1{19}\) | **reproduced** by the same program, from the totals printed in `ledger/evidence/YM-R117/zn_tube.txt` |
| Item 9, the three-dimensional \(\mathbb Z_3\) test on the boxes and weights of Section 14 | **reproduced** by `z3_transverse.rs`. The positive-cost bound of item 1 is not tested. The operator package and the sharp twisted cost are not discharged |
| Item 10, the deficit bound beyond \(2w_k\), conditional on the seed, on item 6, on nonnegative untwisted transverse costs, on the sector decomposition at every dyadic transverse box, and on the sharp twisted cost there | **conjectured**: a paper proof in Section 15. The constant \(\frac{51}{25}\) is the constant \(2.04\) of Proposition 5 of YM-R118 |
| The comparisons that close \(\frac{51}{25}\) and \(\frac{102}{25}\), the reduced form of (C4), and \(e^4>25\) | **reproduced** by `prop5_charged.rs` |
| The passage \(S\le\mu\) at every size and every \(N\) | not claimed. The equal-sector weights of Section 15 have \(S=4>\log 25\) |
| Loops of \(N\)-ality \(0\), a derivation of the operator package, and a proof of the seed | not claimed |

## Findings about existing notes

YM-R117, lines 9–12, quantifies the ratio bound over every sector, including the vacuum. At the vacuum, \(\rho_0=1\). Both displayed upper bounds are strictly smaller than \(1\) when \(0<\kappa\le\frac1{19}\). The charged-sector statements are the ones given a paper proof in Sections 2 and 3. The file was not edited.

YM-R117, line 145, says that item 1 applies to the twelve-torus family with weights \((5,2,2)\). The doubling of total \(45\) has \(e^\kappa=\frac{25}{11}\). The doubling of total \(891\) has \(e^\kappa=\frac{891^2}{544563}\). Both exceed \(\frac1{19}\). The doubling of total \(544563\) has \(e^\kappa=\frac{544563^2}{282515629923}<\exp(\frac1{19})\). The transcript records the trace-square comparison and does not print \(\kappa\). Those lines are not applications of the gated theorem except for the last doubling.

## 1. What is kept from the two-sector argument

YM-R118, lines 60–63, takes four inputs from the two-sector theory: (A) a strict vortex deficit, (B) \(\rho\le\frac y2(1+y^2)\) on the rectangle \((n,2n)\), (F) \(-\log\rho(2n,4n)\ge 4(-\log\rho(n,2n))-\frac{68}{25}\kappa\), and (W) a Wilson loop and a flux energy. Line 103 records that, for \(\kappa\le\frac1{200}\), \(\frac y2(1+y^2)<\frac1{300}\) and \(e^{\frac{68}{25}\kappa}<\frac{102}{100}\), and that \(0\le\rho\le\frac1{100}\) gives \(\delta\le\frac{201}{100}\rho\) together with \(\rho\le\frac\delta2\).

Items 1 and 2 replace (B) and (F) for the charged sum \(S\). Item 4 replaces the two relations between \(\rho\) and \(\delta\). Item 5 is the doubling bound for one twist, and item 6 is the grid. Both assume the sharp twisted cost; Section 11 says what that assumption is for a Wilson theory, and it does not discharge the assumption. Input (W) is item 7 under an operator package, and Section 12 does not derive that package from the action. The review sketches a closure below \(24r^4\). Section 10 proves a closure at that constant by the comparisons in `grid_closure.rs`. It does not adopt the sketch as the proof.

The factor \(\frac{29}{50}\) and the gate \(\frac19\) are the contraction hypothesis inside `TwoDir`. They are not re-derived.

## 2. The rectangle

**Proof of item 1.** The trace square and nonnegativity give
$$u\le\frac{\sum_e a_e^2}{Z_a^2}\le\frac{\max_e a_e}{Z_a}.$$
If \(\kappa=0\), then \(u=1\), so one sector carries the whole mass \(Z_a\). If \(0<\kappa\le\frac1{19}\), the tangent line of the convex function \(e^{-\kappa}\) gives \(u>1-\kappa\ge\frac{18}{19}>\frac12\), so that sector is still unique and strictly heavier than \(Z_a/2\). Call it \(e_*\). Charge conjugation forces \(e_*=-e_*\), hence \(e_*\in\{0,N/2\}\). If \(e_*=N/2\), then \(\cos(\pi)=-1\) and every other cosine is at most \(1\), so
$$Z^{(1)}\le -a_{N/2}+\sum_{e\ne N/2}a_e=Z_a-2a_{N/2}<0.$$
The hypothesis \(Z^{(1)}\ge 0\) excludes that case. For odd \(N\) there is no element \(N/2\), and the sign hypothesis is not used. Therefore \(e_*=0\) and \(a_0>0\). In particular \(a_0/Z_a\ge u\). Every charged weight is at most \(Z_a-a_0\), so \(\rho_e\le S\).

If \(\kappa=0\), then \(a_0=Z_a\), so \(S=0\). Every charged \(a_e\) vanishes, and \(b_e\le a_e^2\) forces every charged \(b_e\) to vanish. Thus \(b_0=Z_b=Z_a^2=a_0^2\). The logarithm of \(y\) is not formed. The rest of the proof assumes \(0<\kappa\le\frac1{19}\), so \(y>0\) and \(S\le y\).

Write \(H=\sum_{e\ne 0}\rho_e^2\). Nonnegativity gives \(H\le S^2\). Since \(u=1/(1+y)\) and \(\sum_e a_e^2=a_0^2(1+H)\),
$$u\le\frac{1+H}{(1+S)^2}\le\frac{1+S^2}{(1+S)^2}.$$
Hence \((1+S)^2\le(1+y)(1+S^2)\), so \(2S\le y(1+S^2)\), or \(yS^2-2S+y\ge 0\). The roots are
$$s_\pm(y)=\frac{1\pm\sqrt{1-y^2}}{y},$$
and \(s_-(y)=y/(1+\sqrt{1-y^2})\), with \(s_+(y)=1/s_-(y)>1\). The series \(e^\kappa=\sum_{j\ge 0}\kappa^j/j!<\sum_{j\ge 0}\kappa^j=1/(1-\kappa)\) gives \(y<\kappa/(1-\kappa)\). At \(\kappa\le\frac1{19}\) one has \(\kappa/(1-\kappa)\le\frac1{18}\), and the series inequality is strict, so \(y<\frac1{18}<1\). Combined with \(S\le y\), one gets \(S<s_+(y)\). The quadratic then forces \(S\le s_-(y)\).

The comparison \(s_-(y)\le\frac y2(1+y^2)\) is the substitution \(t=\sqrt{1-y^2}\). Then \(y^2=1-t^2\) and
$$\frac12(1+y^2)(1+t)-1=\frac t2(1-t)(2+t)\ge 0$$
for \(t\in[0,1]\). Thus \(\frac12(1+y^2)\ge 1/(1+t)\). Multiplying by \(y>0\) gives \(\frac y2(1+y^2)\ge y/(1+t)=s_-(y)\). At \(y<\frac1{18}\) the inequality is strict, so \(S<\frac1{18}\).

For the vacuum weight, \(b_0\ge u Z_a^2-\sum_{e\ne 0}a_e^2\), so
$$\frac{b_0}{a_0^2}\ge u(1+S)^2-H\ge u(1+S)^2-S^2.$$
The identity \(1-u=uy\) rewrites the right-hand side as \(u+uS(2-yS)\). Since \(S\le y<\frac1{18}\), one has \(yS<2\), and the second term is nonnegative. Thus \(b_0/a_0^2\ge u\).

The stronger hypothesis that every \(Z^{(k)}\) is nonnegative implies \(Z^{(1)}\ge 0\), so item 1 applies to it. That stronger hypothesis is not required.

The bound is sharp on the abstract class. For even \(N\), rank-one weights in the sectors \(0\) and \(N/2\) only, with ratio \(S\) and with \(b_e=a_e^2\), give \(H=S^2\) and \(y=2S/(1+S^2)\), so \(2S=y(1+S^2)\). At \(S=\frac1{10}\) this is \(y=\frac{20}{101}\). The transcript checks that integer identity. The same pair has \(Z^{(1)}=a_0-a_{N/2}\ge 0\) precisely when \(S\le 1\).

## 3. The plane step

**Proof of item 2.** Write \(A_*=\sum_{e\ne 0}A_e\) and \(s(x,y)=A_*(x,y)/A_0(x,y)\) wherever \(A_0>0\). Summing the charged square bounds and keeping the nonnegative cross terms,
$$A_*(D_ix)\le\sum_{e\ne 0}A_e(x)^2\le A_*(x)^2.$$
The same holds in the second direction. Two applications give \(A_*(2t,4t)\le A_*(t,2t)^4\). If \(A_*(t,2t)=0\), the later charged sum is \(0\).

The identity `box_step`, lines 157–160 of `TwoDirectionAt.lean`, is algebraic: with \(k(t)=2F_0(t,2t)-F_0(2t,2t)\) and \(p_2(2t,2t)=2F_0(2t,2t)-F_0(2t,4t)\),
$$F_0(2t,4t)=4F_0(t,2t)-2k(t)-p_2(2t,2t).$$
Thus \(A_0(2t,4t)=A_0(t,2t)^4\exp(-2k(t)-p_2(2t,2t))\). Item 1 at \((n,2n)\) gives \(A_0(n,2n)>0\), and the exponential formula keeps \(A_0\) positive on the later rectangles \(B_m\).

Item 1, applied to the doubling of the first side, gives \(A_0(2n,2n)/A_0(n,2n)^2\ge e^{-\kappa}\). That ratio is \(e^{-k(n)}\), so the vacuum cost satisfies \(k(n)\le\kappa\le\frac1{19}\). `iterate`, lines 126–152, and `square_cost_le`, lines 86–92, were read and not rebuilt. The conclusion of `iterate` is \(k(2^jn)\le\frac5{12}\big(\frac{12}{5}k(n)\big)^{2^j}\). Here \(q=\frac{12}{5}k(n)\le\frac{12}{95}<1\), so \(q^{2^j}\le q\) and \(\frac5{12}q^{2^j}\le k(n)\). Thus \(k(2^jn)\le\kappa<\frac19\), and `square_cost_le` gives \(p_2(2t,2t)\le\frac{29}{50}k(t)^2\) at \(t=2^jn\). Therefore
$$s(2t,4t)\le\exp\Big(2k(t)+\frac{29}{50}k(t)^2\Big)\,s(t,2t)^4.$$
The elementary comparison \(\frac{29}{50}\kappa\le\frac1{25}\) is \(\kappa\le\frac2{29}\). Since \(29<38\), one has \(\frac1{19}<\frac2{29}\), so
$$2k(t)+\frac{29}{50}k(t)^2\le 2\kappa+\frac{29}{50}\kappa^2\le\frac{51}{25}\kappa.$$
This is the one-step bound, both for \(S\) and for a single charged ratio (apply the same square bound to that sector alone). The loss \(\frac{68}{25}\) in (F) is larger, so
$$-\log S(2n,4n)\ge 4\big(-\log S(n,2n)\big)-\frac{68}{25}\kappa$$
whenever \(S(n,2n)>0\). If \(S(n,2n)=0\), both sides of the one-step bound are zero.

Iterating the one-step bound,
$$s_m\le\exp\Big(\frac{51}{25}\kappa\cdot\frac{4^m-1}{3}\Big)\,s_0^{4^m}=\exp\Big(\frac{17}{25}\kappa\,(4^m-1)\Big)\,s_0^{4^m}.$$
If \(\kappa=0\), item 1 gives \(s_0=0\), so \(s_m=0\). If \(\kappa>0\) and \(s_0=0\), then \(s_m=0\). If \(s_0>0\), item 1 gives \(s_0\le\frac y2(1+y^2)\), so \(-\log s_0\ge\log(2/y)-\log(1+y^2)\), and the factor \(4^m-1\le 4^m\) produces \(s_m\le\exp(-4^m c(\kappa))\).

The numerical floors are the inequalities \(\exp(\frac{6851}{1900})\,y(1+y^2)<2\) at \(y=e^{1/19}-1\), and \(\exp(\frac{20183}{4500})\,y(1+y^2)<2\) at \(y=e^{1/45}-1\). They are the statements \(c(\frac1{19})>\frac{357}{100}\) and \(c(\frac1{45})>\frac{447}{100}\), because
$$\frac{357}{100}+\frac{17}{475}=\frac{6851}{1900}=3+\frac{1151}{1900}$$
and
$$\frac{447}{100}+\frac{17}{1125}=\frac{20183}{4500}=4+\frac{2183}{4500}.$$
Section 6 records the enclosures. The constant \(\frac{357}{100}\) is \(3.57\) only as a lower bound for \(c(\frac1{19})\). It is not a Wilson-loop coefficient.

## 4. The bounds at cost \(1/200\)

**Proof of item 3.** For \(0<\kappa\le\frac1{200}\), \(y<\kappa/(1-\kappa)\le\frac1{199}\). Then
$$\frac y2(1+y^2)<\frac1{398}\Big(1+\frac1{199^2}\Big)=\frac{199^2+1}{398\cdot 199^2}.$$
The integer comparison \((199^2+1)\cdot 300<398\cdot 199^2\), checked in the transcript, says that the right-hand side is strictly less than \(\frac1{300}\). Thus \(S<\frac1{300}\).

For the plane step at the same gate, \(\frac{51}{25}\kappa\le\frac{68}{5000}\). For \(0<z<1\), \(e^z<\sum_{j\ge 0}z^j=1/(1-z)\). Hence
$$e^{\frac{51}{25}\kappa}\le e^{68/5000}<1/(1-68/5000)=\frac{5000}{4932}.$$
The integer comparison \(5000\cdot 50<4932\cdot 51\) says that \(\frac{5000}{4932}<\frac{51}{50}\). Thus \(e^{\frac{51}{25}\kappa}<\frac{51}{50}\). If \(S(n,2n)>0\), the one-step bound of item 2 gives \(S(2n,4n)<\frac{51}{50}S(n,2n)^4\). The comparisons in this paragraph assume \(0<\kappa\le\frac1{200}\). If \(\kappa=0\), item 1 gives \(S=0\), so \(S<\frac1{300}\) and \(S(2n,4n)=0\). If \(\kappa>0\) and \(S(n,2n)=0\), the one-step bound gives \(S(2n,4n)=0\). The strict fourth-power comparison does not hold in either case, because both sides are zero.

## 5. Deficits

**Proof of item 4.** Charge conjugation makes
$$Z^{(k)}=\sum_e\cos\frac{2\pi ke}{N}\,a_e.$$
Subtracting from \(Z=a_0(1+S)\) cancels the vacuum term and gives the displayed formula for \(d_k\). The cosine bound \(0\le 1-\cos\theta\le 2\) gives \(0\le d_k\le 2S/(1+S)\). Averaging the characters over \(k\in\mathbb Z/N\mathbb Z\) leaves only the vacuum weight, so the average of \(Z^{(k)}\) is \(a_0\) and \(\bar d=1-1/(1+S)=S/(1+S)\). The average includes \(k=0\), where \(d_0=0\). Replacing it by an average over \(k\ne 0\) is a different statement and is not claimed.

If \(S<1\), then \(2S/(1+S)<1\), so every \(d_k<1\) and every \(Z^{(k)}>0\). The function \(f(d)=d/(1-d)+\log(1-d)\) on \([0,1)\) has \(f(0)=0\) and \(f'(d)=d/(1-d)^2\ge 0\), so \(-\log(1-d)\le d/(1-d)\). With \(d_{\max}\le 2S/(1+S)\),
$$1-d_{\max}\ge\frac{1-S}{1+S},\qquad \delta_k\le\frac{d_k}{1-d_{\max}}\le\frac{2S}{1-S}.$$
Averaging the same comparison gives \(\bar\delta\le\bar d/(1-d_{\max})\le S/(1-S)\).

In the other direction, \(g(d)=-\log(1-d)-d\) has \(g(0)=0\) and \(g'(d)=d/(1-d)\ge 0\), so \(d\le -\log(1-d)\). The second derivative of \(-\log(1-d)\) is \(1/(1-d)^2>0\), so Jensen's inequality on the finite uniform average gives \(-\log(1-\bar d)\le\bar\delta\). Therefore \(\bar d\le\bar\delta\). If \(\bar\delta\le E<1\), then \(S/(1+S)\le E\), so \(S\le E/(1-E)\).

For \(N=2\) the single charged ratio and the order-two twist recover \(\delta=2\operatorname{artanh}\rho\), whose linear bound at small \(\rho\) is the pair used in YM-R118. For \(N\ge 3\) that identity is false. The mean deficit is the replacement used here. Section 3 of YM-R118 is not rerun with this replacement in the present note.

## 6. Evidence

The programs are `ledger/evidence/YM-R121/charged_floor.rs`, `ledger/evidence/YM-R121/grid_closure.rs`, and `ledger/evidence/YM-R121/wilson_const.rs`. Each uses the standard library only. Each was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. Each was run with `nice -n 19`, in one thread. All three transcripts end with `ALL CHECKS PASSED`. The third checks \(e^{1/19}(1+e^{1/19})<\frac94\) and \(\exp(32/7)<100\).

The enclosures use the scale \(10^{15}\). Each division that produces an upper bound is rounded upward. The tail of \(e^3\) uses \(e^3<27\), and the tail of \(e^4\) uses \(e^4<81\). Both constants follow from \(e<3\): the series for \(e\) and the comparison \(\frac1{n!}\le\frac1{2^{n-1}}\), strict at \(n=3\) because \(\frac16<\frac14\), give \(e<3\). The geometric tail of a ratio strictly less than \(1\) is the sum of a geometric series. The transcript prints the scaled products \(1995107435177590\) and \(1993885257048018\), both strictly below \(2\cdot 10^{15}\), with slacks \(4892564822410\) and \(6114742951982\). Each slack is larger than \(10^{12}\), which is \(10^{-3}\) at this scale.

The same transcript checks \(29<38\), \(51<68\), \((199^2+1)\cdot 300<398\cdot 199^2\), \(5000\cdot 50<4932\cdot 51\), and \(2\cdot 101\cdot 100=20\cdot 101\cdot 10\). It also checks \(45^2/891=25/11>\exp(\frac1{19})\), \(891^2/544563>\exp(\frac1{19})\), and \(544563^2/282515629923<\exp(\frac1{19})\), using a lower and an upper enclosure of \(\exp(\frac1{19})\).

The brought transcripts `ledger/evidence/YM-R117/zn_tube.txt` and `zero_propagate.txt` are the evidence of YM-R117. They were not rerun. Their totals \(45\), \(891\), \(544563\), and \(282515629923\) are the inputs of the three gate comparisons above.

The program `ledger/evidence/YM-R121/z3_transverse.rs` is the test in Section 14. It uses the standard library only. It was compiled with `rustc -O` and run with `nice -n 19` in one thread, as in the first paragraph of this section. The transcript `ledger/evidence/YM-R121/z3_transverse.txt` ends with `ALL CHECKS PASSED`. Its enclosure of \(\exp(\frac1{19})\) uses the scale \(10^{18}\) and \(40\) terms of the exponential series. The lower sum truncates, with each division rounded downward. The upper sum rounds each division upward and adds the tail \(\lceil \mathrm{term}\cdot 19/18\rceil\).

The program `ledger/evidence/YM-R121/prop5_charged.rs` is the arithmetic of Section 15. It uses the standard library only. It was compiled and run as in the first paragraph of this section. Products that would overflow a \(128\)-bit integer fail the check instead of wrapping. The transcript `ledger/evidence/YM-R121/prop5_charged.txt` ends with `ALL CHECKS PASSED`. It checks the coefficient \(\frac{51}{25}\) at \(r=\frac1{300}\), the comparison \(\frac{600}{299}\le\frac{51}{25}\), the reduced form of (C4) for \(0\le k\le 40\), the contraction \(\frac{12}{5}\) at \(u=\frac1{19}\), the tail factor \(\frac{32129}{35956}\le\frac9{10}\), the inequality \(\frac{29}{50\cdot 19^2}<\frac19\), and the equal-sector integers \(Z=25\), \(Z^{(k)}=1\), and \(e^4>25\).

## 7. What this does not distinguish

Items 1 through 4 assume a rectangle cost at most \(\frac1{19}\) or \(\frac1{200}\). They do not show that a Wilson theory with group \(SU(2)\) has that cost, and they do not show that a Wilson theory with group \(U(1)\) fails it. Item 6 assumes the seed. The finite average over \(\mathbb Z_N\) in item 4 is false for compact \(U(1)\), which has no finite set of central characters. That distinction is not an argument for the seed. The sector shift in Section 12 uses the same finite set of sectors. It assumes the charged sum is already small, and it does not produce the seed. The seed stays open.

## 8. One twist

**Proof of item 5.** Write \(F=\log Z\) and \(F^{(k)}=\log Z^{(k)}\) on every box \(D_j^{\,m}x\) with \(m\ge 0\). Item 5 assumes that both partition functions are positive on that orbit, and that both costs are nonnegative there. Set \(\delta_k=F-F^{(k)}\). The costs in direction \(j\) are \(p_j(y)=2F(y)-F(D_jy)\) and \(p_j^{(k)}(y)=2F^{(k)}(y)-F^{(k)}(D_jy)\). Subtracting these identities gives
$$\delta_k(D_jy)=2\delta_k(y)+p_j^{(k)}(y)-p_j(y).$$
At \(y=x\), the hypothesis \(\delta_k(x)\ge 0\) removes the last two copies of \(\delta_k(x)\) in the unfavorable direction:
$$p_j^{(k)}(x)=p_j(x)+\delta_k(D_jx)-2\delta_k(x)\le Q\le\frac19.$$
Write \(a_m=p_j^{(k)}(D_j^{\,m}x)\) and \(d_m=\delta_k(D_j^{\,m}x)\) for \(m\ge 1\). The sharp estimate gives \(a_1\le\frac{29}{50}Q^2\le\frac{29}{4050}\). If \(0\le a_m\le\frac{29}{4050}\), the same estimate gives
$$a_{m+1}\le\frac{29}{50}a_m^2\le\frac{29}{50}\cdot\frac{29}{4050}\,a_m=\frac{841}{202500}\,a_m.$$
The integer comparison \(841\cdot 15<202500\) says that the coefficient is strictly less than \(\frac1{15}\), so \(a_{m+1}\le\frac1{15}a_m\). Thus \(a_m\le\frac{29}{4050}\) for every \(m\ge 1\), and the sharp estimate may be applied at every later box. The comparison \(29\cdot 9<4050\) says that this ceiling is itself below \(\frac19\).

The identity and \(p_j\ge 0\) give \(d_{m+1}\le 2d_m+a_m\). Set \(\Phi_m=d_m+\frac{15}{29}a_m\). Then
$$\Phi_{m+1}\le 2d_m+a_m+\frac{15}{29}\cdot\frac1{15}a_m=2d_m+\frac{30}{29}a_m=2\Phi_m.$$
Hence \(d_i\le\Phi_i\le 2^{i-1}\Phi_1\). The first term of \(\Phi_1\) is \(\delta_k(D_jx)\), and
$$\frac{15}{29}\cdot\frac{29}{50}Q^2=\frac{15}{50}Q^2=\frac3{10}Q^2,$$
which is the integer identity \(15\cdot 10=50\cdot 3\). \(\square\)

The sign is necessary for the first display. If \(\delta_k(x)=-1\), \(\delta_k(D_jx)=0\), and \(p_j(x)=\frac19\), then \(Q=\frac19\) but \(p_j^{(k)}(x)=\frac19+2\). The sharp estimate is not available at that starting cost. This triple is an arithmetic witness, not a trace.

The quadratic error uses one value of \(Q\), computed at \(x\). Later doublings do not recompute it. The constant \(\frac3{10}\) is \(\frac{15}{29}\) times the contraction \(\frac{29}{50}\), not a new estimate of the cost.

## 9. The three cost bounds

Conditional on the seed \(\kappa(t)\le\frac1{80}\). Let \(\theta=40\kappa_0\le\frac12\) be the constant in \((\star)\), which is Lemma 2 of YM-R112, read at lines 79–80 of that note: for dyadic multiples \(\ell_3,\ell_4\ge 2t\) of \(t\) and for \(n=2^Kt\),
$$p_1(n,2n,\ell_3,\ell_4)\le\max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\frac{\theta^{2^K}}{40}.$$
Estimate (S) is the sentence in Section 1 of YM-R118: a cost at most \(\frac19\) doubles to at most \(\frac{29}{50}\) times its square. Permutation symmetry (P) is the equality of \(F=\log Z\) after an exchange of two sides. Neither (S) nor \((\star)\) is re-proved here. The factor \(\max\{1,\ell/n-1\}\) does not decrease when \(\ell\) grows.

The widths are \(n_k=2^{k+3}t\), \(w_k=2^{2k+5}t\), and \(N=n_{k+1}=2^{k+4}t\). Then \(2w_k/n_k=2^{k+3}\), \(w_k/N=2^{k+1}\), \(2w_k/N=2^{k+2}\), and \(8w_k/N=2^{k+4}\). The set \(I_{k+1}\) is \(I_k\) with the two widths \(4w_k\) and \(8w_k\) added, and its largest element is \(8w_k\).

**(C1).** For \(a,b\in I_k\), \((\star)\) at \(n=n_k\) gives
$$p_1(n_k,2n_k,a,b)\le(2^{k+3}-1)^2\frac{\theta^{2^{k+3}}}{40}\le(2^{k+3}-1)^2\frac1{40\cdot 2^{2^{k+3}}},$$
because \(\theta\le\frac12\). This is at most \(\frac1{200}\) once \(5(2^{k+3}-1)^2\le 2^{2^{k+3}}\). At \(k=0\) the comparison is \(5\cdot 49=245<256\). For \(k\ge 1\), \((2^{k+3}-1)^2<2^{2k+6}\) and \(5<8\), so it is enough that \(2k+9\le 2^{k+3}\). At \(k=1\) this is \(11\le 16\). If it holds at \(k\), then \(2(k+1)+9=2k+11\le 2^{k+3}+2\le 2^{k+4}\). The program checks the inequality for \(1\le k\le 40\). The inductive step covers every larger \(k\).

**(C2) and (C3), the shape.** The cost \(p_3(N,2N,w_k,b)\) equals \(p_1(w_k,2N,N,b)\) by (P). At first side \(N\), \((\star)\) bounds \(p_1(N,2N,N,b)\) by \(e_0=(2^{k+2}-1)\theta^{2^{k+4}}/40\), the side \(N\) contributing the factor one and the side \(b\le 2w_k\) contributing at most \(2^{k+2}-1\). Doubling that first side \(k+1\) times reaches \(w_k=2^{k+1}N\). For (C3), the same exchange of sides 1 and 4 starts from \(e_0=(2^{k+4}-1)\theta^{2^{k+4}}/40\), because \(a\le 8w_k\), and again uses \(k+1\) doublings.

**The iteration.** Let \(0\le e_0\le\frac19\) and \(\alpha=\frac{29}{50}\). Item 6 assumes that every untwisted cost to which (S) is applied here, including each intermediate doubling, is nonnegative. Estimate (S) does not supply that sign. After \(m\ge 1\) applications of (S), the cost is at most \(\alpha^{2^m-1}e_0^{2^m}\). The exponent of \(\alpha\) is \(1+2+\cdots+2^{m-1}\). Since \(\alpha<1\), this is strictly less than \(e_0^{2^m}\) whenever \(e_0>0\). Each intermediate ceiling is at most \(e_0\), so (S) applies at every step once \(e_0\le\frac19\).

**The gate \(\frac19\).** For (C2), \(e_0\le(2^{k+2}-1)/(40\cdot 2^{2^{k+4}})\). The comparison \(9(2^q-1)<2^{q+4}\) holds for every \(q\ge 0\) because \(9<16\). With \(q=k+2\), the numerator \(9(2^{k+2}-1)\) is strictly less than \(2^{k+6}\). If \(k+6\le 2^{k+4}\), then \(2^{k+6}\le 2^{2^{k+4}}\le 40\cdot 2^{2^{k+4}}\), so \(e_0<\frac19\). At \(k=0\) the exponent comparison is \(6\le 16\). If it holds at \(k\), then \(k+7\le 2^{k+4}+1\le 2^{k+5}\). For (C3) the same argument with \(q=k+4\) reduces to \(k+8\le 2^{k+4}\), which is \(8\le 16\) at \(k=0\) and passes to \(k+1\) by the same increment.

**The comparison with \(R_k^2\).** Drop the factor \(\alpha^{2^m-1}<1\). It is enough to show \(e_0^{2^m}\le R_k^2\), with \(m=k+1\) and \(R_k^2=1/(9\cdot 100^{2\cdot 4^k})\). Replace \(2^{k+r}-1\) by \(2^{k+r}\) and \(40\) by \(8=2^3\), both of which increase the upper bound. For (C2),
$$e_0\le 2^{k+2-3-2^{k+4}}=2^{k-1-2^{k+4}},\qquad e_0^{2^{k+1}}\le 2^{(k-1)2^{k+1}-2^{2k+5}}.$$
For (C3) the same replacement gives \(e_0^{2^{k+1}}\le 2^{(k+1)2^{k+1}-2^{2k+5}}\). Since \(100\le 2^7\) and \(9\le 2^4\),
$$R_k^2\ge 2^{-4-14\cdot 4^k}.$$
Also \(2^{2k+5}-14\cdot 4^k=18\cdot 4^k\) and \(2^{2k+4}=16\cdot 4^k\le 18\cdot 4^k\). Therefore either reduced inequality
$$(k-1)2^{k+1}+4\le 2^{2k+4},\qquad (k+1)2^{k+1}+4\le 2^{2k+4}$$
implies the corresponding power of two is at most the lower bound of \(R_k^2\). At \(k=0\) the first is \(2\le 16\) and the second is \(6\le 16\). At \(k=1\) the first is \(4\le 64\). At \(k=2\) the first is \(12\le 256\).

Write \(L_2(k)=(k-1)2^{k+1}+4\), \(L_3(k)=(k+1)2^{k+1}+4\), \(R(k)=2^{2k+4}\), and \(S_i=R-L_i\). Then
$$S_2(k+1)=4S_2(k)+(k-2)2^{k+2}+12,\qquad S_3(k+1)=4S_3(k)+k\cdot 2^{k+2}+12.$$
For (C3), \(S_3(0)=10>0\), and the added term is nonnegative for every \(k\ge 0\), so the inequality holds for every \(k\ge 0\). For (C2), the cases \(k=0,1,2\) are the three comparisons above, and for \(k\ge 2\) the added term is at least \(12\), so \(S_2(k+1)\ge 4S_2(k)\). The program checks both reduced inequalities, and both gates, for \(0\le k\le 40\).

Thus \(p_3(N,2N,w_k,b)\le R_k^2\) for every \(b\in I_k\), and \(p_4(N,2N,a,w_k)\le R_k^2\) for every \(a\in I_{k+1}\). Both are strict when the starting cost is positive. The non-strict form is what Section 10 uses.

## 10. The grid

**Proof of item 6.** Write \(r=R_k\) and \(x=r^2\), so \(r^4=x^2\). The identity \(R_{k+1}=27R_k^4\) is \(27\cdot(1/3)^4=1/3\), since \(27/81=1/3\). Also \(R_0=\frac1{300}\). If \(R_k\le\frac1{300}\), then \(R_{k+1}=27R_k^4\le 27/300^4\le 1/300\) because \(27\le 300^3\). Thus \(r\le\frac1{300}\) and \(x\le\frac1{90000}\) at every scale. Conditions (C2) and (C3) give transverse costs at most \(r^2\), not at most the square of a smaller induction bound. The step is stated for this \(r\) only.

At \(k=0\), (C1) and item 3, under the hypotheses of item 6, give \(S<\frac1{300}=R_0\) on \(I_0^2\). There is no new width.

Fix \(k\ge 0\) and assume \(S\le r\) on the plane \((n_k,2n_k)\) for every pair of widths in \(I_k\). Write \(N=2n_k\). One use of item 3 doubles both plane sides. It applies only with the square bounds, with `TwoDir` for \(F_0\), and, when \(N\) is even, with \(Z^{(1)}\ge 0\) on \((n_k,2n_k,a,b)\). Those are hypotheses of item 6. For \(a,b\in I_k\), the cost \(p_1(n_k,2n_k,a,b)\) is at most \(\frac1{200}\) by (C1). If the charged sum on that rectangle is positive, item 3 gives a strict fourth-power bound, and the sum is at most \(r\), so the image is strictly less than \(\frac{51}{50}r^4\). If the charged sum is zero, item 3 gives zero, which is strictly less than \(\frac{51}{50}r^4\) because \(r=R_k>0\). Thus
$$S(N,2N,a,b)<\frac{51}{50}r^4.$$
The majorant \(\frac{51}{50}r^4\le\frac{51}{50\cdot 300^4}<1\) is the value used below. Item 4, which needs \(S<1\) and nonnegative charge-conjugate weights, gives \(\delta_k\ge 0\), every \(Z^{(k)}>0\), and
$$\max_k\delta_k\le\frac{2\cdot(51/50)\,r^4}{1-(51/50)/300^4},\qquad\bar\delta\le\frac{(51/50)\,r^4}{1-(51/50)/300^4}.$$
The two coefficients equal \(102\cdot 300^4/(50\cdot 300^4-51)\) and \(51\cdot 300^4/(50\cdot 300^4-51)\). The first is at most \(\frac{41}{20}\) once \(10\cdot 300^4\ge 41\cdot 51\), and the second is at most \(\frac{103}{100}\) once \(50\cdot 300^4\ge 103\cdot 51\). Thus, on \(I_k^2\) at the new plane,
$$\max_k\delta_k\le\frac{41}{20}r^4,\qquad\bar\delta\le\frac{103}{100}r^4.$$

*(The third side.)* Let \(b\in I_k\) and let \(x=(N,2N,w_k,b)\). The pair \((w_k,b)\) lies in \(I_k^2\), so the plane step of the previous paragraph gives \(S<1\) at \(x\) and at the doubled box, and \(\delta_k(x)\ge 0\). The doubled box in direction 3 is \((N,2N,2w_k,b)\). The deficit there is at most the maximum just obtained. Condition (C2) gives \(p_3(x)\le r^2\). Hence
$$Q\le x+\frac{41}{20}x^2\le x\Big(1+\frac{41}{20\cdot 90000}\Big)=x\cdot\frac{1800041}{1800000}.$$
The comparison \(9\cdot 1800041<90000\cdot 1800000\) says that \(Q<\frac19\). Item 5 requires both partition functions to be positive on the whole forward orbit. At the starting box, and at the once-doubled box already in \(I_k^2\), \(S<1\) and item 4 give that positivity. Positivity at the later widths \(4w_k\) and \(8w_k\) is not implied by \(S<1\) on \(I_k^2\). It is a hypothesis of item 6. On a box where the sector decomposition holds, \(A_0=\frac1N\sum_k Z^{(k)}\), so those positive values give \(A_0>0\) and the ratios are defined. Item 5, with \(i=2\) and \(i=3\), bounds the deficits at widths \(4w_k\) and \(8w_k\) by \(2\) and \(4\) times \(\delta_k(D_3x)+\frac3{10}Q^2\). The factor \(4\) covers both new widths. Averaging over the \(N\) twists, including the untwisted deficit \(0\), and using \(Q_k\le p_3(x)+\max\delta_k\) for every \(k\), gives the same factor for the mean. The square of the maximum is an upper bound for the average of the squares. The square of the mean is not, and it is not used.

The same factor \(4\) bounds both new third-side widths. A pair whose third side is still in \(I_k\) obeys the smaller plane-step ceilings \(\frac{41}{20}r^4\) and \(\frac{103}{100}r^4\). Those ceilings lie under the two displays below, so the displays cover the old widths as well as the new ones. The uniform bounds on \(I_{k+1}\times I_k\) are
$$\max_k\delta_k\le 4x^2\Big(\frac{41}{20}+\frac3{10}\Big(\frac{1800041}{1800000}\Big)^2\Big)\le\frac{941}{100}x^2$$
and
$$\bar\delta\le 4x^2\Big(\frac{103}{100}+\frac3{10}\Big(\frac{1800041}{1800000}\Big)^2\Big)\le\frac{533}{100}x^2.$$
Both ceilings are the comparison \((1800041/1800000)^2\le 121/120\). Since \(\frac{533}{100\cdot 300^4}<\frac12\), the mean on this grid is strictly less than \(\frac12\). Item 4 then gives \(S\le E/(1-E)<1\) at every such pair of widths. That bound is in hand before the fourth side is touched.

*(The fourth side.)* Let \(a\in I_{k+1}\) and let \(x=(N,2N,a,w_k)\). If \(a\in I_k\), the sign \(\delta_k(x)\ge 0\) comes from the plane step. If \(a\in\{4w_k,8w_k\}\), it comes from the bound \(S<1\) of the previous paragraph at the pair \((a,w_k)\). The doubled box in direction 4 is \((N,2N,a,2w_k)\). Here \(2w_k\in I_k\), so the pair lies in \(I_{k+1}\times I_k\) and the deficit there is at most the maximum from the third side. In particular, the pair of two new widths \((8w_k,8w_k)\) is reached from \((8w_k,2w_k)\), and \(2w_k\) is an old width. Condition (C3) gives \(p_4(x)\le r^2\), so
$$Q'\le x+\frac{941}{100}x^2\le x\cdot\frac{9000941}{9000000}<\frac19,$$
by \(9\cdot 9000941<90000\cdot 9000000\). Item 5 with factor \(4\) bounds the new fourth-side widths \(4w_k\) and \(8w_k\), for every third-side width in \(I_{k+1}\), by
$$\bar\delta\le 4x^2\Big(\frac{533}{100}+\frac3{10}\Big(\frac{9000941}{9000000}\Big)^2\Big)\le 23\,r^4.$$
The comparison is \(5\cdot 9000941^2\le 7\cdot 9000000^2\). A pair whose fourth side is still in \(I_k\) already satisfies the smaller mean bound \(\frac{533}{100}r^4\), whether its third side is old or new. The uniform mean on \(I_{k+1}^2\) is therefore at most \(23r^4\). Item 4, with this mean strictly below \(1\), gives
$$S\le\frac{23r^4}{1-23r^4}\le\frac{23r^4}{1-23/300^4}\le 24r^4,$$
because \(300^4\ge 552\). Finally \(24\le 27\), so \(S\le 24r^4\le 27r^4=R_{k+1}\). Every charged ratio is at most \(S\). \(\square\)

The same ceilings do not close from the maximum. After the third side the maximum is at most \(\frac{941}{100}r^4\), and the fourth side multiplies by \(4\). Already \(4\cdot\frac{941}{100}=\frac{3764}{100}>27\), before the quadratic error is added. A bound that recovers \(S\) from the maximum deficit, through \(S\le M/(1-M)\), is larger than \(27r^4\) and does not prove item 6. The mean is the step that closes. The constant \(24\) is the constant in the review's sketch. The comparisons that produce it are the ones in this section.

The constant does not grow with \(N\). The factor \(1-\cos\le 2\) in item 4 is independent of \(N\), and the average that returns \(S/(1+S)\) runs over all \(N\) twists, including the untwisted one.

## 11. What the sharp twisted cost asks of the Wilson theory

Item 5 assumes that each \(p_j^{(k)}\) is a cost of the trace of the powers of a nonnegative operator. For the Wilson theory that statement is not proved in this note.

Take \(G=SU(N)\), \(N\ge 2\), and the weight \(\exp\big((\beta/N)\operatorname{Re}\operatorname{tr} g\big)\) with \(\beta>0\). The twist through the plane \((1,2)\) replaces that weight by the same function of \(z^k U_p\), on one stack of plaquettes parallel to \((1,2)\), one at each transverse site. Here \(z=\omega I\). For \(SU(2)\) and \(k=1\), \(z=-I\) and \(\frac12\operatorname{tr}(-U)=-\frac12\operatorname{tr} U\), which is the reversal of the sign of \(\beta\) on that stack. For \(N\ge 3\), and for every \(k\) that is not of order two, \(z^k\) is not \(-I\). The twisted weight is still positive, because it is an exponential of a real number, but it is not the untwisted weight with the sign of \(\beta\) reversed.

If direction \(j\in\{3,4\}\) is time, every plaquette of the stack is spatial, and the same stack sits in every time slice. The transfer operator has the form \(M_kKM_k\) of Lemma 1 of YM-R107, lines 48–52: \(M_k\) multiplies by a positive function of the spatial plaquettes, and \(K\) is the integral operator of the plaquettes that contain a time link. Those plaquettes carry the untwisted weight. Nonnegativity of \(K\) is the statement that the untwisted one-link weight has nonnegative character coefficients. For \(SU(2)\) that statement is claim C23, cited in YM-R107 and not opened here. For \(N\ge 3\) it is not proved in this note. The Mercer sentence that passes from a continuous nonnegative kernel to trace class was not re-proved. Until those two points are supplied, item 5 remains a hypothesis for the Wilson theory, including \(SU(2)\).

The same slicing, with a spatial stack and an untwisted temporal kernel of nonnegative Fourier coefficients, holds for compact \(U(1)\). It does not distinguish \(SU(2)\) from \(U(1)\).

## 12. One square

**Proof of item 7.** The function \(c\) is strictly decreasing on \((0,\infty)\). With \(y=e^\kappa-1\),
$$\frac{d}{d\kappa}\log\frac2y=-(1+\tfrac1y),\qquad\frac{d}{d\kappa}\log(1+y^2)=\frac{2y(y+1)}{1+y^2},$$
so
$$\frac{dc}{d\kappa}=-(1+\tfrac1y)-\frac{2y(y+1)}{1+y^2}-\frac{17}{25}<0.$$
Thus \(0<\kappa\le\frac1{19}\) gives \(c(\kappa)\ge c(\frac1{19})>\frac{357}{100}>\frac1{19}\ge\kappa\). The comparison \(\frac{357}{100}>\frac1{19}\) is \(357\cdot 19>100\).

Write \(A_e(s)=\operatorname{Tr} T_e^s\) and \(\lambda_e=\|T_e\|\), so \(\lambda_e^s\le A_e(s)\) for \(s\ge 1\), and \(\lambda_e^0=1\). Let \(h(s)=A_0(s)/\lambda_0^s\). Then \(h(s)=\sum_j(\mu_j/\lambda_0)^s\) decreases in \(s\), and \(h(s)\ge 1\). The vacuum purity \(p\) satisfies \(e^{-p}=h(2t)/h(t)^2\le 1/h(t)\), because \(h(2t)=\sum r_j^2\le\sum r_j=h(t)\) when the largest weight \(r_0\) equals \(1\). Item 1, applied by doubling the first side from \(n\) to \(2n\), gives \(p\le\kappa\), so \(h:=h(t)\le e^\kappa\). The parameter \(t=n\) is the length of that side, and it is the direction of the operators \(T_e\).

Let \(\lambda_*=\max_{e\ne 0}\lambda_e\) and \(X=hS\). For \(e\ne 0\), \(\lambda_e^t\le A_e(t)=\rho_e A_0(t)\le Sh\lambda_0^t\), so \((\lambda_e/\lambda_0)^t\le X\). The bound \(S\le e^{-c(\kappa)}\) gives \(X\le e^{\kappa-c(\kappa)}<1\). Hence \(\lambda_e<\lambda_0\) for every \(e\ne 0\), and \(\lambda_e\le\lambda_0\) for every \(e\).

The flux energy is the rearrangement of the same trace bound in the other direction. If \(S=0\), every charged trace vanishes. If \(S>0\) and \(\rho_e>0\), then \(A_e(t)\ge\lambda_e^t\) gives \(\rho_e h\ge(\lambda_e/\lambda_0)^t\), so \(\rho_e\ge e^{-\kappa}e^{-t\epsilon_e}\) and \(t\epsilon_e\ge-\log\rho_e-\kappa\ge-\log S-\kappa\ge c(\kappa)-\kappa\). Since \(t=n\) and \(L=2n\), this is \(\epsilon_e(L)\ge(c(\kappa)-\kappa)L/(2n^2)\).

Now the loop. Direction 1 is time. The package supplies a nonnegative trace-class operator \(T_Q\), an operator \(B\) with \(B^*B=NI\), and
$$\langle W\rangle=\frac{\|T_Q^{T/2}B\,T^{(L-T)/2}\|_2^2}{NZ},\qquad C_P=\frac{\operatorname{Tr} T_Q^L}{N^2Z}.$$
For \(T<L\), Schatten's inequality with exponents \(2L/T\) and \(2L/(L-T)\) is assumed, in the form used for \(SU(2)\) at lines 170–173 of YM-R107. It gives
$$\|T_Q^{T/2}B\,T^{(L-T)/2}\|_2^2\le(\operatorname{Tr} T_Q^L)^{T/L}\,N\,Z^{1-T/L}.$$
Dividing by \(NZ\) cancels one factor \(N\) and leaves \((N^2 C_P)^{T/L}\). At \(T=L\) the same conclusion is the operator-norm case of that argument. The quantity bounded is the one defined by these identities. For \(SU(2)\) it is the expectation of \(a_0\) of the rectangle. For \(N\ge 3\), identifying it with the expectation of the normalized real trace is part of the package.

Direction 2 is time for \(C_P\). The line shifts the sector by \(1\) and has norm at most \(1\), so
$$\operatorname{Tr}(T_e^{L-R}P^*T_{e+1}^R P)\le A_e(L-R)\,\lambda_{e+1}^R.$$
Since \(Z\ge A_0(L)\ge\lambda_0^L\), a trace divided by \(Z\) is at most the same trace divided by \(\lambda_0^L\). For \(e=0\) and \(1\le R\le t\), the monotonicity of \(h(s)\) gives \(A_0(L-R)\le h\lambda_0^{L-R}\), and \(\lambda_1\le\lambda_*\), so the term is at most \(h(\lambda_*/\lambda_0)^R\le h X^{R/t}\). For \(e\ne 0\), write \(L-R=t+(t-R)\). Then \(A_e(L-R)\le\lambda_e^{t-R}A_e(t)\). Using \(\lambda_{e+1}\le\lambda_0\), \(A_e(t)\le\rho_e h\lambda_0^t\), and \((\lambda_*/\lambda_0)^t\le X\),
$$\sum_{e\ne 0}A_e(L-R)\lambda_{e+1}^R/\lambda_0^{2t}\le X^{1-R/t}h\sum_{e\ne 0}\rho_e\le X^{2-R/t}.$$
Since \(0<X<1\) and \(R\le t\), the exponent \(2-R/t\) is at least \(R/t\), so the sum is at most \(X^{R/t}\). The sector \(e=-1\), which shifts into the vacuum, is included in this sum. Therefore \(C_P\le(1+h)X^{R/t}\). Also \(X=hS\) and \(h\ge 1\), so \(h^{R/t}\le h\) and
$$C_P\le(1+h)h\,S^{R/t}.$$
Raising to the power \(T/L\) and using \((R/t)(T/L)=2RT/L^2\) gives the displayed bound, with \(C(\kappa)=N^2 e^\kappa(1+e^\kappa)\). The comparison \(e^{1/19}(1+e^{1/19})<\frac94\) is the transcript `wilson_const.txt`. If \(S=0\), then \(\lambda_e=0\) for every \(e\ne 0\), and every term with \(R\ge 1\) meets such a block, so \(C_P=0\).

The vacuum iteration that would give \(h\le e^\kappa\) after further doublings of the plane was not rebuilt. Item 7 stops at \(m=0\), where \(L=2n\). At that single square the coefficient of the area is already \(c(\kappa)/(2n^2)\). \(\square\)

The character expansion that would make \(T_Q\) nonnegative for the Wilson weight, the identity \(B^*B=NI\) for \(N\ge 3\), and Schatten's inequality are not proved in this note. For \(SU(2)\) the corresponding identities are Theorem 10 of YM-R107, lines 168–173. Claim C23 was not opened. Until those points are supplied, item 7 remains conditional on the package, including for \(SU(2)\), where this note does not rewrite the cited argument.

## 13. The grid and the statements that do not use the center

**Proof of item 8.** Conditional on the seed. Let \(a,b\in I_k\), \(L=2n_k\), and \(t=n_k\). Condition (C1) gives a total doubling cost at most \(\frac1{200}\le\frac1{19}\) on \((n_k,2n_k,a,b)\), so item 1 supplies \(h\le e^\kappa\le e^{1/19}\). Item 6 supplies \(S\le R_k\le\frac1{300}\). Section 6 records \(e<3\), so \(e^{1/19}<3\) and \(hS<3/300<1\). The algebra of Section 12, with this \(h\) and this \(S\), gives
$$\langle W\rangle\le C_N^{T/L}R_k^{2RT/L^2}.$$
Since \(R_k\le 100^{-4^k}\) and \(n_k^2=2^{2k+6}t^2\),
$$4^k\cdot\frac{2}{L^2}=\frac1{128t^2},\qquad R_k^{2RT/L^2}\le 100^{-RT/(128t^2)}.$$
The transcript checks \(\exp(32/7)<100\), so \(\log 100>32/7\) and \(\log 100/128>\frac1{28}\). Therefore \(100^{-RT/(128t^2)}<\exp(-RT/(28t^2))\).

For the flux energy, if \(S=0\) the charged traces vanish. If \(S>0\), then \(t\epsilon_e\ge-\log S-\kappa\ge-\log R_k-\frac1{19}\). Then \(-\log R_k=\log 3+4^k\log 100\). Section 6 gives \(e<3\), so \(\log 3>1>\frac1{19}\), and \(t\epsilon_e\ge 4^k\log 100\). The same ratio \(4^k/n_k=L/(128t^2)\) gives \(\epsilon_e(L)>L/(28t^2)\).

A unitary representation of dimension \(d\) and \(N\)-ality \(q\not\equiv 0\) shifts the sector by \(q\). The sector \(e=-q\) is charged, and the estimate of Section 12 applies with \(N\) replaced by \(d\), once \(B^*B=dI\) and the trace identities use \(d\). If \(q\equiv 0\), the line preserves every sector. The vacuum term is then at most \(h\), which does not contain \(S\), so the estimate does not give a power of \(S\).

On the cube \(L^4\), line 141 of YM-R118 records that the periodic cube is invariant under permutations of the axes. The bound in a plane other than \((1,2)\) is the same algebra after that permutation, and only when the package is assumed for the permuted plane. \(\square\)

YM-R119, Lemma 1, lines 47–54, is a spectral comparison. It uses nonnegative eigenvalues, the insertion bound on \(\mathsf K_f\), and a cost at most \(\frac15\). The center does not appear. The sentence at line 40 that the kernel is an integral of copies of \(e^{\beta a_0}\) is the \(SU(2)\) weight. A Wilson weight that is a positive function of the plaquette gives the same pointwise bound. This note does not prove that the transfer is trace class.

Lemma 2, lines 61–63, uses permutation symmetry, estimate (S), \((\star)\), and the one-side growth from YM-R112. Those are statements about \(F=\log Z\). The center does not appear.

Theorem 3, lines 67–83, uses Lemmas 1 and 2, convergence of marginals in total variation, and the invariance of Haar measure and of a conjugation-invariant plaquette weight when a link is inverted. The center does not appear. Conditional on the seed, the written argument applies to any compact group whose periodic partition function has that transfer package. The package is the one YM-R119 takes from Lemma 1 of YM-R107. It is not proved here for \(N\ge 3\).

Theorem 5, lines 97–107, uses the factorization \(\mathsf K_{fg}=\mathsf K_f\mathsf T^{d}\mathsf K_g\) at lines 101–102, where \(d\) is the number of free steps between the supports, together with the cube case of \((\star)\) and Theorem 3 (a). The center does not appear. The same hypothesis list as for Theorem 3 covers it. It is a bound on truncated correlations in the coordinate directions. It is not an area law and not a mass gap.

Theorem 4, lines 89–91, quotes Theorem 3 (d) of YM-R118, whose constant is \(9\) and whose ratio is the two-sector \(\rho\). That quotation does not transfer. If item 8 and Theorem 3 (a) of YM-R119 are both granted, the same limit, with \(C_N\) in place of \(9\), gives \(\omega(W)\le\exp(-RT/(28t^2))\) for a fundamental rectangle, because \(C_N^{T/L}\to 1\) for fixed \(T\) and the comparison term \(24\theta^{L/(2t)}\) tends to zero. Remark (1) of YM-R119 was not rewritten.

The proofs of Theorems 3 and 5 do not distinguish \(SU(2)\) from \(U(1)\). They are not a mechanism for the seed. The seed stays open.

## 14. A transverse direction in a three-dimensional \(\mathbb Z_3\) theory

The model is the periodic gauge theory with values in \(\mathbb Z/3\mathbb Z\). Coordinates are \((x,y,t)\). The side \(y\) is the transverse direction, and \(t\) is one transfer direction. A plaquette of holonomy \(0\) has weight \(w_0\), and each of the other two holonomies has weight \(w_1\). The pairs are \((w_0,w_1)\in\{(1,1),(2,1),(3,1),(4,1),(5,1),(5,2),(8,1),(3,2)\}\). The boxes compared by a doubling are \(2\times 2\times 1\) with \(2\times 2\times 2\), \(2\times 1\times 1\) with \(2\times 1\times 2\), and \(2\times 1\times 2\) with \(2\times 2\times 2\). The last of these doubles the transverse side. Two further rows double that side from \(2\) to \(4\), at weights \((1,1)\) and \((2,1)\), giving the box \(2\times 4\times 2\). The side of length \(1\) is a control. The rows with transverse length \(2\) and \(4\) are the nontrivial transverse test.

The transfer matrix is built in a maximal-tree gauge on one spatial slice. On a slice with \(s\) sites the residual gauge has order \(3^{s-1}\), and the matrix has dimension \(3^{s+1}\). The partition function used here is that order, raised to the number of transfer steps, times the trace. A twist \(k\) is the same modified weight in both constructions: each \(XT\) plaquette at \(x=0\), \(t=0\), and at every \(y\), is evaluated at holonomy plus \(k\). Along \(t\), the length-\(2\) twisted trace is the trace of one twisted step times one untwisted step. The comparison \(Z^{(1)}_{\mathrm{large}}\le Z^{(1)}_{\mathrm{small}}{}^2\) is therefore not the comparison of \(\operatorname{Tr}(T^2)\) with \((\operatorname{Tr} T)^2\) for one matrix. Along \(y\), every step carries the spatial seam. Neither identity was assumed. Wherever the torus has at most \(12\) links, the program requires the trace to equal the sum over configurations. The box \(2\times 2\times 2\) has \(24\) links, so it is not enumerated. On that box, and on every smaller box in the list, the program requires the time transfer to equal the transverse transfer, for \(k=0,1,2\). The length-\(2\) transverse matrix at weights \((1,1)\) and \((2,1)\) is required to match the already compared partition function before the length-\(4\) power is used.

At equal weights \((1,1)\) the twist does not change a weight, and the partition function is \(3\) to the number of links. The transcript records \(Z(2\times 2\times 1)=531441=3^{12}\) and \(Z(2\times 2\times 2)=282429536481=3^{24}\). Each of the four uniform doublings is an exact square, so the cost is \(0\). The zero-cost branch of item 1 applies: \(S=0\), the charged image is \(0\), and \(b_0=a_0^2\). The enclosure of \(\exp(\frac1{19})\) places these four rows inside the gate and places the other \(22\) rows outside it. No row was left between the lower and upper enclosures. The \(22\) rows are printed in the transcript and are not evidence for item 1. The positive-cost comparisons inside the program were not entered.

For \(N=3\), with \(Z^{(1)}=Z^{(2)}\), the sectors used by the program are \(A_0=(Z+2Z^{(1)})/3\) and \(A_1=(Z-Z^{(1)})/3\), so \(Z^{(1)}=A_0-A_1\). A square bound on \(Z\) and on \(Z^{(1)}\) does not imply a square bound on \(A_1\), and a square bound on \(A_0\) and on \(A_1\) does not imply a square bound on \(Z^{(1)}\). Both failures occur in the transcript.

On every time doubling, including both transverse lengths and all eight weights, \(A_0\) and \(A_1\) obey the square bound. On the transverse doubling from length \(1\) to \(2\), that bound holds at \((1,1)\) and at \((8,1)\), and it fails at \((2,1)\), \((3,1)\), \((4,1)\), \((5,1)\), \((5,2)\), and \((3,2)\). On the transverse doubling from length \(2\) to \(4\), it holds at \((1,1)\) and fails at \((2,1)\). One failing row, weights \((2,1)\), transverse length \(1\) to \(2\), has \(A_1\) passing from \(118098\) to \(2486689242066\). The total weight and \(Z^{(1)}\) still obey the square bound on that row. The cost is outside the gate, so the row is not a counterexample to item 1.

The twisted square fails on two rows only. Both are time doublings at transverse length \(2\). At weights \((5,1)\), \(Z^{(1)}\) passes from \(25162263873\) to \(928750136936030001729\), and the excess over the square is \(295610613721549041600\). At weights \((8,1)\), \(Z^{(1)}\) passes from \(1975704735852\) to \(19848098445111502743247092\), and the excess over the square is \(15944689241843481649081188\). On both rows \(A_0\) and \(A_1\) still square, and the untwisted cost is outside the gate \(\frac1{19}\). Item 5 assumes a nonnegative twisted cost. These two rows do not satisfy that hypothesis. They are rows of an abelian model, outside the gate, and they do not show that a Wilson theory has a negative twisted cost.

The matrices are entrywise nonnegative on this finite model, and the two directions reproduce the same integer. That is the whole of what was checked. It is not the identity \(B^*B=NI\), not Schatten's inequality, and not the character expansion of a Wilson action. The sharp twisted cost is not discharged. The seed stays open.

## 15. Beyond the grid

Section 5 of YM-R118 states Proposition 5. Under the seed, for every \(k\ge 0\) and all dyadic multiples \(a,b\ge 2t\) of \(t\),
$$\delta(n_k,2n_k,a,b)\le\max\Big\{1,\frac{a}{2w_k}\Big\}\max\Big\{1,\frac{b}{2w_k}\Big\}\,2.04\,R_k.$$
The proof there splits into both sides in \(I_k\), one side above \(2w_k\), and both sides above \(2w_k\). That section was read on this branch and compared with the copy at the tip of `ym/YM-R118-claude-wide-tori`. The statement and the proof agree. The later commit on that branch does not change Section 5, and it was not merged. The argument below keeps the three cases and replaces the vortex free energy by the twist deficits. The fraction \(\frac{51}{25}\) equals \(2.04\). It is not the loss \(\frac{51}{25}\kappa\) of item 2.

**Proof of item 10.** Conditional on the seed. Item 6 gives \(S\le r\) on \(I_k^2\), with \(r=R_k\le\frac1{300}\), and item 4 then gives \(\delta_m\ge 0\) there. The additional hypotheses of item 10 hold on every dyadic transverse box: each \(Z^{(m)}>0\), each \(F^{(m)}\) is symmetric in sides 3 and 4, and each twisted cost in those directions is nonnegative and obeys the sharp estimate. Write \(w=w_k\) and suppress the plane \((n_k,2n_k)\). On \(I_k^2\), item 4 gives
$$\max_m\delta_m\le\frac{2r}{1-r}.$$
The proof uses this ceiling for every \(N\). The doubling identity (1) of YM-R118, Section 2, holds for each twist, with \(p_j^{(m)}\) in place of \(p_j^v\).

**(C4).** For \(b\in I_k\), \(p_3(n_k,2n_k,w,b)\le r^2\), and for \(a\in I_k\), \(p_4(n_k,2n_k,a,w)\le r^2\). By (P) the second cost equals \(p_1(w,2n_k,a,n_k)\). At first side \(n_k\), \((\star)\) bounds \(p_1(n_k,2n_k,a,n_k)\) by
$$e_0=(2^{k+3}-1)\frac{\theta^{2^{k+3}}}{40},$$
because \(a/n_k\le 2w/n_k=2^{k+3}\) and the remaining side \(n_k\) contributes the factor one. The third-side cost has the same bound, with \(b\) in place of \(a\). Since \(\theta\le\frac12\), \(40\ge 32\), and \(2^{k+3}-1\le 2^{k+3}\),
$$e_0\le 2^{k-2-2^{k+3}}.$$
Also \(9\le 16\), so \(9(2^{k+3}-1)<2^{k+7}\). The gate \(k+7\le 2^{k+3}\) holds at \(k=0\) because \(7\le 8\). If it holds at \(k\), then \(k+8\le 2^{k+3}+1\le 2^{k+4}\). Under that gate, \(2^{k+7}\le 2^{2^{k+3}}\le 40\cdot 2^{2^{k+3}}\), and therefore \(e_0<\frac19\). Doubling the first side \(k+2\) times carries it from \(n_k\) to \(w=2^{k+2}n_k\). Estimate (S) applies at every step, and the resulting cost is strictly less than \(e_0^{2^{k+2}}\) whenever \(e_0>0\). That power is at most \(2^{(k-2)2^{k+2}-2^{2k+5}}\). Since \(9\le 2^4\) and \(100\le 2^7\),
$$r^2\ge 2^{-4-14\cdot 4^k},$$
and \(2^{2k+5}-14\cdot 4^k=18\cdot 4^k\ge 2^{2k+4}\). It is enough that
$$(k-2)2^{k+2}+4\le 2^{2k+4}.$$
For \(k\ge 2\), the left side is at most \((k-1)2^{k+2}\) because \(4\le 2^{k+2}\), and \(k-1\le 2^{k+2}\) holds at \(k=2\). If it holds at \(k\), then \(k\le 2^{k+2}+1\), and \(1\le 2^{k+2}\) gives \(2^{k+2}+1\le 2^{k+3}\). For \(k=0\) the left side is \(4-8=-4\). For \(k=1\) it is \(4-8=-4\). Both are less than the positive right side. The program checks the inequality, and the gate, for \(0\le k\le 40\). The induction covers every larger \(k\). Both costs in (C4) are at most \(r^2\).

**Both sides in \(I_k\).** If \(r=0\), then \(S=0\) on \(I_k^2\), so every deficit there is \(0\), and \(\mu=0\). Item 5 with a zero input returns a zero deficit, and \(c(w)\le 0\) forces the transverse recurrence to stay at zero. The comparisons below assume \(0<r\le\frac1{300}\). For \(a,b\in I_k\), \(\max\{1,a/(2w)\}=\max\{1,b/(2w)\}=1\), and
$$\frac{2}{1-r}\le\frac{600}{299}$$
because \(1-r\ge\frac{299}{300}\). The transcript checks \(\frac{600}{299}\le\frac{51}{25}\), so \(\max_m\delta_m\le\frac{51}{25}r=\mu(a,b)\). This case uses item 6 and item 4 only.

**One side above \(2w\).** Let \(a\in I_k\) and let \(b=2^iw\) with \(i\ge 2\), so \(b/(2w)=2^{i-1}\). Set \(x=(a,w)\). Then \(\delta_m(x)\ge 0\) and \(\delta_m(D_4x)\le 2r/(1-r)\), and (C4) gives \(p_4(x)\le r^2\). For \(0<r\le\frac1{300}\),
$$Q_*:=r^2+\frac{2r}{1-r}\le\frac1{90000}+\frac{2}{299}=\frac{180299}{26910000},$$
because \(r^2\le\frac1{90000}\) and \(\frac{2r}{1-r}\le\frac{2}{299}\). The transcript checks that this fraction is strictly less than \(\frac19\) and strictly less than \(\frac1{19}\). At \(r=\frac1{300}\), \(Q_*/r=\frac{180299}{89700}\). Call this ratio \(\beta\). For \(0<r<r'\le\frac1{300}\),
$$r'+\frac{2}{1-r'}-\Big(r+\frac{2}{1-r}\Big)=(r'-r)\Big(1+\frac{2}{(1-r')(1-r)}\Big)>0,$$
so \(Q_*/r\le\beta\) throughout the interval. Thus
$$Q:=p_4(x)+\delta_m(D_4x)\le Q_*<\frac19.$$
Item 5 applies. Its hypotheses are the sign \(\delta_m(x)\ge 0\), the two nonnegative costs, and the sharp estimate. It gives
$$\delta_m(a,b)\le\frac{b}{2w}\Big(\frac{2r}{1-r}+\frac3{10}Q^2\Big).$$
Here \(a\le 2w\), so \(\mu(a,b)=\frac{b}{2w}\cdot\frac{51}{25}r\). Since \(Q/r\le\beta\) and \(r\le\frac1{300}\), one has \(Q^2/r\le\beta^2 r\le\beta^2/300\). Also \(\frac{2}{1-r}\le\frac{600}{299}\). The parenthesis divided by \(r\) is therefore at most the left side of
$$\frac{600}{299}+\frac3{10}\cdot\frac{\beta^2}{300}\le\frac{51}{25}.$$
The transcript checks this integer comparison. The case with the long side in the third position is the same after exchanging sides 3 and 4. That exchange uses the symmetry of \(F\) and of \(F^{(m)}\). Every dyadic side at least \(4w\) equals \(2^iw\) for a unique integer \(i\ge 2\), because \(w\) itself is a dyadic multiple of \(t\).

**Both sides above \(2w\).** Fix a twist \(m\) and write \(q_j\) for the costs of \(F^{(m)}\). They are nonnegative, symmetric in the two transverse sides, and obey the sharp estimate. The exchange identity is the algebraic identity of Section 8, so \(q_3(D_4y)\le 2q_3(y)+q_4(D_3y)\). Set \(c(a)=q_3(a,2a)\) and
$$Q:=p_3(w,2w)+\delta_m(2w,2w).$$
The pair \((w,2w)\) lies in \(I_k^2\), so \(\delta_m(w,2w)\ge 0\). Condition (C4) gives \(p_3(w,2w)\le r^2\). The doubling identity at \(y=(w,2w)\) reads
$$c(w)=p_3(w,2w)+\delta_m(2w,2w)-2\delta_m(w,2w)\le Q,$$
so \(c(w)\le Q\le Q_*<\frac1{19}\).

For \(0\le u<u'\le\frac1{19}\),
$$\Big(2+\frac{29}{50}u'\Big)^2-\Big(2+\frac{29}{50}u\Big)^2=\frac{29}{50}(u'-u)\Big(4+\frac{29}{50}(u'+u)\Big)>0.$$
The transcript checks, at the endpoint \(u=\frac1{19}\),
$$\frac{29}{50}\Big(2u+\frac{29}{50}u^2\Big)^2\le\frac{12}{5}u^2$$
and \(2u+\frac{29}{50}u^2<\frac19\). Both therefore hold for every \(u\in(0,\frac1{19}]\). If \(c(a)\le\frac1{19}\), symmetry and the sharp estimate give \(q_3(2a,2a)\le\frac{29}{50}c(a)^2\), the exchange gives \(q_3(a,4a)\le 2c(a)+\frac{29}{50}c(a)^2<\frac19\), and one further use of the sharp estimate gives \(c(2a)\le\frac{12}{5}c(a)^2\). Since \(\frac{12}{5}\cdot\frac1{19}=\frac{12}{95}<1\) and \(Q_*<\frac1{19}\),
$$c(2^jw)\le Q_*\Big(\frac{12}{5}Q_*\Big)^j\le Q_*.$$
The inductive step uses \(c_{j+1}\le\frac{12}{5}c_j^2\) and \(\frac{12}{5}Q_*\le 1\).

Let \(s(a)=q_3(a,a)\). For \(j\ge 1\), \(s(2^jw)\le\frac{29}{50}c(2^{j-1}w)^2\le\frac{29}{50}Q_*^2\), because \(0\le c\le Q_*<1\). Two uses of the doubling identity, with the untwisted costs removed because item 10 assumes they are nonnegative, give
$$\delta_m(2a,2a)\le 4\delta_m(a,a)+2s(a)+c(a).$$
Set \(\eta_0=\delta_m(2w,2w)\le\frac{2r}{1-r}\) and \(\eta_{j+1}\le 4\eta_j+2s(2^{j+1}w)+c_{j+1}\). For \(a=2^{n+1}w\), unwinding and extending the sum produce
$$\delta_m(a,a)\le\frac{a^2}{4w^2}\Big(\frac{2r}{1-r}+\sum_{t\ge 0}4^{-t-1}\big(2s(2^{t+1}w)+c_{t+1}\big)\Big).$$
The recurrence \(c_{t+1}\le\frac{12}{5}c_t^2\) and the bound on \(s\) give
$$2s(2^{t+1}w)+c_{t+1}\le\frac{89}{25}Q_*^2\Big(\frac{12}{5}Q_*\Big)^{2t}.$$
The series is at most \(\frac{89}{100}Q_*^2\) times \(1\big/\big(1-\big(\frac{12}{95}\big)^2/4\big)\). The identity
$$\frac{89}{100}\cdot\frac{9025}{8989}=\frac{32129}{35956}$$
uses \(144/36100=36/9025\), \(9025-36=8989\), and \(9025/100=361/4\). The transcript checks these products and checks \(\frac{32129}{35956}\le\frac9{10}\). The sum is therefore at most \(\frac9{10}Q_*^2\). Since \(a\ge 2w\) and \(\frac9{10}+\frac{29}{50}=\frac{37}{25}\),
$$\delta_m(a,a)+s(a)\le\frac{a^2}{4w^2}\Big(\frac{2r}{1-r}+\frac{37}{25}Q_*^2\Big).$$

Now let \(b=2^\ell a\) with \(\ell\ge 1\) and \(a\ge 2w\). Any two dyadic multiples of \(t\) have a ratio that is a power of two, so every pair with both sides at least \(2w\) is of this form or of the exchanged form. A cost at most \(\frac19\) does not increase when its own side is doubled. Since \(Q_*<\frac1{19}\),
$$\frac{29}{50}Q_*^2<\frac{29}{50\cdot 19^2}=\frac{29}{18050},$$
and \(9\cdot 29<18050\), which the transcript checks, so \(s(a)\le\frac{29}{50}Q_*^2<\frac19\). Thus \(q_4(a,2^\ell a)\le s(a)\). Iterating the doubling identity gives
$$\delta_m(a,b)\le\frac{b}{a}\big(\delta_m(a,a)+s(a)\big)\le\frac{ab}{4w^2}\Big(\frac{2r}{1-r}+\frac{37}{25}Q_*^2\Big).$$
The parenthesis is at most \(\frac{51}{25}r\). The reduction is the one-side comparison with \(\frac{37}{25}\) in place of \(\frac3{10}\), and the transcript checks
$$\frac{600}{299}+\frac{37}{25}\cdot\frac{\beta^2}{300}\le\frac{51}{25}.$$
If \(a>b\), exchange the two transverse sides.

**Return to \(S\).** In all three cases, \(\max_m\delta_m\le\mu(a,b)\). The vacuum deficit is \(0\). Section 5 records that the average of \(Z^{(m)}\) is \(A_0\) once the weights are the sector weights of the preamble. Item 10 assumes that decomposition on every dyadic pair, including pairs outside \(I_k\). The average of \(e^{-\delta_m}\) is then \(1/(1+S)\). Therefore
$$\frac1{1+S}\ge\frac{1+(N-1)e^{-\mu}}{N}$$
and
$$S\le\frac{(N-1)\big(1-e^{-\mu}\big)}{1+(N-1)e^{-\mu}},$$
where \(\mu=\mu(a,b)\). The denominator exceeds \(1\), so \(S<N-1\). If \(\mu<1\), the mean deficit is at most \(\frac{N-1}{N}\mu\le\mu<1\). Item 4 gives \(S\le\mu/(1-\mu)\). Dropping \(\frac{N-1}{N}\) keeps the comparison independent of \(N\). If \(\mu\le\frac12\), then \(\frac1{1-\mu}\le 2\), so \(S\le 2\mu\), which is the product bound with \(\frac{102}{25}\).

**The step that does not pass.** Deleting the restriction on \(\mu\) and writing \(S\le\mu\) for every \(N\) is false. Take \(N=6\), vacuum weight \(5\), and charged weight \(4\) in every nonzero sector. The weights are nonnegative and satisfy \(a_e=a_{-e}\). The sum of all sixth roots of unity of a nontrivial character is zero, because it is a geometric sum of a number other than \(1\). Each nontrivial twisted sum is therefore \(5-4=1\). The total weight is \(5+5\cdot 4=25\), and \(S=4\). Every nontrivial deficit equals \(\log 25\). The partial sum of \(e^4\) through order \(12\), taken over the denominator \(12!=479001600\), exceeds \(25\), so \(4>\log 25\). The character bound meets the same weights with equality:
$$\frac{5\cdot(24/25)}{30/25}=4.$$
The transcript checks the integers in this display. The weights are an arithmetic example. They are not a gauge configuration, and both \(S\) and the deficit exceed \(1\), so the example does not touch the clause \(\mu<1\).

Every application of the sharp estimate on a box with a transverse side larger than \(2w\) is a hypothesis of item 10. Section 11 still applies to those boxes. The sharp twisted cost is not discharged. \(\square\)

## Not done, not checked

- The operator package of Section 12 is not derived from the Wilson action. The character expansion, the identity \(B^*B=NI\) for \(N\ge 3\), Schatten's inequality, and the center projections were not supplied. Claim C23 was not opened. Items 7 and 8 stay conditional on that package.
- The transfer package used by Theorems 3 and 5 of YM-R119 was not proved for \(N\ge 3\). Section 13 records that those two proofs do not use the center.
- The three-dimensional \(\mathbb Z_3\) test is Section 14. No unequal-weight doubling in that list lies inside the gate \(\frac1{19}\), so the positive-cost bound of item 1 is untested on this family. The test does not derive the operator package or the sharp twisted cost. The brought two-dimensional test was not rerun.
- The statements `iterate` and `square_cost_le` were not rebuilt. Estimate (S) and \((\star)\) were not re-proved.
- Wilson \(SU(N)\) is not shown to meet `TwoDir`, the charged square bounds, or \(Z^{(1)}\ge 0\) for even \(N\). Those three are hypotheses of item 6. The contraction \(\frac{29}{50}\) remains an input. Item 10 likewise assumes nonnegative untwisted costs and the sector decomposition on dyadic boxes outside \(I_k\). Neither is derived.
- Item 10 rewrites Proposition 5 for the twist deficits and for \(S\). The bound \(S\le\mu\) at every size is false, by the equal-sector weights in Section 15. The sharp twisted cost on boxes larger than the grid remains a hypothesis. The character bound depends on \(N\) and was not used as a Wilson loop.

## Questions for a reviewer

1. `iterate`, lines 126–152 of `TwoDirectionAt.lean`, was not rebuilt. The factor \(\frac{5}{12}\) enters only by the quotation \(k(2^jn)\le k(n)\). A failure of that quotation breaks the gate \(\frac19\) at later scales.
2. Item 4 averages all \(N\) twists, including the vacuum twist. An induction that averages only the nontrivial twists is not covered by the inequality \(\bar\delta\le S/(1-S)\).
3. The constant \(3.57\) is a lower bound for \(c(\frac1{19})\) only. It is not the coefficient in a Wilson loop.
4. Section 10 recovers \(S\) from the mean deficit. The same ceilings, applied to the maximum, satisfy \(4\cdot\frac{941}{100}>27\) and do not close. An average over the nontrivial twists only is not the average in item 4.
5. Items 7 and 8 assume the Schatten bound and the shift of sectors. Is that bound, with dimension \(N\), the argument of YM-R107, Theorem 10, with the number \(2\) replaced by \(N\), or does the gauge projection for \(N\ge 3\) need a new estimate?
6. Section 14 finds no unequal-weight doubling inside the gate \(\frac1{19}\). The positive-cost bound of item 1 is therefore untested on these tori. A larger torus, or a weight closer to the uniform weight, would be a different test.
7. Item 10 bounds \(S\) by \(\mu/(1-\mu)\) only when \(\mu<1\). The equal-sector weights of Section 15 have \(S=4>\log 25\). Is the character bound the right replacement on boxes where \(\mu\ge 1\), or does a gauge constraint keep \(S\) of order \(\mu\)?

## Self-review

The quantifier \(e\ne 0\) was checked against \(\rho_0=1\). Including the vacuum makes both upper bounds in YM-R117 false at every positive cost in the gate. The case \(\kappa=0\) was written before any logarithm of \(y\).

The quadratic \(yS^2-2S+y\ge 0\) has two branches. The branch \(S\ge s_+(y)\) is excluded by \(S\le y<1\), which uses the majority argument. Dropping \(Z^{(1)}\ge 0\) at even \(N\) leaves the sector \(N/2\) available; the counter-model in YM-R117, with a negative twist and \(\rho_2=256\), sits on that side of the gate and is not a counterexample to item 1. The equality case \(H=S^2\) with \(y=2S/(1+S^2)\) meets \(2S=y(1+S^2)\). The transcript checks it at \(S=\frac1{10}\).

The sum-of-squares bound \(H\le S^2\) uses nonnegative charged weights. A negative weight is outside the hypotheses. The passage from \(\sum a_e^2\) to \(A_*^2\) uses the same nonnegativity.

The one-step loss uses \(k(t)\le\kappa\) and \(\kappa\le\frac1{19}<\frac2{29}\). The integer \(29<38\) is in the transcript. Replacing \(\frac{51}{25}\) by \(\frac{68}{25}\) is only the comparison \(51<68\). It is not a new estimate of the vacuum cost.

The floor comparisons were not accepted from the printed decimal \(3.57\). The program bounds \(\exp(c_{\mathrm{target}})\,y(1+y^2)\) from above and requires slack greater than \(10^{-3}\). The printed slacks are about \(4.9\cdot 10^{-3}\) and \(6.1\cdot 10^{-3}\). The tail constants are \(27\) and \(81\), from \(e<3\), and the upward rounding can only shrink the slack. The thresholds \(\frac1{19}\) and \(\frac1{45}\) are separate comparisons. Neither is the seed \(\frac1{80}\).

The three \(\mathbb Z_3\) doublings were compared with \(\exp(\frac1{19})\) from the printed totals. The two smaller totals are outside the gate, so they were not used as evidence for item 1. The largest is inside the gate and was not used to choose \(c(\kappa)\).

Item 4 was not replaced by \(\rho\le\delta/2\). The average includes \(k=0\). Jensen's inequality was used in the direction that lowers \(-\log(1-\bar d)\) under the average of \(-\log(1-d_k)\); the opposite direction is false for a convex function and was not used. The grid bound uses the weaker comparison \(\bar d\le\bar\delta\), which follows from \(d\le-\log(1-d)\) and does not need Jensen.

The grid proof was checked against the order of the widths. The pair of two new widths is reached from \((8w_k,2w_k)\), and \(2w_k\) is old. The sign at a new third-side width is the bound \(S<1\) from the third side, and it is used before item 5 is applied on the fourth side. The quantity \(Q\) is computed once, at the undoubled box. Recomputing it at an intermediate width was not done.

The square in the error is the square of the maximum. The average of the squares is at most that number. The square of the mean can be smaller than the average of the squares, so it is not an upper bound, and it was not used. Replacing the mean by the maximum gives \(4\cdot\frac{941}{100}>27\) before the quadratic term. Those ceilings do not prove item 6. The transcript checks the integer \(3764>2700\) in the form \(4\cdot 941>27\cdot 100\).

The slack identities in Section 9 were expanded before they were used. For the second cost, the step is applied only from \(k\ge 2\), because the added term \(k-2\) is negative below that. The cases \(k=0,1,2\) are the direct comparisons \(2\le 16\), \(4\le 64\), and \(12\le 256\). The program checks every \(k\le 40\) as well. The threshold \(\frac1{80}\) enters only through \((\star)\). The gate \(\frac1{200}\) is (C1). The gate \(\frac19\) is the contraction. The threshold \(\frac1{45}\) is not used. The constant \(24\) was not taken from the review's sketch. The cross-multiplications that produce \(23\) and \(24\) are the ones in Section 10, and the transcript checks them. Item 6 alone was not read as a Wilson loop.

The sector sum in Section 12 was checked with the transition \(e=-1\) included. Bounding that transition by itself and the other charged transitions by themselves, and then adding the two bounds, would insert a factor \(2\). The single estimate \(\lambda_{e+1}\le\lambda_0\), which needs \(X<1\), avoids that factor. The comparison \(X^{2-R/t}\le X^{R/t}\) uses \(R\le t\) and \(0<X<1\); at \(R=t\) the exponents agree. The inequality \(h^{R/t}\le h\) uses \(h\ge 1\). Dropping it would enlarge the prefactor. The constant \(9N^2/4\) was not taken from the review's sketch. The transcript checks \(e^{1/19}(1+e^{1/19})<\frac94\) and \(\exp(32/7)<100\). The decimal \(3.57\) is not substituted for \(c(\kappa)\). The bound stops at \(m=0\) because the vacuum iteration was not rebuilt. A line of \(N\)-ality \(0\) leaves a vacuum term of size at most \(h\), with no factor \(S\). No numerical test of the Schatten bound was run.

The transverse test was checked against the gate before any row was used for item 1. The four inside rows are the uniform theory, and the zero-cost branch is the one the program enters. Treating \(Z^{(1)}\) as a squared trace fails at weights \((5,1)\) and \((8,1)\) on the time doubling at transverse length \(2\): the excesses \(295610613721549041600\) and \(15944689241843481649081188\) are the values printed by the program. On those rows \(A_0\) and \(A_1\) still square. Treating \(A_1\) as a squared trace fails on the transverse rows named in Section 14. At weights \((2,1)\), from transverse length \(1\) to \(2\), \(A_1\) passes from \(118098\) to \(2486689242066\), while \(Z\) and \(Z^{(1)}\) still square. Both kinds of failure lie outside the gate \(\frac1{19}\). They were not used as evidence for item 1, and the twisted failures do not meet the hypotheses of item 5. The positive-cost branch of the checker was not entered. The model is abelian. It does not distinguish \(SU(2)\) from \(U(1)\), and it was not offered as a mechanism for the seed.

The three cases of Proposition 5 were checked against the grid \(I_k\). On \(I_k^2\) the comparison is \(\frac{600}{299}\le\frac{51}{25}\), from \(\frac{2r}{1-r}\) at \(r=\frac1{300}\). There is no dyadic multiple of \(t\) strictly between \(2w\) and \(4w\). A side at least \(4w\) is \(2^iw\) for a unique \(i\ge 2\), and \(2^{i-1}=b/(2w)\). The one-side case uses item 5 at the box \((a,w)\) with \(a\in I_k\), where the sign is the bound \(S<1\) from item 6. The quantity \(Q\) is computed once, at that box. The both-sides recurrence starts at \(c(w)\), and \(c(w)\le Q\) uses \(\delta_m(w,2w)\ge 0\), which is the same sign. The pair of two large sides is not started from a pair of two new widths inside one induction step. It is started from the square of side \(2w\), which lies in \(I_k^2\).

The constant \(\frac{51}{25}\) was not taken from the decimal \(2.04\). The comparisons that produce it are the two coefficient checks in `prop5_charged.txt`, both at \(r=\frac1{300}\). The difference displayed in Section 15 shows that \(r+\frac{2}{1-r}\) is larger at that endpoint than at every smaller positive \(r\). Replacing \(\frac{37}{25}\) by \(\frac3{10}\) is the one-side error. The one-side check is the smaller of the two, and it was not used to justify the both-sides parenthesis. The tail factor \(\frac9{10}\) is larger than \(\frac{32129}{35956}\). Using it enlarges the parenthesis. The contraction \(\frac{12}{5}\) was checked at \(u=\frac1{19}\), which is larger than \(Q_*\). The second difference in Section 15 shows that the endpoint covers every smaller positive cost. The intermediate cost at that endpoint is strictly below \(\frac19\), so the sharp estimate applies.

The return from the deficit to \(S\) was checked in both directions. The character upper bound uses \(e^{-\delta_m}\ge e^{-\mu}\) and the vacuum term \(1\). Replacing the mean by the maximum and then using item 4 gives \(S\le\mu/(1-\mu)\) only when \(\mu<1\). At \(\mu=1\) the hypothesis \(E<1\) of item 4 fails. The factor \(\frac{N-1}{N}\) was dropped on purpose. Keeping it would improve the bound and would make the constant depend on \(N\). The clause \(\mu\le\frac12\) then multiplies by \(2\), which is \(\frac1{1-1/2}\), and produces \(\frac{102}{25}\). That factor is not the closure constant \(24\) of Section 10.

The equal-sector weights were not used as a counterexample to item 4 or to the deficit bound. Their deficit is \(\log 25>1\), so the clause \(\mu<1\) does not apply. The character bound equals \(4\) on these weights, and \(S=4\), so the bound is sharp on the abstract class. The geometric sum of the roots of unity was used only for a nontrivial character. The vacuum character sums to \(N\), and it was not given the value \(-1\). The partial sum of \(e^4\) is a lower bound because every omitted term is positive. The comparison \(e^4>25\) is the statement \(4>\log 25\). It is not a decimal approximation of either side.

Condition (C4) doubles the side whose cost is being bounded. The partner side stays \(2n_k\). Estimate (S) does not require the shape \((n,2n)\) after the first step. The factor \(\alpha^{2^{k+2}-1}\) was dropped because it is strictly less than \(1\). Dropping it enlarges the cost. The sufficient comparison \((k-2)2^{k+2}+4\le 2^{2k+4}\) uses \(18\cdot 4^k\ge 16\cdot 4^k\). It is weaker than the comparison with \(18\cdot 4^k\), and a failure of the weaker comparison would not by itself refute (C4). The program found no such failure for \(k\le 40\), and the induction covers the rest. The threshold \(\frac1{80}\) enters only through \((\star)\). The gate \(\frac19\) is the contraction. The threshold \(\frac1{45}\) is not used.

The extension does not distinguish \(SU(2)\) from \(U(1)\). The same doubling identity holds for a single vortex of a compact abelian theory whenever the twisted weight is a positive trace in the transverse directions. Item 10 assumes the seed. It is not a mechanism for the seed.

## Comparison of the Result with the proofs

This comparison was made after items 1 through 10 had been committed. For each item, every hypothesis used in Sections 2, 3, 4, 5, 8, 9, 10, 12, 13, and 15 was set beside the Result. Items 3, 5, 6, and 10 were missing a hypothesis. Item 2 used the symbol \(\kappa^{(0)}(n)\) without a definition in this note. Items 7 and 8 did not say which side is doubled. The missing statements are now in the Result, and the proofs name them at the step that uses them. No numerical ceiling in Sections 9, 10, or 15 was changed. The transcripts were not rerun. The sharp twisted cost and the operator package stay undischarged. The seed stays open.

**Item 1, against Section 2.** The preamble supplies nonnegative charge-conjugate weights, \(Z_a>0\), \(Z_b>0\), and \(b_e\le a_e^2\) for every sector. The gate \(0\le\kappa\le\frac1{19}\) and the sign \(Z^{(1)}\ge 0\) are in the item, and the sign is omitted only for odd \(N\). The case \(\kappa=0\) is stated before \(y\) enters a logarithm. The vacuum bound \(b_0/a_0^2\ge e^{-\kappa}\) is the last display of Section 2, and its proof uses the charged square bounds already in the preamble. No hypothesis was missing.

**Item 2, against Section 3.** The charged doubling bounds, nonnegativity, and `TwoDir` are in the item. The parenthetical on `TwoDir` matches the fields `symm`, `nonneg1`, `nonneg2`, `doubling1`, and `doubling2` read at lines 42–47 of `ledger/evidence/YM-R107/TwoDirectionAt.lean`. The statement `iterate`, lines 126–128 of that file, takes the direction-1 cost of \(F_0\) at \((n,2n)\) and the gate \(\frac1{19}\). The Result used the symbol \(\kappa^{(0)}(n)\) for that cost and did not define it in this note. Item 2 now defines it as the direction-1 cost of \(F_0\). The inequality \(\kappa^{(0)}(n)\le\kappa\le\frac1{19}\) was already present. The one-step constant \(\frac{51}{25}\) uses the same gate, through \(\kappa\le\frac1{19}<\frac2{29}\).

**Item 3, against Section 4.** The bound \(S\le\frac y2(1+y^2)<\frac1{300}\) follows from item 1 at cost at most \(\frac1{200}\), including at \(\kappa=0\), where both sides of \(S\le\frac y2(1+y^2)\) are zero. The old sentence \(S(2n,4n)<\frac{51}{50}S(n,2n)^4\) does not follow when \(S(n,2n)=0\). Section 3 then gives \(S(2n,4n)=0\), and \(0<0\) is false. The Result now states the strict comparison only for \(S(n,2n)>0\), and states equality to zero otherwise. Section 4 says the same. The integer comparisons in `charged_floor.txt` are unchanged.

**Item 4, against Section 5.** Nonnegative charge-conjugate weights and \(a_0>0\) are in the item. The average includes \(k=0\). Both \(\max_k\delta_k\le 2S/(1-S)\) and the implication from a mean at most \(E<1\) sit under \(S<1\). That hypothesis makes every \(d_k<1\), so \(\delta_k=-\log(1-d_k)\) is defined. The comparison \(\bar d\le\bar\delta\) uses \(d\le-\log(1-d)\) and does not use Jensen. No hypothesis was missing.

**Item 5, against Section 8.** The proof takes logarithms only where both partition functions are positive. The step \(d_{m+1}\le 2d_m+a_m\) drops \(p_j(D_j^{\,m}x)\), so that untwisted cost must be nonnegative, and the induction \(0\le a_m\) uses the twisted cost. The conclusion quantifies over every \(i\ge 1\). Positivity and nonnegativity on the whole forward orbit are therefore hypotheses. They are now in item 5. The sign \(\delta_k(x)\ge 0\) and the sharp estimate were already there. The arithmetic witness already in Section 8, with \(\delta_k(x)=-1\), \(\delta_k(D_jx)=0\), and \(p_j(x)=\frac19\), shows that the sign at \(x\) cannot be dropped. It is not a trace.

**Item 6, against Sections 9 and 10.** Section 9 uses the seed, permutation symmetry, (S), \((\star)\), and nonnegativity of the costs to which (S) is applied. Estimate (S) is an implication for a cost already at most \(\frac19\). It does not assert that every untwisted cost is nonnegative. That nonnegativity, including each intermediate doubling in Section 9, was not in the Result. Section 10 invokes item 3, which needs items 1 and 2: the square bound on every sector for the first-side doubling, the charged plane bounds, `TwoDir` for \(F_0\), and, when \(N\) is even, \(Z^{(1)}\ge 0\). The old sentence said that nonnegative charge-conjugate weights alone make items 1 through 4 apply. That is false. Without the square bound, take \(N=2\), \(a_0=a_1=1\), \(b_0=4\), and \(b_1=0\). Then \(Z_a=2\), \(Z_b=4\), so \(\kappa=0\) and \(Z^{(1)}=0\), but \(S=1\) and \(b_0\neq a_0^2\). The zero-cost conclusion of item 1 fails. The weights are an arithmetic witness, not a trace. The same conclusion fails for even \(N\) without \(Z^{(1)}\ge 0\), by the sector \(N/2\) in Section 2. Item 6 now lists these hypotheses. Positivity of both partition functions along the rest of each orbit on which item 5 is applied, including the widths \(4w_k\) and \(8w_k\) in either transverse direction, is also a hypothesis. The bound \(S<1\) on \(I_k^2\) gives it only at the box where item 5 starts and at the once-doubled box already in that square. The closure \(S\le 24R_k^4\) was not recomputed.

The grid step \(S(N,2N,a,b)<\frac{51}{50}r^4\) remains true when the old charged sum vanishes. The new sum then vanishes, and \(r=R_k>0\), so the comparison with \(\frac{51}{50}r^4\) is strict. When the old sum is positive it is at most \(r\), and the strict fourth-power bound of item 3 gives the same display.

**Item 7, against Section 12.** The trace representation, the orthogonal blocks, \(\lambda_0>0\), the norm bound on the line, the shift by one sector, and the Schatten package are in the item. The purity \(h(t)\le e^\kappa\) doubles the side of length \(t=n\). The Result said that item 1 applies to \((n,2n)\) and did not say which side is doubled. It now says that the doubled side is the first side, and that this side is the direction of \(T_e\). The range \(1\le R\le L/2\) equals \(1\le R\le t\) because \(L=2n\) and \(t=n\). The case \(S=0\) is stated. No further hypothesis was missing. The package is still not derived from the action.

**Item 8, against Section 13.** The seed, the hypotheses of item 6, the package, the ranges of \(R\) and \(T\), the replacement of \(N\) by \(d\) for nonzero \(N\)-ality, the exclusion of \(N\)-ality \(0\), and the permuted package on the cube are in the item. The cost that enters item 1 is the first-side cost. The Result now says so, and it points to the sign, the square bounds, and `TwoDir` in item 6. The flux subtraction in the proof was written with \(\frac1{200}\). The stated gate is \(\frac1{19}\). Since Section 6 gives \(e<3\), one has \(\log 3>1>\frac1{19}\), and the same chain with \(\frac1{19}\) in place of \(\frac1{200}\) still yields \(t\epsilon_e\ge 4^k\log 100\). The proof now subtracts \(\frac1{19}\). The constant \(\frac1{28}\) was not recomputed.

**Item 10, against Section 15.** The seed, item 6, positivity of each twisted partition function, symmetry of its free energy, nonnegativity of its costs, and the sharp estimate on every dyadic transverse pair were already in the item. The both-sides recurrence drops the untwisted costs. That step fails if an untwisted cost is negative. The identity \(\delta(D_jy)=2\delta(y)+p_j^{(m)}(y)-p_j(y)\), with \(\delta(y)=p_j^{(m)}(y)=0\) and \(p_j(y)=-10\), gives \(\delta(D_jy)=10\). The bound that drops \(p_j\) gives \(0\). The witness is arithmetic, not a trace. The return from \(\delta_m\) to \(S\) uses the sector decomposition on the box \((a,b)\), including outside \(I_k\). Item 6 supplies that decomposition only on the boxes named in Section 10. Both hypotheses are now in item 10. The character bound, the restriction \(\mu<1\), the restriction \(\mu\le\frac12\), and the failure of \(S\le\mu\) for every \(N\) were already stated.

The repaired statements were compared with the closures that cite them. Item 6 still concludes \(S\le R_k\) on \(I_k\), and item 10 still concludes \(\max_m\delta_m\le\mu(a,b)\). Neither conclusion removes the new hypotheses, and neither is a statement about the Wilson action. No step distinguishes \(SU(2)\) from \(U(1)\). The seed stays open.
