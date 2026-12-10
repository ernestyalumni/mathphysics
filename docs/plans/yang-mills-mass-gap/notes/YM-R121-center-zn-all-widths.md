# YM-R121. Charged flux ratios for a center of order \(N\)

Grok 4.7 (unattended session), December 10, 2026. This note is an unreviewed draft. Items 1 through 5 do not use the four-dimensional seed. Item 6 does, and its first sentence says so. Nothing in this note is a mass gap. The thresholds \(\frac1{80}\), \(\frac1{45}\), and \(\frac1{19}\) are not interchangeable. Packet: [tasks/YM-R121.md](../tasks/YM-R121.md). The note [YM-R117](YM-R117-center-zn.md) is brought unchanged. The review on the branch `ym/YM-R117r-codex-review` was read and is not edited. A sketch in that review is not a theorem of this note. The statements below are paper proofs, labeled conjectured.

## Result

Let \(N\ge 2\) and \(\omega=\exp(2\pi i/N)\). At one rectangle write \(a_e\ge 0\) for \(e\in\mathbb Z/N\mathbb Z\), \(Z_a=\sum_e a_e\), and \(Z^{(k)}=\sum_e\omega^{ke}a_e\). Charge conjugation \(a_e=a_{-e}\) makes each \(Z^{(k)}\) real. The same letters with \(b_e\) denote the rectangle after one side has been doubled. Assume \(b_e\ge 0\) and \(b_e\le a_e^2\), and \(Z_a>0\), \(Z_b>0\). The cost of that doubling is the real \(\kappa\) with \(e^{-\kappa}=Z_b/Z_a^2\). Write \(u=e^{-\kappa}\), \(y=e^\kappa-1\), \(\rho_e=a_e/a_0\) when \(a_0>0\), and \(S=\sum_{e\ne 0}\rho_e\).

1. **Rectangle bound, charged sectors only.** Assume \(0\le\kappa\le\frac1{19}\) and \(Z^{(1)}\ge 0\). Then \(a_0>0\). If \(\kappa=0\), then \(S=0\) and \(b_0=a_0^2\). If \(0<\kappa\le\frac1{19}\), then every charged ratio satisfies
   $$\rho_e\le S\le s_-(y)\le\frac y2(1+y^2)<\frac1{18},\qquad e\ne 0,$$
   where \(s_-(y)=y/(1+\sqrt{1-y^2})\), and the vacuum weight satisfies \(b_0/a_0^2\ge e^{-\kappa}\). The ratio \(\rho_0\) is \(1\), and it is not claimed to obey the same upper bound. For odd \(N\) the sign hypothesis \(Z^{(1)}\ge 0\) may be omitted. This is a paper proof. It does not assume the seed.
2. **Plane step.** Let \(A_e(x,y)\) be nonnegative sector weights on positive integers, with the doubling bound \(A_e(D_ix,y)\le A_e(x,y)^2\) and \(A_e(x,D_iy)\le A_e(x,y)^2\) for every charged sector. Let \(F_0=\log A_0\) satisfy `TwoDir` in `ledger/evidence/YM-R107/TwoDirectionAt.lean` (symmetry, nonnegative costs, and the contraction by \(\frac{29}{50}\) when a cost is at most \(\frac19\)). Assume item 1 at the rectangle \((n,2n)\), with that doubling along the first side and with cost \(\kappa^{(0)}(n)\le\kappa\le\frac1{19}\). Then, for \(B_m=(2^mn,2^{m+1}n)\) and every \(e\ne 0\),
   $$S(B_m)\le\exp\Big(-4^m c(\kappa)\Big),\qquad \rho_e(B_m)\le S(B_m),$$
   when \(\kappa>0\), with \(c(\kappa)=\log(2/y)-\log(1+y^2)-\frac{17}{25}\kappa\), and both sides are \(0\) when \(\kappa=0\). In particular \(c(\frac1{19})>\frac{357}{100}\) and \(c(\frac1{45})>\frac{447}{100}\). One step is
   $$S(2n,4n)\le\exp\Big(\frac{51}{25}\kappa\Big)\,S(n,2n)^4,$$
   and the same bound holds with \(S\) replaced by any single charged ratio. The loss \(\frac{51}{25}\) is smaller than the loss \(\frac{68}{25}\) in (F) of [YM-R118](YM-R118-wide-tori-area-law.md), line 62. This is a paper proof. The vacuum iteration it quotes was not rebuilt. It does not assume the seed.
3. **Small-cost numerical form of (B) and (F).** If the rectangle cost is at most \(\frac1{200}\), then \(S\le\frac y2(1+y^2)<\frac1{300}\), and \(S(2n,4n)<\frac{51}{50}S(n,2n)^4\). This is a paper proof, under the hypotheses of items 1 and 2. It does not assume the seed.
4. **Twist deficits and the charged sum.** Keep nonnegative charge-conjugate weights and \(a_0>0\). For every \(k\in\mathbb Z/N\mathbb Z\),
   $$d_k=1-\frac{Z^{(k)}}{Z}=\frac{\sum_{e\ne 0}\big(1-\cos\frac{2\pi ke}{N}\big)\rho_e}{1+S},\qquad 0\le d_k\le\frac{2S}{1+S}.$$
   The average of \(d_k\) over all \(N\) twists, including \(k=0\), is \(\bar d=S/(1+S)\). If \(S<1\), every \(Z^{(k)}\) is positive, \(\delta_k=-\log(1-d_k)\) satisfies \(\max_k\delta_k\le 2S/(1-S)\) and \(\bar\delta\le S/(1-S)\), and \(\bar\delta\le E<1\) implies \(S\le E/(1-E)\). The binary bounds \(\rho\le\delta/2\) and \(\delta\le\frac{201}{100}\rho\) are not used. This is a paper proof. It does not assume the seed.
5. **One twist.** Fix \(k\) and \(j\in\{3,4\}\). Suppose \(\delta_k(x)\ge 0\), the untwisted cost \(p_j\) is nonnegative, the twisted cost \(p_j^{(k)}\) is nonnegative, and a twisted cost at most \(\frac19\) doubles to at most \(\frac{29}{50}\) times its square. If \(Q:=p_j(x)+\delta_k(D_jx)\le\frac19\), then for every integer \(i\ge 1\)
   $$\delta_k(D_j^{\,i}x)\le 2^{\,i-1}\Big(\delta_k(D_jx)+\frac3{10}Q^2\Big).$$
   This is a paper proof. It does not assume the seed. The sign \(\delta_k(x)\ge 0\) is a hypothesis. Dropping it makes the starting twisted cost larger than \(Q\).
6. **The grid, conditional on the seed.** Conditional on the seed \(\kappa(t)\le\frac1{80}\). Suppose the untwisted free energy satisfies permutation symmetry, estimate (S), and \((\star)\) of [YM-R112](YM-R112-seed-area-law-all-sides.md), Lemma 2. Suppose that on every box named in Section 10 the sector weights are nonnegative and charge-conjugate, so that items 1 through 4 apply when a doubling cost is at most \(\frac1{19}\). Suppose that each twisted cost in directions 3 and 4 is nonnegative and obeys the sharp estimate: a twisted cost at most \(\frac19\) doubles to at most \(\frac{29}{50}\) times its square. Section 10 obtains \(\delta_k\ge 0\) on the boxes where it applies item 5 from item 4, once \(S<1\). Let \(n_k=2^{k+3}t\), \(w_k=2^{2k+5}t\), \(R_k=\frac13\,100^{-4^k}\), and let \(I_k\) be the dyadic multiples of \(t\) from \(2t\) through \(2w_k\). Then for every integer \(k\ge 0\) and all \(a,b\in I_k\),
   $$S(n_k,2n_k,a,b)\le R_k,$$
   and every charged ratio on that box obeys the same bound. The sequence satisfies \(R_k\le\frac1{300}\). Under the cost bounds of Section 9, if \(S\le R_k\) on \(I_k^2\), the mean deficit on \(I_{k+1}^2\) is at most \(23R_k^4\) and \(S\le 24R_k^4\le 27R_k^4=R_{k+1}\). The transverse costs in Section 9 are at most \(R_k^2\), and that square is the one used in the step. The same ceilings, applied to the maximum deficit instead of the mean, exceed \(27R_k^4\). This is a paper proof. It does not show that a Wilson theory meets \((\star)\), (S), or the sharp twisted cost, and it is not a Wilson-loop bound.

Nothing here is a mass gap or a proof of the seed. Input (W) and \(N\)-ality are not claimed.

## Labels

| Statement | Label |
|---|---|
| Item 1, the charged rectangle bound, including the case \(\kappa=0\) | **conjectured**: a paper proof in Section 2. The equality case \(S=\frac1{10}\), \(y=\frac{20}{101}\) is an integer identity in the transcript |
| Item 2, the plane step and the floor \(c(\kappa)\) | **conjectured**: a paper proof in Section 3. `square_cost_le` and `iterate` were read and not rebuilt |
| `square_cost_le`, `iterate`, `box_step`, `kappa_le_of_iter` | read at the lines cited in Section 3. Not rebuilt in this session. The kernel-checked label is the one already recorded for that file |
| Item 3, the bounds at cost \(\frac1{200}\) | **conjectured**: a paper proof in Section 4. The two integer comparisons are in the transcript |
| Item 4, the deficit identities and the two conversions | **conjectured**: a paper proof in Section 5 |
| Item 5, the doubling bound for one twist, given \(\delta_k(x)\ge 0\) and the sharp twisted cost | **conjectured**: a paper proof in Section 8. The identities \(\frac{15}{50}=\frac3{10}\), \(\frac{841}{202500}<\frac1{15}\), and \(\frac{29}{4050}<\frac19\) are **reproduced** |
| Item 6, the grid bound for \(S\), conditional on the seed and on \((\star)\), (S), and the sharp twisted cost | **conjectured**: a paper proof in Sections 9 and 10. The integer comparisons are **reproduced** by `grid_closure.rs`. The sign \(\delta_k\ge 0\) is obtained from item 4 once \(S<1\) |
| The ceilings \(23r^4\) and \(24r^4\), and \(4\cdot\frac{941}{100}>27\) | **reproduced** by `grid_closure.rs`. The inequality \(4\cdot\frac{941}{100}>27\) is the failure of the maximum route under these ceilings |
| \(c(\frac1{19})>\frac{357}{100}\) and \(c(\frac1{45})>\frac{447}{100}\) | **reproduced** by `charged_floor.rs`. The comparison is an upper bound of \(\exp(c_{\mathrm{target}})\,y(1+y^2)\) against \(2\) |
| The three \(\mathbb Z_3\) doublings against the gate \(\frac1{19}\) | **reproduced** by the same program, from the totals printed in `ledger/evidence/YM-R117/zn_tube.txt` |
| Wilson loops, \(N\)-ality, and a proof of the seed | not claimed. The grid bound for \(S\) is item 6 |

## Findings about existing notes

YM-R117, lines 9–12, quantifies the ratio bound over every sector, including the vacuum. At the vacuum, \(\rho_0=1\). Both displayed upper bounds are strictly smaller than \(1\) when \(0<\kappa\le\frac1{19}\). The charged-sector statements are the ones given a paper proof in Sections 2 and 3. The file was not edited.

YM-R117, line 145, says that item 1 applies to the twelve-torus family with weights \((5,2,2)\). The doubling of total \(45\) has \(e^\kappa=\frac{25}{11}\). The doubling of total \(891\) has \(e^\kappa=\frac{891^2}{544563}\). Both exceed \(\frac1{19}\). The doubling of total \(544563\) has \(e^\kappa=\frac{544563^2}{282515629923}<\exp(\frac1{19})\). The transcript records the trace-square comparison and does not print \(\kappa\). Those lines are not applications of the gated theorem except for the last doubling.

## 1. What is kept from the two-sector argument

YM-R118, lines 60–63, takes four inputs from the two-sector theory: (A) a strict vortex deficit, (B) \(\rho\le\frac y2(1+y^2)\) on the rectangle \((n,2n)\), (F) \(-\log\rho(2n,4n)\ge 4(-\log\rho(n,2n))-\frac{68}{25}\kappa\), and (W) a Wilson loop and a flux energy. Line 103 records that, for \(\kappa\le\frac1{200}\), \(\frac y2(1+y^2)<\frac1{300}\) and \(e^{\frac{68}{25}\kappa}<\frac{102}{100}\), and that \(0\le\rho\le\frac1{100}\) gives \(\delta\le\frac{201}{100}\rho\) together with \(\rho\le\frac\delta2\).

Items 1 and 2 replace (B) and (F) for the charged sum \(S\). Item 4 replaces the two relations between \(\rho\) and \(\delta\). Item 5 is the doubling bound for one twist, and item 6 is the grid. Both assume the sharp twisted cost; Section 11 says what that assumption is for a Wilson theory, and it does not discharge the assumption. Input (W) is not given a paper proof. The review sketches a closure below \(24r^4\). Section 10 proves a closure at that constant by the comparisons in `grid_closure.rs`. It does not adopt the sketch as the proof.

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
The integer comparison \(5000\cdot 50<4932\cdot 51\) says that \(\frac{5000}{4932}<\frac{51}{50}\). Therefore \(S(2n,4n)<\frac{51}{50}S(n,2n)^4\).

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

The programs are `ledger/evidence/YM-R121/charged_floor.rs` and `ledger/evidence/YM-R121/grid_closure.rs`. Each uses the standard library only. Each was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. Each was run with `nice -n 19`, in one thread. Both transcripts end with `ALL CHECKS PASSED`.

The enclosures use the scale \(10^{15}\). Each division that produces an upper bound is rounded upward. The tail of \(e^3\) uses \(e^3<27\), and the tail of \(e^4\) uses \(e^4<81\). Both constants follow from \(e<3\): the series for \(e\) and the comparison \(\frac1{n!}\le\frac1{2^{n-1}}\), strict at \(n=3\) because \(\frac16<\frac14\), give \(e<3\). The geometric tail of a ratio strictly less than \(1\) is the sum of a geometric series. The transcript prints the scaled products \(1995107435177590\) and \(1993885257048018\), both strictly below \(2\cdot 10^{15}\), with slacks \(4892564822410\) and \(6114742951982\). Each slack is larger than \(10^{12}\), which is \(10^{-3}\) at this scale.

The same transcript checks \(29<38\), \(51<68\), \((199^2+1)\cdot 300<398\cdot 199^2\), \(5000\cdot 50<4932\cdot 51\), and \(2\cdot 101\cdot 100=20\cdot 101\cdot 10\). It also checks \(45^2/891=25/11>\exp(\frac1{19})\), \(891^2/544563>\exp(\frac1{19})\), and \(544563^2/282515629923<\exp(\frac1{19})\), using a lower and an upper enclosure of \(\exp(\frac1{19})\).

The brought transcripts `ledger/evidence/YM-R117/zn_tube.txt` and `zero_propagate.txt` are the evidence of YM-R117. They were not rerun. Their totals \(45\), \(891\), \(544563\), and \(282515629923\) are the inputs of the three gate comparisons above.

## 7. What this does not distinguish

Items 1 through 4 assume a rectangle cost at most \(\frac1{19}\) or \(\frac1{200}\). They do not show that a Wilson theory with group \(SU(2)\) has that cost, and they do not show that a Wilson theory with group \(U(1)\) fails it. Item 6 assumes the seed. The finite average over \(\mathbb Z_N\) in item 4 is false for compact \(U(1)\), which has no finite set of central characters. That distinction is not an argument for the seed. The seed stays open.

## 8. One twist

**Proof of item 5.** Write \(F=\log Z\) and \(F^{(k)}=\log Z^{(k)}\), on the boxes where both are positive, and \(\delta_k=F-F^{(k)}\). The costs in direction \(j\) are \(p_j(y)=2F(y)-F(D_jy)\) and \(p_j^{(k)}(y)=2F^{(k)}(y)-F^{(k)}(D_jy)\). Subtracting these identities gives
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

**The iteration.** Let \(0\le e_0\le\frac19\) and \(\alpha=\frac{29}{50}\). After \(m\ge 1\) applications of (S), the cost is at most \(\alpha^{2^m-1}e_0^{2^m}\). The exponent of \(\alpha\) is \(1+2+\cdots+2^{m-1}\). Since \(\alpha<1\), this is strictly less than \(e_0^{2^m}\) whenever \(e_0>0\). Each intermediate ceiling is at most \(e_0\), so (S) applies at every step once \(e_0\le\frac19\).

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

At \(k=0\), (C1) and item 3 give \(S<\frac1{300}=R_0\) on \(I_0^2\). There is no new width.

Fix \(k\ge 0\) and assume \(S\le r\) on the plane \((n_k,2n_k)\) for every pair of widths in \(I_k\). Write \(N=2n_k\). One use of item 3 doubles both plane sides. For \(a,b\in I_k\), the cost \(p_1(n_k,2n_k,a,b)\) is at most \(\frac1{200}\) by (C1), so
$$S(N,2N,a,b)<\frac{51}{50}r^4.$$
The majorant \(\frac{51}{50}r^4\le\frac{51}{50\cdot 300^4}<1\) is the value used below. Item 4, which needs \(S<1\) and nonnegative charge-conjugate weights, gives \(\delta_k\ge 0\), every \(Z^{(k)}>0\), and
$$\max_k\delta_k\le\frac{2\cdot(51/50)\,r^4}{1-(51/50)/300^4},\qquad\bar\delta\le\frac{(51/50)\,r^4}{1-(51/50)/300^4}.$$
The two coefficients equal \(102\cdot 300^4/(50\cdot 300^4-51)\) and \(51\cdot 300^4/(50\cdot 300^4-51)\). The first is at most \(\frac{41}{20}\) once \(10\cdot 300^4\ge 41\cdot 51\), and the second is at most \(\frac{103}{100}\) once \(50\cdot 300^4\ge 103\cdot 51\). Thus, on \(I_k^2\) at the new plane,
$$\max_k\delta_k\le\frac{41}{20}r^4,\qquad\bar\delta\le\frac{103}{100}r^4.$$

*(The third side.)* Let \(b\in I_k\) and let \(x=(N,2N,w_k,b)\). The pair \((w_k,b)\) lies in \(I_k^2\), so the plane step of the previous paragraph gives \(S<1\) at \(x\) and at the doubled box, and \(\delta_k(x)\ge 0\). The doubled box in direction 3 is \((N,2N,2w_k,b)\). The deficit there is at most the maximum just obtained. Condition (C2) gives \(p_3(x)\le r^2\). Hence
$$Q\le x+\frac{41}{20}x^2\le x\Big(1+\frac{41}{20\cdot 90000}\Big)=x\cdot\frac{1800041}{1800000}.$$
The comparison \(9\cdot 1800041<90000\cdot 1800000\) says that \(Q<\frac19\). Item 5 is applied where \(Z\) and \(Z^{(k)}\) are positive. On a box where the sector decomposition holds, \(A_0=\frac1N\sum_k Z^{(k)}\), so those positive values give \(A_0>0\) and the ratios are defined. Item 5, with \(i=2\) and \(i=3\), bounds the deficits at widths \(4w_k\) and \(8w_k\) by \(2\) and \(4\) times \(\delta_k(D_3x)+\frac3{10}Q^2\). The factor \(4\) covers both new widths. Averaging over the \(N\) twists, including the untwisted deficit \(0\), and using \(Q_k\le p_3(x)+\max\delta_k\) for every \(k\), gives the same factor for the mean. The square of the maximum is an upper bound for the average of the squares. The square of the mean is not, and it is not used.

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

## Not done, not checked

- Input (W), \(N\)-ality, and the character coefficients that would discharge item 5 for Wilson \(SU(N)\). Section 11 states the missing step and does not fill it. Claim C23 was not opened.
- Which statements of YM-R119 hold for every compact group with a reflection-positive Wilson action.
- An exact test with \(\mathbb Z_3\) sectors and a nontrivial transverse direction. The brought \(\mathbb Z_3\) test is two-dimensional, and several of its doublings lie outside the gate.
- The statements `iterate` and `square_cost_le` were not rebuilt. Estimate (S) and \((\star)\) were not re-proved.
- Wilson \(SU(N)\) is not shown to meet `TwoDir` or \(Z^{(1)}\ge 0\). The contraction \(\frac{29}{50}\) remains an input.
- Proposition 5 of YM-R118, for transverse sides beyond \(2w_k\), was not rewritten for the charged sum.

## Questions for a reviewer

1. `iterate`, lines 126–152 of `TwoDirectionAt.lean`, was not rebuilt. The factor \(\frac{5}{12}\) enters only by the quotation \(k(2^jn)\le k(n)\). A failure of that quotation breaks the gate \(\frac19\) at later scales.
2. Item 4 averages all \(N\) twists, including the vacuum twist. An induction that averages only the nontrivial twists is not covered by the inequality \(\bar\delta\le S/(1-S)\).
3. The constant \(3.57\) is a lower bound for \(c(\frac1{19})\) only. It is not the coefficient in a Wilson loop.
4. Section 10 recovers \(S\) from the mean deficit. The same ceilings, applied to the maximum, satisfy \(4\cdot\frac{941}{100}>27\) and do not close. An average over the nontrivial twists only is not the average in item 4.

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

The slack identities in Section 9 were expanded before they were used. For the second cost, the step is applied only from \(k\ge 2\), because the added term \(k-2\) is negative below that. The cases \(k=0,1,2\) are the direct comparisons \(2\le 16\), \(4\le 64\), and \(12\le 256\). The program checks every \(k\le 40\) as well. The threshold \(\frac1{80}\) enters only through \((\star)\). The gate \(\frac1{200}\) is (C1). The gate \(\frac19\) is the contraction. The threshold \(\frac1{45}\) is not used. The constant \(24\) was not taken from the review's sketch. The cross-multiplications that produce \(23\) and \(24\) are the ones in Section 10, and the transcript checks them. No Wilson loop was inferred from item 6.
