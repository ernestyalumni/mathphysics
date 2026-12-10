# YM-R121. Charged flux ratios for a center of order \(N\)

Grok 4.7 (unattended session), December 10, 2026. This note is an unreviewed draft. It does not use the four-dimensional seed, and it is not a mass gap. The thresholds \(\frac1{80}\), \(\frac1{45}\), and \(\frac1{19}\) are not interchangeable. Packet: [tasks/YM-R121.md](../tasks/YM-R121.md). The note [YM-R117](YM-R117-center-zn.md) is brought unchanged. The review on the branch `ym/YM-R117r-codex-review` was read and is not edited. A sketch in that review is not a theorem of this note. The statements below are paper proofs, labeled conjectured.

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

Nothing here is a mass gap, a proof of the seed, or a Wilson-loop bound. The grid induction of YM-R118 is not claimed for \(N\ge 3\).

## Labels

| Statement | Label |
|---|---|
| Item 1, the charged rectangle bound, including the case \(\kappa=0\) | **conjectured**: a paper proof in Section 2. The equality case \(S=\frac1{10}\), \(y=\frac{20}{101}\) is an integer identity in the transcript |
| Item 2, the plane step and the floor \(c(\kappa)\) | **conjectured**: a paper proof in Section 3. `square_cost_le` and `iterate` were read and not rebuilt |
| `square_cost_le`, `iterate`, `box_step`, `kappa_le_of_iter` | read at the lines cited in Section 3. Not rebuilt in this session. The kernel-checked label is the one already recorded for that file |
| Item 3, the bounds at cost \(\frac1{200}\) | **conjectured**: a paper proof in Section 4. The two integer comparisons are in the transcript |
| Item 4, the deficit identities and the two conversions | **conjectured**: a paper proof in Section 5 |
| \(c(\frac1{19})>\frac{357}{100}\) and \(c(\frac1{45})>\frac{447}{100}\) | **reproduced** by `charged_floor.rs`. The comparison is an upper bound of \(\exp(c_{\mathrm{target}})\,y(1+y^2)\) against \(2\) |
| The three \(\mathbb Z_3\) doublings against the gate \(\frac1{19}\) | **reproduced** by the same program, from the totals printed in `ledger/evidence/YM-R117/zn_tube.txt` |
| The wide-torus induction, Wilson loops, and the seed | not claimed |

## Findings about existing notes

YM-R117, lines 9–12, quantifies the ratio bound over every sector, including the vacuum. At the vacuum, \(\rho_0=1\). Both displayed upper bounds are strictly smaller than \(1\) when \(0<\kappa\le\frac1{19}\). The charged-sector statements are the ones given a paper proof in Sections 2 and 3. The file was not edited.

YM-R117, line 145, says that item 1 applies to the twelve-torus family with weights \((5,2,2)\). The doubling of total \(45\) has \(e^\kappa=\frac{25}{11}\). The doubling of total \(891\) has \(e^\kappa=\frac{891^2}{544563}\). Both exceed \(\frac1{19}\). The doubling of total \(544563\) has \(e^\kappa=\frac{544563^2}{282515629923}<\exp(\frac1{19})\). The transcript records the trace-square comparison and does not print \(\kappa\). Those lines are not applications of the gated theorem except for the last doubling.

## 1. What is kept from the two-sector argument

YM-R118, lines 60–63, takes four inputs from the two-sector theory: (A) a strict vortex deficit, (B) \(\rho\le\frac y2(1+y^2)\) on the rectangle \((n,2n)\), (F) \(-\log\rho(2n,4n)\ge 4(-\log\rho(n,2n))-\frac{68}{25}\kappa\), and (W) a Wilson loop and a flux energy. Line 103 records that, for \(\kappa\le\frac1{200}\), \(\frac y2(1+y^2)<\frac1{300}\) and \(e^{\frac{68}{25}\kappa}<\frac{102}{100}\), and that \(0\le\rho\le\frac1{100}\) gives \(\delta\le\frac{201}{100}\rho\) together with \(\rho\le\frac\delta2\).

Items 1 and 2 replace (B) and (F) for the charged sum \(S\). Item 4 replaces the two relations between \(\rho\) and \(\delta\). Input (A), input (W), and the transverse transfer operator are not given a paper proof here. The review sketches all of them. This note uses the review as a list of corrections to check, and it adopts a correction only together with the proof in the sections below.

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

The program is `ledger/evidence/YM-R121/charged_floor.rs`. It uses the standard library only. It was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. It was run with `nice -n 19`, in one thread. The transcript `ledger/evidence/YM-R121/charged_floor.txt` ends with `ALL CHECKS PASSED`.

The enclosures use the scale \(10^{15}\). Each division that produces an upper bound is rounded upward. The tail of \(e^3\) uses \(e^3<27\), and the tail of \(e^4\) uses \(e^4<81\). Both constants follow from \(e<3\): the series for \(e\) and the comparison \(\frac1{n!}\le\frac1{2^{n-1}}\), strict at \(n=3\) because \(\frac16<\frac14\), give \(e<3\). The geometric tail of a ratio strictly less than \(1\) is the sum of a geometric series. The transcript prints the scaled products \(1995107435177590\) and \(1993885257048018\), both strictly below \(2\cdot 10^{15}\), with slacks \(4892564822410\) and \(6114742951982\). Each slack is larger than \(10^{12}\), which is \(10^{-3}\) at this scale.

The same transcript checks \(29<38\), \(51<68\), \((199^2+1)\cdot 300<398\cdot 199^2\), \(5000\cdot 50<4932\cdot 51\), and \(2\cdot 101\cdot 100=20\cdot 101\cdot 10\). It also checks \(45^2/891=25/11>\exp(\frac1{19})\), \(891^2/544563>\exp(\frac1{19})\), and \(544563^2/282515629923<\exp(\frac1{19})\), using a lower and an upper enclosure of \(\exp(\frac1{19})\).

The brought transcripts `ledger/evidence/YM-R117/zn_tube.txt` and `zero_propagate.txt` are the evidence of YM-R117. They were not rerun. Their totals \(45\), \(891\), \(544563\), and \(282515629923\) are the inputs of the three gate comparisons above.

## 7. What this does not distinguish

Items 1 through 4 assume a rectangle cost at most \(\frac1{19}\) or \(\frac1{200}\). They do not show that a Wilson theory with group \(SU(2)\) has that cost, and they do not show that a Wilson theory with group \(U(1)\) fails it. The finite set of central characters is used in item 4. Compact \(U(1)\) is not that finite set. No implication from the seed is claimed, and the seed stays open.

## Not done, not checked

- The analog of Lemma 1 of YM-R118 for each \(\delta_k\), and the induction on the grid of widths. The review sketches a closure below \(24r^4\). That sketch is not a theorem of this note.
- Input (A), input (W), \(N\)-ality, and the transverse transfer operator for each twist.
- Which statements of YM-R119 hold for every compact group with a reflection-positive Wilson action.
- An exact test with \(\mathbb Z_3\) sectors and a nontrivial transverse direction. The brought \(\mathbb Z_3\) test is two-dimensional, and several of its doublings lie outside the gate.
- The statements `iterate` and `square_cost_le` were not rebuilt.
- Wilson \(SU(N)\) is not shown to meet `TwoDir` or \(Z^{(1)}\ge 0\). The contraction \(\frac{29}{50}\) remains an input.

## Questions for a reviewer

1. `iterate`, lines 126–152 of `TwoDirectionAt.lean`, was not rebuilt. The factor \(\frac{5}{12}\) enters only by the quotation \(k(2^jn)\le k(n)\). A failure of that quotation breaks the gate \(\frac19\) at later scales.
2. Item 4 averages all \(N\) twists, including the vacuum twist. An induction that averages only the nontrivial twists is not covered by the inequality \(\bar\delta\le S/(1-S)\).
3. The constant \(3.57\) is a lower bound for \(c(\frac1{19})\) only. It is not the coefficient in a Wilson loop.

## Self-review

The quantifier \(e\ne 0\) was checked against \(\rho_0=1\). Including the vacuum makes both upper bounds in YM-R117 false at every positive cost in the gate. The case \(\kappa=0\) was written before any logarithm of \(y\).

The quadratic \(yS^2-2S+y\ge 0\) has two branches. The branch \(S\ge s_+(y)\) is excluded by \(S\le y<1\), which uses the majority argument. Dropping \(Z^{(1)}\ge 0\) at even \(N\) leaves the sector \(N/2\) available; the counter-model in YM-R117, with a negative twist and \(\rho_2=256\), sits on that side of the gate and is not a counterexample to item 1. The equality case \(H=S^2\) with \(y=2S/(1+S^2)\) meets \(2S=y(1+S^2)\). The transcript checks it at \(S=\frac1{10}\).

The sum-of-squares bound \(H\le S^2\) uses nonnegative charged weights. A negative weight is outside the hypotheses. The passage from \(\sum a_e^2\) to \(A_*^2\) uses the same nonnegativity.

The one-step loss uses \(k(t)\le\kappa\) and \(\kappa\le\frac1{19}<\frac2{29}\). The integer \(29<38\) is in the transcript. Replacing \(\frac{51}{25}\) by \(\frac{68}{25}\) is only the comparison \(51<68\). It is not a new estimate of the vacuum cost.

The floor comparisons were not accepted from the printed decimal \(3.57\). The program bounds \(\exp(c_{\mathrm{target}})\,y(1+y^2)\) from above and requires slack greater than \(10^{-3}\). The printed slacks are about \(4.9\cdot 10^{-3}\) and \(6.1\cdot 10^{-3}\). The tail constants are \(27\) and \(81\), from \(e<3\), and the upward rounding can only shrink the slack. The thresholds \(\frac1{19}\) and \(\frac1{45}\) are separate comparisons. Neither is the seed \(\frac1{80}\).

The three \(\mathbb Z_3\) doublings were compared with \(\exp(\frac1{19})\) from the printed totals. The two smaller totals are outside the gate, so they were not used as evidence for item 1. The largest is inside the gate and was not used to choose \(c(\kappa)\).

Item 4 was not replaced by \(\rho\le\delta/2\). The average includes \(k=0\). Jensen's inequality was used in the direction that lowers \(-\log(1-\bar d)\) under the average of \(-\log(1-d_k)\); the opposite direction is false for a convex function and was not used. The grid induction was not claimed.
