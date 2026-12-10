# YM-R114b. Corrected status of the area-law extensions

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R120.md](../tasks/YM-R120.md). Status: an unreviewed draft. This note does not edit [YM-R114](YM-R114-area-law-extensions.md) or the review `notes/YM-R114r-codex-review.md`. The review was read from `ym/YM-R114r-codex-review` at `9c8ec86e`. It rejects the text at `0e06aaa`. The text brought into this branch is the later tip `ced5f22c`. Nothing here is a mass gap, and nothing here proves the seed.

## Result

The items below are the items of the Result of YM-R114. Every item is classified. Nothing below proves the seed.

1. **Oriented bound, in the class \(c_i>0\).** Withdrawn. At commit `0e06aaa` the Result allows every weight \(c_i>0\). In that class the bound is false. The witness is the pair in Section 1 of the review: \(n=2\), \(A_0=1+2^{-xy}\), and \(A_1=2^{-12}\). Both seed comparisons hold, \(0<\kappa<1/19\), and \(U(5,11)\) lies strictly below \((333/200)\cdot 55/4\). The integer comparisons are in Section 2. This pair does not meet the current Result, because the charged weight \(2^{-12}\) is less than \(1\).

2. **Oriented bound, in the class \(c_i\ge 1\).** Stands, as a paper proof, under the hypotheses of the current Result: weights at least \(1\), symmetry, the contraction (S) for \(F_0\), and comparisons (1) and (2) at \((n,2n)\), with \(0<\kappa\le 1/19\). The equality at lines 91–93 of YM-R114 is false. The inequality that replaces it is Section 3 below. Sections 2, 3, and 4 of YM-R114 were reread. Each deletion uses nonnegativity, log-convexity, (S), or the comparison lemma. None uses the omitted sum as an equality. The constant \(\alpha(\kappa)\) is not sharp. The numerator \(-\log r_*\) from the review is not proved here.

3. **Signed lower bound.** Stands, as a paper proof, under the hypotheses of item 2 and the additional sign \(0<\rho<1\) at every integer pair of sides at least \(n\). The splitting is Section 4 of YM-R114, lines 212–216.

4. **Necessity of the sign.** Corrected. The family in Section 6 of YM-R114 changes \(\kappa\) with the parameter \(M\), because the extra term at area \(4n^2\) is \(\exp(-2M-136)\). That family does not refute an additive constant that depends on the exact value of \(\kappa\). The replacement is the family in Section 2 of the review. Fix an integer \(n\ge 1\) and set \(\kappa=\log(33/32)\). Then \(0<\kappa<1/19\). For every real coefficient \(c\) and every real constant \(C\), both allowed to depend on \(n\) and on this \(\kappa\), there is an ordinary trace with those \(n\) and \(\kappa\), symmetric, with every weight an integer at least \(1\), with \(F_0\) obeying (S), and with comparisons (1) and (2) at \((n,2n)\), such that \(U(n,n)<c-C\). The global sign \(0<\rho<1\) is not assumed. Section 8 is the proof. The argument does not distinguish \(SU(2)\) from \(U(1)\), and it does not show that a Wilson partition function drops the sign.

5. **Transverse sides.** Corrected. In the class of permutation-invariant ordinary traces on the positive integer 4-tuples, \(p_1\) is neither nondecreasing nor nonincreasing in a transverse side. The gas breaks \(p_1(x_1,x_2,2\ell,x_4)\le p_1(x_1,x_2,\ell,x_4)^2\) on every box where its cost is positive and less than \(2\). The gas meets \(p_1(\ell)=(\ell/L)p_1(L)\), so no smaller factor of \(p_1(L)\) is uniform. The comparison \(p_1(n,2n,\ell,d)\le(\ell/L)\,p_1(n,2n,L,d)\) for \(L\le\ell<2L\) is false. On \(Z=\sum_{i=1}^4 K^{V/x_i}\), every integer \(M\ge 1\) is exceeded by the ratio of the costs at \((2,4,3,4)\) and \((2,4,2,4)\) when \(K=5^M\). The same factor fails at \(K=2\) on \((4,8,3,8)\) against \((4,8,2,8)\), where the dyadic cost is positive and less than \(2^{-126}\). The surface with \(D=13/10\) is not an ordinary trace: with the other sides equal to \(1\), the weight of the eigenvalue \(1\) is \(39/5\). The replacement is: if side \(j\ne 1\) has length \(L\) in the box \(X\), and \(X_\ell\) replaces it by \(\ell\) with \(L\le\ell\le 2L\), and \(Z\) is an ordinary trace in side \(j\), then
$$
p_1(X_\ell)\le\frac{\ell}{L}\left(p_1(X)+\frac12 p_j(D_1X)\right).
$$
Section 5 is the proof. The seed is not used.

6. **November gate, under (S) alone.** Stands. Replacing \(1/80\) by \(1/45\) and \(40\) by \(44\) inside the three-enlargement proof of Lemma 2 of YM-R112 is not justified by (S): \(\varphi^3(1/45)>1/9\), while (S) requires the cost to be at most \(1/9\). The same image at \(1/80\) is at most \(1/9\). This does not produce a cost above \(1/9\), and it does not exclude a different argument that uses only (S).

7. **November form, conditional on the seed and on (W).** Stands, as a paper proof, for a function satisfying (T), (P), (M), (S), and (W), with \(\kappa(t)\le\kappa_0\le 1/45\), \(\theta=44\kappa_0\), and with dyadic transverse sides. The two cost displays in the Result of YM-R114 are unchanged. In corollary (b) of that note, the inequality \(n<2tr\) belongs only to the branch \(A>1/\theta\). On the branch \(A\le 1/\theta\) the scale in that sentence is \(n=t\), and \(n<2tr\) need not hold. The coefficient \(178/(100\,n^2)\) uses \(c(1/19)>356/100\). That certificate is not recomputed here. The thresholds \(1/45\), \(1/80\), and \(1/19\) stay separate. This does not prove the seed, and it is not a mass gap.

8. **No upper bound of the same shape.** Stands, as a paper proof, for ordinary traces under the hypotheses of the oriented bound. No constants \(c'\) and \(C'\), even if both may depend on \(n\) but not on the model, satisfy \(U(x,y)\le c'\,xy/n^2+C'\) for every such model and every integer pair \(x\ge n\), \(y\ge 2n\). The witness is \(A_0=1\) and \(A_1=\exp\big(-\delta\,st/(2n^2)\big)\) with \(\delta\ge 4\). The sentence at line 421 of YM-R114, that a constant \(U\) forces the vacuum cost to vanish, is withdrawn. A coefficient allowed to depend on \(\kappa\) is not ruled out.

## Labels

| Statement | Label |
|---|---|
| The pair \(A_0=1+2^{-xy}\), \(A_1=2^{-12}\) refutes the oriented bound at `0e06aaa` | **reproduced** by `fractional_seed.rs`. The pair lies outside the current weight hypothesis |
| The derivative identity and the four consequences of \(c_i\ge 1\) | **conjectured**: a paper proof in Section 3 |
| The current oriented bound and the signed lower bound | **conjectured**: a paper proof in Section 4, using Sections 2–4 of YM-R114 with the identity repaired |
| \(\alpha(1/19)>333/100\), read as \(601720\cdot 100-333\cdot 180500=65500\) | **reproduced** by `fractional_seed.rs`. The Taylor certificate in `area_extend.txt` was not rerun |
| The sharp numerator \(-\log r_*\) | not claimed |
| Necessity of the sign, at the fixed cost \(\log(33/32)\) | **conjectured**: a paper proof in Section 8. The integer comparisons are **reproduced** by `sign_fixed.rs` |
| Transverse monotonicity, the square failure, and the failure of the factor \(\ell/L\) | **conjectured** for the identities; the integer comparisons are **reproduced** by `trace_class.rs` |
| The bound with one extra transverse cost | **conjectured**: a paper proof in Section 5. The \(K=2\) comparison is **reproduced** |
| \(\varphi^3(1/45)>1/9\), \(\varphi^3(1/45)\le 3/16\), and \(\varphi^3(1/80)\le 1/9\) | **reproduced** by `trace_class.rs` |
| The November cost displays, assuming (W) and the seed | **conjectured**: a paper proof in Section 6. The majorant arithmetic is **reproduced**. \(c(1/19)>356/100\) is not recomputed |
| No model-independent upper bound of area shape | **conjectured**: a paper proof in Section 7. \(e^4>53\) and the cubic coefficients are **reproduced** |
| Line 421 of YM-R114 | withdrawn. The multiplicity-\(5\) ratio is **reproduced** |

## 1. What the review decided, and which text it read

The review's Result rejects the oriented bound and the signed corollary for the positive weighted sums in the Result it read. That text is YM-R114 at `0e06aaa`, whose weights satisfy \(c_i>0\). The later commit `2500fcfc` requires \(c_i\ge 1\). The housekeeping commit `ced5f22c` does not change the mathematics. A counterexample with a weight below \(1\) refutes the earlier statement and does not refute the later one.

The review also records that, for ordinary traces, both conclusions hold and that the optimal numerator at fixed total cost is \(-\log r_*\), where \(r_*=\eta/(1+\sqrt{1-\eta^2})\) and \(\eta=e^\kappa-1\). That argument was read. It is not reproduced in this note.

## 2. The weighted pair

Take \(n=2\), \(A_0=1+2^{-xy}\), and \(A_1=2^{-12}\). At fixed \(y\), the vacuum is \(1^x+(2^{-y})^x\), with both weights equal to \(1\). The charged function is the constant \(2^{-12}\), so its weight on the eigenvalue \(1\) is \(2^{-12}<1\).

Write \(Z=A_0+A_1\). Then
$$
Z(2,4)=\frac{4113}{4096},\qquad Z(4,4)=\frac{65553}{65536},
$$
and
$$
e^\kappa=\frac{4113^2}{256\cdot 65553}=\frac{5638923}{5593856}.
$$
The vacuum ratio is \(e^h=257^2/65537\). The charged ratio at \((2,4)\) is \(r=1/4112\). Set \(\eta=e^\kappa-1=45067/5593856\). The comparisons
$$
h\le\kappa,\qquad 0<\eta<\frac1{19},\qquad 2r<\eta
$$
are the integer checks in `ledger/evidence/YM-R114b/fractional_seed.txt`. Since \(\eta>0\), one has \(\eta(1+\eta^2)>\eta>2r\). At the seed box, \(U=-\log r\), so
$$
U(2,4)=-\log r>\log\frac{2}{\eta(1+\eta^2)}=v_0(\kappa).
$$
Together with \(h\le\kappa\), these are comparisons (1) and (2) of the older Result. The vacuum contraction is not an integer in the transcript. The review states that this vacuum, an ordinary two-eigenvalue trace, obeys the contraction on every box. This note does not recompute those costs. The withdrawal of the older bound uses that sentence of the review together with the integers checked here.

At \((5,11)\),
$$
U(5,11)=\log(1+2^{-55})+12\log 2<2^{-55}+12\log 2.
$$
The partial sum of \(e^7\) through degree \(16\), cleared of the denominator \(16!\), exceeds \(1024\cdot 16!\), so \(e^7>2^{10}\) and \(\log 2<7/10\). Therefore
$$
U(5,11)<\frac{12\cdot 7}{10}+1=\frac{94}{10}.
$$
The numerical oriented lower bound at this box is
$$
\frac{333}{200}\cdot\frac{55}{4}=\frac{18315}{800}>\frac{94}{10}.
$$
The transcript checks \(94\cdot 800<18315\cdot 10\). The older oriented bound fails at \((5,11)\).

## 3. Weights at least \(1\)

Let \(S(t)=\sum_i c_i\lambda_i^t\) with \(c_i\ge 1\), \(\lambda_i\ge 0\), and \(0<S(t)<\infty\). Set \(f=\log S\) and \(w_i=c_i\lambda_i^t/S(t)\). Differentiating the finite sum gives
$$
tf'(t)=\sum_i w_i\log(\lambda_i^t)=\sum_i w_i\log w_i+\log S-\sum_i w_i\log c_i,
$$
and therefore
$$
tf'(t)-f(t)=\sum_i w_i\log w_i-\sum_i w_i\log c_i.
$$
Each \(w_i\) lies in \((0,1]\), so the first sum is at most \(0\). Each \(c_i\ge 1\), so the second sum is at least \(0\). Hence \(tf'-f\le 0\), and \(t\mapsto f(t)/t\) is nonincreasing on \((0,\infty)\). The equality written in Section 1 of YM-R114 drops the second sum. That sum is zero for every \(t\) only if every \(c_i\) that carries mass equals \(1\).

Let \(\lambda_{\max}\) be a largest eigenvalue with positive weight, and set \(\delta(t)=f(t)-t\log\lambda_{\max}\). Then \(\delta'(t)=f'(t)-\log\lambda_{\max}\le 0\), because \(f'\) is a convex combination of the numbers \(\log\lambda_i\). The top weight is at least \(1\), so \(S(t)\ge\lambda_{\max}^t\) and \(\delta(t)\ge 0\). The doubling cost is \(p(t)=2f(t)-f(2t)=2\delta(t)-\delta(2t)\). Since \(\delta\) is nonincreasing, \(p(t)\ge\delta(t)\ge 0\). The same nonnegativity is the expansion
$$
S(t)^2-\sum_i c_i\lambda_i^{2t}=\sum_{i\ne j}c_ic_j\lambda_i^t\lambda_j^t+\sum_i c_i(c_i-1)\lambda_i^{2t},
$$
whose second sum is nonnegative precisely when every \(c_i\ge 1\).

These four facts are the part of Section 1 of YM-R114 that the weight restriction repairs. Sections 2, 3, and 4 of that note were reread in Section 4 below.

The sentence at line 421 of YM-R114 is false for an ordinary trace. If \(F=c+f\) with \(c\) constant, then \(p(F)=p(f)+c\), so a constant ratio of the two sectors does not make the vacuum cost vanish. Section 7 records the multiplicity-\(5\) witness. An earlier paragraph of this note said that the constant factor cancels and leaves the costs equal. That sentence was wrong, and it is not used below.

## 4. The steps after the identity

Sections 2, 3, and 4 of YM-R114 were reread against the repaired identity. The contraction (S) stays a hypothesis on \(F_0\). It was not rebuilt.

Section 2 starts from the exchange identity
$$
p_1(F_0;n,4n)=2\kappa^{(0)}-2p_2(F_0;n,2n)+p_2(F_0;2n,2n).
$$
Section 3 of this note gives \(p_2(F_0;n,2n)\ge 0\) and \(p_1(F_0;n,4n)\ge 0\). Dropping those terms, and using \(p_2(F_0;2n,2n)\le(29/50)\kappa^2\) from (S) at cost at most \(1/19\), produces the two majorants \(B\) and \(r_0\). The passage from log-convexity to \(p_1(F_0;2^an,4n)\le B\) is lines 113–114 and 132–135 of YM-R114. Log-convexity of \(t\mapsto\log\sum_i c_i\lambda_i^t\) for \(c_i>0\) is Hölder's inequality. This note does not rewrite Hölder. That passage does not use the omitted sum. The recurrence for \(r_a\) drops the nonnegative cost \(2p_1\) and does not use the omitted sum.

Section 3 of YM-R114 quotes two bounds from its Section 1: \(\log Z(x)\le(x/L)\log Z(L)\) and \(\log W(x)\ge(x/(2L))\log W(2L)\). Both are the monotonicity of \(f(t)/t\) proved in Section 3 of this note, applied to \(A_0\). The rearrangement
$$
2\log Z(L)-\tfrac12\log W(2L)=G(L)+\tfrac12 p_1(F_0;L,4n)
$$
is an algebraic identity. Inserting \(G(L)\le(L/n)(r_0+B)\) and \(p_1\le B\), with \(B\ge 0\) and \(L\ge n\), gives \(G(x)\le(x/n)(r_0+(3/2)B)\). The arithmetic \(r_0+(3/2)B\le 4\kappa+(29/25)\kappa^2\) is the addition recorded at line 161 of YM-R114. The comparison lemma then uses \(\delta\le p\), the lower bound \(f_0(s)\ge s\log\lambda_{\max}\), and the upper bound on the charged free energy coming from monotonicity of \(f/t\). All three are in Section 3 of this note. Subtracting \(G(x)\) produces \(\alpha(\kappa)\). Symmetry exchanges the sides.

The loss is visible. The review records that the draft drops a negative term before the interpolation, and that the resulting \(\alpha\) is strictly smaller than \(-\log r_*\). This note does not prove the sharper numerator.

Section 4 of YM-R114 differentiates \(v_0\) and splits the square \(n\le x,y\le 2n-1\) by the sign \(U>0\). Neither step uses the omitted sum. On that square, \(xy\le(2n-1)^2<4n^2\), so the area term minus \(2\alpha(\kappa)\) is negative. The numerical constants satisfy \(4\cdot(333/200)=333/50\), which is the integer check \(4\cdot 333\cdot 50=333\cdot 200\). The certificate \(\alpha(1/19)>333/100\) is not rerun from `area_extend.rs`. The one comparison \(18/5-9616/36100=601720/180500>333/100\) is the integer \(601720\cdot 100-333\cdot 180500=65500\) in the transcript. The Taylor bounds that produce \(v_0(1/19)>18/5\) were not recomputed.

## 5. Transverse sides

An ordinary trace, in one side, is a finite sum \(\sum_i m_i\lambda_i^t\) with integers \(m_i\ge 1\) and \(\lambda_i\ge 0\). Section 3 then gives that \(t\mapsto f(t)/t\) is nonincreasing and that every doubling cost is nonnegative. The witnesses below are ordinary traces and are invariant under permutations. No step uses a fact that is true for \(SU(2)\) and false for \(U(1)\).

**The gas.** For \(0<u<1\) and \(V=x_1x_2x_3x_4\),
$$
F(x)=\sum_{i=1}^4\frac{V}{x_i}\log(1+u^{x_i}).
$$
In the difference \(2F(x)-F(2x_1,x_2,x_3,x_4)\), the three terms with \(i\ne 1\) cancel: doubling side \(1\) doubles \(V\) and leaves \(x_i\) fixed, so each of those terms doubles. The remaining term has \(V'/(2x_1)=V/x_1\), and it equals \(x_2x_3x_4\,\pi(x_1)\) with \(\pi(t)=\log\big((1+u^t)^2/(1+u^{2t})\big)\). Thus \(p_1(x)=x_2x_3x_4\,\pi(x_1)\). For \(0<u<1\) and \(x_1\ge 1\), one has \(\pi(x_1)>0\), so \(p_1\) is strictly increasing in each transverse side, and doubling a transverse side doubles \(p_1\).

In the varying side the factor \((1+u^{x_1})^{x_2x_3x_4}\) is a binomial trace. Each other factor is a single positive eigenvalue to the power \(x_1\). The product is an ordinary trace.

At \(u=1/2\) and \((1,1,1,1)\), the product formula gives \(e^{p_1}=9/5\), and the closed form \((1+2^{-1})^2/(1+2^{-2})\) is the same fraction. At \((6,6,2,2)\),
$$
\pi(6)=-\log\Big(1-\frac{128}{4225}\Big)<\frac{128}{4097},
$$
because \(-\log(1-x)<x/(1-x)\) for \(0<x<1\), and \(4225-4097=128\). The exponent is \(24\), and \(24\cdot 128<4097\), so \(0<p_1<1\) on this box. The identity already doubles the cost when a transverse side is doubled. Whenever that cost is positive and less than \(2\), twice the cost exceeds its square. The box \((6,6,2,2)\) is one such box. The gas therefore lies in the ordinary-trace class, is strictly increasing, and breaks the square bound. It also meets \(p_1(\ell)=(\ell/L)p_1(L)\) exactly, so no smaller factor of \(p_1(L)\) is uniform.

**Decrease.** For \(Z=1+2^{-V}\) and \(0<q<1\), the map \(q\mapsto\log\big((1+q)^2/(1+q^2)\big)\) has derivative \(2(1-q)/((1+q)(1+q^2))>0\). Doubling side \(1\) sends \(V\) to \(2V\), so \(p_1=\log\big((1+2^{-V})^2/(1+2^{-2V})\big)\). Raising a transverse side raises \(V\) and lowers this cost, and the cost stays positive because \((1+q)^2>1+q^2\). In the varying side the eigenvalues are \(1\) and \(2^{-V/s}\), each with multiplicity \(1\). The program compares the boxes of volumes \(16\) and \(24\) by cross multiplication: \((2^{16}+1)^2(2^{48}+1)>(2^{24}+1)^2(2^{32}+1)\).

For \(Z=R^V+2\sum_{i<j}D^{x_ix_j}\) with integers \(R,D\ge 1\), every coefficient is an integer, including the coefficient of the eigenvalue \(1\) after terms independent of the varying side are collected. At \(R=2\) and \(D=3\) the program gives
$$
p_1(2,4,2,4)>p_1(2,4,3,4)>0,\qquad p_1(2,2,2,2)>p_1(2,2,3,2)>0.
$$
The second pair is not the pair named in YM-R114. With the other sides equal to \(1\), the collected weight of the eigenvalue \(1\) is \(6D\). At \(D=13/10\) this weight is \(78/10=39/5\). Since \(\gcd(78,5)=1\), it is not an integer. That witness is not used. At \(D=3\) the same weight is \(18\).

**The factor \(\ell/L\) fails.** Let \(Z(x)=\sum_{i=1}^4 K^{V/x_i}\) with an integer \(K\ge 2\). Along side \(j\), the summand \(i=j\) is the multiplicity \(K^{V/x_j}\) on the eigenvalue \(1\), and each other summand is one eigenvalue. These are ordinary traces.

At \((2,4,\ell,4)\) one has \(V=32\ell\), and doubling side \(1\) produces \(V=64\ell\). The resulting costs \(P(\ell)\) satisfy
$$
e^{P(2)}=\frac{4(K^{32}+2K^{16}+1)}{K^{32}+3},\qquad e^{P(3)}=\frac{(K^{48}+K^{32}+2K^{24})^2}{K^{64}+3K^{48}}.
$$
The first ratio is strictly less than \(5\), because with \(w=K^{16}\) the comparison is \(w^2-8w+11=(w-4)^2-5>0\) for every \(w\ge 8\), and \(K\ge 2\) gives \(w\ge 2^{16}\). The second ratio is strictly greater than \(K^{32}/4\): the numerator exceeds \(K^{96}\) and the denominator equals \(K^{48}(K^{16}+3)\), and \(K^{16}>1\) turns \(K^{48}/(K^{16}+3)\) into a number strictly larger than \(K^{32}/4\).

Fix an integer \(M\ge 1\) and set \(K=5^M\). Then \(K^{32}/4=5^{32M}/4>5^M\), because \(5^{31M}>4\). Combined with \(e^{P(2)}<5\),
$$
e^{P(3)}>\frac{K^{32}}{4}>5^M>\big(e^{P(2)}\big)^M,
$$
so \(P(3)>M\,P(2)\). No finite factor that depends only on the two lengths bounds \(P(3)\) by \(P(2)\) for every \(K\ge 2\). In particular \(M=2>3/2\), so the factor \(\ell/L=3/2\) fails. The program certifies the lower bounds \(12\), \(20\), \(31\), and \(44\) at \(K=2,3,5,10\), by the same comparison with powers of \(5\). Those four numbers are samples. The bound for every \(M\) is the choice \(K=5^M\).

The same failure occurs at a very small dyadic cost. At \(K=2\) and \((4,8,2,8)\),
$$
e^{P(2)}-1=\frac{N}{D},\qquad N=2^{-127}+2^{-190}+2^{-256}+2^{-318}+2^{-384},
$$
and \(D=1+3\cdot 2^{-384}>1\), so \(e^{P(2)}-1=N/D\). Then \(N\cdot 2^{384}=2^{257}+2^{194}+2^{128}+2^{66}+1\). The sum of the three smaller terms is strictly less than \(2^{194}\), because \(2^{66}+1<2^{128}\) and therefore \(2^{128}+2^{66}+1<2^{129}\), while \(129<194\). The cleared numerator is strictly less than \(2^{257}+2^{195}=2^{195}(2^{62}+1)<2^{195}\cdot 2^{63}=2^{258}\). Hence \(N<2^{-126}\). Since \(D>1\), one has \(0<P(2)<e^{P(2)}-1<2^{-126}\). At width \(3\), write \(e^{P(3)}-1=N_3/D_3\) with \(D_3=1+3\cdot 2^{-320}\) and
$$
N_3=2^{-63}+2^{-128}+2^{-158}+2^{-222}+2^{-320}>2^{-63}=2^{-64}+2^{-64}.
$$
Then \(2^{-64}D_3=2^{-64}+3\cdot 2^{-384}\), and \(2^{320}>3\), so \(N_3>2^{-64}D_3\) and \(e^{P(3)}-1>2^{-64}\). Therefore
$$
\big(e^{P(3)}\big)^2>(1+2^{-64})^2>(1+2^{-126})^3>\big(e^{P(2)}\big)^3.
$$
The middle comparison, cleared by \(2^{378}\), is \(2^{315}+2^{250}>3\cdot 2^{252}+3\cdot 2^{126}+1\), which follows from \(2^{63}>4\) and \(2^{252}>2^{128}\). Thus \(2P(3)>3P(2)\) while the cost at the dyadic width is smaller than \(2^{-126}\). A small cost at the comparison box does not restore the factor.

**The bound that remains.** Let side \(j\ne 1\) have length \(L\) in \(X\), and let \(X_\ell\) replace it by \(\ell\), with \(L\le\ell\le 2L\). Assume \(Z\) is an ordinary trace in side \(j\), both on \(X\) and on the box with side \(1\) doubled. Write \(G(t)\) for \(F\) with side \(j\) equal to \(t\) and the other sides equal to those of \(X\), and write \(H(t)\) for the same construction after side \(1\) has been doubled. Monotonicity of \(f(t)/t\) gives \(G(\ell)\le(\ell/L)G(L)\) and, because \(\ell\le 2L\), \(H(\ell)\ge(\ell/(2L))H(2L)\). Therefore
\begin{align*}
p_1(X_\ell)
&=2F(X_\ell)-F(D_1X_\ell)\\
&\le\frac{\ell}{L}\cdot 2F(X)-\frac{\ell}{2L}F(D_1X^{(j)}_{2L})\\
&=\frac{\ell}{L}\left(2F(X)-\frac12 F(D_1X^{(j)}_{2L})\right).
\end{align*}
The cost of doubling side \(j\) on \(D_1X\) is \(p_j(D_1X)=2F(D_1X)-F(D_1X^{(j)}_{2L})\), so the expression in parentheses equals \(p_1(X)+p_j(D_1X)/2\).

The extra cost is nonnegative. Dropping it restores the false factor \(\ell/L\). On the gas the two sides differ by \((\ell/(2L))\,p_j(D_1X)\). Inside any bound that uses only \(p_1(X)\), the gas still forces the coefficient to be at least \(\ell/L\). At \(K=2\), on the pair where \(2P(3)>3P(2)\), the program compares the cleared form of \(4P(3)\le 6P(2)+3p_3(4,4,2,4)\) and finds that the repaired bound holds. The two integers have bit lengths \(775\) and \(845\).

## 6. The two November statements

Conditional on the seed where a cost bound is stated. The gate under (S) alone is not a statement about the seed.

Write \(\varphi(E)=2E+(29/50)E^2\). The program iterates the exact map \((a,b)\mapsto(100ab+29a^2,\,50b^2)\) and prints
\begin{align*}
\varphi^3(1/80)&=\frac{134446617898983150348148309}{1310720000000000000000000000}\le\frac19,\\
\varphi^2(1/45)&=\frac{46450968389}{512578125000}\le\frac19,\\
\varphi^3(1/45)&=\frac{2443548109590789502904309}{13136816711425781250000000}.
\end{align*}
The third image at \(1/45\) is strictly greater than \(1/9\) and at most \(3/16\). These are the fractions in Section 8 of YM-R114 and in Section 4 of the review. Since (S) requires the cost after the three enlargements to be at most \(1/9\), that contraction is not available at the third image when the input is \(1/45\). Replacing \(40\) by \(44\) inside the same three-enlargement text does not remove the hypothesis of (S). No cost of a trace was shown to exceed \(1/9\). The gate statement stands as a statement about that proof.

The form that assumes (W) was reread from Section 10 of YM-R114. The scalar step is the following. For \(E\in[0,1/45]\),
$$
\frac{\varphi(E)}{E}=2+\frac{29}{50}E
$$
increases with \(E\), and at \(E=1/45\) it equals \(4529/2250<2013/1000\). Thus \(\varphi(E)\le(2013/1000)E\). The same monotonicity, applied to \(\varphi(cE)/(cE)=2+(29/50)cE\), gives \(\varphi(A_1)\le A_2\) and \(\varphi(A_2)\le A_3\) once those comparisons hold at \(E=1/45\). The program checks them: \(\varphi(2013/45000)\le 408/4500\) and \(\varphi(408/4500)\le 838/4500\). It also checks
$$
\frac{2013/1000}{45}\le\frac19,\qquad\frac{408/100}{45}\le\frac19,\qquad\frac{838/100}{45}\le\frac3{16},
$$
and \((5/8)(838/100)^2\le 44\). Every frozen side is covered, because both \(\varphi\) and \(x\mapsto x^2\) increase on \([0,\infty)\), and a dyadic multiple of \(t\) cannot lie strictly between \(2n\) and \(4n\). The passage from a cost at most \(1/9\) to \(\varphi\) of that cost is the enlargement step of YM-R112, lines 72–75, used as stated there and not re-derived. With that step, the induction in Section 10 of YM-R114 closes for every \(E\in[0,1/45]\), not only at the endpoint. (W) is an extra hypothesis. It is not a consequence of (S): the constant \(F=1/8\) has every doubling cost equal to \(1/8>1/9\), so (S) holds vacuously, while \(1/8=64/512>(5/8)(1/8)^2=5/512\). This scalar example is the one in Section 4 of the review. The arithmetic \(64>5\) is immediate. The example is not a trace.

The clause \(n<2tr\) in corollary (b) of YM-R114 is the clause that follows the choice of the least \(k\) with \(2^k\ge r\), and that choice is the branch \(A>1/\theta\). On the branch \(A\le 1/\theta\) the same sentence takes \(k=0\) and \(n=t\). If \(A\le 1\), then \(r\le 0\), so \(n<2tr\) is false. The coefficient \(178/(100 n^2)\) is \(c(1/19)/(2n^2)\) once \(c(1/19)>356/100\), and \(356/200=178/100\) because \(356\cdot 100=178\cdot 200\). The comparison \(89/200>11/25\) is the same transcript. The certificate \(c(1/19)>356/100\) is not recomputed, so the numerical coefficient is not re-certified beyond that arithmetic. The logical shape of the corollary was reread and was not found to drop (W), the dyadic hypothesis, or the seed.

No step of this section is true for \(SU(2)\) and false for \(U(1)\). (W) is a bound on one transfer spectrum. The hypothesis \(\kappa(t)\le 1/45\) is not proved.

## 7. The upper bound

The witness of Section 11 of YM-R114 is a pair of rank-one traces: \(A_0=1\) and \(A_1=\exp\big(-\delta\,st/(2n^2)\big)\) with \(\delta\ge 4\). The vacuum costs vanish, so (S) holds for \(F_0\) and \(\kappa^{(0)}=0\). The identity \(y=2z/(1+z^2)\) with \(z=e^{-\delta}\), and the factorization
$$
(1+w)^3-(1+6w+w^2)=w(w-1)(w+3),\qquad w=z^2,
$$
are the proof that comparison (1) is strict for every \(\delta>0\). The cubic coefficients are \(0,-3,2,1\), and \((w-1)(w+3)=w^2+2w-3\). Both were recomputed as integer coefficients. As in Section 11 of YM-R114, \(\log(1+z)<z\) gives \(\pi(\delta)<2e^{-\delta}\). The partial sum of \(e^4\) through degree \(12\) equals \(26145442816/479001600>53\), so \(\pi(4)<2/53\). Also \(2\cdot 19=38<53\), so \(0<\pi(\delta)<1/19\) for every \(\delta\ge 4\). At the anchor, \(U=\delta\). Once \(n\) is fixed, \(2c'+C'\) is one real number, and a larger \(\delta\) exceeds it. The obstruction stands for ordinary traces. A coefficient that may depend on \(\kappa\) is not ruled out by this argument.

Line 421 of YM-R114 says that a constant \(U\) would force \(\kappa^{(0)}=0\). Take \(A_1=2^{xy}+3^{xy}\) and \(A_0=5A_1\). In each side the multiplicities are \(1\) and \(1\) for \(A_1\), and \(5\) and \(5\) for \(A_0\). Then \(U=\log 5\) on every box. If \(F=\log 5+f\), the doubling cost is
$$
p(F)=2(\log 5+f(s))-(\log 5+f(2s))=p(f)+\log 5.
$$
At \(y=1\) and \(x=1\), \(f\) is the logarithm of \(2^x+3^x\), and \(2\log 5-\log 13>0\) because \(25>13\). The vacuum cost equals that positive cost plus \(\log 5\). The ratio of the two exponentials is \(5\), not \(1\): the constant does not cancel. The sentence is withdrawn. The second half of the same sentence assumed the vanishing cost and is withdrawn with it.

The slope \(\delta\) is an input. Nothing in the witness is true for \(SU(2)\) and false for \(U(1)\).

## 8. The sign at one fixed cost

The Result of YM-R114 says that, without \(0<\rho<1\) on the whole quadrant, no finite additive constant works for every model of the oriented bound, even if the constant may depend on \(n\) and on \(\kappa\). Section 6 of that note does not prove this quantifier. It states that the extra term at area \(4n^2\) is \(\exp(-2M-136)\). The term depends on \(M\), so the doubled partition function depends on \(M\), and so does \(\kappa\). A constant that is allowed to depend on the exact value of \(\kappa\) is not refuted by a sequence of models whose costs are all different.

The repair is the family in Section 2 of the review. The construction is attributed to that review. The comparisons below were checked again and were not copied as unchecked arithmetic. This is a paper proof.

Fix an integer \(n\ge 1\). Set \(d=2n^2\), \(K=33/32\), and \(b=1/1024\). For each integer \(M\ge 1\) put \(N=1024 M^2\). Let \(a\) be the unique number in \((0,1/32)\) such that
$$
\frac{(1+a+b)^2}{1+a^2+b^2/N}=K,
$$
and define
$$
A_0=1,\qquad A_1(x,y)=a^{xy/d}+N\bigl(b/N\bigr)^{xy/d}.
$$
Both functions depend only on the product \(xy\), so both are symmetric. In the side \(x\), at a fixed positive integer \(y\), the first term has multiplicity \(1\) and eigenvalue \(a^{y/d}\), and the second has multiplicity \(N\) and eigenvalue \((b/N)^{y/d}\). The same holds with the sides exchanged. Thus both are ordinary traces, and every weight is an integer at least \(1\).

Every doubling cost of \(F_0=\log A_0\) is \(0\). A cost \(0\) is at most \(1/9\), and the next doubling of the same side is \(0\), which is \((29/50)\) times the square of \(0\). So \(F_0\) obeys (S). In particular \(\kappa^{(0)}=0\). Comparison (2) is \(0\le\kappa\).

At \((n,2n)\) one has \(xy=d\), so \(A_1=a+b\) and \(A_0=1\). At \((2n,2n)\) one has \(xy=2d\), so \(A_1=a^2+b^2/N\) and \(A_0=1\). The quotient of the two partition functions is \(K\), by the choice of \(a\). Therefore
$$
\kappa=\log K=\log(33/32)
$$
for every \(M\). The series for \(e^{1/32}\) exceeds \(1+1/32\), so \(\log(33/32)<1/32\). The transcript checks \(19<32\), which is the comparison \(1/32<1/19\). Thus \(0<\kappa<1/19\). The thresholds \(1/80\) and \(1/45\) are not used.

Comparison (1) is \(U(n,2n)\ge v_0(\kappa)\). Here \(U(n,2n)=-\log r\) with \(r=a+b\), and \(\eta=e^\kappa-1=1/32\), so
$$
v_0(\kappa)=\log\frac{2}{\eta}-\log(1+\eta^2).
$$
The inequality \(-\log r\ge v_0(\kappa)\) is exactly \(r\le\eta(1+\eta^2)/2\). The right-hand side equals \(1025/65536\), because
$$
\frac1{32}\cdot\frac{1025}{1024}\cdot\frac12=\frac{1025}{65536}.
$$
Set \(a_*=961/65536\). Then \(a_*+b=1025/65536\), since \(b=64/65536\), and \(a_*<1/32\) because \(961<2048\). Write
$$
f(a,N)=(1+a+b)^2-K\bigl(1+a^2+b^2/N\bigr).
$$
The derivative in \(a\) is \(2\bigl(1+b+a(1-K)\bigr)\). On \(0\le a\le 1/32\) the summand \(a(1-K)\) is at least \(-1/1024\), and \(b=1/1024\), so the expression in parentheses is at least \(1\). Thus \(f\) is strictly increasing in \(a\) on that interval. The only term that depends on \(N\) is \(-Kb^2/N\), so \(f(a,N)\ge f(a,1)\) for every integer \(N\ge 1\).

At \(a=0\),
$$
f(0,N)\le(1+b)^2-K.
$$
Clearing the denominator \(1024^2\) turns \((1+b)^2<K\) into \(1025^2\cdot 32<33\cdot 1024^2\), that is \(33620000<34603008\). Thus \(f(0,N)<0\).

At \(a=a_*\) and \(N=1\), the same clearing produces the numerator
$$
66561^2\cdot 32-33\bigl(2^{32}+961^2+4096\bigr)
$$
over the denominator \(2^{37}\). The integer \(66561\) is \(2^{16}+1025\), and \(2^{16}+1025\) is \((1+a_*+b)\,2^{16}\). The transcript evaluates the numerator as \(7202943>0\). Thus \(f(a_*,1)>0\), and \(f(a_*,N)>0\) for every \(N\ge 1\). The unique root satisfies \(0<a<a_*\), so \(r=a+b<1025/65536\), and comparison (1) is strict.

The endpoint used in the review also places a root in \((0,1/32)\) before the floor is imposed. At \(a=1/32\),
$$
\frac{(1+1/32)^2}{1+(1/32)^2+b^2}>K,
$$
because this is \(1/32>1/1024+1/1024^2\), and clearing \(2^{20}\) gives \(32768>1025\). For \(N\ge 1\) the denominator \(1+(1/32)^2+b^2/N\) is at most the denominator above, so the quotient at \(a=1/32\) is at least that large. The floor \(a<a_*\) is the comparison used for (1). It is stronger than that endpoint.

The inequality \(2r\le\eta(1+r^2)\) holds for this family. Indeed \(b^2/N\le b^2\), and \(b^2\le 2ab+b^2\) once \(a>0\), so \(A_1(2n,2n)=a^2+b^2/N\le(a+b)^2\). The cost is exactly \(\log K\), so
$$
e^\kappa=\frac{(1+r)^2}{1+A_1(2n,2n)}\ge\frac{(1+r)^2}{1+r^2},
$$
and rearranging gives \(2r\le\eta(1+r^2)\). That comparison is not (1). Comparison (1) is \(r\le\eta(1+\eta^2)/2\), which asks for a bound by \(\eta\) rather than by \(r\). The direct estimate \(r<1025/65536\) is the one used here.

At \((n,n)\) one has \(xy/d=1/2\), so
$$
A_1(n,n)=\sqrt a+\sqrt{Nb}.
$$
The definition \(N=1024 M^2\) gives \(Nb=M^2\), so the second square root equals \(M\). The transcript checks \(N/1024=M^2\) at \(M=1\), \(M=2\), \(M=80\), and \(M=1000000\). Those four values are samples of the definition. The identity for every integer \(M\ge 1\) is the definition itself. The first square root is positive, so \(A_1(n,n)>M\) and
$$
U(n,n)=-\log A_1(n,n)<-\log M.
$$
Let \(c\) and \(C\) be any real numbers. Choose an integer \(M>\exp(C-c)\). Then \(U(n,n)<c-C\). At the box \((n,n)\) the proposed area term equals \(c\), so
$$
U(n,n)<c\,\frac{n^2}{n^2}-C.
$$
The model meets every hypothesis of the oriented bound named in item 4, and \(\rho(n,n)>1\). Therefore no such pair \((c,C)\) satisfies \(U\ge c\,xy/n^2-C\) for every model of this \(\kappa\) and every integer pair \(x,y\ge n\).

Nothing in the family is true for \(SU(2)\) and false for \(U(1)\). The same formulas are ordinary traces for either group. The construction does not prove that a Wilson partition function has \(\rho>1\).

## Evidence

The three programs use the standard library only. Each was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. Each was run with `nice -n 19`, in one thread. The transcripts `ledger/evidence/YM-R114b/fractional_seed.txt`, `ledger/evidence/YM-R114b/trace_class.txt`, and `ledger/evidence/YM-R114b/sign_fixed.txt` end with `ALL CHECKS PASSED`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114b/fractional_seed.rs -o build/fractional_seed
nice -n 19 build/fractional_seed
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114b/trace_class.rs -o build/trace_class
nice -n 19 build/trace_class
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114b/sign_fixed.rs -o build/sign_fixed
nice -n 19 build/sign_fixed
```

## Not done, not checked

- The sharp numerator \(-\log r_*\). Item 4 is classified in Section 8. The number \(a\) is not given by a closed radical; its existence is the intermediate-value theorem.
- Hölder's inequality was not rewritten. The contraction (S) was not rebuilt. The Taylor certificate for \(v_0(1/19)>18/5\) was not recomputed. The certificate \(c(1/19)>356/100\) was not recomputed. The square of the exact third image \(\varphi^3(1/45)\) was not compared with \(44/2025\); the majorant \(838/100\) was.
- The programs `transverse.rs`, `november_gate.rs`, `november_lemma.rs`, `upper_gap.rs`, `weight_gap.rs`, and `area_extend.rs` were not rerun. The sample \(e^{200}\) in `area_extend.rs` is not an integer multiplicity. The fractions for \(\varphi^3\) in `trace_class.txt` are the fractions printed in Section 8 of YM-R114.
- The repaired transverse bound controls one side by a second cost. It is not an extension of Lemma 2 of YM-R112 off the dyadic grid, and it is not a bound on a general integer box. The limit state and the planes off the grid are not treated. The seed stays open.

## Questions for a reviewer

The repaired transverse bound compares \(F\) at transverse length \(\ell\) with the value at \(2L\) on the doubled box. The factor \(1/2\) in front of \(p_j(D_1X)\) is that comparison. The rearrangement of \(G(x)\) at lines 149–156 of YM-R114, including the sign of \(\log W\) when that logarithm is negative, is the step in the oriented bound most worth checking again. The reading that \(n<2tr\) excludes the branch \(A\le 1/\theta\) should be checked against the sentence in corollary (b) of YM-R114. In Section 8, the review's sentence that \(2r\le\eta(1+r^2)\) yields comparison (1) was not used. The certificate is \(r<1025/65536\). The number \(a\) is not exhibited in closed form.

## Self-review

The pair was tested against the current weight hypothesis before it was used as a counterexample. It fails that hypothesis, so it was not charged against the current Result. The comparisons \(h\le\kappa\), \(\eta<1/19\), \(2r<\eta\), and \(94/10<18315/800\) were not taken from the review's fractions alone: each is an integer check in the transcript. The bound \(\log 2<7/10\) is the Taylor comparison \(e^7>1024\), not a decimal. The contraction of \(A_0\) was not recomputed. Sections 2–4 of YM-R114 were then reread. The deletions use nonnegativity, log-convexity, (S), or the comparison lemma. The rearrangement of \(G(x)\) was expanded once and matched line 153. Hölder was not rewritten, and the Taylor certificate was not recomputed. No step distinguishes \(SU(2)\) from \(U(1)\).

The transverse classification was then checked against ordinary traces. The weight \(39/5\) was rejected before the surface at \(D=13/10\) was used. The factor \(\ell/L\) was tested on the four-power sum, where it fails, and the repaired bound was tested on that same pair, not only on a pair where the costs decrease. The model \(Z=1+2^{-V}\) was not used to choose the extra term. The gas parameter is \(u=1/2\), not the value \(3/10\) printed in YM-R114. The three fractions for \(\varphi\) were compared with the fractions displayed in Section 8 of YM-R114 and in Section 4 of the review; the digits agree. The identity \(p(c+f)=p(f)+c\) was checked on the multiplicities \(5\): the ratio of the exponentials is \(5\), not \(1\), so the earlier cancellation sentence in this note is false and the vacuum cost remains positive. The inequality \(2P(3)>3P(2)\) was kept in that direction. No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not discharged.

The sign family was then checked at one fixed cost. The inequality \(2r\le\eta(1+r^2)\) does not by itself give comparison (1), because (1) bounds \(r\) by a function of \(\eta\). The certificate used is \(f(a_*,1)>0\) together with the increase of \(f\) in \(N\), which forces \(r<1025/65536\). The four printed values of \(M\) are samples of \(N=1024 M^2\). They were not used as a substitute for that definition. The family in Section 6 of YM-R114 was not used, because its extra term at area \(4n^2\) depends on \(M\). No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not discharged.
