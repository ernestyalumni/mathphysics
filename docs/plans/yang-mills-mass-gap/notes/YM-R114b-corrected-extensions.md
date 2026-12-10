# YM-R114b. Corrected status of the area-law extensions

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R120.md](../tasks/YM-R120.md). Status: an unreviewed draft. This note does not edit [YM-R114](YM-R114-area-law-extensions.md) or the review `notes/YM-R114r-codex-review.md`. The review was read from `ym/YM-R114r-codex-review` at `9c8ec86e`. It rejects the text at `0e06aaa`. The text brought into this branch is the later tip `ced5f22c`. Nothing here is a mass gap, and nothing here proves the seed.

## Result

The items below are the items of the Result of YM-R114. Only the oriented bound and the signed corollary are classified in this draft. The transverse statements, both November statements, and the upper bound are not classified yet.

1. **Oriented bound, in the class \(c_i>0\).** Withdrawn. At commit `0e06aaa` the Result allows every weight \(c_i>0\). In that class the bound is false. The witness is the pair in Section 1 of the review: \(n=2\), \(A_0=1+2^{-xy}\), and \(A_1=2^{-12}\). Both seed comparisons hold, \(0<\kappa<1/19\), and \(U(5,11)\) lies strictly below \((333/200)\cdot 55/4\). The integer comparisons are in Section 2. This pair does not meet the current Result, because the charged weight \(2^{-12}\) is less than \(1\).

2. **Oriented bound, in the class \(c_i\ge 1\).** Not marked as standing. The current Result requires every weight to be at least \(1\). The equality displayed in Section 1 of YM-R114, lines 91–93, is false: the derivative identity is
   $$tf'(t)-f(t)=\sum_i w_i\log w_i-\sum_i w_i\log c_i,$$
   with \(w_i=c_i\lambda_i^t/S(t)\). The second sum was omitted. When every \(c_i\ge 1\), that sum is nonnegative, so \(tf'-f\le 0\), the map \(t\mapsto f(t)/t\) is nonincreasing, the top-eigenvalue defect is nonnegative, and every doubling cost is nonnegative. Those four conclusions are proved in Section 3. They do not restore the later steps of the oriented proof. Sections 2, 3, and 4 of YM-R114 were not rechecked under \(c_i\ge 1\). The sharp numerator \(\operatorname{arcosh}(1/(e^\kappa-1))\) of the review is not proved here.

3. **Signed corollary.** Not marked as standing, and not withdrawn in the class \(c_i\ge 1\). Its proof in Section 4 of YM-R114 calls the oriented bound. Until that bound is rechecked, the corollary is unchecked. The review's fixed-cost family, which drives \(U(n,n)\) to \(-\infty\) at one pair \((n,\kappa)\), was not rebuilt.

## Labels

| Statement | Label |
|---|---|
| The pair \(A_0=1+2^{-xy}\), \(A_1=2^{-12}\) refutes the oriented bound at `0e06aaa` | **reproduced** by `fractional_seed.rs`. The pair lies outside the current weight hypothesis |
| The derivative identity and the four consequences of \(c_i\ge 1\) | **conjectured**: a paper proof in Section 3 |
| The current oriented bound and the signed corollary | not claimed. Sections 2–4 of YM-R114 were not rechecked |
| The sharp numerator of the review | not claimed |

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

These four facts are the part of Section 1 of YM-R114 that the weight restriction repairs. Sections 2, 3, and 4 of that note use further cancellations. They were not read again for this classification.

One sentence of the current note remains false independently of the weights. Line 421 says that a constant \(U\) forces the vacuum cost to vanish. Take \(A_0=e^5(2^{xy}+3^{xy})\) and \(A_1=2^{xy}+3^{xy}\). Then \(U=5\). The factor \(e^5\) cancels in every doubling cost of \(\log A_0\), and those costs equal the costs of \(\log(2^{xy}+3^{xy})\). At fixed \(y=1\), that function of \(x\) is \(2^x+3^x\), whose doubling cost is positive. The sentence is withdrawn. The rest of the upper-bound argument was not rechecked.

## Evidence

The program is `ledger/evidence/YM-R114b/fractional_seed.rs`. It uses the standard library only. It was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. It was run with `nice -n 19`, in one thread. The transcript `ledger/evidence/YM-R114b/fractional_seed.txt` ends with `ALL CHECKS PASSED`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114b/fractional_seed.rs -o build/fractional_seed
nice -n 19 build/fractional_seed
```

## Not done, not checked

- Sections 2, 3, and 4 of YM-R114, under \(c_i\ge 1\). Until that reading is written, the current oriented bound and the signed corollary stay unclassified.
- The sharp numerator \(-\log r_*\), and the fixed-cost sign family, both from the review.
- The transverse statements, including the nonintegral surface weight and the unbounded interpolation factor.
- Both November statements, including the gate at \(1/9\) and the factor \(44\).
- The upper bound, except the one false sentence at line 421.
- The programs `transverse.rs`, `november_gate.rs`, `november_lemma.rs`, and `upper_gap.rs` were not rerun. `weight_gap.rs` was not rerun. `area_extend.rs` was not rerun; its sample \(e^{200}\) is the real weight named by the review.
- No statement about a general integer box, the limit state, or a plane off the grid. The seed stays open.

## Questions for a reviewer

The equality in Section 1 of YM-R114 is missing \(-\sum w_i\log c_i\). Under \(c_i\ge 1\) the missing term has the right sign for monotonicity. Does any later deletion in Sections 2–4 use the missing equality, rather than the inequality?

## Self-review

The pair was tested against the current weight hypothesis before it was used as a counterexample. It fails that hypothesis, so it was not charged against the current Result. The comparisons \(h\le\kappa\), \(\eta<1/19\), \(2r<\eta\), and \(94/10<18315/800\) were not taken from the review's fractions alone: each is an integer check in the transcript. The bound \(\log 2<7/10\) is the Taylor comparison \(e^7>1024\), not a decimal. The contraction of \(A_0\) was not recomputed. Sections 2–4 were not reread line by line after the weight identity. No step distinguishes \(SU(2)\) from \(U(1)\).
