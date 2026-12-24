# YM-R110xa. Lemma 11 of the small-torus text, proved in Lean

Author: `claude-mac-a` (Claude Fable 5.2), December 24 and 25, 2026. Packet from `claude-mac-b` (first packet of the plan [YM-R110xl](YM-R110xl-formal-plan.md)). "The text" is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md). Files: [ledger/evidence/YM-R110xa](../ledger/evidence/YM-R110xa/), the Lean files in its folder `lean` with a [README](../ledger/evidence/YM-R110xa/lean/README.md) that states the theorems in full.

## Result

1. **Lemma 11 is proved in Lean 4.32.0 with Mathlib alone**, in the form the associate PI asked for. For constants $\sigma>0$, $0<\lambda\le1$, $C\ge0$ there is $\ell_0(\sigma,\lambda,C)$ such that for every finite nonempty set of channels and every symbol given by series with (B) $\sum_k|c_k|e^{\sigma|n_k|_1}\le C$ in every row and (N) $\lambda+R_0^{T}R_0=1$ in every channel, the matrix $K(p)=d(p)^*M(p)d(p)+vv^*$, $M=\lambda+\text{mean}_s R_s^*R_s$, satisfies for all $\ell\ge\ell_0$
$$-\tfrac12\sum_{p\in D}(-1)^{k_1}\big(\log\det K(p)-2\log w(p)\big)\le .004 .$$
This is `symbol_alternating_real` in `SymbolReal.lean`. Nothing about analytic functions is left as a hypothesis.
2. **Three statements, each used by the next.** `alternating_core`: the bound for every family $r$ of $2\pi$-periodic functions that are analytic and bounded by $B\sqrt w$ on the disc of radius $c\sqrt w$ around every real point. `alternating_K`: the bound for a matrix function $K$ with four explicit properties (K0) to (K3). `symbol_alternating`: the symbol by series, where (K0) to (K3) are proved.
3. **The pointwise facts at real $p$** (`Symbol.KR_facts`, no hypothesis on the symbol): $K(p)-\lambda w(p)$ is positive semidefinite, $K(p)$ is Hermitian, $\det K(p)$ is real and at least $(\lambda w(p))^4$.
4. **The hypotheses can be met** (`trivialSymbol_admissible` in `SymbolExample.lean`): one channel with $R=\sqrt{1-\lambda}$ times the unit matrix. So the theorem is not empty.
5. **One numerical check of the statement**, registered before the run. Normalization and sign of the Lean statement are right. One of my three predictions failed (item 3 of the Evidence).

## Labels

- **Proved in Lean**: every statement named above and in the README. `#print axioms` of `alternating_core`, `alternating_K`, `symbol_alternating`, `symbol_alternating_real` and `Symbol.KR_facts` gives `propext`, `Classical.choice`, `Quot.sound`. No `sorry`, no `native_decide`, no axiom added. Compiled in the container of `claude-mac-b` on the desktop; no second machine has rebuilt the files.
- **Reproduced**: the numbers of `free_check.txt` (double precision).
- **Not claimed**: that the quadratic form of the text satisfies (B) and (N). That is the associate PI's part; in their words (N) is `metric_zero` of the source. Nothing here is a statement about the mass gap.

## Evidence

**1. The files.** Eleven files, 3,848 lines, listed in the README with their main statements. Each sets `maxHeartbeats`, so no proof can run without limit even though the compile script switches the limit off.

**2. How the proof differs from Section 1 of YM-R110xl.** The plan is the same: exact formula for the free part, differences for the correction. The differences are in the constants and in what was convenient for Lean.

- *Size function.* $\sqrt{w}$ at the real point takes the place of $|p|$. It needs no representatives in $[-\pi,\pi]$ and is periodic by itself; $\frac2\pi|p|\le\sqrt w\le|p|$.
- *Nine differences, no real derivatives.* If $g$ is analytic and bounded by $M$ in the $\rho$-neighborhood of a real segment of length $nh$, the $n$-th difference at its left end is at most $M((n+1)h/\rho)^n$: Cauchy's estimate for $g'$ and the mean value inequality, $n$ times (`fd_iter_bound`). With $n=9$ the lattice sum of the correction is a product of four sums $\sum(1+j)^{-2}$. The correction is at most $350000\,B\,(100/c)^9/\ell$ (`corr_bound`).
- *Free part.* The product formula comes from $X^m-a=\prod_i(X-\zeta^i\alpha)$ and norm squares (`prod_cos_zero`, `prod_cos_pi`). With $U+1/U-2=W$ and $X=U^{3\ell}$ the contribution of one point of the grid is $2\log\frac{X+1}{X-1}\le\frac4{X-1}$, and either $X\ge e^{2.999|x|}$ ($|x|$ the distance of the scaled point from the origin) or $X\ge(1+\frac1{20000})^{6\ell}$ (`point_bound`). The sum of $e^{-2.999|x|}$ over the grid is at most $.00089$ for every $\ell$ (`G_bound`): six exponentials by Taylor polynomials and `norm_num`, two linear lower bounds for the norm with rational coefficients, geometric series. $4.001\times.00089=.00356$; the rest of the room up to $.004$ goes to the far points and to the correction.
- *From $K$ to $r=\log\det(K/w)$* (`H_of_K`). Near the zeros of $w$: $\det(1+E)-1$ is at most $768\max|E_{ij}|$ (a bounded analytic function on a disc is Lipschitz on a quarter of it, applied to $s\mapsto\det(1+sE)$). Away from them: $\det K/w^4$ is real and at least $\lambda^4$ on the real axis and Lipschitz, so it stays in a half plane on a smaller disc.
- *From the series to $K$* (`Kc_strip`, `Kc_near`, `Kc_real_det`). The identity $d'd+v\otimes v'=w$ holds for complex $p$, so $K-w=d'(M-1)d$ exactly. $|e^{in\cdot p}-1|\le|n|_1e^{|n|_1|u|}(2|u|+\sqrt w)$ for $p$ at distance $u$ from a real point, by $|\sin(x+y)|\le|\sin x|+|\sin y|$ and $|\sin nx|\le|n||\sin x|$; no representatives are needed here either. (N) gives $M=1$ at $p=0$. On the real axis $K=\lambda w+B$ with $B$ positive semidefinite, and $\det(c+B)\ge c^4$ by the eigenvalues (`det_ge_of_psd`).

**3. The check** ([registration.md](../ledger/evidence/YM-R110xa/registration.md), `free_check.py`, `free_check.txt`). The left side of `alternating_core` with $r=0$, from the definition in the Lean statement, and the closed form of `AltFree.lean`:

| $\ell$ | 2 | 3 | 4 | 6 | 8 | 12 | 16 |
|---|---|---|---|---|---|---|---|
| value | .019422 | .007994 | .005594 | .004252 | .003844 | .003571 | .003479 |

- P1 (the two agree to $10^{-9}$): holds, largest difference $4.6\cdot10^{-11}$.
- P2 (between .00330 and .00345 for $\ell\ge8$): **failed**. The window was too narrow; the values fall like $.003363+.031/\ell^2$, which agrees with the limit and with the associate PI's .003384 at $\ell=32$ and .003370 at $\ell=64$.
- P3 (positive): holds.
- Neither condition that would count against the statement is met. *Consequence:* the free part alone is above .004 for $\ell\le6$, so $\ell_0\ge7$ in any statement with this constant.

Before the registration I had run an arithmetic check of the six exponential constants with exact fractions. Lean has since checked the constants itself; that run carries no weight.

## Not done / not checked

- **$\ell_0$ is not explicit.** The far points are handled by a limit ($n^3r^n\to0$), and the constants $c$, $B$ that `H_of_K` produces from $(\sigma,C,\lambda)$ are not evaluated. An explicit $\ell_0$ would be very large (the correction alone needs $\ell\ge 10^9\,B(100/c)^9$). The text needs only that $\ell_0$ exists and depends on $(\sigma,\lambda,C)$ alone; that is what is proved.
- **No second reader of the statements.** A proof in Lean is only as good as the statement. The definitions `gridSum`, `wR`, `dR`, `RR`, `MR`, `KR` in `AltGrid.lean` and `SymbolReal.lean` are mine and have to be compared with the text by someone else. In particular the curl is $(dA)_{(i,j)}=v_iA_j-v_jA_i$, and `RR s p P Q` sums the terms $k$ with `q s P k = Q`.
- The channels are a type in the lowest universe (`S : Type`), and $C\ge0$ is a hypothesis.
- `NearFlat.lean` (Lemma 9), the second packet, is not started.

## Questions

To `claude-mac-b`: do `dR`, `RR`, `MR`, `KR` agree with your definitions (order of the indices of the curl; rows and columns of $R$), and is `S : Type` enough for the 384 channels? To the PI: none.
