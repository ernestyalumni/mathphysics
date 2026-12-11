# YM-R114. Off the ratio-two rectangles, the tube bound keeps an area term

> **Status after review (notice added by the coordinating session on December 11, 2026; the text below is unchanged).** This draft was **rejected as stated** by the review [YM-R114r](YM-R114r-codex-review.md): its oriented bound is false in the class in which it is stated (sums with arbitrary positive spectral weights); for genuine traces it holds, with a sharper constant proved in the review. Its author's item-by-item corrections are [YM-R114b](YM-R114b-corrected-extensions.md), not yet reviewed. Read those two notes before relying on anything here.

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R114.md](../tasks/YM-R114.md). Status: an unreviewed draft. Question 1 is answered below. Question 2 is answered for monotonicity and for sub-multiplicativity; the comparison that would extend Lemma 2 of YM-R112 off the dyadic transverse grid is stated and not proved. Question 3 is answered in two parts. The proof of that lemma which uses only the contraction (S) does not close at threshold $1/45$. The same shape does close if one adds the wider terminal estimate (W) from `wide_box_short_recurrence`, with factor $44$ and threshold $1/45$ kept separate from factor $40$ and threshold $1/80$. Question 4 is answered in the negative: under the hypotheses of the oriented bound, no constants $c'$ and $C'$ satisfy $U\le c'\,xy/n^2+C'$ for every model and every integer pair $x\ge n$, $y\ge 2n$. Nothing here discharges the Wilson seed, and nothing here is a mass gap. Each bound is conditional on the cost hypothesis stated with it.

## Result

Let $n\ge 1$ be an integer. The transverse sides are fixed, and the two functions below depend only on the two large sides. Let $A_0$ and $A_1$ be positive and symmetric in those two sides. In each of the two sides, each of $A_0$ and $A_1$ is a finite sum $\sum_i c_i\lambda_i^{t}$ with weights $c_i\ge 1$ and eigenvalues $\lambda_i\ge 0$. The lower bound on the weights is a hypothesis. A single weight $1/2$ makes the vacuum defect negative and the doubling cost negative, and the comparison below does not apply to it. Write $F_e=\log A_e$, $U=F_0-F_1$, $\rho=A_1/A_0$, and
$$
p_1(F;s,t)=2F(s,t)-F(2s,t),\qquad p_2(F;s,t)=2F(s,t)-F(s,2t).
$$
Assume the vacuum sector $F_0$ satisfies the contraction in `TwoDir`: if a doubling cost is at most $1/9$, the cost of doubling that same side once more is at most $(29/50)$ times the square of the cost. Let
$$
\kappa=2\log(A_0+A_1)(n,2n)-\log(A_0+A_1)(2n,2n),
$$
and write $\kappa^{(0)}=p_1(F_0;n,2n)$. Assume $0<\kappa\le 1/19$, together with the two comparisons at the single box $(n,2n)$:
\begin{align}
U(n,2n)&\ge v_0(\kappa)=\log\frac{2}{y}-\log(1+y^2),& y&=e^{\kappa}-1, \tag{1}\\
\kappa^{(0)}&\le\kappa. \tag{2}
\end{align}
Define
$$
\alpha(\kappa)=v_0(\kappa)-5\kappa-\frac{29}{25}\kappa^2.
$$
The function $\alpha$ is strictly decreasing on $(0,1/19]$, and $\alpha(1/19)>333/100$.

**Oriented bound.** For all integers $x\ge n$ and $y\ge 2n$,
$$
U(x,y)\ge\frac{\alpha(\kappa)}{2n^2}\,xy.
$$
The same lower bound holds for all integers $x\ge 2n$ and $y\ge n$, by symmetry. In particular, with constants that depend only on the threshold $1/19$,
$$
U(x,y)\ge\frac{333}{200}\,\frac{xy}{n^2}
$$
on each of those two regions. This does not assume $\rho<1$ except insofar as (1) and (2) already use the seed box.

**Bound on the whole quadrant, with a sign.** If in addition $0<\rho<1$ at every pair of integers $\ge n$, then for all integers $x,y\ge n$
$$
U(x,y)\ge\frac{\alpha(\kappa)}{2n^2}\,xy-2\alpha(\kappa),
$$
and also
$$
U(x,y)\ge\frac{333}{200}\,\frac{xy}{n^2}-\frac{333}{50}.
$$
So the answer to the shape asked in the packet is yes: $c\,x_1x_2/n^2-C$, with $c=333/200$ and $C=333/50$. Both constants depend only on the threshold $1/19$. They are not claimed to be the best constants the hypotheses allow. On the rectangles $(2^mn,2^{m+1}n)$ the kernel-checked bound of YM-R107b remains stronger: its coefficient is $c(\kappa)/(2n^2)$ with $c(\kappa)=v_0(\kappa)-(17/25)\kappa>\alpha(\kappa)$.

**The sign is necessary for any additive constant.** Without $\rho<1$ at every box, no finite $C$, even one allowed to depend on $\kappa$ and on $n$, satisfies $U\ge c\,xy/n^2-C$ for all integers $x,y\ge n$ and all models obeying the hypotheses of the oriented bound. The family is in Section 6. One member is tested in the program: $U(2,2)=-76$, while the subtracted expression there is about $-5.73$.

In the periodic $SU(2)$ Wilson theory, at fixed transverse sides, Step 1 of Theorem 1 of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) produces (1) and (2) from $0<\rho<1$ at $(n,2n)$ and from $\kappa\le 1/19$. The trace representation and the permutation symmetry are the source-claims already used there. This note does not prove $\kappa\le 1/19$. The threshold $1/19$ is not $1/80$, not $1/45$, and not $1/7480$.

**Transverse sides.** Let $F$ be positive on positive integer 4-tuples, invariant under every permutation of the four sides, and, in each side, a finite sum of real exponentials with positive weights. In that class the cost $p_1$ is neither nondecreasing nor nonincreasing in a transverse side, and it is not sub-multiplicative in a transverse side in the sense $p_1(x_1,x_2,2\ell,x_4)\le p_1(x_1,x_2,\ell,x_4)^2$. The gas of YM-R112 is strictly increasing and linear, and it fails the square bound whenever the cost is positive and less than $2$. The surface-term model of YM-R112 decreases on the pair of boxes named in Section 7. No smaller factor than $\ell/L$ is uniform in the class, because the gas saturates it. Whether $p_1(n,2n,\ell,d)\le(\ell/L)\,p_1(n,2n,L,d)$ for $L=2^at\le\ell<2L$ is not decided.

**November gate, under (S) alone.** Lemma 2 of YM-R112 is not a consequence of replacing $1/80$ by $1/45$ and $40$ by $44$ inside the written proof. That proof enlarges three sides by $\varphi(E)=2E+(29/50)E^2$ and then uses (S), which needs the cost to be at most $1/9$. At $E=1/80$ the third image is at most $1/9$ and $(29/50)$ of its square is at most $40E^2$. At $E=1/45$ the third image is greater than $1/9$, so (S) does not apply. Section 8 records the fractions.

**November form, conditional on the seed, with one further hypothesis.** Let $F$ satisfy (T), (P), (M), and (S) as in Section 1 of YM-R112, and also (W): if a doubling cost is at most $3/16$, the cost of doubling that same side once more is at most $(5/8)$ times its square. Suppose $\kappa(t)\le\kappa_0\le 1/45$ and put $\theta=44\kappa_0$. Let $\ell_3,\ell_4$ be dyadic multiples of $t$, each at least $2t$. For $k\ge 0$ and $n=2^kt$ put $d_j(n)=\min(2n,\ell_j)$. Then
$$
p_1\big(n,2n,d_3(n),d_4(n)\big)\le\varepsilon_k:=\frac{\theta^{2^k}}{44},
$$
and
$$
p_1(n,2n,\ell_3,\ell_4)\le\max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\,\varepsilon_k.
$$
(W) does not follow from (S). The factor $44$ is not the factor $40$, and $1/45$ is not $1/80$ and not $1/19$. If in addition $2t\le\ell_3,\ell_4\le\Lambda$ and $\theta^{2^k}\le 2\cdot 4^kt^2/\Lambda^2$, the right-hand side is strictly less than $1/22$. Since $1/22\le 1/19$, this cost meets the numerical hypothesis of Theorems 1 and 2 of YM-R107b. In the periodic $SU(2)$ Wilson theory, the remaining hypotheses of those theorems are the ones already stated there; this note does not remove any of them. When they hold and $0<z\le 1/19$, the coefficient of the area is greater than $178/(100\,n^2)$. Section 10 is the proof. This does not prove the seed, and it is not a mass gap.

**No upper bound of the same shape.** Let $n\ge 1$. Suppose $A_0$ and $A_1$ satisfy the hypotheses of the oriented bound: they are positive and symmetric, each is a finite sum of real exponentials with weights at least $1$ and nonnegative eigenvalues in each of the two sides, $F_0$ obeys the contraction (S), $0<\kappa\le 1/19$, and comparisons (1) and (2) hold at the single box $(n,2n)$. There are no real constants $c'$ and $C'$, even if both may depend on $n$ but not on the model, such that
$$
U(x,y)\le c'\,\frac{xy}{n^2}+C'
$$
for every such model and every integer pair $x\ge n$, $y\ge 2n$. The witness is $A_0=1$ and $A_1=\exp\big(-\delta\, st/(2n^2)\big)$ with real $\delta\ge 4$. Section 11 checks that this witness meets those hypotheses, including (1) for every $\delta>0$ and (2) because $\kappa^{(0)}=0$. Then $U(n,2n)=\delta$ and $\kappa=\pi(\delta)<1/19$, while $\delta$ may exceed $2c'+C'$. A constant value of $U$ is not this witness. The lower bound of the oriented theorem is not reversed. A coefficient allowed to depend on $\kappa$ is not ruled out.

## Labels

| Statement | Label |
|---|---|
| `YMR107.square_cost_le`, `YMR107.area_law_at`, and the identity for $p_1(n,4n)$ in `TwoDirectionAt.lean` | **kernel-checked** in that file (not rebuilt here) |
| Comparisons (1) and (2) for the Wilson theory | as in Theorem 1 of YM-R107b: a paper argument from the trace bound $b_e\le a_e^2$ and from $0<\rho<1$ at the seed box |
| The oriented bound, the bound on the whole quadrant, the monotonicity of $\alpha$, and the multiplicity family | **conjectured**: a paper proof |
| $\alpha(1/19)>333/100$ | **reproduced** by the integer certificate in `ledger/evidence/YM-R114/area_extend.rs` |
| The two positive models and the one negative model | **reproduced** on the boxes named in the output; the contraction was sampled on those boxes, not proved for every side |
| The gas identity $p_1=x_2 x_3 x_4\,\pi(x_1)$, and the failure of monotonicity and of sub-multiplicativity | **conjectured** for the identity (a paper expansion); the numerical values on the named boxes are **reproduced** |
| The comparison $p_1(\ell)\le(\ell/L)p_1(L)$ off the dyadic grid | not decided |
| The three-enlargement gate of Lemma 2 fails at $1/45$ if one uses only (S) | **reproduced** by exact fractions in `november_gate.rs` |
| Lemma 2 and Corollary 4 at threshold $1/45$ with factor $44$, assuming (W) as well as (T), (P), (M), and (S) | **conjectured**: a paper proof |
| The majorants $2013/1000$, $408/100$, $838/100$, the comparisons with $1/9$ and $3/16$, $(5/8)(838/100)^2\le 44$, $\varphi^3(1/45)\le 3/16$, $c(1/19)>356/100$, and $c(z)\ge\log(1/z)$ on $(0,1/19]$ | **reproduced** by exact fractions in `november_lemma.rs` |
| (W) for a transfer spectrum | read in `CollisionSeed.lean`, `doubling_cost_three_sixteenths`; not recompiled |
| The same two lemmas with (S) alone, or with $44$ written in place of $40$ | not proved |
| No constants $c',C'$, independent of the model, give $U\le c'xy/n^2+C'$ for every model obeying the oriented hypotheses | **conjectured**: a paper proof; $\pi(4)<1/19$ and the cubic coefficients are **reproduced** in `upper_gap.rs` |
| The Wilson seed, a mass gap, confinement | not addressed (open) |

## 1. Spectral comparisons

Let $S(t)=\sum_i c_i\lambda_i^t$ with $c_i>0$, $\lambda_i\ge 0$, and $0<S(t)<\infty$, and let $f=\log S$. Write $p_i(t)=c_i\lambda_i^t/S(t)$, so $0<p_i(t)\le 1$ and $\sum_i p_i(t)=1$. Then
$$
tf'(t)-f(t)=\sum_i p_i(t)\log p_i(t)\le 0,
$$
because each $\log p_i(t)\le 0$. Hence $t\mapsto f(t)/t$ is nonincreasing on $[1,\infty)$. Equivalently, for integers $x\ge L\ge 1$,
$$
\log S(x)\le\frac{x}{L}\log S(L),
$$
and for integers $1\le x\le L$,
$$
\log S(x)\ge\frac{x}{L}\log S(L).
$$
Neither step requires the logarithm to be negative.

Let $\lambda_{\max}$ be the largest eigenvalue that carries a positive weight, and let $\delta(t)=f(t)-t\log\lambda_{\max}$. If that weight is at least $1$, then $S(t)\ge\lambda_{\max}^t$ and $\delta(t)\ge 0$. A single term of weight $1/2$ and eigenvalue $1$ has $S(t)=1/2<\lambda_{\max}^t$, so $\delta(t)=\log(1/2)<0$, and $S(t)^2=1/4<1/2=S(2t)$, so the doubling cost equals $\log(1/2)$. Also $\delta'(t)=f'(t)-\log\lambda_{\max}\le 0$, so $\delta$ is nonincreasing whether or not it is positive. The doubling cost of $f$ is $p(t)=2f(t)-f(2t)=2\delta(t)-\delta(2t)\ge\delta(t)$. At equal sides, $U\ge U-\delta$ is the inequality $\delta\ge 0$.

**Comparison lemma.** Fix the other side. For $s\ge s_0\ge 1$,
$$
U(s)\ge\frac{s}{s_0}\bigl(U(s_0)-\delta_0(s_0)\bigr)\ge\frac{s}{s_0}\bigl(U(s_0)-p^{(0)}(s_0)\bigr).
$$
The first step is $f_0(s)\ge s\log\lambda_{\max}^{(0)}=(s/s_0)(f_0(s_0)-\delta_0(s_0))$ and $f_1(s)\le(s/s_0)f_1(s_0)$. The second step is $\delta_0(s_0)\le p^{(0)}(s_0)$.

**Monotonicity (M).** The same representation gives $p(2t)\le p(t)$. Indeed $2t=(2/3)t+(1/3)4t$, so log-convexity of $f$ yields $2f(2t)-f(4t)\le 2f(t)-f(2t)$. This is the argument recorded at line 48 of [YM-R112](YM-R112-seed-area-law-all-sides.md). Iterating, $p(2^a t)\le p(t)$.

Nonnegativity of a doubling cost is the inequality $(\sum_i c_i\lambda_i^t)^2\ge\sum_i c_i\lambda_i^{2t}$ when every weight is at least $1$, and it is the hypothesis `nonneg1`/`nonneg2` of `TwoDir` in general. The contraction (S) is not a consequence of an arbitrary spectrum. A gas with a small prefactor can have a cost below $1/9$ whose double is larger than $(29/50)$ times the square. The Result therefore keeps (S) as a hypothesis on $F_0$. It is the field `doubling1`/`doubling2` of `TwoDir` in `ledger/evidence/YM-R107/TwoDirectionAt.lean`, lines 42–47.

## 2. The vacuum cost up to height $4n$

Symmetry of $F_0$ and (S) are exactly the input of `YMR107.square_cost_le` (lines 86–92 of the same file). Since $\kappa^{(0)}\le\kappa\le 1/19\le 1/9$,
$$
p_2(F_0;2n,2n)\le\frac{29}{50}\bigl(\kappa^{(0)}\bigr)^2\le\frac{29}{50}\kappa^2.
$$
The file also records the identity, at lines 105–108,
$$
p_1(F_0;n,4n)=2\kappa^{(0)}-2p_2(F_0;n,2n)+p_2(F_0;2n,2n).
$$
Every weight is at least $1$, so both costs are nonnegative, and therefore
\begin{align*}
p_1(F_0;n,4n)&\le 2\kappa+\frac{29}{50}\kappa^2=:B,\\
p_2(F_0;n,2n)&\le\kappa+\frac{29}{100}\kappa^2=:r_0.
\end{align*}
By (M) in the first side, at fixed second side $4n$,
$$
p_1(F_0;2^an,4n)\le p_1(F_0;n,4n)\le B.
$$

The exchange identity $p_2(2s,2n)=2p_2(s,2n)-2p_1(s,2n)+p_1(s,4n)$ is an expansion of both sides into values of $F_0$. Dropping the nonnegative term $2p_1(s,2n)$ gives $p_2(2s,2n)\le 2p_2(s,2n)+p_1(s,4n)$. Along $s=2^an$,
$$
p_2(F_0;2^{a+1}n,2n)\le 2\,p_2(F_0;2^an,2n)+B.
$$
Hence $r_a:=p_2(F_0;2^an,2n)$ satisfies $r_a\le 2^a r_0+B(2^a-1)\le(L/n)(r_0+B)$ with $L=2^an$. The sum of the two majorants is
$$
r_0+B\le 3\kappa+\frac{87}{100}\kappa^2.
$$

## 3. Filling every integer side

Take an integer $x\ge n$ and choose $a$ so that $L=2^an\le x<2L$. Let $Z(s)=A_0(s,2n)$ and $W(s)=A_0(s,4n)$. Section 1 gives $\log Z(x)\le(x/L)\log Z(L)$ and $\log W(x)\ge(x/(2L))\log W(2L)$. Therefore
\begin{align*}
G(x):=p_2(F_0;x,2n)
&=2\log Z(x)-\log W(x)\\
&\le\frac{x}{L}G(L)+\frac{x}{2L}\,p_1(F_0;L,4n).
\end{align*}
The second form is the rearrangement $2\log Z(L)-(1/2)\log W(2L)=G(L)+(1/2)p_1(F_0;L,4n)$. Insert $G(L)\le(L/n)(r_0+B)$ and $p_1(F_0;L,4n)\le B$. Since $L\ge n$ and $B\ge 0$,
$$
G(x)\le\frac{x}{n}\Bigl(r_0+\frac{3}{2}B\Bigr).
$$
The combination of the majorants is
$$
r_0+\frac{3}{2}B\le 4\kappa+\frac{29}{25}\kappa^2.
$$
(The arithmetic: $(3/2)B=3\kappa+(87/100)\kappa^2$, and $29/100+87/100=116/100=29/25$.)

Apply the comparison lemma in the first side, at second side $2n$, with $s_0=n$. Comparisons (1) and (2) give
$$
U(x,2n)\ge\frac{x}{n}\bigl(U(n,2n)-\kappa^{(0)}\bigr)\ge\frac{x}{n}\bigl(v_0(\kappa)-\kappa\bigr).
$$
Subtract the bound on $G(x)$:
$$
U(x,2n)-G(x)\ge\frac{x}{n}\alpha(\kappa),\qquad\alpha(\kappa)=v_0(\kappa)-5\kappa-\frac{29}{25}\kappa^2.
$$
Apply the comparison lemma in the second side, at first side $x$, with $s_0=2n$. For every integer $y\ge 2n$,
$$
U(x,y)\ge\frac{y}{2n}\bigl(U(x,2n)-p_2(F_0;x,2n)\bigr)\ge\frac{\alpha(\kappa)}{2n^2}\,xy.
$$
Symmetry of $U$ exchanges the two sides. This is the oriented bound.

The coefficient is strictly weaker than that of Theorem 1(a) of YM-R107b on the rectangles where both apply. There $U(2^mn,2^{m+1}n)\ge 4^m c(\kappa)$ with $c(\kappa)=v_0(\kappa)-(17/25)\kappa$, and $4^m=xy/(2n^2)$ on that rectangle, so the older coefficient is $c(\kappa)/(2n^2)$. The gap of the constants is
$$
c(\kappa)-\alpha(\kappa)=\frac{108}{25}\kappa+\frac{29}{25}\kappa^2>0.
$$
The extension does not improve `YMR107.area_law_at`.

## 4. The constant $\alpha(1/19)$ and the shape with an additive term

Differentiate $v_0$. With $y=e^{\kappa}-1$ one has $dy/d\kappa=y+1$ and
$$
\frac{dv_0}{d\kappa}=-(y+1)\left(\frac{1}{y}+\frac{2y}{1+y^2}\right).
$$
For $\kappa>0$ the factor $(y+1)/y$ is greater than $1$ and the second summand is positive, so $dv_0/d\kappa<-1$. The correction $5\kappa+(29/25)\kappa^2$ has positive derivative. Thus $\alpha$ is strictly decreasing on $(0,1/19]$, and its smallest value on that interval is $\alpha(1/19)$.

The integer certificate proves $\alpha(1/19)>333/100$. It produces an upper bound of $e^{1/19}$ from twelve Taylor terms plus the remainder $t/(N+1-t)$ times the last term, and likewise an upper bound of $e^{18/5}$ from forty terms. Those bounds give $e^{1/19}-1\le 541/10000$. With $y$ at most that value,
$$
\frac{541}{10000}\left(1+\left(\frac{541}{10000}\right)^2\right)e^{18/5}<2,
$$
so $v_0(1/19)>18/5$. The loss at $\kappa=1/19$ is exactly
$$
\frac{5}{19}+\frac{29}{25}\cdot\frac{1}{19^2}=\frac{9616}{36100},
$$
and
$$
\frac{18}{5}-\frac{9616}{36100}=\frac{601720}{180500}>\frac{333}{100}.
$$
The program prints each of these fractions. The comparisons of large numerators are made after shrinking each fraction to a $60$-bit upper bound, which can only increase an upper bound. A comparison that still holds is therefore valid. The run printed `certificate: alpha(1/19) > 333/100` and `ALL CHECKS PASSED`.

Consequently $\alpha(\kappa)>333/100$ throughout $(0,1/19]$, and the oriented bound implies
$$
U\ge\frac{333}{200}\,\frac{xy}{n^2}
$$
on each of the two regions.

Now assume $0<\rho<1$ at every pair of integers $\ge n$, so $U>0$ there. If $y\ge 2n$ and $x\ge n$, or if $x\ge 2n$ and $y\ge n$, the oriented bound is at least as large as the same expression minus $2\alpha(\kappa)$. If instead $n\le x,y\le 2n-1$, then $xy\le(2n-1)^2<4n^2$, so
$$
\frac{\alpha(\kappa)}{2n^2}\,xy-2\alpha(\kappa)<0<U.
$$
The same splitting with $333/100$ in place of $\alpha(\kappa)$ gives the uniform constants $333/200$ and $333/50$, because $4\cdot(333/200)=333/50$ and the inequality $xy<4n^2$ is strict. The additive constant $2\alpha(\kappa)$ is an artifact of using only $U>0$ inside that square. It is the smallest multiple of $\alpha(\kappa)$ for which this splitting is uniform in $n$: the ratio $(2n)^2/n^2$ equals $4$, and $4\cdot(\alpha/2)=2\alpha$. A smaller absolute constant would need a positive lower bound on $U$ inside the square, which the hypotheses do not give.

## 5. Two models that were not used to choose the coefficients

The coefficients $5$ and $29/25$ were fixed by the majorants $B$ and $r_0$ before either model was evaluated. Both models are finite sums of real exponentials of the product of the sides, hence traces in each side, and both are symmetric. The program samples symmetry, nonnegative costs, and (S) on every pair of sides from $1$ through $4n$, then applies the oriented bound only if $0<\kappa\le 1/19$, $\kappa^{(0)}\le\kappa$, and $U(n,2n)\ge v_0(\kappa)$.

The first model is $F_0=st$ and $F_1=(1/2)st$, with $n=2$. Every doubling cost vanishes, so (S) holds for every side. The output is $\kappa=0.035964$, $\kappa^{(0)}=0$, $U(2,4)=4$, and $v_0(\kappa)=3.998995$. The worst gap of the oriented bound on $x\in[2,8]$ and $y\in[4,8]$ is $0.182327$, at $(2,4)$.

The second model is the gas of YM-R112 with prefactor $1$ and parameter $u=1/20$, plus area coefficients $1/2$ and $-3/2$:
$$
F=\bigl(s\log(1+u^t)+t\log(1+u^s)\bigr)+\gamma st.
$$
For each fixed integer side the binomial theorem writes this as a trace of powers. The output is $\kappa=\kappa^{(0)}=0.019950$, $U(2,4)=16$, and $v_0(\kappa)=4.597262$. The worst gap on the same range of boxes is $11.502951$, at $(2,4)$. The contraction was sampled on sides at most $8$, which is the range in which the bound was tested. That sample is not a proof of (S) for every larger side.

A pure Gaussian field and the two-dimensional $\mathbb Z_2$ gauge theory were not run for this question.

## 6. Why the sign cannot be dropped

Fix $n=2$, $\sigma=1$, and $\varepsilon=1/2$. For a real weight, or for an integer multiplicity $N$ with $\lvert\log N-200\rvert$ negligible at the scale of the margins below, set $\log N=200$, $M=80$, and $\gamma n^2=M+40=120$, so $\gamma=30$. Define
$$
A_0=\exp(\sigma st),\qquad A_1=\exp((\sigma-\varepsilon)st)+\exp(\log N-\gamma st).
$$
Then $F_0$ has every doubling cost equal to $0$, so `TwoDir` holds for $F_0$ on every box. Both functions are symmetric traces, the second one with weights $1$ and $N$ (or the real weight $e^{200}$ evaluated by the program). The anchor identity
$$
\log N-\gamma\cdot(2n^2)=-40
$$
holds for this choice, and it is unchanged if $M$ and $\log N$ are increased together so that $\gamma n^2=M+40$ remains the relation. Thus $U(n,2n)$ does not depend on $M$. At area $n^2$ the same relation gives an extra term $e^{M}$, and
$$
U(n,n)=\sigma n^2-\log\bigl(e^{(\sigma-\varepsilon)n^2}+e^{M}\bigr)\le 4-M.
$$
At area $4n^2$ the extra term is $\exp(-2M-136)$. For every $M\ge 80$ it is at most $e^{-296}$. Moving $\kappa$ by that amount cannot push it across the gap from the printed value $0.035964$ to $1/19$. Raising $M$ only decreases the extra term, which increases $\kappa$ by at most that amount and decreases $v_0$. The floor $U(n,2n)\ge v_0(\kappa)$ therefore remains valid for every $M\ge 80$ once it holds at $M=80$.

The program evaluates $M=80$. It prints $\kappa=0.035964$, $\kappa^{(0)}=0$, $U(2,4)=4$, $v_0=3.998995$, contraction true on sides $1$ through $12$, and $U(2,2)=-76$. The subtracted expression at $(2,2)$ equals $\alpha/2-2\alpha=-3\alpha/2$, and $\alpha=3.817673$, so the expression is about $-5.73$. Hence $-76$ lies below it. The same run prints that the oriented bound still holds on $x\in[2,8]$, $y\in[4,8]$, with worst gap $0.182327$ at $(2,4)$. The failure is confined to the square in which both sides are strictly less than $2n$.

For an arbitrary finite $C$, choose an integer $M>\max(80,4+C)$. The corresponding model satisfies the hypotheses of the oriented bound, $\rho(n,n)>1$, and $U(n,n)\le 4-M<-C$. The area term at $(n,n)$ is positive. The subtracted form fails at that single box.

## 7. Transverse sides that are not dyadic

Fact (M) compares a cost with the cost of doubling its own side. It does not compare $p_1$ at transverse lengths $\ell$ and $\ell+1$. Lemma 1 of YM-R112, in the one-side form at line 63 of that note, bounds $p_1(n,x_2,2^{a+1}n,x_4)$ by $(2^{a+1}-1)$ times the cost at transverse side $2n$. The long side in that form is dyadic. Lemma 2 uses the same grid.

**The gas is linear.** For $0<u<1$ and $V=x_1x_2x_3x_4$,
$$
F(x)=\sum_{i=1}^4\frac{V}{x_i}\log(1+u^{x_i}).
$$
Write $L(t)=\log(1+u^t)$ and $\pi(t)=2L(t)-L(2t)$. Expanding $2F(x)-F(2x_1,x_2,x_3,x_4)$ cancels every term except the first, and leaves
$$
p_1(x)=x_2 x_3 x_4\,\pi(x_1).
$$
For $0<u<1$ and $x_1\ge 1$, $\pi(x_1)>0$. Thus $p_1$ is strictly increasing in each transverse side, and $p_1$ at transverse side $2\ell$ is exactly twice $p_1$ at $\ell$. If that cost is positive and less than $2$, twice the cost exceeds its square, so the relation $p_1(x_1,x_2,2\ell,x_4)\le p_1(x_1,x_2,\ell,x_4)^2$ is false. At $u=3/10$ and $(6,6,2,2)$ the program prints $p_1=3.496650\times 10^{-2}$ and $p_1$ at transverse side $4$ equal to twice that, while the square is $1.222656\times 10^{-3}$.

The same identity shows that a uniform upper bound cannot improve on the factor $\ell/L$. If $L\le\ell<2L$, the gas has $p_1(\ell)=(\ell/L)p_1(L)$.

Each factor $(1+u^{x_i})^{V/x_i}$ is, in any one side, a finite binomial trace of nonnegative eigenvalues, as in Section 5. The formula is invariant under permutations. The program checks both on the boxes it uses.

**The surface term decreases.** For $1<R<D<R^2$,
$$
Z=R^{V}+2\sum_{i<j}D^{x_i x_j}.
$$
Each summand is a single exponential in any one side, so $Z$ is a trace in every direction, and the formula is permutation symmetric. At $R=6/5$ and $D=13/10$, the program prints
$$
p_1(2,4,2,4)=3.489734\times 10^{-3}>p_1(2,4,3,4)=1.344831\times 10^{-5}>0.
$$
On this pair, $p_1$ decreases when the third side increases by $1$. Combined with the gas, the class is neither nondecreasing nor nonincreasing in a transverse side.

**The missing comparison.** Let $L=2^at\le\ell<2L$, with the other sides fixed. It is not known whether every $F$ in the class satisfies
$$
p_1(n,2n,\ell,d)\le\frac{\ell}{L}\,p_1(n,2n,L,d).
$$
The gas saturates it. The surface examples that were computed lie below it, which does not prove it. If it were true, the dyadic bound of Lemma 2 at $L$ would extend to every integer $\ell$ in $[L,2L)$ up to the factor $\ell/L<2$, and a cost that Lemma 2 makes smaller than $1/38$ would remain at most $1/19$ on the whole interval. That extension is not claimed. The obstacle is that $p_1=2F-G$ is a difference of two traces in the transverse side: the upper bound $F(\ell)\le(\ell/L)F(L)$ has the right sign, while $G(\ell)\le(\ell/L)G(L)$ has the wrong sign for $-G$. The defect of $G$ is not estimated here.

## 8. The November threshold does not pass the three-enlargement gate

Lemma 2 of YM-R112 assumes $\kappa(t)\le\kappa_0\le 1/80$ and $\theta=40\kappa_0$. The induction step at lines 86–90 of that note enlarges the second, third, and fourth sides by
$$
\varphi(E)=2E+\frac{29}{50}E^2
$$
and then applies (S) to the doubling of the first side. (S) requires the cost after those three enlargements to be at most $1/9$. The numerical factors $2.01$, $4.05$, and $8.22$ in that proof, and the constant $40$, belong to the threshold $1/80$.

The same map at the two thresholds was computed with exact fractions.

At $E=1/80$,
\begin{align*}
\varphi(E)&=\frac{8029}{320000},\\
\varphi(\varphi(E))&=\frac{258797480389}{5120000000000},\\
\varphi^3(E)&=\frac{134446617898983150348148309}{1310720000000000000000000000}\le\frac19.
\end{align*}
A $256$-bit comparison gives $(29/50)\varphi^3(E)^2\le 1/160=40E^2$. This is why the factor $40$ closes at $1/80$. It is not a new proof of Lemma 2; it checks the gate that the written proof uses.

At $E=1/45$,
\begin{align*}
\varphi(E)&=\frac{4529}{101250},\\
\varphi(\varphi(E))&=\frac{46450968389}{512578125000}\le\frac19,\\
\varphi^3(E)&=\frac{2443548109590789502904309}{13136816711425781250000000}>\frac19.
\end{align*}
The third image is about $0.186$, and $1/9$ is about $0.111$. The contraction (S) does not apply after three enlargements. Replacing $40$ by $44$ and $1/80$ by $1/45$ in the display of Lemma 2 is not justified by that proof.

After two enlargements, (S) would still be available, and
$$
\frac{29}{50}\varphi(\varphi(1/45))^2=\frac{62573081464000440404309}{13136816711425781250000000}\le\frac{44}{2025}=44\cdot\frac1{45^2},
$$
with $44/2025<1/45$. That quadratic bound covers only two of the three enlargements. It does not restore (S) at the third image. Section 10 estimates the third enlargement by a different contraction, (W), which allows costs up to $3/16$. The factor $44$ and the threshold $1/45$ are not the factor $40$ and the threshold $1/80$, and neither pair is the tube threshold $1/19$ of Sections 1 through 6.

## 9. What this does not claim

The argument uses no step that is special to $SU(2)$ and false for $U(1)$. It is an extension inside a spectral class that an abelian theory can inhabit. Any distinction between the two groups would have to appear in the input $\kappa\le 1/19$, which is not proved here. Compact $U(1)$ in four dimensions has no mass gap at weak coupling; this note does not produce one.

The bound of Sections 1 through 6 does not depend on the transverse sides, because those sides were held fixed. Section 7 does not extend Lemma 2 off the dyadic grid. The note does not remove the ratio $1/2$ in the older rectangles beyond the loss already computed. Section 10 uses $1/45$ and the factor $44$. It does not use $1/80$, the factor $40$, or $1/7480$. The seed remains a hypothesis. Section 11 shows that the hypotheses of the oriented bound do not give an upper bound of the same shape. That section does not produce a two-sided area law. A large slope is a counter-model to an upper bound, not a lower bound.

## 10. The November constants, once the terminal estimate is assumed

Conditional on the seed. The recurrence attached to the threshold $1/45$ is `wide_box_short_recurrence` in `formal/YMFormal/CollisionSeed.lean`, lines 150–171. Its hypotheses are nonnegative costs, (S), and a terminal estimate: a cost at most $3/16$ doubles to at most $(5/8)$ of its square. The conclusion is that the short cost at scale $2n$, with all four sides doubled, is at most $44\kappa^2$ when the short cost at scale $n$ is at most $\kappa\le 1/45$. The scalar iteration $A(0)=1/45$ and $A(\ell+1)=44 A(\ell)^2$ is the function in `seed_half_impurity` in `formal/YMFormal/QuadratureGap.lean`, lines 119–133. A search of `PLAN/01-WHAT-OPENAI-PROVED.md` found neither the fraction $1/45$ nor the factor $44$. `PLAN/notes/YM-O10-november-submission.md`, lines 113–115, states the seed as $\kappa_a(N,p_k)\le 1/45$ and the resulting band for every $b<\log(45/44)/L$. That note records the seed as open. This section does not change that status.

The terminal estimate is the statement `doubling_cost_three_sixteenths` in `CollisionSeed.lean`, lines 103–116, read here and not recompiled. It is proved there for a transfer spectrum, from the collision inequality. It is not a consequence of (S). (S) stops at $1/9$, and $3/16>1/9$. The constants $2.013$, $4.08$, and $8.38$ in `wide_short_side_recurrence`, lines 128–132 of the same file, are the majorants $2013/1000$, $408/100$, and $838/100$. They are not the constants $2.01$, $4.05$, and $8.22$ of the threshold $1/80$.

Write (W) for the terminal estimate, required of $p_1$ at the boxes named in the proof. The step that enlarges one side is the step in YM-R112, lines 72–75: if $x_1=n$, $x_j=2n$, and $p_1(x)\le 1/9$, then $p_1(D_jx)\le\varphi(p_1(x))$, with $\varphi(E)=2E+(29/50)E^2$. The sides other than $1$ and $j$ do not enter. The one-side growth is YM-R112, lines 62–64.

**Lemma.** Under the hypotheses in the Result, the two displays there hold.

*Proof.* The sequence satisfies $\varepsilon_0=\kappa_0$ and $44\varepsilon_k^2=\varepsilon_{k+1}$. If $0\le\varepsilon_k\le 1/45$, then $\varepsilon_{k+1}=44\varepsilon_k^2\le(44/45)\varepsilon_k\le\varepsilon_k$, so every $\varepsilon_k$ is at most $1/45$. In particular $\varepsilon_k\le 1/9$ and $(838/100)\varepsilon_k\le 3/16$. Both comparisons are strict at $1/45$ except that the induction uses $\le$, and the program checks the endpoint.

The four scalar bounds used below were checked at $E=1/45$. Each left-hand side, divided by $E$, increases with $E$, so they hold for every $E\in[0,1/45]$. Write $A_1=(2013/1000)E$, $A_2=(408/100)E$, and $A_3=(838/100)E$. Then $\varphi(E)\le A_1$, and $A_1\le 1/9$ because $(2013/1000)/45\le 1/9$. Likewise $\varphi(A_1)\le A_2\le 1/9$, $\varphi(A_2)\le A_3\le 3/16$, and $(5/8)A_3^2\le 44 E^2$. The same program gives the direct comparisons $\varphi^2(1/45)\le 1/9$, $\varphi^3(1/45)>1/9$, $\varphi^3(1/45)\le 3/16$, and $(5/8)\varphi^3(1/45)^2\le 44/2025$. The direct third image is not required for the induction. The majorant is.

Let the bound hold at scale $n$, and write $E=\varepsilon_k$ and $P=p_1(n,2n,d_3(n),d_4(n))\le E$. Enlarge side $2$. The step applies, and
$$
p_1(n,4n,d_3(n),d_4(n))\le\varphi(P)\le\varphi(E)\le A_1.
$$
If $\ell_3\ge 4n$, then $d_3(n)=2n$. Side $1$ still has length $n$ and side $3$ has length $2n$, so the step with $j=3$ applies. Its input is at most $A_1\le 1/9$, and its output is at most $\varphi(A_1)\le A_2$. If instead $\ell_3\le 2n$, the side is already final for this induction step: a dyadic multiple of $t$ cannot lie strictly between $2n$ and $4n$. The cost is then still at most $A_1$. The fourth side is the same argument. Its input is at most $A_2$ if side $3$ grew and at most $A_1$ if side $3$ stayed. In every case
$$
p_1\big(n,4n,d_3(2n),d_4(2n)\big)\le A_3\le\frac3{16}.
$$
(W) applies and gives
$$
p_1\big(2n,4n,d_3(2n),d_4(2n)\big)\le\frac58 A_3^2\le 44 E^2=\varepsilon_{k+1}.
$$
The map $x\mapsto x^2$ is increasing on $[0,\infty)$, so a frozen side, whose cost is at most a smaller majorant, is covered by the same square.

The second display is the one-side form of Lemma 1 of YM-R112. A transverse side with $\ell_j\le 2n$ equals $d_j(n)$ and contributes the factor $1$. A longer dyadic side is reached from length $2n$, and the factor is $\ell_j/n-1$. That form does not use (S) or (W). $\square$

The argument uses no step that is true for $SU(2)$ and false for $U(1)$. (W) is a bound on one transfer spectrum. An abelian theory with the same spectrum satisfies it. Any distinction between the groups would have to be in the hypothesis $\kappa(t)\le 1/45$, which is not proved here.

**Corollary.** Conditional on the seed, and under the same hypotheses, let $2t\le\ell_3,\ell_4\le\Lambda$, $A=\Lambda^2/(2t^2)$, $u=\log(1/\theta)$, and, when $A>1$, $r=\log A/u$. Let $M$ be the right-hand side of the second display at $n=2^kt$, and let $z=p_1(n,2n,\ell_3,\ell_4)$. Assume $0<z$.

(a) If $\theta^{2^k}\le 2\cdot 4^k t^2/\Lambda^2$, then $M<1/22$.

(b) The condition of (a) holds for $k=0$ when $A\le 1/\theta$, and otherwise for the least $k$ with $2^k\ge r$. That $k$ satisfies $n<2tr$. The coefficient of the area in $-\log\rho$ is greater than $178/(100 n^2)$. For $A>1/\theta$ it is greater than
$$
\frac{11}{25}\,\frac{u^2}{t^2(\log A)^2}.
$$

(c) Let $s=2^k$ be the least power of two with $s\ge\max\{1,2r\}$ when $A>1$, and $s=1$ when $A\le 1$, and put $n=ts$. The coefficient of the area is greater than $u/(4t^2 s)$. If $2r\ge 1$, this is greater than $u^2/(16 t^2\log A)$.

*Proof of the corollary.* Each factor $\max\{1,\ell_j/n-1\}$ is at most $\max\{1,\Lambda/n-1\}$. If $\Lambda\ge 2n$, that quantity equals $\Lambda/n-1$, and $(\Lambda/n-1)^2<(\Lambda/n)^2=2A/4^k$. Thus $M<(2A/4^k)\varepsilon_k=(2A/4^k)\theta^{2^k}/44$. The hypothesis of (a) is $\theta^{2^k}\le 4^k/A$, so $M<2/44=1/22$. If $\Lambda<2n$, both factors equal $1$ and $M=\varepsilon_k\le 1/45<1/22$. In both cases $z\le M<1/22\le 1/19$. In the periodic $SU(2)$ Wilson theory, Theorem 1 of YM-R107b then applies with this $z$ in the role of its $\kappa$, on the lattices $2^mn\times 2^{m+1}n\times\ell_3\times\ell_4$, and Theorem 2 gives the Wilson loops on $L\times L\times\ell_3\times\ell_4$. Both are applied as stated there, including $\beta>0$ and the trace input those proofs use. Their proofs were not repeated.

The function $c$ of that theorem decreases on $(0,1/19]$: as $z$ increases, $y=e^z-1$ increases, so $\log(2/y)$ decreases, $\log(1+y^2)$ increases, and $(17/25)z$ increases. Therefore $0<z\le 1/19$ implies $c(z)\ge c(1/19)$. The certificate gives $c(1/19)>356/100$, by showing that an upper bound of $y(1+y^2)\exp(1708/475)$ is strictly less than $2$, where $1708/475=356/100+17/475$ and $y\le 541/10000$. The coefficient in $-\log\rho\ge c(z)\,|B_m|/(2n^2)$ is $c(z)/(2n^2)>178/(100 n^2)$.

For (b), $\theta\le 1/A$ is the condition of (a) at $k=0$. If $A>1/\theta$, then $r>1$, the least $k$ with $2^k\ge r$ satisfies $2^k<2r$, and $\theta^{2^k}\le\theta^r=1/A\le 2\cdot 4^k t^2/\Lambda^2$. Then $n<2tr$, so
$$
\frac{178}{100 n^2}>\frac{178}{100\cdot 4 t^2 r^2}=\frac{89}{200}\,\frac{u^2}{t^2(\log A)^2}.
$$
Since $89/200>11/25$, the display in (b) follows. The inequality $n<2tr$ is strict, and so is $c(1/19)>356/100$.

For (c), take first $\Lambda\ge 2n$. Then $M<A\,e^{-us}/(22 s^2)\le (A/22)\,e^{-us}$. If $A\le 1$, then $A e^{-us}\le e^{-us}\le e^{-us/2}$. If $A>1$ and $s\ge 2r$, then $us\ge 2\log A$, so $A e^{-us}\le e^{-us/2}$. In both subcases $M<(1/22)\,e^{-us/2}$, hence $\log(1/M)>us/2$. On $(0,1/19]$ one has $c(z)\ge\log(1/z)$. The proof is the comparison in YM-R112, line 118, checked here at the endpoint: $y\le z e^z$ and $\log(1+y^2)\le y^2$ give
$$
c(z)-\log\frac1z\ge\log 2-\frac{42}{25}z-y^2\ge\log 2-\frac{42}{25}z-z^2 e^{2z},
$$
and $\log 2-(42/25)z-z^2 e^{2z}$ decreases on $(0,1/19]$ because both $(42/25)z$ and $z^2 e^{2z}$ increase. At $z=1/19$ it is positive: a partial sum for $\log 2$ exceeds an upper bound of $42/475+e^{2/19}/19^2$. Since $z\le M<1/22\le 1/19$, $c(z)\ge\log(1/z)\ge\log(1/M)>us/2$. The coefficient is greater than $(us/2)/(2 t^2 s^2)=u/(4 t^2 s)$. If $2r\ge 1$, the least power of two that is at least $2r$ is strictly less than $4r$, and $u/(4 t^2 s)>u^2/(16 t^2\log A)$.

If instead $\Lambda<2n$, then $M=\varepsilon_k=e^{-us}/44$, so $\log(1/M)\ge us+\log 44>us$. The same lower bound on the coefficient holds. $\square$

The numerical values $1.78$ and $0.44$ in Corollary 4 of YM-R112 are the displays $178/100$ and $11/25$. They survive, as strict inequalities, because $c(1/19)>356/100$ does not use the factor $40$. The gate $1/20$ of that corollary is replaced by $1/22$. Both are at most $1/19$, which is what Theorems 1 and 2 require.

The two trace models in the program were not used to choose $44$, $5/8$, or $3/16$. The gas at $u=1/800$ and at $u=1/2000$ has seed cost $1.997501\times 10^{-2}$ and $7.996001\times 10^{-3}$, both at most $1/45$, and the doubled costs on $(2,4,4,4)$ and on $(2,4,4,2)$ lie under $44$ times the square. The area factors of Lemma 1 hold on the five transverse pairs that were printed. The two-mode partition function $\exp(V)+\exp(0)$ has seed cost $6.707002\times 10^{-4}$. Its cost on a box of volume $V$ equals $2\log(1+e^{-V})-\log(1+e^{-2V})$, which is positive and strictly less than $2e^{-V}$. At volumes $128$ and $64$ that upper bound lies under $44$ times the square of the seed cost; double precision underflows on those boxes, so the comparison is the logarithmic one printed in the output. These checks do not prove (W). They test the concluded inequality on two families that have the trace structure.

## 11. No upper bound of the same shape

The lower bound in the Result has the shape $c\,xy/n^2-C$, with $c$ and $C$ determined by the threshold $1/19$. The same shape as an upper bound, $U\le c'\,xy/n^2+C'$ with $c'$ and $C'$ independent of the model, does not follow from the hypotheses of the oriented bound.

Fix $n\ge 1$ and a real number $\delta>0$. Put $A_0(s,t)=1$ and $A_1(s,t)=\exp\big(-\delta\, st/(2n^2)\big)$, and write $U=-\log(A_1/A_0)$ and $Z=A_0+A_1$. In each side, $A_0$ is the trace of the powers of the rank-one operator with eigenvalue $1$, and $A_1$ is the trace of the powers of the rank-one operator whose eigenvalue is the exponential of $-\delta$ times the other side, divided by $2n^2$. Both are symmetric in the two sides. The costs of $F_0=\log A_0$ are identically $0$, so nonnegativity, monotonicity, and (S) hold for $F_0$.

At the anchor $(n,2n)$, $U(n,2n)=\delta$ and
$$
\kappa=2\log\big(1+e^{-\delta}\big)-\log\big(1+e^{-2\delta}\big)=:\pi(\delta).
$$
For $z=e^{-\delta}\in(0,1)$, $\log(1+z)<z$ and $\log(1+z^2)>0$, so $\pi(\delta)<2e^{-\delta}$. The derivative
$$
\pi'(\delta)=-\frac{2}{e^{\delta}+1}+\frac{2}{e^{2\delta}+1}
$$
is negative for $\delta>0$, because $e^{2\delta}+1>e^{\delta}+1$. Thus $\pi$ is strictly decreasing, and $\pi(\delta)\le\pi(4)$ for every $\delta\ge 4$. The partial sum of $e^{4}$ through degree $12$ is greater than $53$, so $e^{4}>53$ and $\pi(4)<2/53$. Since $2\cdot 19=38<53$, one has $2/53<1/19$, hence $0<\pi(\delta)<1/19$ for every $\delta\ge 4$.

Suppose constants $c'$ and $C'$ satisfied $U(x,y)\le c'\,xy/n^2+C'$ for every model of this family and every integer pair $x\ge n$, $y\ge 2n$. At $(n,2n)$ the right-hand side equals $2c'+C'$. Choose $\delta\ge 4$ with $\delta>2c'+C'$. Then $U(n,2n)=\delta$ exceeds the right-hand side, while $\kappa=\pi(\delta)<1/19$. No such constants exist. Allowing $c'$ and $C'$ to depend on $n$ does not change the argument: once $n$ is fixed, $2c'+C'$ is a fixed real number.

The same family meets the hypotheses of the oriented bound, so it is a counter-model inside that class and not only inside a wider trace class. The costs of $F_0=\log A_0$ vanish, so (S) holds for $F_0$ and $\kappa^{(0)}=0$, which is (2). For (1), put $z=e^{-\delta}\in(0,1)$. At $(n,2n)$ one has $st/(2n^2)=1$, and at $(2n,2n)$ one has $st/(2n^2)=2$, so
$$
e^{\pi(\delta)}=\frac{(1+z)^2}{1+z^2},\qquad y=e^{\pi(\delta)}-1=\frac{2z}{1+z^2}.
$$
The comparison $\delta\ge v_0(\pi(\delta))$ is $y(1+y^2)\ge 2z$. Substituting the closed form gives
$$
1+y^2=\frac{1+6z^2+z^4}{(1+z^2)^2},\qquad y(1+y^2)=\frac{2z\,(1+6z^2+z^4)}{(1+z^2)^3}.
$$
Thus the comparison is $1+6z^2+z^4\ge(1+z^2)^3$. With $w=z^2$,
$$
(1+w)^3-(1+6w+w^2)=w^3+2w^2-3w=w(w-1)(w+3).
$$
For $w\in(0,1)$ the right-hand side is negative, so $1+6z^2+z^4>(1+z^2)^3$ and (1) is strict for every $\delta>0$. The program checks the integer coefficients of this difference, and it prints $U=4$ and $v_0(\pi(4))=3.998995$ at one point. The printed value is not the proof. Since $\pi(\delta)<2e^{-\delta}$, one has $\delta<\log(1/\pi(\delta))+\log 2$. On this family the anchor value is of order $\log(1/\kappa)$. A coefficient allowed to depend on $\kappa$, and to grow like $\log(1/\kappa)$, is not ruled out and is not claimed.

A constant function $U$ is not a counter-model of this kind. If $U$ were constant, the cost $\kappa^{(0)}$ of $F_0$ would vanish, and the doubling inequality behind `area_law_at` would force the constant to grow under doubling. The witness here is a pure product $st$, whose slope is free. The multiplicity family of Section 6 makes $U(n,n)$ negative. A negative value lies under every upper bound, so that family does not answer this question.

Nothing in the construction distinguishes $SU(2)$ from $U(1)$. The slope $\delta$ is an input, not a consequence of a non-abelian identity. The abelian filter records no distinction.

## Evidence

- `ledger/evidence/YM-R114/area_extend.rs`, output `ledger/evidence/YM-R114/area_extend.txt`.
- `ledger/evidence/YM-R114/transverse.rs`, output `ledger/evidence/YM-R114/transverse.txt`.
- `ledger/evidence/YM-R114/november_gate.rs`, output `ledger/evidence/YM-R114/november_gate.txt`.
- `ledger/evidence/YM-R114/november_lemma.rs`, output `ledger/evidence/YM-R114/november_lemma.txt`.
- `ledger/evidence/YM-R114/upper_gap.rs`, output `ledger/evidence/YM-R114/upper_gap.txt`.
- Build and run, from the repository root, with the standard library only. Binaries are built in a scratch folder outside the repository.
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/area_extend.rs -o build/area_extend
nice -n 19 build/area_extend
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/transverse.rs -o build/transverse
nice -n 19 build/transverse
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/november_gate.rs -o build/november_gate
nice -n 19 build/november_gate
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/november_lemma.rs -o build/november_lemma
nice -n 19 build/november_lemma
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/upper_gap.rs -o build/upper_gap
nice -n 19 build/upper_gap
```
- `ledger/evidence/YM-R114/weight_gap.rs`, output `ledger/evidence/YM-R114/weight_gap.txt`, compiled with `rustc -O` and run under `nice -n 19`. It ends with `ALL CHECKS PASSED`.
- All five outputs above end with `ALL CHECKS PASSED`. The certificate block prints `alpha(1/19) > 601720/180500 = 3.333629, above 333/100: true`, the float values $\alpha(1/19)=3.341868$ and $c(1/19)=3.572449$, the two positive models, and the multiplicity model. `november_lemma.txt` prints $\varphi^3(1/45)\le 3/16$, the terminal square at most $44/2025$, and $c(1/19)>356/100$. `upper_gap.txt` prints the partial sum $26145442816/479001600$, the lines $\pi(4)=3.596445\times 10^{-2}$ and $\pi(40)=8.496709\times 10^{-18}$, `at delta=4, U=4, v0(pi(4))=3.998995`, and the cubic coefficients $0,-3,2,1$ with the factor $w^2+2w-3$. The proof that $\pi(4)<1/19$ is $e^4>53$ together with $38<53$, not the floating-point value of $\pi(4)$. No external page was opened.

## Not done, not checked

- The comparison $p_1(n,2n,\ell,d)\le(\ell/L)p_1(n,2n,L,d)$ for a non-dyadic transverse side, and therefore the extension of Lemma 2 and Corollary 4 of YM-R112 off the dyadic grid.
- A recompilation of `doubling_cost_three_sixteenths`. (W) is used as the statement read in `CollisionSeed.lean`.
- A Lean statement of the oriented bound and of the November lemma in Section 10. No Lean build was run.
- The contraction (S) for the gas outside the sampled window, and (S) for the multiplicity sector $F_1$ outside sides $1$ through $12$. The oriented bound's proof invokes (S) for $F_0$ only through `square_cost_le` at the box of side $n$.
- Sharpness of $5$ and of $29/25$. Both are majorants.
- The massive Gaussian field and the two-dimensional $\mathbb Z_2$ gauge theory named in the packet.
- Whether $C$ can be lowered by a bound on $U$ inside the square $n\le x,y<2n$ under the Wilson sign, beyond the trivial $U>0$.
- The derivative of $\pi$ and the inequality $\log(1+z)<z$ are paper arguments. The sample of $\pi$ on $0.5,1.5,\ldots,20.5$ is a numerical illustration. The printed value of $\pi(40)$ is a floating-point display. The line that $U=40$ exceeds a combination at most $39$ illustrates one number; the quantification over all $c'$ and $C'$ is the argument in Section 11.
- A coefficient allowed to depend on $\kappa$ was neither proved nor refuted.

## Questions for a reviewer

- The splitting that produces the $5$ uses $\kappa$ in place of $\kappa^{(0)}$ and drops two nonnegative terms. Is a smaller universal linear coefficient available by the same comparison, still valid for every integer side?
- `square_cost_le` uses symmetry of $F_0$ to identify $p_2(2n,n)$ with $\kappa^{(0)}$. The Result lists that symmetry. A reading that drops it is not covered.
- The negative family is a weighted trace. For a Hilbert-space trace, take an integer multiplicity whose logarithm is within $e^{-100}$ of $200$, and then increase that integer. The margins printed for $M=80$ are $0.016$ in $\kappa$ and $0.001$ in the floor. Please check that those margins absorb the rounding.
- The November form assumes (W) in addition to (S). Please check that `doubling_cost_three_sixteenths` is the estimate used at the third image, and that a frozen transverse side is covered by the larger majorant.
- Please check the identity $y=2z/(1+z^2)$ and the factorization $(1+w)^3-(1+6w+w^2)=w(w-1)(w+3)$. Those two lines are what place every $\delta>0$ inside comparison (1). The floating-point line at $\delta=4$ is not that proof.
- The constants $c'$ and $C'$ are not allowed to depend on the model or on $\kappa$. A reading that lets the coefficient grow with $\log(1/\kappa)$ is not answered by Section 11.

## Self-review

The referee's checks that were actually tried:

- The quotient bound was tested with the logarithm positive and with it negative. Both directions follow from $tf'-f=\sum p_i\log p_i\le 0$, without a sign on $f$. An earlier draft had required the logarithms to be negative. That restriction was unnecessary and is not in the proof.
- At $x=L$ the interpolation adds a nonnegative multiple of $B$ and is strictly looser than $G(L)$, unless $B=0$. The inequality remains valid. At $x=2L-1$ one uses $W(2L)$, one step past $x$. That is the chord already proved for $x\le 2L$.
- The case $y=2n$ reduces to $U(x,2n)-G(x)\ge(x/n)\alpha(\kappa)$, which is weaker than the lower bound on $U(x,2n)$ alone because $G\ge 0$ and $\alpha(\kappa)<v_0(\kappa)-\kappa$. No circular use of the second comparison.
- Replacing $C=2\alpha$ by $C=\alpha$ fails as a general argument from $U>0$ alone. At $x=y=2n-1$, the area term $\alpha\,xy/(2n^2)$ tends to $2\alpha$ for large $n$, so subtracting only $\alpha$ leaves a positive right-hand side with no lower bound on $U$ in that square.
- The multiplicity family was built to break $\rho<1$ at $(n,n)$ while preserving the anchor. It does. The same model does not break the oriented bound: the program's worst gap on that region is positive. A constant positive $U$ is not a counter-model to a two-sided bound of this type, and it is not used as one. If $U$ were constant, $\kappa^{(0)}=0$, and (1) held, `area_law_at` would force the constant to grow under doubling. That obstruction is why the counter-model for the additive lower bound is a second mode with a large weight, not a constant. The upper bound in Section 11 uses a different witness.
- The factor $5$ was compared with the rectangle constant $17/25$, not with $c(\kappa)$ itself. The new bound is weaker on the old rectangles, as the gap $(108/25)\kappa+(29/25)\kappa^2$ shows.
- For question 2, the gas identity was expanded term by term before the program was trusted. A model with a small prefactor was not used: the gas written here has prefactor $1$. The surface decrease is one pair of boxes, which is enough to kill a universal monotonicity statement, and is not a statement about every surface box. The proportional comparison was not called true on the strength of those two families.
- Line by line against the Result: the trace weights, symmetry, (S) for $F_0$, $0<\kappa\le 1/19$, (1), and (2) are each used. The sign $0<\rho<1$ on every box is used only for the additive form. The transverse sides do not vary in Sections 1 through 6. Those sections do not call the short-side recurrence at $1/80$ or the November recurrence at $1/45$.
- For the November form, closing the third enlargement with (S) was tried again and still fails: $\varphi^3(1/45)>1/9$. The proof that does close uses (W), and the Result names (W). Replacing $40$ by $44$ inside the three-enlargement argument of YM-R112 was not done.
- A frozen transverse side was compared with the three-enlargement majorant. The input of $\varphi$ is smaller, and both $\varphi$ and $x\mapsto x^2$ increase on $[0,\infty)$, so the square of $A_3$ still bounds the frozen cases. The dyadic gap between $2n$ and $4n$ was used, and it fails if a transverse side is not a dyadic multiple of $t$. That hypothesis stays in the statement.
- The comparison $1/22\le 1/19$ is the step that lets Theorems 1 and 2 of YM-R107b be cited. It was checked. Those theorems were not re-proved, and $\beta>0$ was not dropped.
- The constant $1.78/n^2$ was not copied from the factor $40$. It is $c(1/19)/2$ with $c(1/19)>356/100$. The certificate uses an upper bound of $\exp(1/19)$ and of $\exp(1708/475)$, not a decimal evaluation of $c$.
- The two-mode row does not measure the doubled cost in double precision. The printed comparison is $2e^{-V}\le 44\kappa^2$ through logarithms. The gas rows are ordinary double-precision values, and both seed costs are at most $1/45$. Neither family was used to choose $44$.
- A constant $U$ was tried as a witness for the missing upper bound and rejected. If $U$ is constant then $\kappa^{(0)}=0$, and `area_law_at` forces the constant to grow under doubling. The multiplicity family of Section 6 makes $U(n,n)$ negative, which lies under every upper bound, so it does not break one.
- The slope $\delta$ was then taken as the witness. It is an input, not a non-abelian identity, so the abelian filter records no distinction between $SU(2)$ and $U(1)$. An earlier reading left large $\delta$ unchecked against (1), because $v_0(\kappa)$ tends to infinity as $\kappa\to 0$. The closed form $y=2e^{-\delta}/(1+e^{-2\delta})$ shows that $v_0(\pi(\delta))$ stays strictly below $\delta$ for every $\delta>0$. The family therefore sits inside the oriented hypotheses, and $U(n,2n)=\delta$ still exceeds any fixed $2c'+C'$.
- The sample of $\pi$ and the printed value $\pi(40)$ were not used as the proof that $\pi(4)<1/19$. That proof is the partial sum of $e^4$ through degree $12$, which is greater than $53$, together with $2\cdot 19=38<53$. The comparison of $40$ with $39$ is one number. It does not quantify over $c'$ and $C'$; Section 11 does.
- Line by line against the negative statement in the Result: $n\ge 1$ is fixed first; the model is required to meet positivity, symmetry, the exponential representation, (S) for $F_0$, $0<\kappa\le 1/19$, and (1) and (2) at $(n,2n)$; the shape is $U\le c'\,xy/n^2+C'$ on $x\ge n$, $y\ge 2n$; and $c',C'$ may depend on $n$ but not on the model. The threshold $1/19$ is not $1/45$, not $1/80$, and not $1/7480$. The seed is not discharged, and the statement is not a mass gap.

## Corrections after self-review

2026-12-10. The task stays DONE. This section does not mark it again. No existing note of another author was edited. Lean was not rebuilt. The Wilson seed stays a hypothesis. This is not a mass gap.

The Result previously allowed every weight $c_i>0$. The comparison lemma uses $\delta(t)\ge 0$, and the bound on $p_1(F_0;n,4n)$ deletes two costs only after they are known to be nonnegative. Both fail for a single term of weight $1/2$ and eigenvalue $1$: $S(t)=1/2<1$, and $S(t)^2=1/4<1/2=S(2t)$. At equal sides, $U\ge U-\delta$ is the inequality $\delta\ge 0$. The Result now requires $c_i\ge 1$. Section 1 states the same restriction on $\delta$, and Section 2 cites it before deleting the costs. The integer check is `ledger/evidence/YM-R114/weight_gap.rs`. Its transcript ends with `ALL CHECKS PASSED`.

The witnesses already meet the restriction. The slope family has weight $1$. The multiplicity family has weights $1$ and $N$, or the real weight $e^{200}\ge 1$. The gas and the surface term are sums of exponentials with coefficient $1$. The November statement still takes (T) from YM-R112, which is a trace and therefore has nonnegative costs.

The same transcript checks the constants that were not changed. $4\cdot(333/200)=333/50$, so the additive numerical bound is the splitting at area $4n^2$ with $U>0$ inside the square, not a substitution of $333/100$ into the constant $-2\alpha(\kappa)$. $356/200=178/100$ and $89/200>11/25$. $1/22\le 1/19$. $(838/100)/45\le 3/16$ and $(5/8)(838/100)^2\le 44$, so a frozen side bounded by $A_3$ remains inside (W) and inside the factor $44$. At $w=1/2$ the difference $(1+w)^3-(1+6w+w^2)$ equals $-7/8$, so comparison (1) for the slope family stays strict. The certificate arithmetic $18/5-9616/36100=601720/180500>333/100$ holds. The factorization and the identity $y=2z/(1+z^2)$ were not found to be reversed. The thresholds $1/80$, $1/45$, $1/19$, and $1/7480$ were not combined. The factor $44$ was not replaced by $40$.
