# YM-R114. Off the ratio-two rectangles, the tube bound keeps an area term

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R114.md](../tasks/YM-R114.md). Status: an unreviewed draft. Question 1 is answered below. Question 2 is answered for monotonicity and for sub-multiplicativity; the comparison that would extend Lemma 2 of YM-R112 off the dyadic transverse grid is stated and not proved. Question 3 is begun: the three-enlargement gate of that lemma fails at threshold $1/45$, and the lemma is not restated. Question 4 is not started. Nothing here discharges the Wilson seed, and nothing here is a mass gap. The bound is conditional on a cost hypothesis at one box, in the sense stated in the Result.

## Result

Let $n\ge 1$ be an integer. The transverse sides are fixed, and the two functions below depend only on the two large sides. Let $A_0$ and $A_1$ be positive and symmetric in those two sides. In each of the two sides, each of $A_0$ and $A_1$ is a finite sum $\sum_i c_i\lambda_i^{t}$ with weights $c_i>0$ and eigenvalues $\lambda_i\ge 0$. Write $F_e=\log A_e$, $U=F_0-F_1$, $\rho=A_1/A_0$, and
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

**November gate.** Lemma 2 of YM-R112 is not restated at threshold $1/45$. Its proof enlarges three sides by $\varphi(E)=2E+(29/50)E^2$ and then uses (S), which needs the cost to be at most $1/9$. At $E=1/80$ the third image is at most $1/9$ and $(29/50)$ of its square is at most $40E^2$. At $E=1/45$ the third image is greater than $1/9$, so (S) does not apply. The factor $44$ is not substituted for $40$. Section 8 records the fractions.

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
| The three-enlargement gate of Lemma 2 fails at $1/45$ | **reproduced** by exact fractions in `november_gate.rs` |
| Lemma 2 and Corollary 4 at threshold $1/45$ with factor $44$ | not proved |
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

Let $\lambda_{\max}$ be the largest eigenvalue that carries a positive weight, and let $\delta(t)=f(t)-t\log\lambda_{\max}$. Then $\delta(t)\ge 0$. Also $\delta'(t)=f'(t)-\log\lambda_{\max}\le 0$, so $\delta$ is nonincreasing. The doubling cost of $f$ is $p(t)=2f(t)-f(2t)=2\delta(t)-\delta(2t)\ge\delta(t)$.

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
Both costs are nonnegative, so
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
with $44/2025<1/45$. That quadratic bound covers only two of the three enlargements. The estimate of the remaining enlargement, and Corollary 4 with these constants, are not written. The factor $44$ and the threshold $1/45$ are not the factor $40$ and the threshold $1/80$, and neither pair is the tube threshold $1/19$ of Sections 1 through 6.

## 9. What this does not claim

The argument uses no step that is special to $SU(2)$ and false for $U(1)$. It is an extension inside a spectral class that an abelian theory can inhabit. Any distinction between the two groups would have to appear in the input $\kappa\le 1/19$, which is not proved here. Compact $U(1)$ in four dimensions has no mass gap at weak coupling; this note does not produce one.

The bound of Sections 1 through 6 does not depend on the transverse sides, because those sides were held fixed. Section 7 does not extend Lemma 2 off the dyadic grid. The note does not remove the ratio $1/2$ in the older rectangles beyond the loss already computed, and it does not give an upper bound of the same shape. Questions 3 and 4 are untouched. The thresholds $1/80$, $1/45$, and $1/7480$ are not used.

## Evidence

- `ledger/evidence/YM-R114/area_extend.rs`, output `ledger/evidence/YM-R114/area_extend.txt`.
- `ledger/evidence/YM-R114/transverse.rs`, output `ledger/evidence/YM-R114/transverse.txt`.
- `ledger/evidence/YM-R114/november_gate.rs`, output `ledger/evidence/YM-R114/november_gate.txt`.
- Build and run, from the repository root, with the standard library only:
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/area_extend.rs -o grok-desk/build/area_extend
nice -n 19 grok-desk/build/area_extend
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/transverse.rs -o grok-desk/build/transverse
nice -n 19 grok-desk/build/transverse
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/november_gate.rs -o grok-desk/build/november_gate
nice -n 19 grok-desk/build/november_gate
```
- All three outputs end with `ALL CHECKS PASSED`. The certificate block prints `alpha(1/19) > 601720/180500 = 3.333629, above 333/100: true`, the float values $\alpha(1/19)=3.341868$ and $c(1/19)=3.572449$, the two positive models, and the multiplicity model. No external page was opened.

## Not done, not checked

- The comparison $p_1(n,2n,\ell,d)\le(\ell/L)p_1(n,2n,L,d)$ for a non-dyadic transverse side, and therefore the extension of Lemma 2 and Corollary 4 of YM-R112 off the dyadic grid.
- The third enlargement in Lemma 2 after (S) has been applied at the two-enlargement gate, and therefore Lemma 2 and Corollary 4 at threshold $1/45$ with factor $44$.
- Question 4 of the packet: an upper bound of the same shape as the lower bound.
- A Lean statement of the oriented bound. No Lean build was run.
- The contraction (S) for the gas outside the sampled window, and (S) for the multiplicity sector $F_1$ outside sides $1$ through $12$. The oriented bound's proof invokes (S) for $F_0$ only through `square_cost_le` at the box of side $n$.
- Sharpness of $5$ and of $29/25$. Both are majorants.
- The massive Gaussian field and the two-dimensional $\mathbb Z_2$ gauge theory named in the packet.
- Whether $C$ can be lowered by a bound on $U$ inside the square $n\le x,y<2n$ under the Wilson sign, beyond the trivial $U>0$.

## Questions for a reviewer

- The splitting that produces the $5$ uses $\kappa$ in place of $\kappa^{(0)}$ and drops two nonnegative terms. Is a smaller universal linear coefficient available by the same comparison, still valid for every integer side?
- `square_cost_le` uses symmetry of $F_0$ to identify $p_2(2n,n)$ with $\kappa^{(0)}$. The Result lists that symmetry. A reading that drops it is not covered.
- The negative family is a weighted trace. For a Hilbert-space trace, take an integer multiplicity whose logarithm is within $e^{-100}$ of $200$, and then increase that integer. The margins printed for $M=80$ are $0.016$ in $\kappa$ and $0.001$ in the floor. Please check that those margins absorb the rounding.

## Self-review

The referee's checks that were actually tried:

- The quotient bound was tested with the logarithm positive and with it negative. Both directions follow from $tf'-f=\sum p_i\log p_i\le 0$, without a sign on $f$. An earlier draft had required the logarithms to be negative. That restriction was unnecessary and is not in the proof.
- At $x=L$ the interpolation adds a nonnegative multiple of $B$ and is strictly looser than $G(L)$, unless $B=0$. The inequality remains valid. At $x=2L-1$ one uses $W(2L)$, one step past $x$. That is the chord already proved for $x\le 2L$.
- The case $y=2n$ reduces to $U(x,2n)-G(x)\ge(x/n)\alpha(\kappa)$, which is weaker than the lower bound on $U(x,2n)$ alone because $G\ge 0$ and $\alpha(\kappa)<v_0(\kappa)-\kappa$. No circular use of the second comparison.
- Replacing $C=2\alpha$ by $C=\alpha$ fails as a general argument from $U>0$ alone. At $x=y=2n-1$, the area term $\alpha\,xy/(2n^2)$ tends to $2\alpha$ for large $n$, so subtracting only $\alpha$ leaves a positive right-hand side with no lower bound on $U$ in that square.
- The multiplicity family was built to break $\rho<1$ at $(n,n)$ while preserving the anchor. It does. The same model does not break the oriented bound: the program's worst gap on that region is positive. A constant positive $U$ is not a counter-model to a two-sided bound of this type, and it is not used as one. If $U$ were constant, $\kappa^{(0)}=0$, and (1) held, `area_law_at` would force the constant to grow under doubling. That obstruction is why the negative example is a second mode with a large weight, not a constant.
- The factor $5$ was compared with the rectangle constant $17/25$, not with $c(\kappa)$ itself. The new bound is weaker on the old rectangles, as the gap $(108/25)\kappa+(29/25)\kappa^2$ shows.
- For question 2, the gas identity was expanded term by term before the program was trusted. A model with a small prefactor was not used: the gas written here has prefactor $1$. The surface decrease is one pair of boxes, which is enough to kill a universal monotonicity statement, and is not a statement about every surface box. The proportional comparison was not called true on the strength of those two families.
- Line by line against the Result: the trace weights, symmetry, (S) for $F_0$, $0<\kappa\le 1/19$, (1), and (2) are each used. The sign $0<\rho<1$ on every box is used only for the additive form. The transverse sides do not vary. The proof does not call the short-side recurrence at $1/80$ or the November recurrence at $1/45$.
