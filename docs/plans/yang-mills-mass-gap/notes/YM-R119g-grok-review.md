# YM-R119g. Review of the periodic limit state

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R119g.md](../tasks/YM-R119g.md). Status: an unreviewed draft. This note reviews [YM-R119](YM-R119-limit-state-area-law.md) (second version). Section 1 is the check of Lemma 1. Section 2 is the check of Lemma 2. Items 3 through 7 of the packet are not in this draft. Everything that assumes the seed is conditional on the seed. The seed is open, and nothing here is a mass gap.

## Result

Items 1 to 3 check Lemma 1. That lemma does not use the seed, and these items are not a convergence theorem. Items 4 to 6 check Lemma 2 and are conditional on the seed where they say so.

1. **The spectral bound, given the trace formula and the kernel bound.** Assume $\ell$ is even, $h=\ell/2$, $p=2\log Z(h)-\log Z(\ell)\le\frac15$, and the support of $f$ has thickness $s\le h$. Assume $Z(\ell)\langle f\rangle_\ell=\operatorname{Tr}(\mathsf T^{\ell-s}\mathsf K_f)$ for every period strictly larger than $s$, the normalization $\mathsf K_1=\mathsf T^s$, the bound $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$, and that $\mathsf T$ is self-adjoint, positive semidefinite, and trace class. Then $\lambda_0$ is simple and
$$
\big|\langle f\rangle_{2\ell}-\langle f\rangle_\ell\big|\le 5\,p\,\|f\|.
$$
The comparison $\frac{4p}{1-p}\le 5p$ is an equality at $p=\frac15$ and fails for every larger $p$. The factor $5$ is this comparison, applied after the triangle inequality. It is not a claim that some observable meets $5p$.
2. **The integral identity at equal period and thickness holds for a finite transfer matrix.** Let $T$ be any finite matrix of transition weights and let $f$ be a function of the states along a chain of $s$ steps. The periodic sum at period $s$, with the last state identified with the first, equals $\operatorname{Tr} K_f$. The same identity at period $\ell>s$ is $\operatorname{Tr}(T^{\ell-s}K_f)$. A parenthetical in Section 1 of YM-R119 says that the formula is false at $\ell=s$. That assertion is not confirmed in this class. The estimates of Lemma 1 do not use the case $\ell=s$.
3. **What the constant does not use.** No step of this check is true for $SU(2)$ and false for compact $U(1)$. The positivity of the character coefficients of $e^{\beta a_0}$ is claim C23 as cited by YM-R107; it was not re-proved.
4. **Lemma 2 inside its hypothesis, conditional on the seed.** Assume the seed at $t$, with $\theta=40\kappa_0\le\frac12$. Let $y$ be a dyadic box, $h=y_i\ge t$, and let the other three sides lie between $2t$ and $4h$. Then $p_i(y)\le\frac{27}{40}\theta^{h/t}$. If those three sides are at most $2h$, the stronger bound $p_i(y)\le\theta^{h/t}/40$ holds. The factor $27$ is $3\times3\times3$: one application of the one-side growth, from $2h$ to $4h$, and two factors from $(\star)$, each at most $3$. The written proof does not display the product. Both uses of $(\star)$ are inside Lemma 2 of YM-R112 as written there and as stated by `seed_all_widths`.
5. **The same constant on a larger class, conditional on the seed.** Keep the seed, the dyadic hypothesis, $h\ge t$, and the lower bound $2t$ on the other sides. Let $d\ge b\ge c$ be those sides, write $\alpha(\ell)=\max\{1,\ell/h-1\}$, and put $\mu=\big(\max(d,2h)/h-1\big)\,\alpha(b)\,\alpha(c)$. If $\mu\le27$, then $p_i(y)\le(\mu/40)\,\theta^{h/t}\le\frac{27}{40}\theta^{h/t}$. Every box of item 4 has $\mu\le27$. The class also contains a box with one side $8h$ or $16h$, provided the other two are at most $2h$, and a box with sides $8h$, $4h$, and at most $2h$. It does not contain a side $32h$, nor the box with sides $8h$, $8h$, and $2h$.
6. **The bound fails outside the hypothesis.** On the gas of Section 6 of YM-R112, at $u=\frac1{1400}$ and $t=1$, the seed cost satisfies $\kappa(1)<\frac1{80}$. With $\kappa_0=\frac1{80}$ and $\theta=\frac12$, the box $(1,8,8,4)$ has cost $32\kappa(1)>\frac{27}{80}=\frac{27}{40}\theta$, and the box $(1,8,8,8)$ has cost $64\kappa(1)$, also above that number. Both have a side larger than $4h$. The corner $(1,4,4,4)$, which is inside the hypothesis, has cost $8\kappa(1)$ and stays below the bound. The thresholds $\frac1{45}$ and $\frac1{19}$ are not used.

## Labels

| Statement | Label |
|---|---|
| $e^{-p}\ge 1-p$ for every real $p$, with equality only at $p=0$ | **conjectured**: the convexity argument in Section 1. The endpoint $e^{1/5}<5/4$ is **reproduced** by `lemma1_algebra.rs` |
| $\frac{4p}{1-p}\le 5p$ for $0\le p\le\frac15$, with equality at $\frac15$ | **reproduced** by the integer comparison $5k\le 1000$ for $k\le 200$, and by $800/800=1=1000/1000$ |
| The spectral bound of Lemma 1, under the hypotheses of Result item 1 | **conjectured**: a paper check of the written argument |
| The trace identity at period equal to the thickness, for a finite transfer matrix | **conjectured**: the chaining argument in Section 1.3. The four integer rows in `lemma1_algebra.rs` are **reproduced** |
| Self-adjointness, the continuous kernel, and trace class of the Wilson transfer operator | read from YM-R107, the proof paragraph of its Lemma 1; not re-proved. Mercer and claim C23 were not re-proved |
| Lemma 2 of YM-R119 inside its stated hypothesis | **conjectured**: the paper check in Section 2. The product $3\times3\times3=27$, the comparison $\frac{29}{50}\le40$, and $2^{a+1}-1$ are **reproduced** |
| The bound on the class $\mu\le27$ | **conjectured**: the same paper argument, with the census of shapes **reproduced** |
| The statements `grow3`, `wfac`, and `seed_all_widths` | read from `SeedAllWidths.lean`; the file was not built. The kernel-checked label remains the author's |
| The gas ratios $8$, $4$, $16$, $32$, and $64$, and the cleared comparisons at $u=\frac1{1400}$ | **reproduced** by `lemma2_class.rs` |
| $\kappa(1)<\frac1{80}$ and $32\kappa(1)>\frac{27}{80}$ for that gas | **conjectured**: the integral comparison for $\log(1+x)$ in Section 2.4, together with the reproduced integer comparisons |
| The seed for the Wilson theory; uniqueness across boundary conditions; a mass gap | not addressed (open) |

## 1. Lemma 1, the volume comparison

The Result of YM-R119 states the third bound only: if $x_i$ is even, $x'$ is $x$ with side $i$ halved, and $p=p_i(x')\le\frac15$, then every local observable whose support has extent at most $x_i/2$ in direction $i$ satisfies $|\langle f\rangle_{D_ix}-\langle f\rangle_x|\le 5p\,\|f\|$. In the notation of the lemma, $x$ has side $\ell=2h$ and $D_ix$ has side $2\ell$, so this is $|\langle f\rangle_{2\ell}-\langle f\rangle_\ell|\le 5p\,\|f\|$. The first two displays of the lemma, the comparisons with $\bar f$, are not in the Result. They are used to reach the third.

### 1.1. The operator, from the slicing already written

YM-R107, in the proof paragraph of its Lemma 1, fixes direction $1$ as time. The transfer operator is $\mathsf T=\mathsf M\mathsf K\mathsf M$. The factor $\mathsf M$ multiplies by the exponential of $\frac\beta2$ times the sum of $a_0$ over the spatial plaquettes. The factor $\mathsf K$ integrates the plaquettes that contain a time link. The same paragraph says that $\mathsf K$ is nonnegative because $U\mapsto e^{\beta a_0(U)}$ has positive character coefficients, and that $\mathsf T$ is a self-adjoint positive semidefinite operator with a continuous kernel on a compact space, hence trace class, with $\operatorname{Tr}\mathsf T^{L_1}=Z$. The parenthetical there says that nonnegative means positive semidefinite. Claim C23 and Mercer's theorem were not re-proved. The signs of a center twist are absent from the periodic theory, which is the case YM-R119 cites.

Let $f$ be supported on $s+1$ consecutive slices, $s<\ell$. Cut the time circle into that arc and the complementary arc of length $\ell-s$. The complementary arc is a power of $\mathsf T$. The support arc contributes an operator $\mathsf K_f$ between its outer slices. Split the outer spatial weights as in $\mathsf T=\mathsf M\mathsf K\mathsf M$, and leave each interior slice with the product of the two adjacent factors of $\mathsf M$. For the constant function $1$ this is $\mathsf T^s$. For a general $f$ of sup norm $\|f\|$, the pointwise bound $|f|\le\|f\|$ and the positivity of the weights give $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\langle|\psi|,\mathsf T^s|\varphi|\rangle$. Self-adjointness and positive-semidefiniteness give $\|\mathsf T^s\|=\lambda_0^s$, so the right-hand side is at most $\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$.

The Result sentence of YM-R119 names nonnegativity and a pointwise positive kernel. It does not name self-adjointness. The orthonormal eigenbasis used in the proof requires it, and the cited paragraph of YM-R107 states it. The kernel bound uses both properties. The operator-norm bound on $\mathsf T^s$ uses self-adjointness and positive-semidefiniteness, not positivity of the kernel. Positivity of the kernel is what moves $\|f\|$ outside the integral.

### 1.2. The spectral argument

The weights $w_a=\lambda_a^h/Z(h)$ are nonnegative and sum to $1$, because $Z(h)=\operatorname{Tr}\mathsf T^h$. Their square sum is $Z(\ell)/Z(h)^2$. Since $\ell=2h$, this is $e^{-p}$.

Let $g(p)=e^{-p}-1+p$. Then $g(0)=0$, $g'(p)=1-e^{-p}$, and $g'(0)=0$. The second derivative $g''(p)=e^{-p}$ is positive. So $g'(p)>0$ for $p>0$, and $g(p)>0$ for $p>0$. Thus $e^{-p}>1-p$ for $p>0$, and $e^{-p}\ge 1-p$ for every real $p$, with equality only at $0$. The cost $p$ is nonnegative because $\sum_aw_a^2\le 1$. The proof of YM-R119 writes $e^{-p}\ge 1-p$ and may use it.

The square sum is at most the largest weight, so $w_0\ge e^{-p}\ge 1-p$. For $p\le\frac15$ one has $1-p\ge\frac45>\frac12$, so $w_0>\frac12$. A second weight at least as large would exceed total mass $1$. Hence $\lambda_0$ is simple. Simplicity needs only $p<\frac12$. The threshold $\frac15$ is stricter, and it is used for the constant $5$, not for simplicity.

The quantity $\epsilon(h)=(1-w_0)/w_0$ decreases as $w_0$ increases. The lower bound $w_0\ge 1-p$ gives $\epsilon(h)\le p/(1-p)$. The sharper lower bound $w_0\ge e^{-p}$ gives $\epsilon(h)\le e^p-1$. At $p=\frac15$, the series of Section 1.4 gives $e^{1/5}<5/4$, so $e^p-1<\frac14=p/(1-p)$. The proof uses the weaker bound. That does not disturb the inequality.

For $0\le\lambda_a<\lambda_0$ the ratio $(\lambda_a/\lambda_0)^k$ decreases in $k$, so $\epsilon(k)$ decreases. The expansion
$$
\langle f\rangle_k-\bar f=\frac{\sum_{a\ge 1}\lambda_a^{k-s}\langle\psi_a,\mathsf K_f\psi_a\rangle-\bar f\,\lambda_0^k\,\epsilon(k)}{\lambda_0^k\,(1+\epsilon(k))}
$$
is the separation of the eigenvalue $a=0$ in $\operatorname{Tr}(\mathsf T^{k-s}\mathsf K_f)/Z(k)$. The numerator is at most $\|f\|\,\lambda_0^k\big(\epsilon(k-s)+\epsilon(k)\big)$ in absolute value, and the denominator is at least $\lambda_0^k$. For $k\ge s+h$ one has $k-s\ge h$ and $k\ge h$, so both $\epsilon$ factors are at most $\epsilon(h)$. Each of $\langle f\rangle_\ell$ and $\langle f\rangle_{2\ell}$ is therefore within $\frac{2p}{1-p}\|f\|$ of the same number $\bar f$.

The triangle inequality is the step the written proof does not display. It gives
$$
\big|\langle f\rangle_{2\ell}-\langle f\rangle_\ell\big|\le\frac{4p}{1-p}\,\|f\|.
$$
For $0\le p\le\frac15$, $\frac{4p}{1-p}\le 5p$. Cross-multiplication for $p>0$ is $4\le 5(1-p)$, that is $p\le\frac15$. At $p=\frac15$ both sides equal $1$ after dividing by $p$, and the undivided sides are equal as well: $\frac{4\cdot(1/5)}{4/5}=1=5\cdot\frac15$. For every $p>\frac15$ the comparison $4p/(1-p)\le 5p$ is false. The lemma does not claim the bound past that threshold.

The hypothesis $s\le h$ is the condition $k\ge s+h$ at $k=\ell=2h$. At $k=2\ell$ the same condition holds as soon as $s\le 3h$, so the doubled period is not the reason for $s\le h$. The Result's restriction, extent at most $x_i/2$, is this hypothesis.

### 1.3. Equal period and thickness

For a finite set of states, let $T(x,y)$ be the transition weight and let $f$ be a function of a chain $x_0,\ldots,x_s$. Define
$$
K_f(x_0,x_s)=\sum_{x_1,\ldots,x_{s-1}}f(x_0,\ldots,x_s)\prod_{i=0}^{s-1}T(x_i,x_{i+1}).
$$
The trace is the sum of the diagonal. Setting $x_s=x_0$ produces the periodic sum at period $s$. So $\operatorname{Tr} K_f$ equals that numerator. For $\ell>s$ the same chaining, with $\ell-s$ further transitions, is $\operatorname{Tr}(T^{\ell-s}K_f)$.

Section 1.4 runs this on the weights $T(0,0)=10$ and $T=1$ otherwise. The middle-state observable at period $2$, which equals its thickness, has numerator $99$ and trace $99$, on partition function $103$. At period $4$ both the trace $\operatorname{Tr}(T^2 K_f)$ and the periodic numerator equal $10197$, on partition function $10447$. The step observable, equal to $1$ when the first step changes state, has off-diagonal entries $1$. At period $1$ both the numerator and the trace are $0$. At period $2$ both equal $2$, on partition function $103$.

The parenthetical in YM-R119 says that at $\ell=s$ the outer slices are identified and the formula is false in general. In the class just defined the identification is the trace, and the formula is the definition of that trace. A counterexample needs an observable, or a convention for the outer weights, that this chaining does not include. No such example was built. The example mentioned from a review was not opened. Lemma 1 does not apply the formula at $\ell=s$: its periods are $\ell$ and $2\ell$, and $s\le h=\ell/2$, so the complementary length is at least $h\ge 1$ whenever the side $\ell$ is at least $2$.

The spectral estimate, as distinct from the integral identity, does need a positive complementary length. At $\ell=s$ the factor $\epsilon(\ell-s)$ becomes $\epsilon(0)$, which counts every excited eigenvalue with weight $1$. The comparison with $\epsilon(h)$ is then unavailable. That is why the bound is stated for $s\le h$ and is not stated at thickness equal to the period.

### 1.4. The endpoint series

The inequality $e^{1/5}<5/4$ is equivalent to $e^{-1/5}>4/5=1-\frac15$. The Taylor sum of $e^{1/5}$ through order $12$, plus a geometric majorant of the tail, lies strictly below $5/4$. The ratio of successive terms is $1/(5(k+1))\le 1/5$, so the tail after term $12$ is strictly less than $\frac54$ times term $13$. The program clears the positive denominator $4\cdot 5^{12}\cdot 13!$ and compares the resulting integers. This is one point. The inequality $e^{-p}\ge 1-p$ on the whole line is the convexity argument of Section 1.2, not this series.

No step of Sections 1.1 through 1.4 distinguishes $SU(2)$ from compact $U(1)$.

## 2. Lemma 2, the costs of dyadic boxes

Conditional on the seed at $t$. The lemma does not claim a mass gap. No step below is true for $SU(2)$ and false for compact $U(1)$.

YM-R112 states $(\star)$ for $n=2^kt$ and for dyadic transverse sides $\ell_3,\ell_4\ge2t$:
$$p_1(n,2n,\ell_3,\ell_4)\le\max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\,\frac{\theta^{n/t}}{40}.$$
The same note states the one-side form, for arbitrary $x_2$ and $x_4$,
$$p_1\big(n,x_2,2^{a+1}n,x_4\big)\le\big(2^{a+1}-1\big)\,p_1(n,x_2,2n,x_4),$$
and (S): if a cost is at most $\frac19$, the cost after doubling its own side is at most $\frac{29}{50}$ times the square of the cost. The file `SeedAllWidths.lean` was read and not built. In the namespace `YMR112W`, `grow3` is the display above, with the second and fourth sides arbitrary; `wfac` is $1$ when the transverse side is at most $2n$ and is $\ell/n-1$ otherwise; `seed_all_widths` is $(\star)$ for $\kappa\le\frac1{80}$. The file `CostGrowth.lean` has a narrower `grow3`, whose second side is fixed at $2n$. The citation `YMR112W.grow3` in YM-R119 is the wider statement. The induction step of that statement was read through the call to `nlinarith`. The closed form was not taken from that call. It is the recurrence $Q_{a+1}\le2Q_a+Q_0$ of YM-R112, and $Q_a=2^{a+1}-1$ starting from $Q_0=1$.

### 2.1. The case $d\le2h$

Let $d$ be the largest of the three sides other than $h$, and let $b,c$ be the other two. Symmetry gives $p_i(y)=p_1(h,d,b,c)$. The hypothesis $d\ge2t$ makes $n=d/2$ an integer of the form $2^kt$ with $k\ge0$, and $d\le2h$ makes $h/n$ a power of two. Apply $(\star)$ to $(n,2n,b,c)$. Both $b$ and $c$ are at most $2n$ and at least $2t$, so both factors are $1$, and the cost is at most $\theta^{n/t}/40$. The phrase "however small" in YM-R119 is bounded by this lower threshold: a side equal to $t$ has exponent $0$ and is outside `seed_all_widths`, which requires the exponent to be at least $1$.

Doubling the first side from $n$ to $h$ is `Hyp.sharp`, which is stated for every box, not only for boxes of shape $(n,2n,\cdot,\cdot)$. The input bound is at most $\theta/40\le\frac1{80}\le\frac19$, so (S) applies. If $e\le\theta^{m}/40$, then
$$\frac{29}{50}e^2\le\frac{29}{50}\,\frac{\theta^{2m}}{1600}.$$
The target $\theta^{2m}/40$ is $40$ times the same numerator over $1600$. The comparison $\frac{29}{50}\le40$ is $29\le2000$. It holds, and it is independent of $\theta$ and of $m$. After the step the new bound is again of the form $\theta^{m'}/40\le\frac1{80}$, so (S) applies at every doubling. The result is $p_1(h,d,b,c)\le\theta^{h/t}/40$.

### 2.2. The case $d>2h$

The sides are $t$ times powers of two, and $d\le4h$, so $d/h$ is a power of two lying in $(2,4]$. The only such power is $4$, and $d=4h$. This use of the dyadic hypothesis is the one the proof names. The first case uses it as well, to keep $n$ and $h/n$ on the grid.

The one-side growth is stated for the third side. Symmetry in the second and third coordinates follows from the two exchanges of the first coordinate with each of them: $F(a,b,c,d)=F(b,a,c,d)=F(c,a,b,d)=F(a,c,b,d)$, and the cost of doubling the first side is unchanged because that side is not moved. Therefore
$$p_1(h,4h,b,c)=p_1(h,b,4h,c)\le3\,p_1(h,b,2h,c)=3\,p_1(h,2h,b,c).$$
The factor $3$ is $2^{2}-1$, the value at one doubling. It is not $2$. The recurrence gives $Q_1\le2Q_0+Q_0=3Q_0$.

Now $(\star)$ at $n=h$ bounds $p_1(h,2h,b,c)$. For a transverse side $\ell\le4h=4n$, the factor $\max\{1,\ell/n-1\}$ is at most $3$, and it equals $3$ when $\ell=4n$. This is `wfac`: at $c=k+2$ the value is $2^2-1=3$. The product of the growth factor and the two width factors is $3\times3\times3=27$. YM-R119 does not write the product. The last sentence of its proof names the growth and the two factors, and the lemma states $\frac{27}{40}$. The arithmetic is that product and nothing further. The bound is $\frac{27}{40}\theta^{h/t}$.

Both boxes in the proof, $(d/2,d,b,c)$ and $(h,2h,b,c)$, have second side exactly twice the first and transverse sides at least $2t$. They lie in the stated range of Lemma 2 of YM-R112. The second of them is allowed to have a transverse side $4h$, which is the case $c=k+2$ of `wfac`, not a side beyond that statement.

### 2.3. The class $\mu\le27$

The same two steps, with the growth factor $d/h-1$ in place of $3$ and with the width factors left in the form $\alpha$, give
$$p_1(h,d,b,c)\le\frac{\mu}{40}\,\theta^{h/t}$$
whenever $d\ge2h$. When $d\le2h$, Section 2.1 gives the stronger bound with numerator $1$, and the formula for $\mu$ returns $1$. Thus $\mu\le27$ implies the constant of the lemma.

On the stated range every other side is at most $4h$, so each of the three factors is at most $3$ and $\mu\le27$, with equality at $(4h,4h,4h)$. Replacing $27$ by $26$ would make this argument fail at that corner, whether or not a trace meets the bound. The gas of Section 2.4 has ratio $8$ there, so the constant is the constant of the argument, not a value read off an observable.

The shapes with a side larger than $4h$ and with $\mu\le27$, up to replacing a side in $[2t,2h]$ by any other such side, are $(8h,\le2h,\le2h)$ with $\mu=7$, $(8h,4h,\le2h)$ with $\mu=21$, and $(16h,\le2h,\le2h)$ with $\mu=15$. The next power $(32h,\le2h,\le2h)$ has factor $31$. The box $(8h,8h,2h)$ has $\mu=7\times7=49$. Neither is in the class. The census of nonincreasing exponent triples through $32h$ finds $10$ shapes inside the cap $4h$, all with $\mu\le27$, and $8$ triples outside the cap with $\mu\le27$, representing the three shapes just listed.

This is the largest class on which the written argument produces a numerator of at most $27$. It is not claimed to be the largest class of boxes on which every trace obeys the bound. The gas at $(t,8t,8t,2t)$ has ratio $16\le27$, while its majorant is $\frac{49}{40}$. No proof for that box was found, and no counterexample there was built.

### 2.4. A box on which the bound fails

The gas of YM-R112, Section 6, is $Z(x)=\prod_i(1+u^{x_i})^{V/x_i}$ with $V=x_1x_2x_3x_4$ and $0<u<1$. That section says it is, in each direction, the trace of the powers of a tensor product of $2\times2$ nonnegative diagonal matrices. The consequences (M) and (S) of that trace structure were not re-proved, except for the one (S) comparison below. Symmetry in the four sides is the product. The cost is exactly $p_1(x)=x_2x_3x_4\,\varphi(x_1)$, with $\varphi(s)=2\log(1+u^s)-\log(1+u^{2s})$: the three terms that do not belong to the first side cancel in $2F(x)-F(D_1x)$, and $\varphi(s)=\log\big((1+u^s)^2/(1+u^{2s})\big)>0$ because $(1+u^s)^2>1+u^{2s}$.

At $t=1$ the ratio of two costs with the same first side is the ratio of the products of the other three sides. The seed box $(1,2,2,2)$ has product $8$. The boxes $(1,4,4,4)$, $(1,8,2,2)$, $(1,8,8,2)$, $(1,8,8,4)$, and $(1,8,8,8)$ have ratios $8$, $4$, $16$, $32$, and $64$.

Take $u=\frac1{1400}$. Then $(1+u)^2/(1+u^2)=1+x$ with $x=2u/(1+u^2)=2800/1960001$, and $\kappa(1)=8\log(1+x)$. For $t>0$,
$$\frac1{1+t}-(1-t)=\frac{t^2}{1+t}>0,$$
so $\int_0^x(1-t)\,dt< \log(1+x)< \int_0^x 1\,dt$. Thus $x-x^2/2<\log(1+x)<x$. The upper bound gives $\kappa(1)<8x=22400/1960001$, and $22400\times80=1792000<1960001$, so $\kappa(1)<\frac1{80}$. The seed hypothesis holds with $\kappa_0=\frac1{80}$ and $\theta=\frac12$. The comparison $\frac{27}{40}\theta$ is then $\frac{27}{80}$.

The lower bound is $x-x^2/2=2800\times1958601/1960001^2$. Clearing the positive denominator shows $32$ times the resulting lower bound of $\kappa(1)$ is strictly larger than $\frac{27}{80}$, and so is $64$ times that lower bound. Therefore the costs on $(1,8,8,4)$ and on $(1,8,8,8)$ are strictly larger than $\frac{27}{40}\theta^{h/t}$. Both boxes are dyadic, the side $h$ is $t$, and a side is strictly larger than $4h$. They lie outside the hypothesis, and outside the class $\mu\le27$.

The same upper bound gives $8\kappa(1)<8\times8x$, and $8\times8x<\frac{27}{80}$. The corner $(1,4,4,4)$ stays under the bound. The ratio $16$ on $(1,8,8,2)$ is at most $16\kappa_0=\frac{16}{80}<\frac{27}{80}$ whenever the seed holds, so this $u$ does not make that box a counterexample.

At the seed box, $\varphi(2)=\log(1+y)$ with $y=2u^2/(1+u^4)=3920000/(1400^4+1)$. The doubled cost is $8\varphi(2)<8y$. The program compares $\frac{29}{50}$ times the square of the lower bound of $\kappa(1)$ with $8y$ and finds the sharp inequality in the direction (S) requires. That is one box. It is not a proof of (S) for every box of the gas.

## Evidence

Binaries are built in a scratch folder outside the repository.

- `ledger/evidence/YM-R119g/lemma1_algebra.rs`, output `ledger/evidence/YM-R119g/lemma1_algebra.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/lemma1_algebra.rs -o build/lemma1_algebra
nice -n 19 build/lemma1_algebra
```

The transcript ends with `ALL CHECKS PASSED`. It records the equality $1=1$ at $p=\frac15$, the failure of the same comparison at $201/1000$, the integers in the majorant of $e^{1/5}$, and the four rows `middle_period_2`, `middle_period_4`, `step_period_1`, and `step_period_2`.

- `ledger/evidence/YM-R119g/lemma2_class.rs`, output `ledger/evidence/YM-R119g/lemma2_class.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/lemma2_class.rs -o build/lemma2_class
nice -n 19 build/lemma2_class
```

The transcript ends with `ALL CHECKS PASSED`. It records the product $27$, the growth values $1,3,7,15,31$, the agreement of `wfac` with $\max\{1,\ell/n-1\}$, the eight extra triples, the five gas ratios, and the five boolean rows for the seed, the corner, the two outside boxes, and (S) at the seed box.

## Not done, not checked

- Theorem 3, Theorem 4, Theorem 5, and the independent exact test on a gauge model are not in this draft. The verdict is not given.
- Claim C23 and Mercer's theorem were not re-proved. The Wilson operator was not shown to lie outside the finite transfer-matrix class in which the identity at $\ell=s$ holds.
- The constant $5$ was not tested on an expectation. The chain loses the denominator $1+\epsilon(k)$ and uses $p/(1-p)$ rather than $e^p-1$, so equality at $p=\frac15$ is equality of the last comparison, not saturation by an observable.
- The constant $27$ was not tested on a trace that meets the corner. The gas ratio there is $8$. (S) and (M) for the gas, beyond the one seed box, were not re-proved. `SeedAllWidths.lean` was not built. The bound on a box with $\mu>27$, including $(8h,8h,2h)$, was neither proved nor refuted.
- The seed is not decided.

## Questions for a reviewer

- The parenthetical that the trace formula fails at $\ell=s$ is not confirmed for a finite transfer matrix. Is the intended counterexample outside that class, and does any later estimate depend on it?
- Should the Result of YM-R119 name self-adjointness, which its proof uses and which YM-R107 states?
- The triangle inequality is the step between $\frac{2p}{1-p}$ and $\frac{4p}{1-p}$. Is an observable known for which the difference of the two expectations is close to $5p$?
- The product $3\times3\times3$ is the step between the three factors and $\frac{27}{40}$. Can the constant be lowered without leaving the hypotheses of $(\star)$ and of the one-side growth?
- The gas at $(t,8t,8t,2t)$ has ratio $16$, below $27$, while the majorant is $\frac{49}{40}$. Does every trace with the seed obey $\frac{27}{40}\theta^{h/t}$ on that box?

## Self-review

The step most likely to reverse an inequality was $e^{-p}\ge 1-p$. The function $g(p)=e^{-p}-1+p$ has vanishing value and derivative at $0$, and positive second derivative, so it is positive for $p>0$. The series at $p=\frac15$ was computed after that argument, as a check that the endpoint used by the constant lies on the side the convexity predicts. The next most likely error was dropping a factor of $2$ between the two comparisons with $\bar f$ and the difference of the expectations. The triangle inequality supplies that factor, and $\frac{4p}{1-p}\le 5p$ was then checked by cross-multiplication, with equality at $p=\frac15$ and failure at $201/1000$. The trace identity at equal period and thickness was the claim most likely to be false, because the note says it is false. On a finite matrix it is the diagonal sum of the open chain. The four rows match, including a transition observable at period $2$, where the numerator is $2$ and not zero. The period-$1$ row vanishes on both sides; its off-diagonal entries are $1$, so that row does not say the operator is zero. No step distinguishes $SU(2)$ from $U(1)$. The seed was not used.

For Lemma 2 the step most likely to be an off-by-one was the factor on a single transverse doubling. The recurrence $Q_{a+1}\le2Q_a+Q_0$ gives $3$ at the side $4n$, and `grow3` states $2^{a+1}-1$, which is the same value. The next most likely error was to read the width factor as $\ell/(2n)-1$. At side $4n$ that reading would give $1$, while `wfac` gives $3$, and the program prints both. The logarithm was used in both directions: the upper bound only to enter the seed, the lower bound only to pass $\frac{27}{80}$. Swapping them does not produce a failing box. The corner ratio $8$ was checked against the same upper bound and stays below $\frac{27}{80}$. The box $(1,8,8,2)$ has ratio $16$, which cannot exceed $\frac{27}{80}$ while $\kappa\le\frac1{80}$; it was not offered as a counterexample. No step of the cost argument distinguishes $SU(2)$ from $U(1)$.
