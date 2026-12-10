# YM-R119g. Review of the periodic limit state

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R119g.md](../tasks/YM-R119g.md). Status: an unreviewed draft. This note reviews [YM-R119](YM-R119-limit-state-area-law.md) (second version). Section 1 is the check of Lemma 1. Items 2 through 7 of the packet are not in this draft. Everything that assumes the seed is conditional on the seed. The seed is open, and nothing here is a mass gap.

## Result

Lemma 1 does not use the seed. The statements below are checks of that lemma, not a convergence theorem.

1. **The spectral bound, given the trace formula and the kernel bound.** Assume $\ell$ is even, $h=\ell/2$, $p=2\log Z(h)-\log Z(\ell)\le\frac15$, and the support of $f$ has thickness $s\le h$. Assume $Z(\ell)\langle f\rangle_\ell=\operatorname{Tr}(\mathsf T^{\ell-s}\mathsf K_f)$ for every period strictly larger than $s$, the normalization $\mathsf K_1=\mathsf T^s$, the bound $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$, and that $\mathsf T$ is self-adjoint, positive semidefinite, and trace class. Then $\lambda_0$ is simple and
$$
\big|\langle f\rangle_{2\ell}-\langle f\rangle_\ell\big|\le 5\,p\,\|f\|.
$$
The comparison $\frac{4p}{1-p}\le 5p$ is an equality at $p=\frac15$ and fails for every larger $p$. The factor $5$ is this comparison, applied after the triangle inequality. It is not a claim that some observable meets $5p$.
2. **The integral identity at equal period and thickness holds for a finite transfer matrix.** Let $T$ be any finite matrix of transition weights and let $f$ be a function of the states along a chain of $s$ steps. The periodic sum at period $s$, with the last state identified with the first, equals $\operatorname{Tr} K_f$. The same identity at period $\ell>s$ is $\operatorname{Tr}(T^{\ell-s}K_f)$. A parenthetical in Section 1 of YM-R119 says that the formula is false at $\ell=s$. That assertion is not confirmed in this class. The estimates of Lemma 1 do not use the case $\ell=s$.
3. **What the constant does not use.** No step of this check is true for $SU(2)$ and false for compact $U(1)$. The positivity of the character coefficients of $e^{\beta a_0}$ is claim C23 as cited by YM-R107; it was not re-proved.

## Labels

| Statement | Label |
|---|---|
| $e^{-p}\ge 1-p$ for every real $p$, with equality only at $p=0$ | **conjectured**: the convexity argument in Section 1. The endpoint $e^{1/5}<5/4$ is **reproduced** by `lemma1_algebra.rs` |
| $\frac{4p}{1-p}\le 5p$ for $0\le p\le\frac15$, with equality at $\frac15$ | **reproduced** by the integer comparison $5k\le 1000$ for $k\le 200$, and by $800/800=1=1000/1000$ |
| The spectral bound of Lemma 1, under the hypotheses of Result item 1 | **conjectured**: a paper check of the written argument |
| The trace identity at period equal to the thickness, for a finite transfer matrix | **conjectured**: the chaining argument in Section 1.3. The four integer rows in `lemma1_algebra.rs` are **reproduced** |
| Self-adjointness, the continuous kernel, and trace class of the Wilson transfer operator | read from YM-R107, the proof paragraph of its Lemma 1; not re-proved. Mercer and claim C23 were not re-proved |
| The seed; uniqueness across boundary conditions; a mass gap | not addressed (open) |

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

## Evidence

Binaries are built in a scratch folder outside the repository.

- `ledger/evidence/YM-R119g/lemma1_algebra.rs`, output `ledger/evidence/YM-R119g/lemma1_algebra.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/lemma1_algebra.rs -o build/lemma1_algebra
nice -n 19 build/lemma1_algebra
```

The transcript ends with `ALL CHECKS PASSED`. It records the equality $1=1$ at $p=\frac15$, the failure of the same comparison at $201/1000$, the integers in the majorant of $e^{1/5}$, and the four rows `middle_period_2`, `middle_period_4`, `step_period_1`, and `step_period_2`.

## Not done, not checked

- Lemma 2, Theorem 3, Theorem 4, Theorem 5, and the independent exact test on a gauge model are not in this draft. The verdict is not given.
- Claim C23 and Mercer's theorem were not re-proved. The Wilson operator was not shown to lie outside the finite transfer-matrix class in which the identity at $\ell=s$ holds.
- The constant $5$ was not tested on an expectation. The chain loses the denominator $1+\epsilon(k)$ and uses $p/(1-p)$ rather than $e^p-1$, so equality at $p=\frac15$ is equality of the last comparison, not saturation by an observable.
- The seed is not decided.

## Questions for a reviewer

- The parenthetical that the trace formula fails at $\ell=s$ is not confirmed for a finite transfer matrix. Is the intended counterexample outside that class, and does any later estimate depend on it?
- Should the Result of YM-R119 name self-adjointness, which its proof uses and which YM-R107 states?
- The triangle inequality is the step between $\frac{2p}{1-p}$ and $\frac{4p}{1-p}$. Is an observable known for which the difference of the two expectations is close to $5p$?

## Self-review

The step most likely to reverse an inequality was $e^{-p}\ge 1-p$. The function $g(p)=e^{-p}-1+p$ has vanishing value and derivative at $0$, and positive second derivative, so it is positive for $p>0$. The series at $p=\frac15$ was computed after that argument, as a check that the endpoint used by the constant lies on the side the convexity predicts. The next most likely error was dropping a factor of $2$ between the two comparisons with $\bar f$ and the difference of the expectations. The triangle inequality supplies that factor, and $\frac{4p}{1-p}\le 5p$ was then checked by cross-multiplication, with equality at $p=\frac15$ and failure at $201/1000$. The trace identity at equal period and thickness was the claim most likely to be false, because the note says it is false. On a finite matrix it is the diagonal sum of the open chain. The four rows match, including a transition observable at period $2$, where the numerator is $2$ and not zero. The period-$1$ row vanishes on both sides; its off-diagonal entries are $1$, so that row does not say the operator is zero. No step distinguishes $SU(2)$ from $U(1)$. The seed was not used.
