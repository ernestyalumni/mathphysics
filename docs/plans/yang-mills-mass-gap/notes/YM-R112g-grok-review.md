# YM-R112 review

Grok 4.7, December 9, 2026. Independent rereading of `YM-R112-seed-area-law-all-sides.md` against `YM-R107b-seed-implies-tube-area-law.md`, `cost_growth.rs`, `Rectangle.lean`, and `ShortSide.lean` in this directory. The search program is `lemma1_search.rs`. Nothing here was kernel-checked. The seed is not discussed.

## Verdict

Lemma 1 is correct, including the constant, the number of monotonicity steps, and the transposition.
Monotonicity holds for integer time and a self-adjoint nonnegative trace-class operator.
Corollary 3(a) follows from `box_short_recurrence` and permutation symmetry; 3(b) and 3(c) are valid sufficient conditions.
Result item 3 drops \(2n\le\min(\ell_3,\ell_4)\); the scale it names need not exist.
Flux conclusions match YM-R107b on the rectangle; the Wilson loop is proved in YM-R107b only on the square.

## Findings

1. **Substantive.** Result item 3 and the sentence beginning "So under the seed" assert that every dyadic pair \(2t\le\ell_3,\ell_4\le\Lambda\) admits a scale \(n\le 2t\max\{1,\log(\Lambda^2/(2t^2))/\log(1/\theta)\}\) at which Theorem 2 applies. Corollary 3(c) has the proviso that this number is at most \(\frac12\min(\ell_3,\ell_4)\). The proviso is necessary for the argument. Counter-model inside the axioms used: the symmetric gas of Section 5, with \(\kappa(t)=1/80\), so \(\theta=\frac12\). Costs are exactly extensive, \(Q(a,b)=2^{a+b}\kappa(t)\). At \(t=n=1\), \(\ell_3=2\), \(\ell_4=16\), the only admissible scale is \(n=1\), and \(Q(0,3)=8/80=0.1>1/19\). Theorem 2 does not apply. The same box meets every hypothesis written in Result item 3 with \(\Lambda=16\).

2. **Substantive.** Theorem 2 and Result item 2 place all four conclusions of YM-R107b on the rectangle \(2^mn\times 2^{m+1}n\times\ell_3\times\ell_4\). Conclusions 1–3 are stated there. Conclusion 4 (Wilson loops) is stated in YM-R107b on the square \(L\times L\times\ell_3\times\ell_4\), \(L=2^{m+1}n\). The Hölder step uses a spatial circle of length \(L\) and time extent \(L\). The rectangle does not have that square. The numerical factor \(9^{T/L}e^{-1.78\,RT/n^2}\) is the square-lattice bound, rounded as in finding 4.

3. **Minor.** The chain \(3.57\cdot 4^m=1.78\,x_1x_2/n^2\) is a rounding. Since \(x_1x_2=2\cdot 4^mn^2\), one has \(c\cdot 4^m=(c/2)\,x_1x_2/n^2\). With \(c(1/19)>3.572\), the coefficient \(c/2\) is at least \(1.786\), so \(1.78\) is a legitimate lower bound and \(3.57\cdot 4^m\) is a legitimate lower bound, but they differ: \(1.78\cdot x_1x_2/n^2=3.56\cdot 4^m\).

4. **Minor.** Section 5 says the program checks fact (T). The program checks nonnegativity of costs, the exchange identity, and monotonicity. Exchange is an algebraic identity for every \(F\). It does not test the trace representation. Nonnegativity and monotonicity are consequences of the trace representation, not equivalents.

5. **Minor.** Corollary 3(c) is only a sufficient condition. Its \(k\) is the least integer with \(2^k\ge\log(\Lambda^2/(2t^2))/\log(1/\theta)\), which uses \(\theta^{2^k}\le 2t^2/\Lambda^2\) and throws away the factor \(4^k\) in (b). A smaller \(k\) often already satisfies (b). When \(k=0\) is admissible the stated ceiling is \(2t\), while the scale that works is \(t\). Neither slip makes (b) or (c) false.

6. **Minor.** The constant \(1/20\) in (b) is an arbitrary loosening of \(1/19\). Replacing \(2\) by \(40/19\) in the hypothesis of (b) is legal and slightly stronger. Not needed below.

No fatal error was found in Lemma 1, in monotonicity, in Corollary 3(a), or in the passage from Lemma 1 to the hypothesis of YM-R107b when that hypothesis is actually met.

## 1. Derivation of Lemma 1

Notation as in the note: \(F=\log Z\), \(D_i\) doubles side \(i\), \(p_i(x)=2F(x)-F(D_ix)\), and
\[
Q(a,b)=p_1\bigl(n,2n,2^{a+1}n,2^{b+1}n\bigr),\qquad Q(0,0)=\kappa(n).
\]
The ingredients used here are only \(p_i\ge 0\), the identity
\[
p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)\qquad(i\ne j),
\]
monotonicity \(p_i(D_ix)\le p_i(x)\), and invariance of \(F\) under the transpositions \((1\ 3)\) and \((1\ 4)\). The identity is the expansion of both sides into \(2F(D_jx)-F(D_iD_jx)\); it is `cost_swap`. Nonnegativity drops the term \(-2p_j(x)\).

**Step in direction 3.** Let \(x=(n,2n,\ell_3,\ell_4)\) with \(\ell_3=2^{a+1}n\) and \(\ell_4=2^{b+1}n\). Then \(Q(a+1,b)=p_1(D_3x)\), and
\[
Q(a+1,b)=2Q(a,b)-2p_3(x)+p_3(D_1x)\le 2Q(a,b)+p_3(2n,2n,\ell_3,\ell_4).
\]
Monotonicity in side 3, applied to the \(a+1\) successive halves from \(\ell_3\) down to \(n\), gives
\[
p_3(2n,2n,2^{a+1}n,\ell_4)\le p_3(2n,2n,2^an,\ell_4)\le\cdots\le p_3(2n,2n,n,\ell_4).
\]
The transposition \((1\ 3)\) fixes side 2 and side 4. It sends \((2n,2n,n,\ell_4)\) to \((n,2n,2n,\ell_4)\) and sends the doubled-third-side box \((2n,2n,2n,\ell_4)\) to the doubled-first-side box of that image. Hence
\[
p_3(2n,2n,n,\ell_4)=p_1(n,2n,2n,\ell_4)=Q(0,b).
\]
The recurrence is \(Q(a+1,b)\le 2Q(a,b)+Q(0,b)\). The solution is \(Q(a,b)\le(2^{a+1}-1)Q(0,b)\): the case \(a=0\) is equality, and if the bound holds at \(a\) then
\[
Q(a+1,b)\le\bigl(2(2^{a+1}-1)+1\bigr)Q(0,b)=(2^{a+2}-1)Q(0,b).
\]

**Step in direction 4, at \(a=0\).** The same expansion with \((i,j)=(1,4)\) yields
\[
Q(0,b+1)\le 2Q(0,b)+p_4(2n,2n,2n,2^{b+1}n).
\]
Halving side 4 exactly \(b+1\) times and applying the transposition \((1\ 4)\) produces
\[
p_4(2n,2n,2n,n)=p_1(n,2n,2n,2n)=Q(0,0).
\]
Thus \(Q(0,b+1)\le 2Q(0,b)+Q(0,0)\), so \(Q(0,b)\le(2^{b+1}-1)\kappa(n)\). Combining the two steps is Lemma 1.

**Comparison with the note, line by line.** The inequality direction on the exchange step matches: \(-2p_3(x)\le 0\) is dropped, and \(p_3(D_1x)\) is kept. Monotonicity is applied to the cost whose own side is the one being shortened, and the number of halvings from \(2^{a+1}n\) to \(n\) is \(a+1\), not \(a\) and not \(a+2\). The image of the transposition is exactly the box in \(Q(0,b)\), including when \(\ell_4\ne 2n\). The induction arithmetic \((2^{a+2}-1)=2(2^{a+1}-1)+1\) is correct, and the symmetric step at \(a=0\) really does land on \(Q(0,0)\) rather than on \(Q(0,b)\). The constant is the one this induction gives. It is saturated at \((a,b)=(0,0)\) by every model with \(\kappa(n)>0\).

The note's parenthetical bound \(Q<(\ell_3\ell_4/n^2)\kappa(n)\) is true because \(2^{a+1}-1<2^{a+1}\). The flat gas below saturates the growth \(2^{a+b}\) and shows that no inequality \(Q(a,b)\le C(a,b)\kappa(n)\) with \(C(a,b)<2^{a+b}\) is true for all models with the trace and symmetry hypotheses. Asymptotically \((2^{a+1}-1)(2^{b+1}-1)/2^{a+b}\to 4\), so the constant in Lemma 1 is at most four times the pointwise minimum constant compatible with the gas. That sharpness statement in the note is correct.

## 2. Monotonicity

**Proposition.** Let \(\mathsf T\) be a self-adjoint nonnegative trace-class operator on a complex Hilbert space, and let \(Z(t)=\operatorname{Tr}\mathsf T^t\) for integers \(t\ge 1\). If \(Z(t)>0\), the doubling cost \(p(t)=2\log Z(t)-\log Z(2t)\) satisfies \(p(2t)\le p(t)\).

"Nonnegative" is read as \(\langle\psi,\mathsf T\psi\rangle\ge 0\) for every vector. On a complex Hilbert space this forces \(\mathsf T\) to be self-adjoint, so the spectral theorem supplies eigenvalues \(\lambda_k\ge 0\) with \(\sum_k\lambda_k<\infty\) and \(Z(t)=\sum_k\lambda_k^t\). For \(0\le\lambda\le\|\mathsf T\|\) and \(t\ge 1\), \(\lambda^t\le\|\mathsf T\|^{t-1}\lambda\), so every sum below converges. Zero eigenvalues may be omitted.

**Proof.** Set \(a_k=\lambda_k^t\ge 0\). The claim \(p(2t)\le p(t)\) is \(Z(4t)Z(t)^2\ge Z(2t)^3\), that is \((\sum a_k^2)^3\le(\sum a_k^4)(\sum a_k)^2\). Hölder's inequality in the form \((\sum x_ky_kz_k)^3\le(\sum x_k^3)(\sum y_k^3)(\sum z_k^3)\), applied to \(x_k=a_k^{4/3}\), \(y_k=z_k=a_k^{1/3}\) (with the value \(0\) at \(a_k=0\)), gives the estimate. Equality holds when every positive \(a_k\) takes the same value, i.e. when every positive eigenvalue of \(\mathsf T^t\) is equal.

The note's argument is the same fact seen through convexity. For \(\alpha_k=\log\lambda_k\) on the positive eigenvalues, \(t\mapsto\log\sum_k e^{t\alpha_k}\) is convex on \((0,\infty)\) because its second derivative is the variance of \(\alpha\) under the Gibbs weights \(e^{t\alpha_k}\). The combination \(2t=\frac23 t+\frac13\cdot 4t\) produces \(3F(2t)\le 2F(t)+F(4t)\), which rearranges into \(p(2t)\le p(t)\). The weights \(\frac23,\frac13\) are correct, and the direction is the one monotonicity needs.

The self-adjoint hypothesis is necessary for the statement as used. A trace-class operator with a negative eigenvalue need not satisfy the inequality: on \(\operatorname{diag}(2,-1/2)\),
\[
Z(1)=\tfrac32,\quad Z(2)=\tfrac{17}4,\quad Z(4)=\tfrac{257}{16},
\]
and \(Z(4)Z(1)^2=2313/64<4913/64=Z(2)^3\). Reflection positivity is what excludes that spectrum in the lattice theory. That input is not re-derived in this directory.

## 3. The Lean statements and Corollary 3(a)

`Rectangle.lean`, theorem `cost_swap`: for every \(G\), every exponents \(e\), and every directions \(i,j\),
\[
\operatorname{cost} G\, i\, (\operatorname{dbl}\, j\, e)=2\operatorname{cost} G\, i\, e-2\operatorname{cost} G\, j\, e+\operatorname{cost} G\, j\, (\operatorname{dbl}\, i\, e).
\]
The proof is `ring` after commutativity of doublings. No positivity is used. This is the exchange identity in the note, including the case \(i=j\), which is then an identity \(p_i(D_ix)=2p_i-2p_i+p_i(D_ix)\).

`ShortSide.lean`, theorem `box_short_recurrence`: if \(n\ge 1\), every side cost on a positive box is nonnegative, every side cost obeys
\[
p_i(x)\le\tfrac19\implies p_i(D_ix)\le\tfrac{29}{50}p_i(x)^2,
\]
\(\kappa\le 1/80\), and \(\operatorname{shortCost}(n,i)\le\kappa\) for all four directions \(i\), then \(\operatorname{shortCost}(2n,i)\le 40\kappa^2\). The short cost in direction \(i\) is \(2F-F\circ D_i\) on the box with side \(i\) equal to the scale and the other three sides equal to twice the scale (`shortCost_eq`). The passage from scale \(n\) to scale \(2n\) is `atScale_shortE_succ`: exponents in `shortE i + 1` are the box \((2n,4n,4n,4n)\) up to order.

Corollary 3(a) follows. Permutation symmetry makes the four short costs on \((2^kt,2^{k+1}t,2^{k+1}t,2^{k+1}t)\) equal, so a bound on \(\kappa(2^kt)\) is a bound in all four directions, which is the seed hypothesis of the theorem. The quadratic input is `doubling_cost_sharp` in the same file, i.e. the one-direction spectral estimate; fact (T) in every direction is what the note is using when it invokes the recurrence, even though the one-line proof of (a) does not name it again. Set \(\theta=40\kappa_0\le 1/2\) and \(\varepsilon_k=\frac1{40}\theta^{2^k}\). Then \(\varepsilon_0=\kappa_0\), and \(40\varepsilon_k^2=\varepsilon_{k+1}\) because \(40\cdot(1/40)^2=1/40\) and \((\theta^{2^k})^2=\theta^{2^{k+1}}\). Also \(\varepsilon_k\le 1/80\): at \(k=0\) this is \(\kappa_0\le 1/80\), and for \(k\ge 1\) one has \(\theta^{2^k}\le\theta^2\le 1/4\), so \(\varepsilon_k\le 1/160\). The inductive step is exactly `box_short_recurrence`. The tower exponent is \(2^k\), not \(k\).

## 4. YM-R107b at arbitrary transverse sides, and the arithmetic

Theorem 1 of YM-R107b is stated for every \(\beta>0\) and every \(\ell_3,\ell_4,n\ge 1\), with hypothesis only
\[
\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le\tfrac1{19}.
\]
The objects \(A_e\), \(\rho\), and \(Z^v\) are functions of \((L_1,L_2)\) at fixed transverse sides. The trace and symmetry inputs (T) and (S) are in directions \(1\) and \(2\). Lemma A does not restrict \((\ell_3,\ell_4)\). The Wilson-loop argument in its Section 5 is on \(L\times L\times\ell_3\times\ell_4\) and uses \(\kappa\le 1/19\) only through \(e^{1/19}\) and \(c(1/19)\). Nothing in that note imposes \(\ell_3=\ell_4=2n\) except when it specializes to the seed of the program. Within this directory the tube theorem is available at the transverse sides produced by Lemma 1, as soon as the doubled cost \(Q(a,b)\) is at most \(1/19\).

Whether reflection positivity on the periodic lattice needs even sides is not discussed in either note. Both notes state the results for every integer side \(\ge 1\). That parity question was not reopened.

The constant \(c\) is strictly decreasing on \((0,\infty)\). With \(y=e^\kappa-1\),
\[
c(\kappa)=\log\frac2y-\log(1+y^2)-\frac{17}{25}\kappa,
\]
and
\[
\frac{dc}{d\kappa}=-\frac{e^\kappa}{y}-\frac{2ye^\kappa}{1+y^2}-\frac{17}{25}<0
\]
because \(e^\kappa=y+1\). Thus \(\kappa'\le 1/19\) yields \(c(\kappa')\ge c(1/19)\). A direct evaluation of the closed formula in `f64` gives
\[
c(1/19)=3.572449279449,\qquad c(1/19)/2=1.786224639725,
\]
in agreement with the enclosure \(c(1/19)=3.57244\ldots\) quoted in YM-R107b. The same run gives \(c'(1/19)=-20.298\ldots\).
So \(c(1/19)\ge 3.57\) and \(c(1/19)/2\ge 1.78\). On the rectangle, \(|B_m|=x_1x_2=2\cdot 4^mn^2\), and YM-R107b's bound \(-\log\rho\ge c\,|B_m|/(2n^2)\) is exactly \(c\cdot 4^m\). The comparisons
\[
-\log\rho\ge 1.78\,\frac{x_1x_2}{n^2},\qquad 1-\frac{Z^v}Z\le 2e^{-1.78\,x_1x_2/n^2},\qquad \langle W\rangle\le 9^{T/L}e^{-1.78\,RT/n^2}
\]
are valid on the lattices where YM-R107b proved them, as weakenings of \(c/2\ge 1.78\). The flux-energy lower bound in YM-R107b is \((c(\kappa)-\kappa)L/(2n^2)\), not \(c(\kappa)L/(2n^2)\). The note only says that the energy grows linearly. At \(\kappa=1/19\) one still has \(c-\kappa>3.51\).

**Corollary 3(b).** Let \(n=2^kt\). The hypothesis \(2^{k+1}t\le\min(\ell_3,\ell_4)\) puts both transverse sides in the range of Lemma 1. Dyadic multiples of \(t\) are then dyadic multiples of \(n\). From (a),
\[
\Bigl(\frac{\ell_3}n-1\Bigr)\Bigl(\frac{\ell_4}n-1\Bigr)\kappa(n)
<\frac{\Lambda^2}{4^kt^2}\cdot\frac1{40}\theta^{2^k}.
\]
The inequality is strict because \(\ell/n-1<\ell/n\). The side condition written in (b) makes the right-hand side at most \(1/20<1/19\). Theorem 2 applies. The factor \(2\) is exactly \(40\cdot(1/20)\).

**Corollary 3(c).** If \(\Lambda^2\le 2t^2/\theta\), then \(k=0\) meets (b) whenever \(\ell_3,\ell_4\ge 2t\). If \(\Lambda^2>2t^2/\theta\), the least integer \(k\ge 1\) with \(2^k\ge L\), \(L=\log(\Lambda^2/(2t^2))/\log(1/\theta)\), satisfies \(2^{k-1}<L\), hence \(2^k<2L\), and
\[
\theta^{2^k}\le\frac{2t^2}{\Lambda^2}\le\frac{2\cdot 4^kt^2}{\Lambda^2}.
\]
Under the additional assumption \(2tL\le\frac12\min(\ell_3,\ell_4)\) one gets \(2^{k+1}t<\min(\ell_3,\ell_4)\). This proves (c) as a sufficient condition. It does not prove the unconstrained claim in the Result.

**The displayed tension.** Whenever such an \(n\) exists, \(n<2tL\) in the logarithmic regime, so
\[
\frac{1.78}{n^2}>\frac{1.78}{4t^2L^2}=\frac{0.445}{t^2L^2}\ge\frac{0.44\,\log^2(1/\theta)}{t^2\log^2(\Lambda^2/(2t^2))}.
\]
The constant \(0.44\) is safe when the scale exists. The cube remark is the special case \(\ell_3=\ell_4=2L\), \(x_1=L\), for large \(L\): \(-\log\rho\ge 1.78\cdot 2L^2/n^2=3.56\,(L/n)^2\), while applying YM-R107b directly at scale \(L\) only returns \(c(\kappa(L))\), of order \((L/t)\log(1/\theta)\), because \(\kappa(L)\le\frac1{40}\theta^{L/t}\). For large \(L\) the route through a shorter scale is the stronger lower bound. It requires \(n\le L\), which holds for large \(L\) and fails for some moderate ratios \(L/t\).

**Vortex free energy from Theorem 2.** YM-R107b gives \(1-Z^v/Z\le 2e^{-c\,4^m}\). Set \(\varepsilon=e^{-c\,4^m}\). Then \(\varepsilon\le e^{-c(1/19)}<1/4\) already at \(m=0\), so \(u=2\varepsilon\le 1/2\) and
\[
\delta=\log\frac{Z}{Z^v}=-\log\Bigl(1-\bigl(1-\tfrac{Z^v}Z\bigr)\Bigr)\le-\log(1-u)\le\frac{u}{1-u}\le 2u=4\varepsilon.
\]
Since \(c/2\ge 1.78\), one has \(\delta\le 4\exp(-1.78\,x_1x_2/n^2)\) on every box where Theorem 2 applies. The factor \(4\) in Section 4 of the note is correct.

## 5. The search

The program `lemma1_search.rs` searches models that are, in each direction separately, the trace of the powers of a self-adjoint nonnegative operator, and that are symmetric under all permutations of the four sides. The families are:

- the gas \(Z=\prod_i(1+u^{x_i})^{V/x_i}\) and the flat gas \(Z=d^{\sum_{i<j<k}x_ix_jx_k}\), both exactly extensive;
- pure volume terms \(R^{x_1x_2x_3x_4}\) with real \(R>1\), and integer-base surface, line, and pair terms, including the note's surface model;
- finite joint spectra \(\sum_\alpha m_\alpha\prod_{i=1}^4 r_{\alpha,i}^{x_i}\) with positive integer bases and positive integer multiplicities, symmetrized by summing the orbit (multiplicity of an eigenvalue in direction \(i\) is then an integer);
- symmetrized anisotropic gases, and positive-integer mixtures of the above.

A ratio \(Q/\text{bound}>1\) in any of these would refute Lemma 1. The exchange identity was used as a numerical sanity check; it holds to rounding on every model that was kept. Models with \(\kappa\le 10^{-8}\) were not used in the maximum, because the ratio is then a quotient of two rounding errors. The gas and the flat gas were required to reproduce \(Q=2^{a+b}\kappa\) to relative error \(10^{-9}\).

Command, from this directory:

```text
rustc -O lemma1_search.rs -o /tmp/lemma1_search && /tmp/lemma1_search
```

The run recorded below used the generator seed `0x1121209` hard-coded in `lemma1_search.rs`. Named models use \(n\in\{1,2,4\}\) and \(0\le a,b\le 4\); random models use \(n\in\{1,2\}\) and \(0\le a,b\le 3\).

**Result of the search** (8224 models, 50 skipped for \(\kappa\le 10^{-8}\)):

- Largest ratio of the left side of Lemma 1 to the right side: \(1\), at the gas \(u=0.9\), \(n=1\), \((a,b)=(0,0)\). Not exceeded.
- Largest ratio with \(a+b\ge 1\): \(2/3\), at the gas \(u=0.5\), \(n=1\), \((a,b)=(1,0)\). This is the gas value \(2^{a+b}/((2^{a+1}-1)(2^{b+1}-1))\).
- Largest value of \(Q(a,b)/(2^{a+b}\kappa(n))\): \(1\), attained by the gas and the flat gas, and not exceeded by the orbit models, the anisotropic gases, the mixtures, or the hill climbs.
- Largest relative violation of nonnegativity, monotonicity, or the exchange identity: \(1.43\times 10^{-15}\).

No legitimate model in the search refuted the lemma. The program also evaluates \(F=2\log(x_1x_2x_3x_4)\), which is symmetric and not a trace. Its lemma ratio is \(1\) and is not counted. That function violates monotonicity (\(p_i(D_ix)=p_i(x)+2\log 2\)), so it is not a counterexample to the abstract inequality either. The unit checks printed `Q/(2^{a+b} kappa) = 1.000000000000` for the flat gas and the gas at \((a,b)=(2,1)\). The last line of the run is `NO RATIO ABOVE 1`.

The note's Section 5 ratios for the gas, \(1,\frac23,\frac49,\frac{16}{49},\frac{64}{225}\), match the formula \(2^{a+b}/((2^{a+1}-1)(2^{b+1}-1))\).

## Part 2

Part 1 stands, with the corrections in the findings. Nothing in this part repairs a false lemma. The bounds below are what the same tools actually give.

### 6. The logarithmic loss is the limit of these tools

**Theorem.** Assume only the following, for a permutation-symmetric \(F=\log Z\) with nonnegative doubling costs: Lemma 1; the recurrence \(\kappa(2s)\le 40\varepsilon^2\) whenever \(\kappa(s)\le\varepsilon\le 1/80\); and YM-R107b, which needs the doubled cost at scale \(n\) to be at most \(1/19\) and then returns a string tension at least \(1.78/n^2\). Let \(\kappa(t)\le\kappa_0\le 1/80\) and \(\theta=40\kappa_0\). Then every lower bound on the tension of a tube of transverse size \(\Lambda\) which uses only these inequalities is at most a constant multiple of
\[
\frac{\log^2(1/\theta)}{t^2\log^2(\Lambda/t)}
\]
in the worst case the inequalities allow, as soon as \(\Lambda/t\) is large. In particular, replacing the base of Lemma 1 by the gas-sharp factor \(2^{a+b}\), or replacing \(40\) and \(1/80\) by any fixed constants in a recurrence of the shape \(\kappa(2s)\le C\kappa(s)^2\), changes the constant and not the power \(-2\).

**Proof.** The flat gas \(Z=d^{\sum_{i<j<k}x_ix_jx_k}\) for an integer \(d\ge 2\) is a trace in every direction: in direction \(1\),
\[
Z=d^{x_2x_3x_4}\bigl(d^{x_2x_3+x_2x_4+x_3x_4}\bigr)^{x_1},
\]
one eigenvalue and an integer multiplicity. It is fully symmetric, and \(p_1(x)=x_2x_3x_4\log d\), so \(Q(a,b)=2^{a+b}\kappa(n)\). Any theorem that uses only properties shared by this model must allow a transverse factor as large as \(2^{a+b}=(\ell_3/(2n))(\ell_4/(2n))\cdot 4/1\), i.e. a constant times \(\ell_3\ell_4/n^2\). Lemma 1's larger factor \((2^{a+1}-1)(2^{b+1}-1)\) is of the same order. No rearrangement of the exchange-and-monotonicity induction removes the area factor.

The recurrence, iterated, permits
\[
\kappa(2^kt)=\frac1{40}\theta^{2^k}=\frac1{40}\exp\bigl(-2^k\log(1/\theta)\bigr)
\]
and does not permit a proof to insert a smaller function. (The ordinary gas decays faster, by a factor \(1/n^3\) in the ratio \(\kappa(2n)/\kappa(n)^2\), because its prefactor is the slice volume. That improvement is a property of one model. It is not implied by \(\kappa(2s)\le 40\kappa(s)^2\). Replacing \(40\) by any constant \(C\) and the threshold \(1/80\) by any positive constant only changes \(\log(1/\theta)\) by a constant.) Set \(n=2^kt\). The area factor times this worst-case cost is at most \(1/19\) only when
\[
\frac{\Lambda^2}{n^2}\cdot\frac1{40}\theta^{n/t}\lesssim 1,
\]
hence \(n/t\ge\bigl(\log(\Lambda^2/n^2)+O(1)\bigr)/\log(1/\theta)\). The smallest such \(n\) is \(\Theta\bigl(t\log(\Lambda/t)/\log(1/\theta)\bigr)\). YM-R107b, started at that \(n\), multiplies free energy by the area ratio \(x_1x_2/(2n^2)\) and produces a tension \(\Theta(1/n^2)\). This is \(\Theta\bigl(\log^2(1/\theta)/(t^2\log^2(\Lambda/t))\bigr)\).

Choosing a larger \(n\) makes \(1/n^2\) worse. Choosing a smaller \(n\) leaves the worst-case product above \(1/19\), so YM-R107b's hypothesis is not available from these inequalities. Starting the iteration at aspect ratio other than \(1:2\) is not part of YM-R107b. A base box of area \(\Theta(t^2\log(\Lambda/t))\) rather than \(\Theta(t^2\log^2(\Lambda/t))\) would give one logarithm, and these tools do not supply that base box: the short side itself must already be \(\Theta(t\log(\Lambda/t))\) before the worst-case cost is below \(1/19\), and the base area is the product of the two large sides.

Two refinements inside the same circle of ideas do not change the power.

- **Feed the area law back into the costs.** An area law at scale \(n\) makes the flux weight on larger rectangles small. The cost that enters YM-R107b is the cost of the sector without flux, and YM-R107b already uses only that cost. In a dilute gas the even sector is a gas of pairs, with weight about the square of the odd-sector weight, so it becomes pure only after the odd sector does. Quantitatively, for \(Z=(1+\alpha^{x_1x_2})^{\ell_3\ell_4}\) one has \(A_0=\cosh(N\gamma)\,e^{-N\gamma^2/2}\) in the regime \(\gamma=\alpha^{x_1x_2}\ll 1\), \(N=\ell_3\ell_4\), and the doubling cost of \(A_0\) drops below a constant only when \(N\alpha^{x_1x_2}\) drops below a constant, i.e. when the large-plane area is already at least a constant times \(\log N\). That is the same threshold the direct argument sees. It does not open a base whose linear size is \(o(t\log(\Lambda/t))\) under the worst-case recurrence.
- **Separate the sector without flux from the total cost in Lemma 1.** Lemma 1 uses a trace in the transverse directions. YM-R107b records that \(A_1\) is a difference of two traces in a transverse direction, not a trace. Monotonicity and the exchange identity are not available for \(F_0\) in directions \(3\) and \(4\). There is nothing to induct on.

The factor \(4\) between \((2^{a+1}-1)(2^{b+1}-1)\) and \(2^{a+b}\), the factor \(1/20\) instead of \(1/19\), and the constant \(40\) in the recurrence, are all of order one. Improving them improves the constant in front of \(\log^{-2}\) and leaves the power. The search did not produce a legal model with \(Q>2^{a+b}\kappa\); a proof of \(Q\le 2^{a+b}\kappa\) would be a constant-factor sharpening of Lemma 1 and would not change Theorem 2's dependence on \(\Lambda\).

### 7. The corrected open question

**What is proved.** Under the seed, on those dyadic boxes where Corollary 3(b) supplies a scale \(n\),
\[
\delta(x)\le 4\exp\Bigl(-1.78\,\frac{x_1x_2}{n^2}\Bigr),
\]
with \(n\le 2t\max\{1,\log(\Lambda^2/(2t^2))/\log(1/\theta)\}\) and with the side constraint of Corollary 3(c). This is the bound in Section 4 of the note, restricted to the boxes where the scale exists. It is weaker than \(\delta\le C\ell_3\ell_4\exp(-c\,x_1x_2/t^2)\) by two logarithms in the rate.

**What was not proved.** The strong bound, with rate \(1/t^2\) and prefactor the transverse area, for every dyadic box with sides at least \(2t\).

**No counter-model was found.** The following legal models were written out and satisfy the strong bound as soon as the seed holds.

- *Area-law pair, multiplicity one.* For integers \(P>Q\ge 1\) and \(A\ge 2\),
  \[
  A_0=P^{x_1x_2}A^{x_1x_2\ell_3\ell_4},\qquad A_1=Q^{x_1x_2}A^{x_1x_2\ell_3\ell_4}.
  \]
  Each is a single eigenvalue in directions \(1\) and \(2\). The sums \(Z=A_0+A_1\) and \(Z^v=A_0-A_1\) are traces in directions \(3\) and \(4\), with integer multiplicity \(P^{x_1x_2}\pm Q^{x_1x_2}\) of the eigenvalue \(A^{x_1x_2\ell_4}\) (and likewise in direction \(4\)), provided \(P>Q\). Symmetry under \(x_1\leftrightarrow x_2\) and under \(\ell_3\leftrightarrow\ell_4\) holds. The doubling cost in direction \(1\) is
  \[
  p=2\log(1+q)-\log(1+q^2),\qquad q=(Q/P)^{x_1x_2},
  \]
  the pure volume factor cancelling. The seed at area \(2t^2\) forces \(q\le O(\kappa_0)\), hence \(\log(P/Q)\ge c_0/t^2\) with \(c_0=\frac12\log(1/O(\kappa_0))\). Then \(\delta=\log((1+q)/(1-q))\le C\exp(-c_0 x_1x_2/t^2)\), which is stronger than the requested bound.

- *Dilute gas of lines.* \(Z=(1+\alpha^{x_1x_2})^{\ell_3\ell_4}\) with \(0<\alpha<1\), even and odd parts for \(A_0\) and \(A_1\), and \(Z^v=(1-\alpha^{x_1x_2})^{\ell_3\ell_4}\). Binomial multiplicities make \(A_e\) traces in directions \(1\) and \(2\); a single positive eigenvalue makes \(Z\) and \(Z^v\) traces in directions \(3\) and \(4\). The seed forces \(\alpha^{2t^2}\le O(\kappa_0/t^2)\), and \(\delta\le C\ell_3\ell_4\alpha^{x_1x_2}\) is exactly the requested shape.

Both models lack a mass gap of the four-dimensional theory and lack gauge-field topology; they are recorded only as abstract models that obey the strong bound. Attempts to break the bound produced one of three failures: a negative coefficient in \(Z^v=A_0-A_1\); a non-integer multiplicity (the function \(C\lambda^t\) with \(C\notin\mathbb Z\) is not a trace, by uniqueness of Dirichlet polynomials); or a seed cost of order \(\log 2\) or larger, from a near-degeneracy of the leading eigenvalue. A perimeter weight \(S^{x_1+x_2}\) with \(0<S<1\) is the typical multiplicity failure. A transverse entropy \(a^{\ell_3\ell_4}\) with \(a>1\) multiplying a flux term either dominates the vacuum, which makes \(A_0-A_1<0\), or, once the coefficient is reduced until the seed holds, decays with a uniform rate \(1/t^2\). This is a description of the models that were tried, not a classification.

## Not proved, not checked

- Lemma 1 was not kernel-checked. The search covers the families above, not every Dirichlet polynomial with the symmetries.
- The inequality \(Q(a,b)\le 2^{a+b}\kappa(n)\), which the search suggests and the flat gas saturates, was not proved. If true, it sharpens the constant in Lemma 1 by at most \(4\) and does not change the power \(-2\).
- Facts (T) and (P) for the Wilson theory were taken from the two notes. Reflection positivity, the identification of the transfer operator, and the parity restrictions of the periodic lattice were not re-derived.
- `doubling_cost_nonneg` is cited by `ShortSide.lean` and is not in this directory. The constant \(40\) was read off `box_short_recurrence` and not re-derived from `doubling_cost_sharp`.
- The quadratic smallness hypothesis of YM-R107b (`TwoDir`, the bound with \(29/50\)) is used as stated in that note. Its proof is not in this directory.
- No proof, and no counter-model, for \(\delta\le C\ell_3\ell_4\exp(-c x_1x_2/t^2)\) on every dyadic box with sides at least \(2t\).
- Infinite transverse volume, \(SU(N)\) for \(N\ge 3\), and the numerical values of the November \(1/45\) recurrence were not done. The Wilson-loop bound on a non-square rectangle was not proved and not refuted.
- The search used double precision. Ratios with \(\kappa\le 10^{-8}\) were discarded. No interval arithmetic was used except the explicit evaluation of \(c(1/19)\), which was done in the same program by a straightforward `f64` computation of the closed formula.
