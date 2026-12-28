# YM-GLUE8L independent statement review

## Result

**Accept the formal covariance statement and the specialization in dimension four.** `Rare.rare_criterion` proves the covariance implication of Theorem 3 of YM-GLUE8s with the wider influence range in that theorem's Remark 2. The radius-two shell, radius-four ball, radius-five separation and the order of the quantifiers agree after replacing microscopic sites by cells. The normalizer is strictly positive and finite for every choice of held values. The transfer-matrix conclusion uses an additional paper argument and a hypothesis that the finite-volume covariance bound holds along the time return. The benchmark and continuum inputs remain open.

## Labels

Independent Codex **statement comparison** against commit `76a75868fcbb69dd489de96d4c086662801faf65`. The probability-to-spectral conversion below is a conditional paper calculation. The Lean declarations and their existing compilation and replay receipts are the source for the formal result.

## Evidence

`sha256sum -c SHA256SUMS` from the audited `YM-GLUE8L/lean` directory matched all ten Lean source files. This verifies the source inventory referenced by the existing replay receipt.

### Finite law and the boundary of a box

Let \(V\) be a finite cell set with integer-valued symmetric distance satisfying the triangle inequality and \(d(v,v)=0\). The formal distance may vanish for distinct cells. Set

\[
 B_j(Q)=\{v\in V:d(Q,v)\le j\},\qquad
 S_j(Q)=\{v\in V:d(Q,v)=j\}.
\]

For each cell \(v\), \(\mu_v\) is a probability measure. For each factor \(\phi_i\) the support \(P_i\subset V\) satisfies

\[
 \phi_i(x)>0,\qquad \sup_x\phi_i(x)<\infty,\qquad
 u,v\in P_i\ \Longrightarrow\ d(u,v)\le1.
\]

The finite density is \(h(x)=\prod_i\phi_i(x)\). For a set \(K\subset V\), denote by \(x^{K\leftarrow y_K}\) the configuration obtained from \(x\) by replacing the coordinates in \(K\) by \(y_K\). The specification is

\[
 (P_K G)(x)=\frac{\displaystyle\int G(x^{K\leftarrow y_K})h(x^{K\leftarrow y_K})\,d\bigotimes_{v\in K}\mu_v(y_K)}{\displaystyle\int h(x^{K\leftarrow y_K})\,d\bigotimes_{v\in K}\mu_v(y_K)}.
\tag{1}
\]

The probability measure in the denominator has total mass one. Every integrand in that denominator is strictly positive and bounded by the finite product of the factor bounds. Thus the denominator belongs to \((0,\infty)\) at every exterior, including pins that have probability zero. This is `Field.Z_ne` and `Field.Z_top` in `RareCond.lean:64–76`. The same argument for \(K=V\) normalizes the full field. No uniform lower bound on any factor is required.

Suppose \(Q\in K\subset B_1(Q)\) and write \(S=B_1(Q)\setminus K\). If \(P_i\cap K=\varnothing\), the same fixed factor occurs in numerator and denominator of (1) and cancels. Otherwise take \(u\in P_i\cap K\). For every \(v\in P_i\),

\[
 d(Q,v)\le d(Q,u)+d(u,v)\le1+1=2.
\]

The remaining factors read their exterior on

\[
 B_2(Q)\setminus K=(B_1(Q)\setminus K)\cup S_2(Q)=S\cup S_2(Q).
\tag{2}
\]

Thus the marginal in (1) with \(G(x)=1_H(x_Q)\) is exactly the paper's \(p_{Q,S}(H\mid\sigma,\xi)\). The formal `Criterion.loc` says that the good set is pulled back from the same coordinates (2). The universal `K` in `Criterion.meas` and `Criterion.loc` adds no assumption about boxes outside the paper's range. Set `good Q K` to the whole configuration space for every invalid `K`.

Sources at the audited pin are `RarePage.lean:35–87` and `YM-GLUE8s-static-domination-suffices.md:134–144`.

### Influence, rarity and constants

Formal `Criterion.influence` gives for every measurable \(H\subset X_Q\)

\[
 p_{Q,S}(H\mid\sigma,\xi)-p_{Q,S}(H\mid\sigma,\xi')\le\delta.
\]

Interchanging \(\xi\) and \(\xi'\), which preserves the held \(\sigma\) and goodness, gives the opposite inequality. Taking the supremum over \(H\) gives the paper's probability total variation convention \(\sup_H|p(H)-p'(H)|\) with no factor of two. The bad event at \(Q\) is

\[
 E_Q=\bigcup_{\substack{Q\in K\\K\subset B_1(Q)}}\{x:x\notin\operatorname{good}(Q,K)\}.
\]

This is a finite union of measurable sets and agrees with the paper's union over \(S=B_1(Q)\setminus K\). For every finite \(N\) with \(d(u,v)\ge5\) for all distinct \(u,v\in N\), `Criterion.rare` is exactly

\[
 \mathbb P\!\left(\bigcap_{Q\in N}E_Q\right)\le z^{|N|}.
\tag{3}
\]

The distance restriction controls a family of joint events. It supplies no conditional bound at every exterior and no bound on overlapping families. The case \(N=\varnothing\) reads \(1\le1\). Local influence remains a conditional comparison.

The quantifiers in `RareCriterion` have the order

\[
 \forall a,b,\delta\
 \Bigl(\delta\ge0,\ a\delta<1\Bigr)\quad
 \exists z_0>0,\ 0<\rho<1\quad
 \forall(V,d,\mu,\phi,\operatorname{good}).
\tag{4}
\]

The geometry required after (4) is \(\sup_Q|S_2(Q)|\le a\) and \(\sup_Q|B_4(Q)|\le b\). For any input \(0\le z\le z_0\), \(z^{|N|}\le z_0^{|N|}\). The Lean statement at its selected witness \(z_0\) therefore includes the paper's smaller rarity budgets. The witnesses are uniform in the field, the number of cells and the side \(L\) of the cells. `RareMain.lean:226–250` makes the dependency visible. It takes `a b δ` first, proves the constants exist and uses the bounded balls to conclude `Decays` only after introducing the finite field.

For a \(D\)-dimensional torus with the maximum coordinate distance use

\[
 a=5^D-3^D,\qquad b=9^D.
\]

Indeed, the shell has at most the number of vectors in \(\{-2,-1,0,1,2\}^D\) with at least one coordinate \(\pm2\), using shortest signed representatives in each periodic coordinate. Representatives at tied endpoint distances can be chosen consistently. The ball of radius four uses the corresponding shortest representatives in \([-4,4]^D\cap\mathbb Z^D\). Short periods can only reduce those counts. In four dimensions \(a=544\) and \(b=6561\), and the ball of radius two has at most \(625\) cells. The displayed Theorem 3 uses \(\delta<1/(4e^3 5^D)\). Its Remark 2 gives \(\delta<1/(5^D-3^D)\), matching (4). `RareFour.lean:63–66` fixes \(\delta=1/1088\) and writes

\[
 z_0=\left(\frac{1/3400}{4}\right)^{68000000\cdot6561}=13600^{-446148000000},
 \qquad \rho=\exp(-1/48960000).
\]

The separate Lean control `criterion_of_empty` shows (3) with arbitrarily small \(z\) for independent cells. Choose all pins good so that \(E_Q=\varnothing\) and the conditional distribution of \(x_Q\) is \(\mu_Q\) regardless of the exterior. The interacting control `strong_decay` uses the explicit sufficient bound \(\sup_g|s(g)|\le1/20000000\). Neither serves as a bound at the proposed weak-coupling scale.

### Covariances and the conditional spectral consequence

Let \(A,A'\) be the cell supports and \(R=\min_{u\in A,w\in A'}d(u,w)\). With nonempty supports, `Decays` at \(M=\lfloor R/2\rfloor\) states

\[
 |\operatorname{Cov}(f_0,g_0)|\le12\,2^{|A|}\rho^{\lfloor R/2\rfloor},\qquad |f_0|,|g_0|\le1.
\tag{5}
\]

For a nonconstant bounded real \(f\), put \(m_f=(\sup f+\inf f)/2\) and \(f_0=2(f-m_f)/\operatorname{osc} f\), with the same definition for \(g\). Constants cancel in the covariance, giving

\[
 |\operatorname{Cov}(f,g)|=\frac{\operatorname{osc} f\,\operatorname{osc} g}{4}|\operatorname{Cov}(f_0,g_0)|
 \le 3\,2^{|A|}\operatorname{osc} f\,\operatorname{osc} g\,\rho^{\lfloor R/2\rfloor}.
\]

A constant test or an empty support gives zero covariance. For the paper's cut into intervals of length at most \(2L-1\), any two fine support points in a minimizing pair of cells are at most \((2L-1)(R+1)-1\) sites apart in the maximum distance. Follow a shortest coarse path along each coordinate. Thus the fine separation \(d_{\rm fine}\) satisfies \(d_{\rm fine}\le2L(R+1)\) and the integer bound \(\lfloor R/2\rfloor\ge(R-1)/2\) gives

\[
 \lfloor R/2\rfloor\ge d_{\rm fine}/(4L)-1,
 \qquad
 \rho^{\lfloor R/2\rfloor}\le\rho^{-1}\exp\!\left(-\frac{-\log\rho}{4L}d_{\rm fine}\right).
\]

This recovers the form of the paper's covariance result. The factor can be written \(C^{|A_{\rm fine}|+1}\) with \(C\ge\max(2,3/\rho)\), since projecting a fine support to cells cannot increase its cardinality.

`RareGauge.lean:165,264,296–307` instantiates (5) in four dimensions for an action \(\sum_p s(U_p)\) on a torus with \(n_iL\) sites in coordinate \(i\). It requires measurable multiplication and inversion, a probability reference measure and bounded measurable \(s\). It proves a statement about the Gibbs integrals. A transfer operator, its positivity and its time-return representation are additional objects in the paper argument. To spell out that argument with equal side \(L\), fix a spatial torus and a bounded gauge-invariant slice test. Assume (5) along time periods tending to infinity and the fixed-spatial return to the positive vacuum-normalized transfer \(T\) with a simple vacuum. Time displacement \(t\) gives \(M=\lfloor t/(2L)\rfloor\) in that return. Write \(g\) for the centered test applied to the vacuum. Its spectral measure \(\nu_g\) obeys

\[
 \int_0^1\lambda^t\,d\nu_g(\lambda)=\langle g,T^t g\rangle
 \le C_g\rho^{\lfloor t/(2L)\rfloor}\le C_g\rho^{-1}\bigl(\rho^{1/(2L)}\bigr)^t.
\tag{6}
\]

If \(\nu_g([r,1])>0\) for \(r>\rho^{1/(2L)}\), the left side of (6) is at least \(r^t\nu_g([r,1])\), contradicting (6) as \(t\to\infty\). Density of centered bounded slice tests then gives a spectral gap in log-transfer units of at least \(-\log\rho/(2L)\). This argument requires (3) throughout the time return. A check on one finite time period cannot supply it without another theorem. In lattice-spacing units \(a_{\mathrm{lat}}\), the corresponding physical bound would be \(-\log\rho/(2La_{\mathrm{lat}})\). A physical application requires the hypotheses along the regulator family and a positive limiting lower bound of this expression. The required construction and limits of the four-dimensional theory are separate inputs.

### Explanatory corrections

1. In `YM-GLUE8L-rare-boundary-values-lean.md:3,18,60`, identify the formal conclusion as covariance decay and the threshold as that of Theorem 3, Remark 2. Statement (3) is unconditional. Influence is a comparison of conditional laws. For volume-uniformity the same cell size and rarity/influence constants are needed across the tori in question.
2. In lines 22–24, the general criterion is conditional and the note's own `strong_decay` establishes it at very strong coupling. For SU(2), choose \(s(g)=-\beta\operatorname{ReTr}(g)/2\). This differs from \(\beta(1-\operatorname{ReTr}(g)/2)\) by a constant \(-\beta\) per plaquette that cancels between numerator and denominator of the Gibbs expectation. Hence \(0\le\beta\le1/20000000\) is directly within the demonstrated sufficient range for the Wilson action. The claim that \(L\) has to grow like the correlation length is a scaling heuristic, beyond the sufficient condition in (6).
3. In line 26, state measurable multiplication **and** measurable inversion. The implication from covariance decay to the transfer gap remains the separate paper step described in lines 79–82.

## Not done / not checked

This was a source audit. No Lean compilation, kernel replay, lattice computation or Section 9 registered check was run. There is no new finding on reflection positivity as a way to establish (3), on verifying influence at the benchmark or running coupling, or on the continuum mass gap. The audited source lines and theorem declarations remain unchanged.
