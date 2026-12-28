# YM-R110yl. Independent review of local correlations

**Verdict.** Accept the second-version construction with the chart-radius correction and statement precisions below. The observable produces a nonzero correlation in the joint-law limit and an upper bound on the infimum of the excited spectrum of the reconstructed space. The proof uses the specified small twisted torus, the joint-theorem lattice family, and the renormalization kernel estimates.

Source reviewed at 76a75868fcbb69dd489de96d4c086662801faf65. The second-version change starts at 83144e1ab. I checked the new observable and Gaussian estimates, the uniform order of constants, and the changes to the correlation and reconstruction argument. This is a mathematical review of the paper and the named Lean statements. No computational replay was performed.

## Chart comparison and the size of the linearization error

The chart radius quoted in Lemma 2 has one square root too many. The archive defines
\[
m(b)=\exp((\log\log b)^2),\qquad t_b=\frac{m(b)}{\sqrt b}.
\]
The definition of the threshold is in YM-R110xu/lean/PairSharp.lean, in the proof of sharp_of. The definition of m is Numbers.lean in YM-R110x. PairNumbers.lean in YM-R110xz defines
\[
r_{\rm b}=2 C_{\rm f}(KP)^{k_{\rm f}}K t_b,\qquad
r_{\rm a}=7K^3P^6 r_{\rm b}.
\]
PairLaplace.lean substitutes these two radii into WW_up, whose proof integrates in the chart of radius \(4(r_{\rm a}+r_{\rm b})\). Consequently the bound supplied by this route, for fixed \(K\), is
\[
\mu=4(r_{\rm a}+r_{\rm b})
 \le 64 C_{\rm f}K^{k_{\rm f}+4}P^{k_{\rm f}+6}\frac{m(b)}{\sqrt b}.
\]
In Lemma 2 replace \(C P^k\sqrt{m(b)/b}\) by \(C P^k m(b)/\sqrt b\), with \(k=k_{\rm f}+6\) sufficient. In Proposition 5 the resulting error is \(C P^{2k+2}m(b)^2/b\). The ratio of this error to \(\eta_1=s_0\sqrt{2K/b}\) tends to zero.
\[
\frac{C P^{2k+2}m(b)^2/b}{s_0\sqrt{2K/b}}
=\frac{C}{s_0\sqrt{2K}}\frac{P^{2k+2}m(b)^2}{\sqrt b}
\longrightarrow 0.
\]
Indeed \((2k+2)\log P+2(\log\log b)^2-\tfrac12\log b\to-\infty\) since \(P\le C'(\log b)^q\). The repair leaves the fixed positive separation \(u_0\) and the order of all thresholds intact.

The weighted step in Lemma 2 follows from the proof of SectorInt.upper with the following input. Let \(F_0\) be the coarse density and let \(F=F_0\mathbf 1_{\rm calm}\varphi\). On the calm set the gauge-average cutoff and lower bound on that average are the same as in WW_up. Each chart integrand after multiplying by the cutoff density is bounded by a common prefactor times
\[
w(\varepsilon)e^{-\beta_K\|T\varepsilon\|^2}.
\]
Apply the Haar-chart upper comparison to this majorant and sum over the flat representatives. Thus the Gaussian integral in WW_up is replaced by its original value times \(\gamma(w)\). The case \(\gamma(w)=\infty\) is immediate. The normalizing lower bound for the whole sector comes from pair_low, and the discarded part has relative mass at most \(e^{-\kappa}\) by sharp_small. Choosing \(e^{-\kappa}\le\delta\) and the allowed fixed comparison error gives \(P_{\rm box}(\varphi)\le2\gamma(w)+\delta\). The theorem sharp_of has the threshold before the history and \(N\) quantifiers. The proof uses only the uniform bound \(0\le\varphi\le1\) and the pointwise majorant, so the threshold is uniform in these two tests as claimed.

## Segment averaging

Transporting every loop to the common site conjugates its matrix by the same matrix under a gauge transformation. In normal form, the Hermitian part is \(R\operatorname{diag}(A_{c,x})\), with \(R\) the unitary involution on the extra component of the holonomy. Its norm is \(\max_c|A_{c,x}|\). Averaging over the additional segment consequently adds no factor of \(K\) to the linearization error.

Here is a direct error bound for the SU(2) quaternion product. After transporting through the flat background, write \(E_j=1+B_j=(1+\varepsilon_j)/\sqrt{1+\|\varepsilon_j\|^2}\). In scalar-first quaternion norm,
\[
\|B_j\|\le\|\varepsilon_j\|,
\qquad
\|B_j-\varepsilon_j\|=\sqrt{1+\|\varepsilon_j\|^2}-1
 \le \tfrac12\|\varepsilon_j\|^2.
\]
If \(v=\sum_{j=1}^{P}\|\varepsilon_j\|\le\sqrt3P\mu\le\tfrac12\), the ordered product expansion gives
\[
\left\|\prod_{j=1}^{P}(1+B_j)-1-\sum_{j=1}^{P}\varepsilon_j\right\|
\le \tfrac12 v^2e^v+\tfrac12\sum_{j=1}^{P}\|\varepsilon_j\|^2
< 6P^2\mu^2 .
\]
The flat holonomy \(q_1\) is imaginary, so \(\operatorname{Re}(\varepsilon_jq_1)=-\langle\varepsilon_j,q_1\rangle\). This gives (2) with its sign, and the long-direction center signs of the flat representatives cancel because the loops do not wind in those directions. The conjugation fixes the direction of \(q_1\) along direction 3. Conjugation by the other small-torus holonomy makes this color component antiperiodic along direction 4.

In Lemma 3 first reduce \(r\) modulo \(P\) if the statement retains all integer \(r\ge1\). Because the selected color component is periodic in direction 1 in class a, a zero remainder gives an identically zero difference. A nonzero remainder is at most \(r\) and visits distinct translated time layers. For the proof's range \(1\le r\le\delta_0P\) no reduction is needed. Summing the \((1,3)\)-curl over the direction-3 loops cancels the periodic direction-3 difference. With \(L=\lambda_{c,x+re_1}-\lambda_{c,x}\) the remaining sum contains \(rMP^2\) terms, and Cauchy–Schwarz yields
\[
|L|^2\le \frac{rMP^2}{M^2P^2}\sum |{\rm cur}_{13}|^2
\le \frac{384r}{M\lambda_{\rm d}}\|T\varepsilon\|^2 .
\]
The last bound uses the identity orientation summand of Quad.TT, of weight \(\lambda_{\rm d}/384\) before summing the six planes. Completing the square for the centered Gaussian gives \(\mathbb E_\gamma e^{vL}\le e^{v^2\kappa r/(4\beta_K M)}\) with \(\kappa=384/\lambda_{\rm d}\). Applying this at \(v=2\beta_K M s/(\kappa r)\) to \(L\) and \(-L\) gives the stated tail.

The test field in Lemma 4 is admissible under the twist. Its only nonzero component is along direction 3 in the chosen color, and it is periodic along direction 3 and antiperiodic along direction 4. Summing its values gives \(\lambda_{c,x}=1\), and its divergence is zero. Its only nonzero curl, up to the signed permutations, obeys \(|{\rm cur}|\le\pi^2/(2P^2)\) on at most \(P^4\) terms. For a row with coefficients \(c_j\), each flat transport is an \(\ell^2\) isometry on the twisted-periodic arrays. Thus
\[
\|{\rm row}\|_2\le \sum_j|c_j|\,\|{\rm cur}_{j}\|_2
\le A\pi^2/2.
\]
Summing six planes and averaging orientations proves \(\|T\varepsilon^*\|^2\le150(1+A^2)\). The disjoint-interval shifting bound in Lemma 4 then gives its small-ball estimate. Equivalently, for \(S=T^*T>0\),
\[
1=|\lambda(\varepsilon^*)|^2
\le \langle\lambda,S^{-1}\lambda\rangle\,\|T\varepsilon^*\|^2,
\qquad
\operatorname{Var}_{\gamma}(\lambda)
=\frac{\langle\lambda,S^{-1}\lambda\rangle}{2\beta_K}
\ge\frac1{2\beta_K S_0}.
\]
The Gaussian density bound implies the stated interval estimate.

## Uniform threshold and nonzero correlations

The order is \(K,C_*,A,\lambda_{\rm d}\), then \(\varepsilon_0=\frac12(64C_*)^{-4}\), then \(s_0,\delta_0\), then sufficiently large \(b\). Since
\[
\max_c|\lambda_{c,x}|=\Psi_x+O(P^2\mu^2),
\]
an interval of width \(2\eta_1\) for \(\Psi_x\) gives two intervals of width at most \(3\eta_1\) for at least one \(\lambda_{c,x}\). A discrepancy of magnitude \(\eta_1\) between the two \(\Psi\)'s gives one color discrepancy of at least \(\eta_1/2\). With \(P\ge72\), \(M=\lfloor P/8\rfloor\ge P/9\). The two weighted Gaussian bounds give exactly the coefficients \(12eK\) and \(4K\) in Proposition 5, followed in each case by \(\delta=\varepsilon_0/2\). The fourth-root transfer to the plane is bounded by \(C_*(2\varepsilon_0)^{1/4}=1/64\).

Choose the supports with the full margin \(\rho_0+2\) required by (1). For instance \(x_1=x_2=\lfloor P/8\rfloor\), \(P\ge16(\rho_0+2)\), and a further fixed enlargement of the lower bound for \(P\) give that margin. The shift is \(r_1=\lfloor\delta_0P\rfloor\), so \(r_1\ge4\rho_0\) and \(u=r_1/P\ge\delta_0/2\). Disjoint neighborhoods justify \(\widehat{g_xg_{x'}}=\hat g_x\hat g_{x'}\). With \(p\in[3/8,1/2]\), the covariance bound is
\[
p(1-p)-2/64\ge13/64.
\]
The circle-to-plane error applies uniformly to bounded tests of the stated support, so it permits the \(y\)-dependent choice of the conditioned field \(z\). On a circle the \(K\)-copy operator inequality follows pointwise from \(\prod_{c\in S}t_c\le\sum_{c\in S}t_c\) on the nonvacuum copy set \(S\). The measure in the \(z\)-average is \(\varphi^{\otimes(K-1)}(z)^2\,dz\). This gives a single-copy nonzero estimate without any assertion about independence of copies in the long-box sector of other arguments.

For \(s_1=u-2w\ge u/2\), the spectral moments are nonnegative and nonincreasing, with \(\alpha(0)\le1\). Jensen on the spectral measure divided by its mass gives
\[
\alpha(2js_1)\ge\alpha(0)
 \left(\frac{\alpha(s_1)}{\alpha(0)}\right)^{2j}
 \ge(8K)^{-2j}.
\]
Pass this inequality to the plane using uniform local convergence at fixed \(N\). Since \(ju\le2js_1\), the claimed \(c=(8K)^{-2}\) follows.

## Statement and reconstruction precision

Use the geometric half-plane algebra in the statement of Theorem 2. It contains \(X_a\) for \(a_1\ge0\) and \(Y_a\) for \(a_1\ge u/2\), which is the algebra used in the proof. These variables have underlying supports in the positive half-plane. The subscript alone would not have this property for all \(Y_a\) with \(a_1\ge0\). Take the uniform norm of a polynomial over the coordinate cube. This norm bounds all its finite-lattice evaluations. YM-R110yi gives a product-test covariance bound with a one-direction gap and common enclosing rectangular supports. With the supports placed at the facing ends of the two rectangles, the enlarged rectangles keep the gap \(s\).

For the reconstruction, reflection positivity gives the semidefinite form. The first Cauchy–Schwarz step is
\[
\|T_sF\|_{\rm OS}^2
=\langle F,T_{2s}F\rangle_{\rm OS}
\le\|F\|_{\rm OS}\|T_{2s}F\|_{\rm OS}.
\]
This preserves null vectors and iteration gives the contraction bound. The shifted reflection forms are positive by the circle transfer formula and compact-cylinder convergence. For \(s=p/q\in D_+\), the equality \(T_s^q=T_1^p\) and uniqueness of positive roots give \(T_s=T_1^{p/q}\). Removing \(\ker T_1\), define \(H=-\log T_1\). The vacuum is simple once a rate \(\pi-\eta>0\) is fixed. For an arbitrary input \(\eta>0\) one can use \(\eta'=\min(\eta,1)\) in the construction and retain the claimed bounds with \(\eta\).

If the spectral projection of a centered polynomial onto energies at most \(E_*<\pi-\eta\) has squared norm \(d>0\), its matrix element of \(e^{-sH}\) is at least \(d e^{-sE_*}\). This contradicts the covariance upper bound as \(s\to\infty\). Centered projected polynomials are dense, so the lower spectral gap holds on the reconstructed excited space. For the coordinate \(X_0\) the lower covariance gives \(c^j\le e^{-jum}\nu_{X_0}(\mathbb R)\). This proves that the excited space is nonzero and that \(m\le\log(1/c)/u_0\). It establishes an infimum of the spectrum and does not assert an isolated eigenvalue.

State the parameter dependence in the chosen units of the torus circumference. The theorem supplies arbitrarily large starting bare coupling in the constructed family. A relation identifying every sufficiently small circumference in separate fixed physical units would need an additional scale determination. The even observable has a center selection rule against the odd mass channel when the center action is preserved. The paper does not measure its overlap with any neutral two-particle state.
