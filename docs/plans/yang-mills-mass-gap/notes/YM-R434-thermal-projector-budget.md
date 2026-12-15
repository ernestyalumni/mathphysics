# YM-R434. Thermal error bars for repeated local transfer projections

## Result

A sequence of overlapping local projections inserted into a repeated transfer step gives a one-sided purity certificate. Its only compression-error inputs are rejection probabilities of each individual projection in the **same uncompressed** thermal state. The retained purity still needs an independent enclosure. For Wilson electric factorization, each individual rejection is the expectation of an insertion supported at one time crossing and on the corresponding spatial patch. This permits training local retained subspaces separately from certifying their joint trace loss.

## Labels

**Conjectured** under the program's review convention. The trace inequalities, the Wilson factorization and the controls are paper derivations. The sequential projection bound is the quantum union bound, already used in YM-R137. No statistical or contraction measurement was run.

## Evidence

### 1. Repeating a positive compressed step

Let \(T=A^*A\ge0\) on the physical slice, with \(Z_n=\operatorname{Tr}T^n\) finite and positive for the period \(n\ge1\). For finite Wilson boxes \(T\) is trace class. Take an ordered sequence of orthogonal projections \(P_1,\dots,P_m\) on the intermediate slice, preserving the domain of the physical projection. Write \(V=P_m\cdots P_1\), \(S=A^*V^*VA\), and \(\widehat Z_n=\operatorname{Tr}S^n\). Then \(0\preceq S\preceq T\). This uses a repeated *symmetric* compression and preserves positivity. The same traces are obtained from the nonzero spectrum of \(VA A^*V^*\).

The original thermal state on the intermediate slice and its rejection probability are
\[
 \rho_n=A T^{n-1}A^*/Z_n,\qquad
 d_n=1-\operatorname{Tr}(\rho_n V^*V).
\]
In particular \(A T^{n-1}A^*=(AA^*)^n\). Hölder's inequality for the trace pairing gives
\[
 Z_n(1-d_n)=\operatorname{Tr}(T^{n-1}S)
 \le Z_n^{(n-1)/n}\widehat Z_n^{1/n}.
\]
For \(n=1\) the equality is immediate. Together with min-max this proves
\[
             (1-d_n)^n Z_n\le \widehat Z_n\le Z_n .
 \tag{1}
\]
No operator monotonicity of \(x^{n-1}\) is used. In particular one cannot replace the thermal state by a norm bound on a local tensor residual.

Let \(s_n=\sum_{j=1}^m\operatorname{Tr}(\rho_n(I-P_j))\). To see why the losses may all be evaluated in the original state, put \(B=\rho_n^{1/2}\) in the Hilbert–Schmidt space and apply the projections on its left. The telescoping energy identity gives
\[
 d_n=\sum_{j=1}^m\|B_{j-1}-B_j\|_2^2,\qquad B_j=P_j B_{j-1},\quad B_0=B.
\]
Since \(B_{j-1}-B_j\) is orthogonal to the range of \(P_j\),
\[
 1-\operatorname{Re}\langle B,B_m\rangle_{\mathrm{HS}}
   \le \sqrt{s_n d_n}.
\]
Also \(|\langle B,B_m\rangle_{\mathrm{HS}}|\le\sqrt{1-d_n}\). Hence \(d_n\le4s_n/(1+s_n)^2\) when \(s_n\le1\), and \(d_n\le1\) generally, exactly as in YM-R137, equations (9)–(10). For commuting \(P_j\) the joint projection gives the sharper \(d_n\le s_n\) by \(I-\prod P_j\preceq\sum(I-P_j)\).

Choose an upper bound \(d_n\le b_n<1\). On the two periods \(n,2n\) use the *same* compressed step \(S\). Since \(Z_{2n}\ge\widehat Z_{2n}\), (1) yields
\[
 \frac{Z_{2n}}{Z_n^2}
   \ge (1-b_n)^{2n}\frac{\widehat Z_{2n}}{\widehat Z_n^2}.
 \tag{2}
\]
For example if the compressed purity has certified lower bound \(p_*\), compare \((1-b_n)^{2n}p_*\) with the required threshold. This is a sufficient budget for repeated compression. It is a different geometry of compression from applying one projection to the half-period operator in YM-R411.

### 2. Local gauge projectors and the thermal state

Choose a patch \(\Lambda\) of spatial links, so the intermediate slice is a tensor product of its patch and complement link Hilbert spaces before gauge projection. Let \(P_\Lambda\) act there as a patch projection tensored with the exterior identity. Require it to commute with each restricted site gauge action. It then preserves the full physical subspace. The reduction \(\rho_{n,\Lambda}=\operatorname{Tr}_{\Lambda^c}\rho_n\), where the physical state is extended by zero to the full link space, commutes with these same restricted actions. Indeed the original state is gauge invariant and the exterior action is unitary under the partial trace. Thus in a decomposition into inequivalent irreducible multiplets it is the identity on the representation factor tensored with a positive multiplicity matrix. A projection that retains a prescribed number of complete copies in each sector is optimized, for this individual rejection, by keeping leading eigenvectors of the corresponding multiplicity matrix. This follows from the variational principle for the trace against a projection. If a patch rank budget allows different allocations among sectors, a copy of dimension \(d\) has cost \(d\) in that budget. The optimization must use these costs. The result optimizes a term of the upper bound, not the correlated product of the projections.

For Wilson transfer in the form \(T=hDh\) on gauge invariants, take \(A=D^{1/2}h\) and \(Q_\Lambda=I-P_\Lambda\). Before performing the site gauge average in the affected temporal step, the kernel of the insertion is supplied by
\[
 D^{1/2}Q_\Lambda D^{1/2}
 =\big(D_\Lambda^{1/2}(I-P_\Lambda^{\rm patch})D_\Lambda^{1/2}\big)
       \otimes D_{\Lambda^c}.
 \tag{3}
\]
Here \(D\) is the product of single-link normalized temporal Wilson convolutions, so \(D^{1/2}\) is a tensor product of their positive operator square roots. Let \(k_{\Lambda,Q}(x,y)\) be the kernel of the patch factor. Its kernel exists because it is a pairing of the square-root convolution rows in \(L^2\). The expectation \(\operatorname{Tr}(\rho_n Q_\Lambda)\) equals the normalized period-\(n\) Wilson path expectation of
\[
 \frac{k_{\Lambda,Q}(x,y^g)}
      {\prod_{e\in\Lambda} f_\beta(x_e^{-1}(y^g)_e)}.
 \tag{4}
\]
Here \(x,y\) are the spatial slices at that crossing, the temporal links \(g\) gauge-rotate the upper endpoint, and \(f_\beta\) is the probability-Haar-normalized electric face kernel. Equation (4) is obtained by replacing the single factor at that crossing in the unnormalized trace and then dividing by the exact original crossing weight. Both spatial half weights and all exterior temporal factors cancel. The physical trace follows by the same gauge averages as in YM-R129. The insertion kernel may have either sign or be complex. Its expectation is real and nonnegative by the operator definition.

The norm of each square-root row at an endpoint is \((\prod_{e\in\Lambda} f_\beta(1))^{1/2}\). By Cauchy–Schwarz and \(\|Q_\Lambda\|\le1\), the ratio in (4) is bounded in absolute value by \(e^{2\beta|\Lambda|}\). This is a finite observable height estimate and can be very coarse. For a projector diagonal in the representation label of a single link, the insertion is directly the omitted character series with the original Wilson coefficients. This special case is precisely a temporal regulator loss, not a new contraction. For more general patches it is a local signed estimator with a certificate conditional on a bound on its expectation. Independently rounded contraction or valid statistical error bars have to enclose that same expectation.

### 3. Controls and the required numerical inputs

First take \(T=A=|\psi\rangle\langle\psi|\) and a projection \(P\) with \(\langle\psi,P\psi\rangle=1-\epsilon\), where \(0<\epsilon<1\). Then \(d_n=\epsilon\), \(Z_n=1\), and \(\widehat Z_n=(1-\epsilon)^n\), so (1) is sharp even for a true orthogonal projection. A repeated compression can require per-step error of order \(1/n\). The purity itself remains one in this example. The trace inequality alone does not use cancellation of the two trace errors in (2).

For an overlapping projection control take a two-dimensional intermediate slice, \(P_1\) onto \((1,0)\), \(P_2\) onto \((3/5,4/5)\), and \(\psi=(2,1)/\sqrt5\). Using the same rank-one thermal state, each individual rejection is \(1/5\), so \(s_n=2/5\). The retained squared norm is \((4/5)(3/5)^2=36/125\), and the total rejection is \(89/125>2/5\). Thus the coefficient-one union rule fails for the ordered product even though the thermal state is pure. Formula (1) and the sequential bound still apply.

In a Wilson computation the data must enclose the retained trace ratio and all original-state rejection terms at the same bare coupling, thermal period, and box. A training run can select the patch projections, preserving the necessary gauge sectors. The error bars must then apply to the actual fixed projections used by the transfer contraction. A trace of \(S\) in just the retained vacuum sector cannot replace the sum over all physical sectors in (2).

## Not done / not checked

GAP: No local tensor truncation has yet supplied simultaneous \(p_*,b_n\) budgets on either physical Wilson box. Overlapping local projectors may enlarge auxiliary dimensions. Nothing here bounds the cost of the retained contraction or the estimator variance at the returning cutoff. The height bound in (4) can grow rapidly when the patch spans a fixed physical area. The finite certificate still requires the usual common direction, period, cutoff, and volume quantifiers for a continuum application.

## Resume here

First use the exact gauge transfer of YM-R432 to compute (4) for a patch representation projector and compare it with a direct thermal insertion. Include overlapping projections and a symmetry-preserving omission control. A useful first design reports every rejection term, their sum, and the actual trace errors on both periods. Move to a non-Abelian patch only after separating regulator, contraction, and statistical errors for that estimator.
