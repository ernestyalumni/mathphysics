# Ordinary conditional entropy and the Wilson boundary cost

## Result

Let \(p\) be the joint law of two boundaries. Write
\[
 A=\sqrt p,\qquad P(A)=\operatorname{Tr}[(AA^*)^2],\quad
 k(p)=-\log P(A).
\]
The square root is pointwise in product coordinates. For separate coarse maps \(X\mapsto U,\ Y\mapsto V\) with actual joint law \(p_0\), the following two bounds suffice:
\[
 \boxed{\quad k(p_0)\le 1/80,\qquad
 I(X;Y)-I(U;V)\le 1/80\quad\Longrightarrow\quad k(p)<1/18.\quad}       \tag{1}
\]
Here the two mutual informations are finite and measured in nats. More generally the second premise can be an ordinary mean conditional relative entropy against separate reconstruction laws. No maximum over cells and no bound on the ratio of cycle to observation probabilities is needed. There is an explicit correction if the coarse law itself is approximated.

## Labels

Paper argument for probability tables and dominated boundary laws. Conditional implication for the original Wilson family via R134. Opus accepted the conditional paper result after the precision edits recorded in YM-R135r. Neither input of (1) has been obtained on a physical continuum trajectory.

## Evidence

### The comparison

Use standard Borel spaces, with a product of two **probability** reference measures on the fine coordinates and their disintegrations along the separate maps. All displayed laws and fiber kernels are assumed to have densities with respect to the corresponding references. The conditional laws \(r_u,s_v\) are measurable probability kernels dominated by the respective fiber references. Their densities can be taken jointly measurable. Equivalent changes of the single-side reference measures induce isometries on the corresponding square-root densities, by multiplication by square roots of Radon–Nikodym derivatives. The purity and the relative entropies are unchanged. For example, Haar product measure works for finite compact Wilson lattices and its pushforward works for cell labels. Let \(q\) be a coarse joint trial law on \(U,V\). Let \(R\) reconstruct the two sides independently by \(r_u(dx),s_v(dy)\), each supported on its defining fiber and depending on its own label only. Define
\[
 \begin{split}
 d_0&=D(p_0\Vert q),\\
 d_1&=\int D(p_{uv}\Vert r_u\otimes s_v)\,p_0(du,dv),\\
 D&=d_0+d_1=D(p\Vert Rq),\qquad k_c=k(q).
 \end{split}
\]
Here \(p_{uv}\) is the conditional joint law on the two fibers. The last equality follows by splitting the logarithmic density ratio into its coarse and conditional parts. Assume finite \(D\). Terms on \(p_0\)-null cells contribute zero. Infinite divergence gives no certificate by this test.

Put
\[
 B_* = e^{-D/2}-\sqrt{e^{k_c/2}-1}
       \min\left\{\sqrt{1-e^{-D}},
       \sqrt{1-e^{-d_0}}+\tfrac12\sqrt{d_1}\right\}.
\]
Then
\[
                 B_*>0\quad\Longrightarrow\quad
                 k(p)\le k_c-4\log B_* .                              \tag{2}
\]
The term involving \(d_1\) exploits the fact that the cell masses are known. It is important that the weight inside \(d_1\) is the joint law actually observed on the coarse variables.

### The fourth-power functional

Use the real Hilbert space of Hilbert–Schmidt kernels, with inner product \(\langle F,G\rangle=\operatorname{Tr}(F^*G)\). The product lift \(\mathcal L\) sends a coarse kernel \(M(u,v)\) to its pullback times \(\sqrt{r_u(x)s_v(y)}\) in conditional coordinates. It is multiplication on the two sides by the single-coordinate isometries and their adjoints. In particular
\[
 Q=\mathcal L M,\quad M=\sqrt q,\qquad
 P(Q)=P(M)=P_c,\quad QQ^*Q=\mathcal L(MM^*M).
\]
The isometries follow by integrating the conditional densities, each of integral one. All amplitudes \(A,Q,M\) have Hilbert–Schmidt norm one.

Define the kernel \(W=QQ^*Q/P_c-Q\), which lies in the lifted subspace and is orthogonal to \(Q\). Its squared norm satisfies
\[
 \|W\|_2^2=\frac{\operatorname{Tr}[(QQ^*)^3]}{P_c^2}-1
       \le P_c^{-1/2}-1=e^{k_c/2}-1.                                \tag{3}
\]
Indeed the sum of cubes of the nonnegative eigenvalues of \(QQ^*\) is at most the sum of squares to power \(3/2\). This also follows by bounding the operator norm of \(QQ^*\) by its Hilbert–Schmidt norm. On the other hand
\[
 \langle QQ^*Q,A\rangle
 =\langle QQ^*,AQ^*\rangle
 \le \sqrt{P_c}\,\|AQ^*\|_2
 \le P_c^{3/4}P(A)^{1/4}.
\]
For the second inequality square the middle norm and apply Cauchy–Schwarz to \(A^*A\) and \(Q^*Q\). Consequently
\[
     \left(\frac{P(A)}{P_c}\right)^{1/4}
        \ge \langle Q,A\rangle + \langle W,A\rangle .                  \tag{4}
\]
These manipulations also hold in the dominated setting by the Hilbert–Schmidt bounds above, or by finite-rank approximation in that norm.

### The conditional improvement

The affinity \(F=\langle Q,A\rangle\) is at least \(e^{-D/2}\) by Jensen applied under \(p\) to the square root of the likelihood ratio. Since \(\|A-FQ\|_2=\sqrt{1-F^2}\), orthogonality gives
\[
 |\langle W,A\rangle|\le\|W\|_2\sqrt{1-e^{-D}}.
\]
For the other estimate put \(U_0=\sqrt{p_0}\) and \(h_{uv}=\int\sqrt{p_{uv}\,r_u s_v}\) in the fiber references. The adjoint lift satisfies \(\mathcal L^* A=U_0h\) pointwise. Write \(W=\mathcal L W_0\). Then \(W_0\perp M\), \(\|W_0\|_2=\|W\|_2\), and
\[
 |\langle W,A\rangle|
 \le \|W\|_2\left[
      \sqrt{1-\langle M,U_0\rangle^2}+\|U_0(1-h)\|_2\right].            \tag{5}
\]
This uses \(U_0h=U_0-U_0(1-h)\), removing the component of \(U_0\) parallel to \(M\) from the first term.

The coarse affinity is at least \(e^{-d_0/2}\). To control the other term, for \(0<t\le1\) one has
\[
 2(1-t)^2\le-\log t,
\]
because the derivative of \(-\log t-2(1-t)^2\) is \(-(2t-1)^2/t\) and its value at one is zero. Conditional Jensen gives \(-\log h_{uv}\le D(p_{uv}\Vert r_u\otimes s_v)/2\) wherever the divergence is finite. Hence
\[
             \|U_0(1-h)\|_2^2
                 =\int(1-h)^2\,dp_0\le d_1/4.                          \tag{6}
\]
Combining (3)–(6) proves (2). For \(p=Rq\) the bound is exact. For a product \(q\) it gives the product-trial estimate \(k(p)\le2D\), including the one-cell case.

In the matched finite case the R52 cycle marginal is \(\pi_{uv}=M_{uv}(MM^*M)_{uv}/P_c\). Then \(\langle W,A\rangle=\sum(\pi_{uv}-p_{0,uv})h_{uv}\). Where \(M=0\), \(\pi=0\) as well. Thus (3) controls the sum of squared discrepancies divided by the positive cell masses, even when the largest likelihood ratio diverges. More explicitly,
\[
 \sum_{uv}\pi_{uv}h_{uv}=\langle QQ^*Q,A\rangle/P_c,\qquad
 \sum_{p_{0,uv}>0}\frac{(\pi_{uv}-p_{0,uv})^2}{p_{0,uv}}
 \le\|W\|_2^2 .
\]
In the second relation, zero cells can make the inequality strict. On the support this is the squared norm of the corresponding entries of \(MM^*M/P_c-M\). Applying Cauchy–Schwarz there gives \(\sum\pi(1-h)\le d_1/2+\sqrt{e^{k_c/2}-1}\sqrt{d_1}/2\). The bounded loss \(1-h\) in (6) is crucial. We never apply this second-moment bound directly to the cellwise relative entropies.

### Two allowances of \(1/80\)

Take \(q=p_0\). If \(k_c,d_1\le1/80\), equations (2) and (6) give
\[
 B_*\ge 1-\frac1{160}-\frac1{\sqrt{320\cdot159}}
 > 1-\frac{77}{7200} > \exp(-31/2880).
\]
Indeed \(e^{1/160}-1\le1/159\), \(320\cdot159>225^2\), and
\(77/7200<31/2880-(31/2880)^2/2\).
The latter two inequalities use only integer arithmetic. Thus
\(k(p)<1/80+4\cdot31/2880=1/18\).

Choose \(r_u,s_v\) to be the actual one-side conditional marginals \(p(dx\mid U=u)\), \(p(dy\mid V=v)\). Factoring the joint law relative to the independent marginals into the coarse density ratio and the conditional ratio gives \(d_1=I(X;Y)-I(U;V)\). This proves (1). This difference includes information between discarded coordinates and the opposite labels. A bound only on the conditional mutual information given both labels need not control it.

For nested finite blocking, the one-side conditional laws compose by disintegration. The information losses telescope. Equivalently one can use arbitrary separate reconstruction kernels at each level and take \(d_1\) to be the sum of the ordinary mean conditional divergences. These equal the one-step divergence on the full fiber by the chain rule because the parent labels are deterministic functions of the child. The square root in (2) is applied **once to the sum**. If \(q\) differs from the actual coarsening, \(d_0\) cannot be omitted.

### A correlated test

Let the visible law be a shared bit with rare probability \(1/200\). Its amplitude is diagonal. Its cost is at most \(-2\log(199/200)\le2/199<1/80\), while its mutual information exceeds \(1/36\). Indeed its entropy is at least \((\log200)/200+199/40000>1/36\) since \(\log200>5\). Append an independent pair of hidden signs with joint probabilities \((1+tij)/4\), \(i,j=\pm1\), \(t=3/20\). The new information loss is
\[
 \tfrac12[(1+t)\log(1+t)+(1-t)\log(1-t)]
 \le \frac{t^2}{2(1-t^2)}=\frac9{782}<1/80 .
\]
For the inequality integrate the second derivative \(1/(1-t^2)\) twice from zero. This genuinely correlated case is certified by (1), while the sufficient one-bin test \(2I(X;Y)\le1/18\) fails. The fine amplitude is a tensor product of positive semidefinite matrices. One can mix the visible probabilities with an arbitrarily small positive fraction of the independent visible marginals to fill the empty cells. Continuity preserves the strict inequalities and the two-by-two visible amplitude remains positive definite. This is an abstract example, with no claim that it is a Wilson box.

### Physical substitution and sources

For an even short side \(m\) and transverse sides \(2m\), set \(A=T^{m/2}/\sqrt{\operatorname{Tr}T^m}\) using the **same** transverse slice of side \(2m\) in both traces. Use normalized product Haar measure on the two copies. The Wilson kernel is pointwise strictly positive by its continuous positive Boltzmann integrand, independently of the positive semidefinite property (C23). Its positive integer powers are pointwise positive by integration. The opposite-boundary joint density is \(p=A^2\) pointwise, by closing the two equal halves and using symmetry. Contraction gives \(P(A)=\operatorname{Tr}T^{2m}/(\operatorname{Tr}T^m)^2=e^{-K_m}\). This is the R13 boundary identity. Thus (1) gives a sufficient starting estimate in R134 for even \(m\ge128\). Assume \(M\to\infty\) along the original order. Require that frequently on that order, at a common nonnegative coupling fixed by the regulator and one fixed positive integer physical length \(L\), the side \(m=LM\) is even and both input bounds hold together. Then \(m\ge128\) eventually. Under the remaining R134 hypotheses on periods, construction and attachment this gives the conditional excluded band \(0<E\le u\) for \(u<\log(18/17)/L\). The coarse observables and the reconstruction may change with the regulator. The length, thresholds and ordered family must stay fixed.

Source checks from the plan directory are

```sh
sed -n '11,15p' notes/YM-G02-C23-codex-2026-11-30.md
sed -n '1,12p' notes/YM-R13-boundary-information.md
sed -n '1,13p' notes/YM-R52-sufficient-coarse-endpoints.md
sed -n '68,75p' ledger/evidence/YM-R52/Compression.lean
sed -n '68,77p' ledger/evidence/YM-R52/Cycle.lean
sed -n '1,22p' notes/YM-R134-one-unit-growth.md
```

R52 supplies the comparison with a weighted certificate. The proof of (2) above derives its own inequality. The composite entropy is the same quantity used in the boundary-law problem YM-R124.

## Not done / not checked

No formal proof of (2) or numerical estimate of the conditional entropy in the crossover regime is claimed. Even exact coarse probabilities cannot bound invisible correlations without further hypotheses. The challenge is to control the loss over the two **whole** boundaries uniformly in the cutoff.
