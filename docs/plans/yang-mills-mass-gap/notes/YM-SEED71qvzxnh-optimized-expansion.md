# YM-SEED71qvzxnh. Uniform expansion errors for two integrations in the Wilson chart

## Result

This is a supplement to YM-SEED71qvzxna, here called NA. It concerns the **same local chart integrals**, with the full Jacobian on the ordinary transverse slice and the representative \(e^{v_e}e^{a_i}\). We keep the three product cutoffs of NA (2), including \(J\ge2\) fixed. Reserve \(a\) for the twelve angles. Use the following exponents.
\[
 \begin{gathered}
 \lambda=t^{-1/2},\qquad L=\log t,\qquad
 d=b^{-1}\asymp\lambda^{2+\sigma},\qquad
 \theta=d/\lambda,\qquad
 R=\lambda^\zeta,\qquad r=\lambda^{1+c},\\
 0\le\sigma<c,\qquad 2\sigma<\zeta,\qquad
 2\zeta+\sigma<1,\qquad 2c<\min(\zeta+\sigma,1-\zeta-\sigma).
 \end{gathered}                                                     \tag{1}
\]
Use the same fixed angular region, small constants, box periods, norms and notation as NA. In particular \(\lesssim_L\) and \(O_L\) allow fixed powers of L. The soft, middle and high fields are \(z,m,y\), with \(x=z+m\), and \(\Psi(x),\Phi(z)\) are negative log integrals, first over y and then over m. The soft and middle inputs are initially arbitrary in their prescribed cutoffs.

Subject to the stated inputs below, NA (3) and its three half-cutoff probability conclusions hold in (1). This permits every fixed \(0\le\sigma<1/5\), or \(1\le\alpha<11/10\) for \(b\asymp t^\alpha\). Indeed choose \(2\sigma<\zeta<(1-\sigma)/2\), then take c just above \(\sigma\), since \(\zeta+3\sigma<1\). The inequalities imply \(c<\zeta\). No endpoint assertion is made. An example is \(\sigma=.19,\ c=.191,\ \zeta=.395\). Section 1 gives an independent, shorter improvement to \(\sigma<1/27\) using only a more precise count of inverse factors.

**Conjectured**, conditional on the following paper **Source-claims**. We retain the deterministic chart estimates cited by NA §1, its one-loop estimates in §4, and its formal finite-volume coefficient identification (10). In particular we use the mixed angular estimate with the product chart. We use the two-loop cancellation NA (4), from YM-SEED71qvzxnc with high cutoff R. Only the value at zero field with two soft marks is needed. No larger-box coverage theorem, entropy comparison on the original torus or physical thermal bound follows from this calculation by itself.

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 6e14670ca "$N" | grep -E '/YM-(R(369|373|375|379|404)-|SEED71qvzx(n[ac]|mj)-)'
~~~

Throughout, the high covariance at the origin is \(G=G_H=P_HD^{-1}\), \(D=-\Delta_{\rm lat}\), \(A=G^{1/2}\), with zero extensions. We suppress superpolynomially small cutoff errors as in NA §1.

### 1. A shorter range from counting the inverse factors

First impose \(9\zeta<1\) along with \(\sigma<c,\ 2c+\sigma<\zeta\) and \(\sigma\ge0\). The original high mean and determinant estimates of NA §§1–2 apply unchanged since \(\lambda\ll R^3\). Here and below \(\ll\) denotes a strict power saving. In (9) of NA the inverse Ornstein–Uhlenbeck operator on polynomials only pairs fields at bounded covariance cost. A new explicit G between two differentiated expressions costs \(O_L(R^{-2})\). A pair of standard deviation bounds in a terminal covariance costs \(O(R^{-2})\). The following is enough to replace the common coarse \(R^{-20}\) count.

* For the mean of the coordinate score through order three, and of the low Hessian through order three, the first y-dependent coefficient is of order at least one. The mean for two soft slots through order four starts at order at least two since \(P_H S_3[h,k]=0\). Each recursive score insertion increases the order by at least one. Including the first omitted insertion therefore costs at most three G factors in all three cases. The respective errors from recursion are \(O_L(\lambda^4R^{-6}), O_L(\lambda^4R^{-6}), O_L(\lambda^5R^{-6})\).
* For the covariance take out \(\lambda^2\) and retain n more orders, \(n=1,2\). With k recursive score insertions, the scalar expectation branch costs k factors followed by one joining G and at most \(n-k+1\) further factors including its remainder. The terminal covariance branch costs at most \(n+1\) factors followed by the pair of standard deviation bounds. Thus the costs including the powers of \(\lambda\) are \(O_L(\lambda^4R^{-6})\) and \(O_L(\lambda^5R^{-8})\). Truncating the original inputs or a score insertion earlier only reduces these counts. Use the remainder estimates for maximum and derivative norms in NA §3 when the final term is not polynomial.

The first and third remainders in NA (8) are unchanged since \(\lambda R^{-8}\ll R\). In its second row and in (13) take \(R^{-6}\) in place of \(R^{-20}\). This gives \(o(\lambda^2 R^2)\) for the general Hessian error, and in (25) its cost after division by \(\lambda\) is \(o(dR)\) since \(7\zeta+\sigma<1\). For the remaining exponent checks use (10) below and the observations in §§6–7 for the shorter argument. This gives the shorter range, including \((\sigma,c,\zeta)=(.01,.011,.04)\) and \((.02,.021,.065)\), without the new expansion in §§2–5.

### 2. The high mean at the larger cutoff exponents

Now use (1), in particular \(\lambda\ll R^2\). The initial local inverse, injectivity and high Hessian estimates of NA §1 use
\[
              \lambda R/r=o(1),\quad \lambda/R=o(1),\quad d/R=o(1)
\]
with power savings. These still hold. On the high domain the conditional law has Hessian at least \(D/2\). We use its centered linear moment bounds and the variance bound with metric \(2G\), as well as the corresponding Gaussian bounds. For any fixed \(p\ge2\) we may use
\[
         \|f-Ef\|_p\le C_p\big\|\,\|A\nabla f\|_2\,\big\|_p .
                                                                    \tag{2}
\]
The inner norm is a counting norm. For instance apply Poincaré to \(|f-Ef|^{p/2}\), use Hölder on the weighted squared gradient and induct by halving p, starting with the ordinary variance bound. This also holds on the product with finitely many independent centered Gaussian fields of covariance G, with the product metric.

Temporarily assume \(\|Ey\|_\infty\le R\) at the given x. Under this hypothesis all high integrations by parts in NA §1 have negligible boundary errors, and the maximum norm of y is \(O_L(1)\) in every fixed probability norm. Put
\[
  \mathcal U=\nabla_y V(x+y)-Dy,\qquad
  U_1(Y)=\tfrac12 P_H S_3[x+Y,x+Y,\cdot],
  \qquad \mathcal U=\lambda U_1(y)+O_L(\lambda^2).                  \tag{3}
\]
Here \(S_3=S_0'''(0)\), and the error is in maximum norm in all fixed probability norms. Use the smooth action, \(|a|=O(d)\), the zero spatial mode of the constant terms, and the first-order Jacobian estimate of NA §2. The bare mixed term \(P_H S_2 x\) vanishes. The symbol \(S_3[f]\) denotes the matrix obtained by fixing one argument. Projections on high slots can be dropped next to G or A.

We claim the following bound for a cubic attached by one G to the rest of the expression. For every \(Y=u y+\sqrt{1-u^2}\,y_G\) with \(0\le u\le1\) and independent centered Gaussian \(y_G\) of covariance G,
\[
              \sup_i\|(G U_1(Y))_i\|_p\lesssim_{L,p}1 .             \tag{4}
\]
This is a bound on individual entries, uniform in the interpolation parameter. It also bounds a fixed first difference of that output. We do not pass from fixed moments to a maximum over a growing box in (4).

To prove (4), let \(f=Ge_i\). Its counting norm is \(O_L(1)\) by the normalized inverse fourth-power sum. The derivative in (2) costs \(\|A S_3[f](x+Y)\|_2\). On the centered field this has \(L^p\) norm at most \(C_p\|A S_3[f] A\|_{\rm HS}\lesssim_{L,p}1\). Apply the centered linear bounds to each row and sum the squares by Minkowski. The Hilbert–Schmidt estimate follows by writing the local cubic as finitely many translations with a diagonal f between the two kernels. Parseval bounds the squared cost by \(C\|f\|_2^2\) times the maximum normalized convolution of two inverse squares, at most \(C\log(2b)\) by Cauchy. On \(x+EY\) use \(\|A\|\le1/R,\ \|x+EY\|_\infty\lesssim_L R\) and locality. This proves the centered estimate.

For the mean, set \(X_*=\sup_i\|(GU_1(y))_i\|_{L^2}\). The high-coordinate integration by parts gives the **uncentered** identity
\[
 E y_i y_j-G_{ij}=-E[y_i(G\mathcal U)_j] .
\]
Thus each left entry is \(O_L(\lambda X_*+\lambda^2/R^2)\) by (3) and the first norm of G. For Y the corresponding difference is multiplied by \(u^2\). The pure Gaussian pair contribution \(S_3:G\) is spatially constant and killed by the outgoing G. The x and \(EY\) terms cost \(O_L(R^2)\) before that G. At \(u=1\) the centered estimate now gives
\[
            X_*\lesssim_L 1+R^{-2}(R^2+\lambda X_*+\lambda^2/R^2).
\]
Absorb by \(\lambda\ll R^2\). This proves (4) for \(u=1\) and then for every u by the same mean formula. Finally \(Ey=-E G\mathcal U\), so
\(\|Ey\|_\infty\lesssim_L\lambda+\lambda^2/R^2\lesssim_L\lambda\ll R\).
At zero x translation gives zero mean. Continuity along the segment from zero precludes a first exit at R. This closes the temporary bound and proves (4) uniformly. The interpolation may involve multiple independent Gaussian fields, since its marginal with y is of the stated form.


### 3. Determinant remainder and initial Taylor terms

For the larger range we modify the low-output estimate of NA §2 and improve its bound for a single column. There \(P\) projects to the chart complement, \(M_c=I+\Delta\) is its Jacobian matrix, and \(H'\) is the first derivative at zero against a counting-unit vector. We need NA (6) with right side \(O_L(\lambda R)\), while the earlier estimate of the contribution away from the small frequencies was \(O_L(\lambda^2/R^2)\). Split the **left** factor as
\[
 \Delta=U+\bar\Delta,\qquad
             U=P\,{\rm ad}(\lambda y)B_0P .
\]
In the notation of NA §2, \(U\) has norm \(O_L(\lambda/R)\) by R369 (7). The coefficients of the remaining local diagonals in \(\bar\Delta\) are \(O_L(\lambda R+d+\lambda^2)=O_L(\lambda R)\) in maximum norm in fixed moments. In particular angular perturbations have their d factor before an order minus one kernel. Also \(\bar\Delta\) is bounded in operator norm on the entire chart by the inverse construction and the corresponding bound on U. Let Q be the projection to \(\rho\le R^2\) including constants. For either \(B=H'\) or \(B=Pe_i\), use the decomposition
\[
 \begin{split}
 \|\Delta^2 B\|_{\rm HS}\le{}&
    \big(\|U\|+\|\bar\Delta(I-Q)\|\big)\|\Delta B\|_{\rm HS}
                    +\|\bar\Delta\|\|Q\Delta B\|_{\rm HS} .
 \end{split}
\]
The first product is \(O_L(\lambda^2/R)\) by the order minus one bound on \(I-Q\) and NA (5). For \(Q\Delta B\) use the unchanged low-output calculation in NA §2. The \(\bar\Delta\) contribution costs \(O_L(\lambda R)\) by its coefficient bound. For U the projection Q forces the input of \(B_0P\) above \(R/2\). The smooth restricted kernel has first norm \(O(R^{-1})\), giving column cost \(O_L(\lambda R^4/R)\). In \(H'=P\,{\rm diag}(h)K\), with a finite sum understood, use row second norm \(O(R^2)\) on \(KQ\) and operator norm \(O(R^{-2})\) on \(K(I-Q)\), as there. Thus the contribution costs \(O_L(\lambda R)\). Since \(\lambda^2/R\ll\lambda R\), this proves NA (6). Its inverse expansions then give its degree-two Taylor remainders for the log Jacobian Hessian and for each gradient entry, in all fixed probability norms.

There is a stronger bound for a **single coordinate** of the gradient. Write \(s=|a|+\|v\|_\infty\) as in NA §2. For each component i one has
\[
          \|\Delta^2Pe_i\|_2\lesssim_L s^2 .
\]
Indeed each term is \(P g_1 K_1 g_2 K_2 e_i\) with diagonal multipliers of size \(O(s)\) and kernels from NA §2 satisfying \(K_jP=K_j\). Remove the first bounded projection and diagonal. The remaining absolute convolution of two kernels decaying as \((1+\mathrm{dist})^{-3}\) is at most \(C s(1+\mathrm{dist})^{-2}\), with second norm \(O_L(s)\). A one-coordinate derivative matrix is a bounded sum of \(Pe_i e_j^*K\) with local coefficients. In its single trace with the inverse, the third-order inverse remainder \(-\Delta M_c^{-1}\Delta^2\) therefore costs \(O_L(s^3)\), using \(\|e_j^*K\Delta\|\lesssim_L s\). Expanding the lower inverse powers and local coefficients through degree two also costs \(O_L(s^3)\) in discarded terms, using the same row and column bounds with the relevant diagonal sizes. Include the ordinary local determinant in this Taylor expansion. Thus for the coordinate gradient of the log Jacobian the degree-two remainder is \(O_L(\lambda^3)\) in fixed moments, uniformly in the component and also in maximum norm since the bounds are deterministic in s. This improvement uses a column \(Pe_i\) on the right. We keep the previous Hessian estimate for arbitrary pairs of unit marks.

For clarity we index the initial polynomial terms by the power j of \(\lambda\), with \(a/\lambda^2\) frozen and bounded. Every **grade j** below means precisely this coefficient. All estimates for random remainders in this section are in fixed probability norms. Use the following truncations in NA (7) and (9).

1. In the mean of the coordinate score retain grades through three. Its direct error in maximum norm is \(O_L(\lambda^4)\). In the mean of \(V''[h,k]\) retain through four, with direct error \(O_L(\lambda^4 R)\) in operator norm. Both follow from the preceding determinant estimates and the smooth action. In either case the grade-zero term is independent of y.
2. For an input \(V'[h]\) of the covariance remove constants in y and retain grades 1 through 3. The high gradient of its error has counting norm \(O_L(\lambda^4)\). This uses the Hessian estimate through first order in the Jacobian, with factor \(\lambda^2\). For the first retained term use
\(\|A S_3[h](x+y)\|_{L^p(\ell^2)}\lesssim_{L,p}1\)
by the proof of (4), with h in place of f. Higher retained terms have ordinary gradient second norm \(O_L(1)\) per coefficient. Thus the whole input has centered second moment norm \(O_L(\lambda)\) by (2). Replacing the two inputs by their truncations costs \(O_L(\lambda^5/R)\) in covariance. Here it matters that only one of the two factors needs the \(1/R\) loss.
3. In \(\mathcal U\) retain grades 1 through 3 with remainder \(\mathcal U_*\). Then
\[
 \|\mathcal U_*\|_\infty=O_L(\lambda^4),\qquad
             \|\nabla\mathcal U_*\|_{\rm op}=O_L(\lambda^4).
                                                                    \tag{5}
\]
Use the degree-two gradient and degree-one Hessian remainders of the determinant respectively, as in the first two items. For both score expansions the grade-three coefficients are actual Taylor polynomials. Count \(\mathcal U_*\) as grade four when bounding a terminal term. It will never be expanded by another polynomial identity.

The polynomial coefficient tensors have the rooted sums of NA §2 bounded by \(O_L(1)\). Indeed the determinant enters with two fewer powers of the field in each coefficient and uses derivatives at the origin of order at most four. Projection of marks costs at most logarithms in first norm. Every grade-one vertex that enters a recursion is the local action cubic \(S_3\), with one or two marks for the original differentiated action or one output for (3). The grade-one Hessian with two soft marks has zero high derivative. All coefficients are sums of homogeneous terms in x and the high variables with the following parity. A term of grade j with l marked or output arguments has remaining field count congruent to \(j-l\) modulo two. In fact the counts are \(j+2-l-2n\) from the action and \(j-l-2n\) from the determinant with n angular insertions. This includes angular terms and the constant-column contribution. Translation-invariant constant first derivatives vanish on the nonzero tested modes.

### 4. Bounds for the recursive terms

We give details to track the factors of R without estimates of total action moments. The exact operations are the mean and covariance identities NA (9), with \(\mathcal R\) the inverse of the positive Gaussian Ornstein–Uhlenbeck operator on centered polynomials. For a polynomial f,
\[
       \nabla\mathcal R f(y)
       =\int_0^1 E_{y_G}\,\nabla f(u y+\sqrt{1-u^2}\,y_G)\,du .
                                                                    \tag{6}
\]
This follows by integrating the Gaussian interpolation semigroup with measure \(du/u\) after subtracting the mean, then differentiating in y. It also follows on monomials by the polynomial inverse in NA §3. Use independent auxiliary fields at each application. A later derivative brings a scalar of absolute value at most one along a differentiated field occurrence. Each remaining field at a vertex is x plus a single such interpolation, possibly nested. Its marginal is as in (4). The two free high fields of an untouched original cubic at a vertex undergo the **same** substitutions. One must keep this equality when estimating (4). We take expectations of products using Hölder, allowing all correlations between the different vertices.

Each recursive insertion \(\langle\nabla\mathcal R f,G\mathcal U\rangle\) joins one field at an existing vertex to the output of a new vertex by G. The scalar branch \(E\langle\nabla\mathcal R f,G\nabla g\rangle\) joins the two existing components once. By (6) these are trees of bounded size before Gaussian averaging. In the covariance branch that stops with two components, use (2) once per component. This adds an \(A\) at the differentiated field in each component. Each component has one original unit mark and its output is measured in counting second norm. Thus with N vertices in total the inverse cost **before cubic gains** is
\[
      R^{-2(N-1)} .
\]
Indeed a connected expectation has \(N-1\) edges G. Two components have \(N-2\) edges G and two factors of A costing \(R^{-1}\) each. Angular entries frozen above are bounded constants. Only nonzero y-dependent terms can acquire edges. We use the following estimate with the displayed powers including the \(\lambda\)'s. Write n for the sum of the grades and v for the number of grade-one vertices.
\[
     O_L\big(\lambda^n R^{-2(N-1)+v}\big)
              \ \subset\ O_L\big(\lambda^n R^{2-n}\big).            \tag{7}
\]
For polynomial terms this refers to the whole expression before separately expanding x and the random inputs. A terminal insertion \(\mathcal U_*\) uses grade four as specified above. Here is the proof.

**Local differences.** A fixed-order coordinate difference on a G edge has first-norm bound \(O_L(R^{l-2})\) at order \(0\le l\le2\), and on A has bound \(O_L(R^{l-1})\) for \(0\le l\le1\). Use the smooth dyadic bounds of NA §4 or R373 §2, with the rectangular cut kept as a final first-norm factor. On a mark below R use a smooth low multiplier equal to one on its frequencies. It has first norm \(O(1)\) and its first difference costs \(O(R)\). For a single-coordinate low projection use the same multiplier followed by the actual projection, at first-norm cost \(O_L(1)\). The local cubic vanishes at joint zero momentum. Given any two of its three legs, its translation sum can therefore be written as a bounded sum with a first difference on one of those two. To see this, translate each stencil to put the third leg at the summation site, subtract the constant-offset value by the zero identity, and telescope the two finite translations. The argument holds component by component.

At a cubic with at most one free random field choose the other two legs. They are edges, external marks or a differentiated output. If x has been separately extracted from a field, it may also serve as one such leg. The corresponding difference always gains R. A G edge may be differentiated once from each end. The two bounds on G accommodate this. One may expand all these local stencils successively since each shifted endpoint of an edge still depends only on its own vertex coordinate. A cubic with two free fields is handled next.

**Cubic at the end of a branch.** In a term with an edge, a cubic with two free fields and no marks is joined through exactly one G, unless a derivative has consumed one of those fields. Apply (4) to the output through that edge, with or without the neighbor's first difference. The combined cost is \(O_L(1)\) per entry. This pays its own gain R and, if applicable, the R at the neighbor, relative to \(R^{-2}\). A single such cubic cannot be an entire component, since every component starts with an original mark. A cubic carrying one external mark and two free fields is possible only as an isolated original vertex. For a terminal covariance the Poincaré differentiation consumes a field. For a scalar with a lone original vertex and no recursion one can take the Gaussian expectation directly if its coefficient is retained. The only use of the gain count here is on terms with inverse factors and on terminal covariance derivatives.

**Summation.** After applying the differences and (4), use Hölder on the remaining individual random entries. All moment orders needed are fixed since the recursion stops after finitely many steps. The kernels and finite stencils can then be summed in absolute value. In a scalar with two unit marks use the row and column bounds on their connecting path, with first norms on the other branches. Equivalently sum outward from either mark and apply the Schur bound. A projected coordinate alone costs its first norm. For the two gradient outputs first take the \(L^2\) norm of each row by the triangle inequality in probability and the same Hölder bounds. Then take the counting norm, using the row and column bounds from the mark to the output. This avoids requiring a random maximum estimate for (4). General higher vertices use their rooted sums. The argument includes the case when multiple shifted stencils use the same random entry.

If \(\mathcal U_*\) occurs, it is the last insertion. In a scalar or an undifferentiated branch use its maximum norm in (5). If a terminal Poincaré derivative hits this insertion, then from the original mark to the insertion there is an ordinary vector with the preceding second-norm bound, followed by \(\nabla\mathcal U_*\) or its transpose and A. Use the operator norm in (5) and \(\|A\|\le R^{-1}\). The preceding bound holds in any fixed larger moment by the same row argument and Minkowski. Together these bounds give the full factor \(\lambda^4\) without treating a nonlocal operator as if it had bounded absolute row sums. The remaining powers follow by \(v\ge2N-n\).

**Extracted x factors.** For a polynomial terminal term evaluated at the Gaussian law, with p specified x leaves, the bound in (7) has the extra factor \(\|x\|_\infty^p\). This means the bound for the coefficient multilinear in arbitrary low inputs with the product of their individual maximum norms. Indeed a cubic with two remaining Gaussian leaves uses (4) with x zero under the centered Gaussian. If one leaf is an x, it is now available for a first difference with the low support estimate. If both are x's the same rule applies. The other vertices use their absolute rooted sums. The bound also applies to the corresponding coefficient with different deterministic low arrays at the different leaves. In particular no inverse factor is lost if a single input is replaced by its mean after a later integration.

For the Gaussian terms with a single vertex and no inverse factors, use its rooted sum directly. All uses below of the extracted-input estimate are at total grade at least four, so these single-vertex terms also fit the weaker \(R^{2-n}\) bound. This proves (7) in the needed cases.


### 5. Gaussian parity and what is retained

Start with the Taylor polynomials of §3. Recursively apply NA (9), using (6) and stopping a branch when the sum of the grades exceeds the indicated limit. Also stop immediately on \(\mathcal U_*\). Such a term has total grade at least five for the gradient or the general Hessian, and at least six for the two-soft Hessian, since there the only grade-one Hessian coefficient is independent of y. A scalar expectation with no further score insertion contributes its Gaussian value and the next insertion with minus sign. In a covariance the joined scalar branch keeps the same total grade but ceases to be a covariance. Thus the number of operations at each fixed grade is bounded. Every terminal term above grade n has bound \(O_L(\lambda^{n+1}R^{1-n})\) by (7) and \(\lambda/R\ll1\). The terms below the truncation orders of NA (8) reproduce exactly its coefficients. All powers in the following estimates concern this finite expansion of true expectations. No truncation of the uncentered total action density is made.

For a Gaussian scalar term of total grade n with l original marks, the number of x leaves has parity \(n-l\). Here a projected coordinate counts as one mark. To see this, count all argument slots of the underlying vertices before contractions. Each internal edge uses two, and every joint centered Gaussian expectation of an odd number of the remaining random slots vanishes. Internal interpolations (6) preserve the joint sign symmetry. With two original marks and no x, translation invariance makes the resulting bilinear form zero between disjoint bands. This applies term by term, including terms carrying a constant angle.

Here are the remainders needed instead of NA (8). For \(h,k\) take unit vectors in the indicated bands. Let \(\mathcal P(x)\) be the displayed part of NA (13) without its remainder.
\[
\begin{array}{ll}
 \text{coordinate score, through grade 3}&O_L(\lambda^4 R^{-1}),\\
 \Psi''-\mathcal P,\quad h,k\in S+M
                                      &O_L(\lambda^4 R^{-2}),\\
 \Psi''-\mathcal P,\quad h\in S,\ k\in M
                                      &O_L(\lambda^4+\lambda^5R^{-3}).
\end{array}                                                         \tag{8}
\]
All these hold uniformly at fixed x. For two soft marks, at fixed x, there is a deterministic linear form \(B_{h,k}(x)\) satisfying
\[
\begin{split}
 |B_{h,k}(x)|&\lesssim_L\lambda^5R^{-3}\|x\|_\infty ,\\
 \big|(\Psi''(x)-\mathcal P(x))[h,k]-B_{h,k}(x)\big|
      &\lesssim_L\lambda^4 R+\lambda^5 R^{-1}+\lambda^6 R^{-4}.
\end{split}                                                         \tag{9}
\]
The second line alone with \(B=0\) is not needed at fixed x.

* For the first row of (8), recurse through grade four. Gaussian grade four has odd x count, hence costs \(O_L(\lambda^4R^{-1})\) by (7) and \(\|x\|_\infty\lesssim_L R\). The first omitted grade costs \(O_L(\lambda^5R^{-3})\). These costs and the direct error \(O_L(\lambda^4)\) in §3 fit the stated bound since \(\lambda\ll R^2\).
* For the second and third rows recurse through grade four. The first omitted grade costs \(O_L(\lambda^5R^{-3})\). A Gaussian fourth-grade expression costs \(O_L(\lambda^4R^{-2})\). Between S and M its part independent of x vanishes, and two or more x's give \(O_L(\lambda^4)\). The direct errors of §3 also fit. Keeping \(Q_a\) intact in \(\mathcal P\) causes no discrepancy since its higher angle orders are \(O(d^3)\) in operator norm and the mixed block is zero.
* For (9) recurse through grade five. Here the order-one coefficient of the Hessian has no y dependence. The first omitted grade costs \(O_L(\lambda^6R^{-4})\). Retain only the part linear in x in the Gaussian grade-five terms and call it \(B_{h,k}\). The cubic and higher parts cost \(O_L(\lambda^5)\) by (7). The Gaussian grade-four terms combine to the coefficient identified in NA (10). Relative to \(\mathcal P\) their cost is \(O_L(\lambda^4 R)\) by the four estimates following NA (13), using NA (4) and \(d\lesssim\lambda^2\). Include the direct errors of §3.

In these arguments, the recursive grade-four or grade-five terms used only for bounds need not constitute the **full** Taylor coefficient at that order. Direct remainders and (5) have already been set aside. The formal Gaussian coefficients used for identification are complete through grade three for the coordinate gradient and general Hessian, and through grade four for two soft marks. In the latter case the missing higher coefficient of \(\mathcal U\) cannot enter through grade four because the order-one Hessian is constant in y. For the covariance both initial scores start at grade one. This explains why no derivative of order greater than four of the log Jacobian at zero is required.

### 6. Middle-band integration

We detail the transfer of the errors so that (9) is used only after averaging its linear term. The constants in this section may depend on the fixed exponents and J.

NA (11) continues to hold, with R for the high integration and r for the final quadratic comparison. Its geometric hypotheses are \(d\ll r\ll R\ll1\). In particular the sharp rectangular kernels cost logarithms in first norm, and the mixed angular estimate concerns precisely the original product chart. No use of a scale inequality \(\lambda\ll r\) is permissible. In NA (14) use the first row of (8) and retain the separate costs of the discarded grade-three terms. This gives total remainder
\[
                   O_L(\lambda^4/R+\lambda dR^2+\lambda^3R^3).
\]
Here the angle change in the cubic costs the middle term, and the third derivative of the one-loop term and fifth derivative of the stationary action cost the last term by NA (11). On M, the second row of (8) satisfies \(\lambda^4R^{-2}\ll\lambda^2 R^2\). The difference estimate for the cubic therefore gives both middle Hessian bounds since \(\lambda R/r=\lambda^{\zeta-c}\ll1\). This step does not use (9).

From now on use E for the middle conditional at fixed z. As in NA set
\[
  \mu=Em,\quad w=z+\mu,\quad u=m-\mu,\qquad e=dR,\qquad \eta=e/r.
\]
The temporary mean hypothesis \(\|\mu\|_\infty\le\epsilon\theta\) gives the same moment and boundary estimates before NA (15). The noncubic remainder in (15) costs \(O_L(e)\) since \(\lambda^2 R^2/e\asymp\lambda^{\zeta-\sigma}\). The small quantities in NA (16) satisfy
\[
 \frac{\lambda R}{\eta}=\frac r\theta\asymp\lambda^{c-\sigma},
 \quad\frac{\eta^2}{e}\asymp\lambda^{\zeta+\sigma-2c},
 \quad\frac e{\theta^2}\asymp\lambda^{\zeta-\sigma},
 \quad\frac{\eta}{\theta}=\frac{\lambda R}r=\lambda^{\zeta-c}.
                                                                    \tag{10}
\]
These all tend to zero by powers. In NA (17) the two high ends of a middle cubic joined by a soft mark have comparable lengths since their difference has radius at most \(2r\) and the shorter has radius at least r. The inverse fourth-power sum is logarithmic throughout. Thus (18)–(20) there follow with the same \(e,\eta\), including the signed covariance error \(O_L(e)\). In NA (21) use the improved score remainder above and divide by \(\theta\). Since \(e=dR=\lambda\theta R,\ \eta\ll\theta\) and \(\theta\ll R\), this gives
\[
 \frac{\|\mu\|_\infty}{\theta}
   \lesssim_L r^{-2}\left[
      dR+\lambda^2 R^2+\frac{\lambda^4}{R\theta}
                              +\frac{\lambda^3 R^3}{\theta}\right]
   \lesssim_L \lambda^{\zeta+\sigma-2c}
          +\lambda^{2\zeta-2c}
          +\lambda^{1-\zeta-\sigma-2c}
          +\lambda^{3\zeta-\sigma-2c}.                              \tag{11}
\]
For example the covariance contribution is \(\lambda R(e+\theta^2)/\theta=\lambda^2R^2+dR\), and the discarded angular term costs \(\lambda dR^2/\theta=\lambda^2R^2\). All four exponents are positive by (1). Translation at z zero and continuity close the mean hypothesis uniformly in z. For the shorter proof of §1 the original score cost \(\lambda^3R\) gives the sufficient exponent \(\zeta-2c-\sigma>0\) instead.

For NA (22)–(24) the extra factors are \(\lambda R/r,\ \lambda R\eta/e=\lambda R/r\) and the ratios (10). In particular the linear score bound uses a constant independent of the logarithm. In NA (25) only a mixed Hessian is used. The third row of (8) divided by \(\lambda\) fits \(O_L(e)\) since
\[
  \lambda^3/e\asymp\lambda^{1-\zeta-\sigma},\qquad
  \lambda^4 R^{-3}/e\asymp\lambda^{2-4\zeta-\sigma}.
\]
Both powers are strictly positive. The estimates on the quartic and its derivative use only \(O_L(1)\) rooted sums, (10) and the middle covariance. These give the same bound (26) in NA with \(O_L(e+\eta\theta)\), which is \(o(\theta^2)\). This use of the mixed row avoids requiring \(\lambda^3R^{-2}\ll e\).

### 7. Averaging the soft slots and final balance

By (11) the mean satisfies \(\|Ex\|_\infty=\|w\|_\infty\le2\epsilon\theta\). Hence in (9)
\[
                 |E B_{h,k}(x)|\lesssim_L\lambda^5R^{-3}\theta .
\]
The four ratios to \(d^2\) from (9) after averaging are bounded up to constants by
\[
 \lambda^{\zeta-2\sigma},\quad
 \lambda^{1-\zeta-2\sigma},\quad
 \lambda^{2-4\zeta-2\sigma},\quad
 \lambda^{2-3\zeta-\sigma},                                      \tag{12}
\]
respectively for the three terms in its second line and the mean of its first. All vanish by powers under (1). In the shorter argument of §1 only the first of these errors is needed. In that argument use its mixed estimate in place of the third row of (8).

For the other terms of NA §8, \(\lambda\theta=d\) exactly, so the cubic and its angular change have the needed small constant. Both soft pairings into a high line vanish in the quartic with two z's. Each input \(\mu\) has the saving (11). The ratios of \(\lambda^3 R\theta\) and \(\lambda^3 R^{-1}\theta^3\) to \(d^2\) are \(O(\lambda^{\zeta-\sigma})\) and \(O(\lambda^{2+\sigma-\zeta})\). The terms with \(\eta\) are smaller by (10). Also \(\lambda^2(e+\eta\theta)=o(d^2)\). Thus the exact combination in NA (27) is unchanged. In particular the two crossed quartic pairings give the mixed trace with minus sign and coefficient one, and the full Jacobian appears once. The resulting one-loop term divided by \(d^2\) costs \(O_L(\lambda^2r^2/d^2)=O_L(\lambda^{2(c-\sigma)})\). This proves the last Hessian comparison on choosing \(\epsilon\) sufficiently small.

The three half-cutoff tails at fixed angular tuple are bounded by
\[
 C W\left(\exp(-c_0\theta^2/r^2)+
           \exp(-c_0 L^{2J})+\exp(-c_0 R^2/\lambda^2)\right)
\]
for some \(c_0>0\), by the centered estimates and the mean bounds at the respective levels. In particular \(\theta/r\) grows by a power since \(c>\sigma\), and W is polynomial in t. The estimate holds before any selection of an image. We have used fixed angles throughout, with uniform estimates on the prescribed angular region.

## Checks and limits

The threshold \(1/5\) in this argument comes from the \(O_L(\lambda^4 R)\) fourth-order error and the unsigned grade-six term \(O_L(\lambda^6/R^4)\) in (12). At the endpoint one would have no margin in those two bounds together. The coordinate estimate (11) would also lose its third saving with \(c=\sigma\) and \(\zeta=2\sigma\). These are limits of this argument. Independent paper readers examined (4) under the unmodified high conditional, the low-output split and the single-column estimate for the inverse determinant, the two possible endpoints of a shifted cubic derivative, and the use of a linear form only after middle averaging. **GAP.** The calculation is local to (2) of NA. Neither the full torus probability of that representation nor a physical mass gap is established here.
