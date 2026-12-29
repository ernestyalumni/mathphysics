# YM-SEED71qvzxnl. A quadratic cutoff error for the two-loop Wilson Hessian

## Result

Use the four-dimensional periodic SU(2) Wilson chart and the two-loop coefficient of SEED71qvzxnc, abbreviated NC. Write \(b\le N_i\le2b,\ d=b^{-1},\ W=\prod_i N_i,\ L_b=\log(2b)\). Use the lattice radii \(\rho,\rho_\infty\) in that note, with \(\rho_\infty\le\rho\le2\rho_\infty\). We call its sharp high cutoff R, \(d\le R\le R_*\) for a sufficiently small absolute \(R_*\). The high space H is the ordinary divergence-free slice at \(\rho_\infty\ge R\). Extend inverses by zero. Use the full chart determinant, including its angular columns and the extension in NC (3).

Take \(h_x=W^{-1/2}e^{\mathrm i kx}c\) for a unit direction-color tuple c. With \(j\) the full log Jacobian and \(G\) the inverse of the action Hessian compressed to H, write
\[
 W\beta_H=\tfrac12 j'':G-\tfrac18 S^{(4)}:G^{\otimes2}
               +\tfrac1{12}(S^{(3)}\otimes S^{(3)}):G^{\otimes3}.
\]
The cubic term has three cross lines. Its six Wick pairings give the factor 1/12 as in NC §1. The signed estimate is
\[
 \boxed{\quad |(W\beta_H)''(0)[h,\bar h]|
         \lesssim_L d+R^2+\rho_k,\qquad \rho_\infty(k)<R .\quad}    \tag{1}
\]
A subscript L permits a fixed power of \(L_b\). In particular, at external frequencies bounded by \(r\ll R^2\) we obtain a quadratic error in R when \(d\le R^2\).

## Status and evidence

**Conjectured** for independent review, conditional on the earlier finite-grid **Source-claims**. The proof uses NC §§1–5 and the ambient one-loop estimates in SEED71qvzxna (NA) §4, independently of any large-box Taylor remainder. At zero angular tuple all angular variations in §§1–2 below are ordinary variations of the exponential background u by a constant tuple. The fixed column prescription of NC (3) still applies.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 6e14670ca "$N" | grep -E '/YM-(R(340|360|387)-|SEED71qvzx(n[ac]|mj)-)'
~~~

### 1. Restoring the full one-loop derivatives

Use \(G_0(u)\) on the whole **nonconstant** ordinary transverse slice, denoted by V. Define
\[
 \mathcal D(u)=\tfrac12\log\det (S''(u)|_V)-j(u),\qquad
 \mathfrak M(u)=-\tfrac12 \mathcal D''(u).
\]
The two legs of this matrix are ambient. Its exact expression is
\[
 \mathfrak M(u)=\tfrac12 j''(u)-\tfrac14 S^{(4)}(u):G_0(u)
           +\tfrac14\big(S^{(3)}(u)\otimes S^{(3)}(u)\big):G_0(u)^{\otimes2}.
\]
For constant \(u_x=a\) this is a Fourier multiplier \(\mathfrak M_a(p)\). Put \(\delta_p=\max(d,\rho_p)\). We claim
\[
 \big\|\partial_a^l\mathfrak M_a(p)|_{a=0}\big\|
                         \lesssim_L\delta_p^{\,2-l},\qquad l=0,1,2 .       \tag{2}
\]
The a derivatives are unnormalized and can have any unit tuple directions.

Take first \(\delta_p\) small and give the action determinant an auxiliary high cutoff \(w\asymp \delta_p,\ w\ge2\delta_p\). Before the stationary substitution in NA §4, its ambient coefficients of orders \(2,3,4\), combined with the full negative log Jacobian, have rooted sums \(O_L(w^2),O_L(w),O_L(1)\) on \(\rho\le w\). The two tests of total second norm one are waves at \(p,-p\), and the remaining l tests are constant entries. Thus these are the bounds (2) with this auxiliary cutoff. The cubic estimate here is the one with three ordinary u marks. Reflection in the additive column comparison in NA §4 removes the constant cubic symbol. The angle is being varied through u, with j unchanged as a function on the ambient link space.

Restoring the action lines has the same cost. In the differentiated action traces the remaining loop momentum q enters through \(q,q\pm p\), omitting absent terms. At zero background the absolute integrand is bounded by
\[
                C\sum_{q'\ {\rm present}}\delta_{q'}^{-2-l}.
\]
Indeed each unmarked cubic contributes a factor of the larger radius, canceling two powers from the product with two inverse lines. Each mark on a cubic loses at most one such factor, while a differentiated inverse loses at most one power of its own radius per mark by NC §3. The restoration requires one line within \(2w\) of zero, so all radii are \(O(w)\). By the normalized count \(\langle{\bf1}_{\delta_q\le s}\rangle_q\le C s^4\), the cost is \(O_L(w^{2-l})\), allowing a logarithm at \(l=2\). On \(\delta_p\) bounded below use the same count without the restriction, with the Jacobian rooted sums of NA §2. This proves (2).

### 2. Delete low action lines at a constant background

At constant a define \(L_a=G_0(a)-G(a)\). Frequency blocks are invariant for every such a and \(L_a\) is exactly the full covariance on \(0<\rho_\infty<R\), extended by zero. Expand the difference of the full and truncated expressions **in this covariance argument only**. With \(\beta_0\) denoting the coefficient on V one has
\[
   \beta_0(a)-\beta_H(a)
          =W^{-1}\operatorname{Tr}\big(L_a\mathfrak M_a\big)
                    +\text{terms with at least two factors of }L_a.          \tag{3}
\]
The linear multiplicities are 1, 2 and 3. In particular the open form in (3) is the derivative of the full one-loop term, with its signs and factors fixed by those multiplicities.

Use two derivatives of (3) at \(a=0\). With l of the marks on \(\mathfrak M\) the trace per site costs at most
\[
              C_L\langle{\bf1}_{\delta_p\le 2R}
                              \delta_p^{-4+l}\delta_p^{2-l}\rangle_p
                      \lesssim_L R^2 .
\]
Here \(C_L\) absorbs the logarithms of (2). The expression with two low factors and a quartic is confined to \(\delta_p,\delta_q\lesssim R\). The terms with two or three low factors and two cubics also have all radii \(O(R)\) by momentum conservation. They contain only action lines. If \(v,h_*\) are the smallest and largest floored radii, the two-mark absolute integrands are bounded by \(C v^{-4} h_*^{-2}\). For the quartic the undifferentiated bound is \(C v^{-2} h_*^{-2}\). For the cubic pair the two larger radii are comparable and the two cubics regain two powers of \(h_*\), giving the same bound. Each mark loses at most one v.

Distinct original momentum slots are pairwise independent under the normalized double sum. Choose ordered slots for the smallest and largest, breaking ties with distinct slots. After dropping the ordering their normalized cost is at most
\[
    C \langle{\bf1}_{\delta_p\le C R}\delta_p^{-4}\rangle_p\,
      \langle{\bf1}_{\delta_q\le C R}\delta_q^{-2}\rangle_q
                                              \lesssim_L R^2.
\]
Apply NC (8) to the full coefficient with its additive coordinate convention from NC §2. It costs \(O(d L_b)\). Consequently two normalized constant marks on \(W\beta_H\) cost \(O_L(d+R^2)\). This use of the constant comparison requires the full finite-grid estimate in NC, including its collinear input.

### 3. Change the external momentum at fixed R

Set \(u=\max(d,\rho_k)\). It suffices to handle \(u<c_0 R\) for a small absolute \(c_0\), since otherwise NC (2) implies (1). Use the paths, inverses and Fourier normalization of NC §5. Each original momentum slot in (9) there has segments at \(q_i,q_i\pm k\) up to orientation. The sums are over two uniform momenta. No Fourier interpolation of a rectangular characteristic function will be used.

When both marks hit the same G, the remaining open matrix on a retained outer momentum p satisfies
\[
       \|\mathfrak M_H(p)\|\lesssim_L \rho_p^2 .
\]
This follows from (2) and the \(O(R^2)\) deletion in NC (12). The repeated derivative of G in NC (14), after canceling the external normalizations, costs \(O(\rho_p^{-4})\). In the layer
\[
               |\rho_\infty(p)-R|\le 2u                               \tag{4}
\]
take absolute values on the shifted and unshifted expressions. Its normalized size is \(O(uR^3)\). Indeed one coordinate has chord in an interval of length \(O(u)\) near the small radius R, the other three have chords \(O(R)\), and \(d\le u\). Thus (4) contributes \(O_L(uR)\). Off this layer the momentum derivative costs \(O(\rho_p^{-5})\) by the smooth inverse rule in NC §5. Multiply by the open bound and integrate over distance \(O(u)\) for total cost \(O_L(u)\).

For all other placements let \(D_i=\min_{\epsilon=0,\pm1}\delta_{q_i+\epsilon k}\). By NC §5 each of the shifted and unshifted integrands is bounded by C times the inverse cubes of the two smallest \(D_i\)'s. The region with any original radius at most \(C_0 u\) costs \(O(u)\) by the proof of NC (15), using \(C_0 u\) as the small-region threshold. This includes inverse-column segments exactly at zero. Here \(C_0\) is a large fixed constant and \(c_0\) may be decreased.

Next, handle the layer (4) for any original action slot l. Its \(D_l\) is comparable to R. For a three-slot row there is at least one other slot of comparable or larger size by the triangle inequality and \(u\ll R\) with small absolute ratio. Thus for both two- and three-slot rows the bound on this layer is
\[
                      C R^{-3}\sum_{i\ne l} D_i^{-3}.
\]
Pair independence with slot l and integrability of the inverse cubes give cost \(O(u)\). This includes every gain or loss of a high segment at the sharp cutoff. On the remaining set interpolate all symbols along the straight segment of k in principal angles. Radii stay comparable there. The derivative bound in NC §5 is \(C v^{-4}h_*^{-3}\), whose average is \(O(L_b)\) by pair independence. Thus the total change is \(O_L(u)\), proving (1). The argument neither differentiates a vanishing segment nor discards the actual inverse at the constant mode.

### 4. Scaled application

With \(\lambda=t^{-1/2},\ d\asymp\lambda^{2+\sigma},\ R=\lambda^\zeta,\ r=\lambda^{1+c}\), the contribution of the displayed two-loop term to the scaled soft Hessian divided by \(d^2\) is at most
\[
 C_L\left(\lambda^{2-\sigma}+\lambda^{2\zeta-2\sigma}
                               +\lambda^{1+c-2\sigma}\right)
                       \qquad (\rho_\infty(k)<r).
\]
This goes to zero for \(0\le\sigma<c<\zeta<1\). Translation invariance gives the same operator estimate over the soft band. The term enters the integrated potential with a minus sign as in NC (4). This estimate is for the coefficient at zero. The other terms in the background expansion, the true-law coverage and the pressure argument are separate requirements.

**GAP.** No absolute thermal smallness at physical lengths or continuum spectral conclusion follows from (1).
