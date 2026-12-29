# YM-SEED71qvzxog. Conditional Wilson integrals through any fixed number of scales

## Result and status

Consider the periodic Wilson product chart, with positive price per face \(1-\operatorname{Re}U_f\), coupling \(t\to\infty\), and four periods \(b\le N_i\le2b\). Use the conventions of SEED71qvzxof, abbreviated OF, and abbreviate its companion notes by their capitalized suffixes. Put
\[
 L=\log t,\quad \lambda=t^{-1/2},\quad d=1/b\asymp\lambda^{D_*},
 \quad D_*>1,\qquad\theta=d/\lambda .
\]
All exponents are fixed. For positive numbers x and y, \(x\ll y\) denotes a power saving as t increases. A logarithmic subscript permits fixed powers of L. Use the ordinary co-closed mean-zero slice, the four link directions and all twelve angular slots. Fix an allowed tuple a with \(\max N_i |a_i|\le .55\pi,\ b\,{\rm dist}(a,\mathcal C)\le\kappa\), where \(\mathcal C\) is the cone of collinear tuples.

Take \(0<\Delta<1/8,\ 0<\tau\le\Delta\). Choose a decreasing sequence of cutoffs from 8 to \(\theta\) and append \(r=\theta\lambda^\tau\). Require \(q/s\gtrsim\lambda^\Delta\) for consecutive endpoints \(s>q\). Use a fixed finite number of bands. For instance divide \([0,D_*-1]\) into equal exponent increments strictly less than \(\Delta\), use the powers of \(\lambda\) at interior divisions, and use the specified values at the two ends. We include the entire upper range by starting at 8, above every chord frequency. Use \(\rho_\infty\), include lower endpoints and exclude upper endpoints.

Use
\[
  v=\lambda\left(\sum m_{q,s}+z\right),\qquad
   \|m_{q,s}\|_\infty<s L^{12},\qquad
   \lambda\|z\|_\infty<\epsilon d ,
\]
with \(m_{q,s}\) in \([q,s)\) and z below r. The potential is \(V=tS_a(v)-j_a(v)\), including the full product-chart log Jacobian. For each cutoff s let \(\Psi_s(X)\) be the negative log integral of the Wilson density over the higher arguments, with X the sum of the remaining scaled arguments. Thus \(\Psi_8=V\). Integrate with ordinary Lebesgue measures in these subspaces. No image is selected.

**Conjectured**, subject to the paper **Source-claims** below. For small fixed chart constants, the conditional mean and scaled Hessian at each band satisfy, uniformly in all fixed lower arguments,
\[
 \begin{aligned}
  q^{-1}\|E[m_{q,s}]\|_\infty &\lesssim_L \lambda(s/q)^3\ll1,\\
             \Psi_s''|_{[q,s)}&\asymp D|_{[q,s)},\\
             \Psi_r''&\asymp D|_{<r},\qquad D=-\Delta_{\rm lat}.
 \end{aligned}                                                       \tag{1}
\]
Moreover the joint lower and mixed comparisons at each band are those of OD (2), with threshold q. The half-cutoff probabilities are smaller than every inverse power of t. The number of bands may depend on \(D_*\). There is no initial integration over a single wide band.

**Evidence and dependencies.** We use the full fixed-loop calculation in OF §§1–9, including its absolute sums on prescribed supports and angular jets at the final sharp cut, the finite stationary substitution NV (6), the chart complement in NK §3 and OA §1, the individual block estimates of OB §1, the cutoff integrations of NA §1 and the polynomial Gaussian integration by parts of NW (5). These are used through their indicated arguments, with the new scales verified here. We give the argument for arbitrary fixed \(D_*\) and do not assume uniform error bounds from a smaller previous exponent. In particular no centered estimate on the highest conditional field is a prerequisite.

~~~sh
git ls-tree -r --name-only 2b24e6763 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvzx(n[a-kvw]|o[abdf])-'
~~~

Write \(C_s^{[N]}\) for the polynomial of the ordinary formal negative log integral through grade N, using the full density including every determinant term at that grade. Constants are immaterial. An hth derivative in scaled variables of a term with loop order j, p remaining scaled fields X and k angle inputs has grade
\[
                          n=2j+h+p+k-2 .                           \tag{2}
\]
Assign the angle weight one. This counts powers of \(\lambda\) with \(a/\lambda\) fixed at each finite box. We use \(d/s\le\lambda\) on every elimination step and keep \(a=O(d)\) in all bounds. Use all field derivatives on the appropriate slice. In particular a coordinate of the gradient is taken after projection.

We prove for N fixed sufficiently large that, uniformly on all the remaining product cutoffs at each endpoint,
\[
 \boxed{\quad
 \|\Psi_s'-(C_s^{[N]})'\|_\infty\lesssim_L\lambda d^3,\qquad
 \|\Psi_s''-(C_s^{[N]})''\|_{\rm op}\lesssim_L\lambda^2 d^2 .
          \quad}                                                    \tag{3}
\]
The proof works, for instance, with \(N=\lceil100(D_*+1)/(1-5\Delta)\rceil\). No derivatives in the changing integration boundary are needed. The conditional domains are independent of the lower field.

## 1. Stationary coefficients at an endpoint

At loop order j, let h of the field arguments be arbitrary components at frequencies \(O(s)\), and the remaining arguments transverse on prescribed dyadic shells with floored frequencies \(\omega_i\). On summing the absolute kernel with one location fixed, the estimate for k angular derivatives at zero is
\[
 C_L\sup_{d\le\ell\le s}\ell^{4-h-k}\prod_i(\ell\vee\omega_i)^{-1}.
                                                                    \tag{4}
\]
We use it with all field arguments below s for an ordinary coefficient, or with arguments of frequencies \(O(s)\) on centered components of its expansion. For branches of loop order zero use only \(\ell=s\). An angular derivative counts all contributions to the product-coordinate derivative, including any derivative of a frame. The estimate on centered components is OF (8)–(10) with §9. For finite-column terms take \(\ell=d\) there. We need only a fixed number of arguments and derivatives. Real-space displacements and dyadic restrictions always refer to the actual periodic grid.

Estimate (4) holds also for each ordinary coefficient at cutoff s after the stationary mean substitution NV (6), evaluated on external labels below s. This includes k angular derivatives at zero, acting on the power of the smallest scale in (4). The bare action vertices satisfy it with \(\ell=s\) alone. For the second and third derivatives this uses respectively the quadratic and first-order zeros of the local symbols, and subsequent derivatives are bounded. Solve the stationary equation near zero angle and field with high inverse \(P_{\ge s}D^{-1}\). A bare quadratic in the high correction at zero angle is absorbed in that inverse. Every internal edge is a sum of low external labels, has radius between s and \(Cs\), and has rooted cost \(O_L(s^{-2})\) by OF §9. Its two incident slots are transverse and cost at most \(C/s\) each in the bounds for the incident vertices. A vertex with only one field has zero projected output on internal edges by translation. Terms involving only angles pose no exception. At fixed order the stationary trees are finite by counting field valence, loop order and angle marks as in NV §3.

With v vertices the product has \(v-1\) edges. Charging them and their endpoints uses \(s^{-4(v-1)}\). For vertex scales \(\ell_i\le s\), \(\prod\ell_i^4\le(\min_i\ell_i)^4 s^{4(v-1)}\), proving the assertion by the same minimum rule. When the total loop order is zero only \(\ell=s\) is needed. This proof uses all derivative contributions of the true log density at the given grade.

Hereafter suppress fixed logarithmic losses. For \(s\ge\theta\), all remaining X satisfy
\[
  \|X\|_\infty\lesssim_L s,\qquad
  \lambda\|X_\omega\|_\infty\lesssim_L \lambda^{1-\Delta}\omega+d
                                                                    \tag{5}
\]
on every dyadic piece \(\omega\), by the cutoffs, including clipped shells. Consequently an unscaled field insertion in (4) costs \(O_L(\lambda^{1-\Delta}+d/\ell)\). An angle costs \(O(d/\ell)\). A positive-loop term with h derivatives, for \(h=1,2\), has price at most
\[
   C_L\lambda^{2j+h-2}\sup_{d\le\ell\le s}
             \ell^{4-h}(\lambda^{1-\Delta}+d/\ell)^{p+k}.           \tag{6}
\]
For bare trees use instead the sharper \(C_L\lambda^{h-2}s^{4-h}\lambda^{p+k}\), by the first bound in (5) and \(d/s\le\lambda\). These statements also hold after replacing an I-band part of X by any Gaussian interpolation as used below, in fixed moments, where \(I=[q,s)\). Indeed its centered Gaussian on a piece has maximum \(O_L(\omega)\) by the inverse diagonal and union bound. Only polynomial terms are interpolated.

Consequently, assuming (3) at such s, on all allowed arguments
\[
 \|\Psi_s'-Q_a X\|_\infty\lesssim_L\lambda s^3,\qquad
 \|\Psi_s''-Q_a\|_{\rm op}\lesssim_L\lambda s^2 .                  \tag{7}
\]
For the bare part remove exactly the quadratic terms at all angles. Their discarded high angle tail costs a further power at sufficiently large N. There is no linear term after projection. For the other bare terms there are at least three fields, including the derivatives. In (6) the power in parentheses is uniformly bounded up to logs. For positive loops the Hessian price is even \(O_L(\lambda^2 s^2)\).

Here \(Q_a=S_a''(0)\) is the bare product-chart Hessian, with \(Q_a\asymp D\) on the slice by R351. Its multiplier differs from D at labels \(\rho=O(s)\) by \(O(ds+d^2)\), with the same bound for the localized absolute kernel by the local stencil. Its inverse on \([q,s)\) costs \(O_L(q^{-2})\) in first norm, by smooth dyadic inversion and final rectangular clipping as in OA §6.

## 2. A deterministic start with all fields below 8

At the first endpoint the active integration is empty. We only need (3) for the Taylor expansion of \(V\). The controlling parameter for the complement and injectivity proofs of NK §3 and OA §1 is
\[
 b\|\lambda z\|_\infty+
              \sum_{q,s}q^{-1}\|\lambda m_{q,s}\|_\infty
 \le\epsilon+L^{12}\lambda\sum_{q,s}s/q .
\]
Use the co-closed high pairing separately for each term of the sum. In that pairing two gauge inputs below one third of the corresponding cutoff give zero. Move the inverse to the higher input using the gradient symmetry, as in NK. The same bound holds on chart segments. The sum is small for the fixed band count and \(\epsilon\) small. The complement inverse on the nontransverse and constant columns is bounded. The angular derivative and cutoff estimates are those of NK (4), including the factor b for the inverse of the lowest nonzero site frequency.

We record the determinant estimate in detail because merely expanding a scalar analytic function in the maximum field norm can introduce losses in d. Use the row factorization of MJ (3) and OB (3), with P the orthogonal projection on gradients and constants, and write \(I+\mathcal D\) for the complement matrix. On dyadic shells of the two labels of \(\mathcal D\), including a separate constant block at d, the row and column first norms are at most
\[
              C_L b_u,\qquad b_u=\lambda^{1-\Delta}+d/u ,
\]
where u is the larger of their floored radii. Indeed the linear transverse term uses only frequencies \(O(u)\), so (5) gives \(O_L(\lambda^{1-\Delta}u+d)\). The gradient symmetry in OB §1 allows placing the inverse on the larger label. A constant input has bounded kernel and a constant output already has the inverse on the gradient input. The remaining purely transverse changes are order zero starting at degree two. Their coefficients cost \(O_L(\lambda^2)\). Pure angle terms preserve the frequency. Mixed terms with an inverse have an extra factor \(O(d)\) in addition to at least one field. These prove the row and column bounds on each shell, with the same bounds for the separate homogeneous terms. This argument uses the transverse maximum bounds on the product domain, before any average.

For clarity, a kernel K in the differentiated local factors is of order zero or minus one in OB §1. For counting-unit h a mark has the form \(H'=P\,{\rm diag}(h)K\) up to a finite sum, shifts and bounded local coefficients. For \(j=k+l\), (3) of OB gives
\[
 \begin{aligned}
  \|\mathcal D^k H'\mathcal D^l\|_{\rm HS}
       +\sup_i\|e_i^*K\mathcal D^j\|_2 &\lesssim_L\sup_u u b_u^j,\\
  \sup_i\|\mathcal D^jPe_i\|_2 &\lesssim_L\sup_u u^2 b_u^j .
 \end{aligned}                                                       \tag{8}
\]
Indeed at the smallest shell in a chain make one transition from first to second norm at cost \(O(u^2)\) and bound K by \(O_L(1/u)\). For a mark take this transition on the side containing the smallest shell, starting at the diagonal. Sum the squared row or column prices against the squared mark. All increments are controlled by the same decreasing function \(C_L b_u\).

Take \(j=N+1\), for example. For \(p=1,2\) the supremum of \(u^p b_u^j\) is \(O_j(\lambda^{(1-\Delta)j}+d^p)=O_j(d^p)\). In each occurrence of the inverse use the exact finite polynomial in \(-\mathcal D\) through \(2j-1\) plus the remainder \(\mathcal D^{2j}(I+\mathcal D)^{-1}\). The inverse commutes with its own increment. At a marked trace split one remainder with j adjacent increments at each end. The single-mark price after (8) is \(O_L(d^3)\) per coordinate. On the two-mark trace each end costs \(O_L(d)\) in Hilbert–Schmidt norm and the other gap is bounded in operator norm up to logarithms. A double derivative of a single coefficient uses the summable product of two unit inputs and the single-mark price. Thus the double price is \(O_L(d^2)\). No convergence of this geometric series in the first norm is used.

Expand the finitely many remaining local coefficient factors far enough in fields and angles. With at most \(4j+O(1)\) inverses even a bound \(O_L(d^{-1})\) per inverse and a volume charge \(O(d^{-4})\) suffice for a local Taylor remainder of order \(J>20(j+2)(D_*+1)\), since \(\|v\|_\infty\lesssim_L\lambda\). Analyticity on the small compact domain controls all such finite Taylor remainders. For the homogeneous terms still omitted, with u field factors besides \(h=1,2\) marks, and k angles, use the monomial argument of OB (5), obtaining before the derivative scalings
\[
         C_L\sup_{d\le w\le8}
                  w^{4-h}(\lambda^{1-\Delta}+d/w)^{u+k}.
\]
For a single marked site pass from first to maximum norm at the smallest shell w for \(O(w^4)\). For separated marks do this in the gap containing that shell, and use row and column first norms in the other gap followed by Schur. Charge at most \(1/w\) per marked kernel. Each unmarked linear transverse field has the shell cost above. Higher local products have their ordinary powers of \(\lambda\), and any mixed angular inverse is paid by an angle. This applies to the separate expanded terms, with no use of a cancellation in the low derivatives of j. A local log determinant is simpler, with no inverse loss. Since \(h+u+k>N\), the endpoint bounds on the supremum are \(O_L(d^{4-h})\). No retained term of grade at most N can have been placed in a resolvent remainder, as each increment has positive degree. The action Taylor remainder uses only the local stencil, with the factor \(\lambda^{-2}\) included. With \(\lambda^h\) for the marked determinant derivatives this proves (3) at 8.

## 3. Polynomial identities with actual remainders

In a conditional integration on a band let G be the projected inverse of D on that band, \(A=G^{1/2}\), and U the gradient of the true potential minus the Gaussian gradient on the band. For polynomials f,g use NW (5), writing \(\mathcal R\) for the positive inverse Gaussian Ornstein–Uhlenbeck operator on centered polynomials,
\[
 E f=E_\gamma f-E[\nabla\mathcal R f\cdot GU],\qquad
 {\rm Cov}(f,g)= E[\nabla\mathcal R f\cdot G\nabla g]
                    -{\rm Cov}(\nabla\mathcal R f\cdot GU,g).
\]
All identities suppress boundary errors of arbitrary polynomial order. Use these on the mean gradient, and on the mean Hessian minus the **connected** score covariance. Retain the polynomial through N in the initial observations and in each U. Stop when the total positive grade first exceeds N, including at the initial covariance, or when the true remainder is inserted. At such a stop simply bound the actual terminal including any interpolation averages already present. The true remainder itself is never interpolated. The degree-zero term in U is absent and the degree-zero cross score has no random dependence. Thus the procedure has a fixed finite number of operations.

A terminal mean with v vertices has \(v-1\) joining G edges, with the two original tests, or a single coordinate, distributed among its vertices. For a terminal covariance there are two components and \(v-2\) edges. Apply the D-metric Poincaré estimate to each side with one A end apiece. Thus both counts have \(2(v-1)\) joining ends and the cost of \(v-1\) inverse Laplacians. A variance derivative strikes a free field slot or the last true remainder. The two A ends cost \(q^{-2}\) in product in a band with lower endpoint q. These counts include a joined covariance which becomes a mean. To justify the tree description, a derivative of an interpolation differentiates just one of its field slots, with a scalar of absolute value at most one. Every insertion introduces one additional edge to a new vertex. Keep all other Gaussian factors in their interpolated fields without pairing them. For the derivative of \(\mathcal R\) the Mehler factor from at least one differentiation is integrable in Gaussian time. At a fixed number of iterations all resulting moments are bounded by Hölder and conditional Jensen. A two-ended contraction uses the rooted bound down the path between the tests, or the path from the test to a variance derivative in each component. The terminal A in the latter case uses its second norm as an operator. A single coordinate uses first norms and a sharp projected delta. A derivative hitting an actual remainder leaf uses only its Hessian operator bound, because that end is on the differentiated path. These conventions are the moment version of NW §2.

All scalar Gaussian terms returned through N are the full new coefficients through N. This follows first at each fixed box by applying the same polynomial identities to the formal Gaussian series coefficientwise. The normalized denominator terms are retained by construction. Successive ordinary integrations on disjoint bands commute in this formal calculation. A projected gradient or Hessian discards the intervening field-independent constants. No symmetry or formal truncation is imposed on the actual measure in the estimates.

## 4. Induction on the bands

Assume (3) at \(s\ge\theta\) and condition on any lower argument beneath q. On \(I=[q,s)\), (7) and \(\lambda s^2/q^2\ll1\) give conditional curvature comparable to D. Temporarily bound the conditional mean of m by q in maximum. The inverse diagonal is \(O(s^2)\), so centered linear subGaussian estimates from convexity, including linear tilts, put the half-cutoff failure below every polynomial order. Conditional integration by parts in the mean gradient and (7) yield
\[
         \|E m\|_\infty\lesssim_L \lambda s^3/q^2=o(q).
\]
The lower arguments have no I component in the quadratic score, by translation. The temporary bound holds at zero lower argument by translation, and continuation on the segment to the required argument closes it. This proves the required superpolynomial margin.

The integration by parts here and below uses NA §1. A smooth product cutoff on the individual band coordinates, one at half size and zero before the full boundary, changes the identities only on the tail just bounded under the temporary mean condition. Derivatives of the cutoff and the polynomials grow at most polynomially in t for fixed orders. The same is true of the true scores by the chart inverse and conditional differentiation. The resulting boundary estimates are uniform throughout the continuation and thereafter.

The replacement of the initial covariance inputs by the polynomial costs at most \(O_L(\lambda^2d^2)\), since the conditional standard deviations of the unit marked score and its error are at most \(C_L\lambda s^2/q\) and \(C_L\lambda^2 d^2/q\), respectively. This follows by Poincaré and the zero quadratic cross. Keep the direct errors outside the recursion, and use §3.

A formal vertex at s with loop order j, h original marks, e joining ends, p free fields and k angle inputs costs at most
\[
 C_L s^{4-h-e}(s/q)^e\lambda^{2j+h+e-2}
 \left[\lambda^{(1-\Delta)(p+k)}
                     +1_{j\ge1}(d/s)^{4-h}\right] .               \tag{9}
\]
For \(j\ge1\) this is (6) with e additional transverse slots, paying \(1/q\) for each such slot and taking the two endpoints in \(\ell\). More explicitly \(\sup_{\ell\le s}\ell^{4-h}(d/\ell)^{p+k}\) with floor d is bounded by the sum \(s^{4-h}(d/s)^{p+k}+d^{4-h}\), and \(d/s\le\lambda\). For \(j=0\) use the unweakened bare stationary tree bound at s. The grade of the vertex is \(2j+h+e+p+k-2\). At a true remainder leaf take \(j=1,\ h=0,\ e=1,2\) according as the variance derivative misses or hits it, using only the second price and replacing \(4-h\) there by \(4-e\). This gives exactly (3)'s input errors up to the harmless \((s/q)^e\).

Write \(v\) for the number of vertices and \(H=1,2\) for total marks. With \(2(v-1)\) ends and inverse costs \(q^{-2(v-1)}\), the product of the front factors in (9) is
\[
     C_L\,s^{4-H}(s/q)^{4(v-1)}
                    \lambda^{2\sum j_i+H-2}.                        \tag{10}
\]
If only first prices occur, put \(U_i=p_i+k_i\) and
\(A_0=2\sum j_i+H-2+\sum U_i\).
Then \(A_0\ge v\). Indeed \(2j_i+h_i+e_i+U_i\ge3\) for every vertex of positive grade. For a bare term with fewer than two field slots use translation to discard it. A quadratic with no additional fields or angles at zero loop is part of D. The total grade is \(n=A_0\). The power after the s/q losses is at least
\[
 A_0-\Delta\sum U_i-4\Delta(v-1)
                         \ge (1-5\Delta)A_0-\Delta .
\]
So the \(n>N\) stop fits (3).

Otherwise distinguish a vertex * with a second price, taking the true leaf first if present. Set \(l_*=h_*\) for an ordinary such choice, \(l_*=e_*\) for the true leaf. In either case \(l_*\le H\). Divide (10) including that price by \(\lambda^H d^{4-H}\). The remaining scale power is \((d/s)^{H-l_*}\), and the remaining \(\lambda\) exponent before the s/q loss and other prices is \(2\sum j_i-2\). On every other vertex put \(U_i=p_i+k_i\) for a first price and \(U_i=4-h_i\) for a second price. Since \(d/s\le\lambda\), its price is at most \(\lambda^{(1-\Delta)U_i}\). Also
\[
 \sum_{i\ne *}(2j_i+U_i)
     \ge3(v-1)-(H-h_*)-(2(v-1)-e_*)
     =v-1-H+h_*+e_* .
\]
Adding \(H-l_*\) pays at least \(v-1\) since \(l_*\le h_*+e_*\). With the factor \(1-\Delta\), the remaining gain after losses is at least \((1-5\Delta)(v-1)\). This proves (3) at q. In particular the previous exact-law derivative errors were never divided by a bare factor \(q^2\) without paying for the adjacent vertices. A fixed finite repetition proves (3) down to r.

For the joint lower and mixed bounds consider s before each elimination. By (7),
\[
   \Psi_s''\succeq cD-o(q^2) I,\qquad
   \|D^{-1/2}P_{[q,s)}\Psi_s''P_{<q}\|
            \lesssim_L\lambda s^2/q=o(q).
\]
This uses the exact quadratic comparison and the zero cross block of any translation multiplier between the two bands. Since \(\lambda s^2/q^2\ll1\), these bounds give the requisite uniform version of OD (2).

## 5. The final soft law

On the last argument z the dyadic amplitudes are now bounded by \(C_L d\) in unscaled units. The positive-loop Hessian price from §1 is at most \(C_L\lambda^2r^2=o(d^2)\). Indeed the analog of (6) uses \((d/\ell)^{p+k}\), \(\ell\ge d\), and the front \(\ell^2\). The error in (3) is also \(o(d^2)\).

For the bare trees keep zero-angle terms through second field order in the Hessian and use \(Q_a\) for the quadratic. Every further input in a tree costs \(C_L d/r\), with the prefactor \(r^2\). Terms with three or more further inputs are \(o(d^2)\). Keep the exact pure angular part by the local Taylor remainder. A field and an angle as the two additional inputs occur only at a local vertex, since a split by an internal high edge would either separate one low leg from the others or force a low leg plus a zero-angle momentum through a high edge. This local term costs \(C\epsilon d^2\) with no logarithm.

The cubic at one field costs \(C\epsilon d\,\|h\|_2\|D^{1/2}h\|_2\) on a repeated test h by telescoping the finite stencil at the field location. The local quartic costs \(C\epsilon^2d^2\|h\|_2^2\). For the remaining tree of two cubic vertices and one high inverse, first consider a test on each side. A mixed endpoint has second norm at most \(C r\|\lambda z\|_\infty\|h\|_2\) by the same cubic differences and the frequency restriction. Use the high inverse operator norm \(Cr^{-2}\). If both tests occur on the same side, their sum must have maximum chord radius at least r. Split each test below and above \(r/2\), so at least one test costs \(C r^{-1}\|D^{1/2}h\|_2\). The rooted estimate \(C_L\epsilon^2d^2\) now suffices since \(d/r\) has a strict power saving. This deals with the sharp high projection even in the placement where a pure maximum-norm bound for the two field inputs could carry a logarithm.

Thus, subject to the inputs above, \(\Psi_r''\asymp D\) on the soft slice by choosing \(\epsilon\) small and then \(\lambda\) small, since the nonzero frequency floor bounds \(d\|h\|_2\) by \(C\|D^{1/2}h\|_2\). The soft mean vanishes by translation and the centered maximum is \(O_L(r)\). Half-cutoff failure is superpolynomial since \(r/\theta\) is a positive power. This is a conditional argument solely for the local, unselected multiband chart at a fixed angle.

**GAP.** The conclusion concerns the original conditional integrals in the fixed chart, before selecting any representative. It leaves the transfer of local chart events to larger ordinary Wilson boxes and the information and pressure estimates to a separate argument. All constants may depend on the fixed order and the chosen width exponent.
