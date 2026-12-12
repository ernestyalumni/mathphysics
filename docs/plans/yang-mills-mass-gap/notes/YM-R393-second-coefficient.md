# YM-R393 | A common second coefficient from the contracted third-order sums

## Result

Use the ordinary transverse slice and the angles of YM-R358. Thus \(b\le N_i\le2b,\ W=\prod_i N_i\), with integer periods in four dimensions, \(b\) sufficiently large, \(\max_i N_i|a_i|<0.55\pi\) and \(b\,{\rm dist}(a,\mathcal C)<\kappa\) for a sufficiently small fixed tube about the collinear tuples. Retain the ordinary zero-mode conventions of that chart. We propose a real number \(\delta\), independent of the periods, angles and coupling, such that the coefficient of YM-R390 (23) satisfies
\[
        \boxed{\displaystyle
                |\delta_N(a)-\delta|\le C b^{-1}\log^C(2b).}          \tag{1}
\]
The definition of \(\delta\) below uses only zero-background Fourier symbols and integrals over angle tori with normalized Haar measure. No perturbative coefficients from the literature are used. We make no assertion of novelty of the coefficient.

For \(b\le t^{5/8}\) the error from replacing this one term in the local log integral is bounded by \(C b^3 t^{-2}\log^C(2b)\), hence tends to zero. A bound on the coefficient **itself** without a rate of convergence would allow a growing error of order \(W/t^2\).

## Labels

**conjectured**. Paper argument for the Gaussian coefficient. The needed imported inputs are the chart symbols of YM-R326 and YM-R327, and the cancellation for the expected Hessian of YM-R358. The conclusion concerns an explicitly specified polynomial expression. Identification with the second correction to an actual integral additionally requires YM-R390. No measurements or formal replay.

## Evidence

### 1. The coefficient and the prescription

Let \(S_j,J_j\) be the homogeneous Taylor terms, including factorials, of the sum of Wilson prices and the logarithm of the chart volume density at \(v=0\) for the fixed tuple \(a\). With the notation of YM-R390 write
\[
 \begin{gathered}
 Q=S_a''(0)|_{\mathscr V},\quad G=Q^{-1},\quad g=N(0,G),\quad
 B=GD,\quad C_3=S_3,\quad R=S_4-J_2,\quad T=S_5-J_3,\\
 U(y)=B\int_0^\infty e^{-sD}\nabla C_3(e^{-sD}y)\,ds,\qquad
 Y=U',\\
 \Theta=R-\langle\nabla C_3,U\rangle+
                   \tfrac12\langle U,Q U\rangle+\tfrac12{\rm Tr}(Y^2),
 \qquad M=\mathbb E_g\Theta'',\\
 P_6=S_6-J_4-\langle\nabla T,U\rangle+
                   \tfrac12 R''[U,U]-C_3(U)+\tfrac14{\rm Tr}(Y^4).
 \end{gathered}
\]
The ordinary mean-zero transverse slice is \(\mathscr V\). The positive scalar Laplacian \(D\) has symbol \(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\). All products are on the real counting spaces before complexification. In particular the last trace uses the fourth power. Let \(\Theta_4\) denote the homogeneous quartic. By the Wick decomposition in YM-R390 (6), its formula (23) is
\[
 \delta_N(a)= -W^{-1}\mathbb E_g P_6
       +\frac1{2W}\mathbb E_g(:\Theta_4:_g)^2
       +\frac1{4W}{\rm Tr}(GMGM).                                   \tag{2}
\]
Indeed the centered quadratic in \(\Theta\) is one half the centered form with matrix \(M\), of variance \(\tfrac12{\rm Tr}(GMGM)\). This step keeps the entire expected Hessian together. Separate bounds on the individual quadratic terms after squaring could cost a logarithm already in the value.

Define \(\delta\) from (2) by the following rules.

1. In the first two terms take every ordinary Gaussian pairing in the first term and only cross pairings of the Wick quartics in the second. Delete a term that sends an identically zero momentum into a slice slot. After the normalization below, replace the independent uniform frequency averages by integrals and set \(a=0\). Use the local matrix symbols on their regular sets. Values at isolated singular arguments or lower-dimensional zero sets are immaterial.
2. For the last term use
\[
           \frac14\int {\rm tr}\left[G_0(k)M_\infty(k)
                                         G_0(k)M_\infty(k)\right]\,dk ,         \tag{3}
\]
where \(G_0(k)=P_k/\rho_k^2\), \(P_k\) the ordinary transverse projection. Compute \(M_\infty\) by the continuous internal average at zero background in YM-R358 (3), then project its two external slots. The subscript zero on \(G_0\) refers to background, and the value at frequency zero need not be set.

These rules preserve signs, Taylor coefficients, pairing multiplicities and the color and direction contractions of (2). The next sections give absolute convergence and the error bound. Conjugation pairs the values at opposite frequencies, giving a real number.

### 2. A grid comparison with dependent arguments

Write \(\varepsilon=b^{-1}\), \(d(p)=\max(\rho_p,\varepsilon)\). The independent frequencies are denoted by \(x=(x_1,\ldots,x_n)\), usually \(n=3\), each \(x_i\) a four-vector. Use finitely many nonzero integer linear forms \(\ell(x)\) with fixed coefficients acting on the frequency labels, modulo \(2\pi\). For a subcollection, rank means the ordinary real rank of the coefficient rows. Repetitions are allowed. Suppose
\[
      H(x)=\prod_\ell d(\ell(x))^{-\gamma_\ell},\qquad
      \gamma_\ell\ge0,\qquad
      \sum_{\ell\in E}\gamma_\ell\le4\,{\rm rank}(E)-1
                                     \quad(E\ne\varnothing).          \tag{4}
\]
One can add arbitrary finitely many nonzero forms with exponent zero. Then the following estimates are uniform over the allowed periods.

* The normalized grid average is bounded, as is the integral with the floors removed.
* The grid part on which any argument has \(\rho\le C_0\varepsilon\), and the corresponding unfloored integral, are \(O(\varepsilon\log^C(2b))\) for each fixed \(C_0\).
* With any one extra inverse \(d(\ell)^{-1}\), possibly for a newly included nonzero form, the grid average is \(O(\log^C(2b))\).

To prove this, sort the scales \(j_\ell\) of the radii in decreasing order, with radius comparable to \(2^{-j_\ell}\), beginning at scale zero up to a fixed factor. On the grid stop at \(J=\lceil\log_2 b\rceil\), putting smaller radii there. Select independent rows greedily in this order. For any independent selection the measure of the restrictions to balls of these radii is at most
\[
                         C\prod_{\rm selected} 2^{-4j_\ell}.
\]
For Haar measure the independent integer rows give a surjective homomorphism onto a product of tori, carrying Haar to Haar. For counting measure thicken each grid point to its rectangular cell, whose width in each direction is \(O(\varepsilon)\). Each of the finitely many linear restrictions expands by a bounded factor relative to the smallest retained radius. The cells have equal volume and disjoint interiors. This argument permits nonprimitive rows and aliases.

The exponent of two in the bound for a shell tuple is therefore
\[
   \sum_{h=1}^{\max j_\ell}
       \left(\sum_{\ell:j_\ell\ge h}\gamma_\ell
              -4\,{\rm rank}\{\ell:j_\ell\ge h\}\right).
\]
Each nonempty level costs at most \(-1\) by (4). There are only polynomially many tuples at a fixed maximum scale. This proves the first two estimates by summing up to \(J\) or to infinity as appropriate, using a lower bound \(J-O(1)\) on the maximum for the small-radius part. With one more inverse every level costs at most zero, proving the last estimate.

We will use the following consequence. Compare a grid summand at \(a\) to its continuous expression at zero background. Suppose their values are bounded respectively by \(CH\) and its unfloored version. Away from the small-radius part suppose the background derivative on the segment to zero, at fixed grid point, and the first frequency derivatives at zero background on its cell are bounded by
\[
                        C H(x)\sum_\ell d(\ell(x))^{-1}.              \tag{5}
\]
Take \(C_0\) large enough for comparability on each remaining cell. Since \(|a|\le C\varepsilon\), the averaged error is \(O(\varepsilon\log^C(2b))\). Indeed on the removed cells apply the second estimate to the center and the integral on a slightly enlarged region. Elsewhere use the mean value theorem and the third estimate. A finite sum of such majorants also works. No evaluation of the nonzero-background inverse at off-grid arguments is required.

### 3. Symbols and volume factors

Use the real counting inner product and its complexification with the unitary site-based Fourier transform. Link values are indexed by their initial sites, so every shift has an integral phase vector. At zero background and regular arguments the grid formulas are exactly the restrictions of period-independent \(2\pi\)-periodic torus symbols. This also fixes the conventions across wrapped cells. Pairing two fields imposes opposite frequencies and inserts \(G(p)\). Every action vertex of degree \(j\) costs \(W^{1-j/2}\) times the constraint of zero total frequency and the collected bounded local tensor. In particular the cubic tensor without its volume factor is bounded by \(C(\sum\rho_i+b^{-1})\) on its three slots, since it vanishes at zero momenta and zero angle. The symbols of all local derivative tensors and their first derivatives are bounded. The collected vertex, including the cancellation of its constant part, must be used before the following estimates.

Here is the required list, with the powers of \(W\) suppressed. All slice projections and internal slice maps vanish at an ordinary zero argument.

* On nonzero slots \(P_p,B(p)\) are bounded, \(G(p)\) costs \(C d(p)^{-2}\), and \(Q(p)\) costs \(C d(p)^2\). These statements concern the slice operators with zero extension on its orthogonal complement. One derivative as in (5) costs at most one reciprocal \(d(p)\) more. For background derivatives use the segment inside the cap and tube, the bounds \(Q\simeq D,\ |\partial_a Q|\le C\rho_p\) and the inverse derivative formula. For frequency derivatives take the explicit zero-background symbols \(P_p,\ G_0(p)=P_p/\rho_p^2,\ Q_0(p)=\rho_p^2 P_p\) away from zero. These are the estimates of YM-R358 Section 4.
* A \(U\) with inputs \(p,q\) and output \(p+q\) has factor \(W^{-1/2}\). Its tensor, apart from constants and projections, is the cubic vertex divided by \(\rho_p^2+\rho_q^2+\rho_{p+q}^2\), multiplied on the output by \(B\). Consequently it costs \(C/(d(p)+d(q))\). One differentiated denominator or cubic coefficient costs at most one extra reciprocal of that sum, and differentiation of the bounded multipliers can use one extra reciprocal of the corresponding slot. In particular, when \(p+q\) is small we include its form in the list for (5). The linear matrix \(Y\) has the same rule, with one field slot replaced by the matrix input. Either input radius alone gives a valid enlarged denominator bound in the form \(C/d(p)\) or \(C/d(q)\).
* For \(J_j\) use the square derivative matrix in YM-R360 (3), denoted here by \(\mathcal A(v)\). Put \(K_i=\mathcal A_i\mathcal A(0)^{-1}\) using homogeneous Taylor components at the given \(a\). Expand the degree \(j\) part of \(\sum_{h=1}^j(-1)^{h+1}{\rm Tr}(\sum_{i=1}^j K_i)^h/h\). A row with \(i\) entries of the field, including replacements in polarized derivatives, has factor \(W^{-i/2}\). The trace sums over one free loop \(k\). Each row costs at most one inverse \(C/d(k+u)\), where \(u\) is the sum of preceding field momenta in that cyclic word. Indeed off zero the gauge inverse is \((z^*B_{\rm g})^{-1}z^*\) with \(z_i=1-e^{\mathrm i p_i}\) and \((B_{\rm g})_i=I-e^{\mathrm i p_i}{\rm Ad}(e^{a_i})\). The slice output is identity minus \(B_{\rm g}\) times that inverse. The Hermitian lower bound \(c\rho_p^2 I\) for \(z^*B_{\rm g}\) gives the stated cost including neighboring site shifts. At ordinary zero the constant-array map is the inverse of \(L_{a_i}\) in the scaled angular metric. This has norm \(O(1)\) uniformly through \(a=0\), hence also the required bound \(C/d(0)\). In a two-row trace a neighboring nonzero inverse may have size \(C b\), giving the rank-twelve \(O(b/W)\) contribution with normalized external waves mentioned in YM-R358. The two bounds concern different slots. No inverse of \(|a|\) is used. One derivative in the far cells costs at most one additional reciprocal as in YM-R358 Section 4. This description includes rows where the net shift vanishes. Constant gauge columns are handled by the same mean-zero shear as in YM-R360, without introducing a propagating zero mode.

Each action contribution to \(\mathbb E_g P_6\) has six Gaussian inputs after substitution. One ordinary action vertex with \(j\) slots and \(6-j\) insertions of \(U\) has factor \(W^{1-j/2}W^{-(6-j)/2}=W^{-2}\). Its three pairs therefore give normalized triple averages after dividing by \(W\). Each log-Jacobian contribution has four Gaussian slots after substitution, factor \(W^{-2}\), two paired frequencies and one free loop. The fourth power of \(Y\) has the same count. Each quartic in the cross pairing has coefficient \(W^{-1}\), with three freely summed momenta in the two-vertex contraction. Finally \(M\) involves one normalized internal sum as in YM-R358 (3). Thus in every case the constants in the continuum prescription are the same as in the finite expression, with no shape factor left. The free loops in the traces are those of the complexified real operators, so no further factor of two for a conjugate frequency pair occurs.

### 4. Check the singular collections in the first two terms

For the first term of (2) the following enumeration verifies (4) and (5). The list is fixed independently of \(b\). Include every nonzero form entering a projection, \(B\), a heat denominator or a gauge inverse with weight zero if not already charged. In particular include each matrix output on the \(Y\) cycle, the projected cubic-gradient output and every shifted Jacobian row. An identically zero slice slot kills the whole term, both before and after taking the limit. A momentarily zero argument on just part of the grid is priced by Section 2.

**Action contributions.** The three independent paired frequencies \(p,q,r\) start with exponents \(2,2,2\). They exhaust \(S_6\). For \(\langle\nabla S_5,U\rangle,\ S_4''[U,U]\) and \(C_3(U)\), a pairing within a single \(U\) has zero output and is absent. On two distinct pair labels the divided vertex costs at most \(C(d(p)d(q))^{-1/2}\). Each pair has only two endpoints. Thus every exponent is at most three, and all charged forms are independent after equal labels are combined. This verifies (4), including when two \(U\)'s use the same two labels. Bound the unscaled outer cubic by a constant in the last term.

**Log-Jacobian contributions.** Use the independent paired frequencies \(p,q\) and free loop \(k\). The charged rows all have form \(k+u(p,q)\).

* For \(J_4\) the two field exponents are two and the loop exponents have total at most four. No single loop form occurs four times. Four rows would all be singletons, and consecutive shifts differ by the nonzero form \(\pm p\) or \(\pm q\). Thus among four singleton rows any one form occurs at most twice, counting also the last-to-first transition. Distinct forms here can coincide at some grid points, which is allowed by the rank count.
* For \(\langle\nabla J_3,U\rangle\) the two field exponents are at most \(5/2\) and the loop exponents total at most three.
* For \(J_2''[U,U]\) they are at most three and the loop exponents total at most two.

In all three rows of this enumeration a rank-one collection has weight at most three. A rank-two collection containing a loop form can contain at most one of \(p,q\), since each loop form has coefficient one on \(k\). Its weight is at most six. Without a loop form it is also at most six. Rank three has weight at most eight. This covers all log-Jacobian traces including coincident factors.

**The trace of \(Y^4\).** Again pair the four field slots into \(p,q\) and use a free loop \(k\). For one occurrence of each pair use the inverse of its field radius to bound the divided vertex. For the two remaining occurrences use the inverses of the two matrix input radii \(d(k+u)\), which may coincide. The result has field exponents three and loop weight two, already covered by the rank calculation. This allocation avoids charging both ends of either pair to the same field radius.

**Cross pairing of the quartics.** Put \(p_1+p_2+p_3+p_4=0\), with the first three independent. All four covariances cost two powers each. The ordinary quartic vertex is bounded. In \(\langle U,Q U\rangle\), the shared frequency \(k\) has radius at most either pair sum. The two powers from \(Q(k)\) pay for both divided factors. Differentiating the product costs at most one extra reciprocal of a slot, including \(k\), as in (5). In \(\langle\nabla C_3,U\rangle\) bound the ordinary vertex by a constant and split the single inverse equally over its pair. The two quartics therefore add at most two powers in all, at most one per external label. Any three external labels are independent. Rank one costs at most three, rank two at most six, rank three at most ten. Additional zero-weight forms do not spoil these bounds.

This proves the required error estimate for the first two terms. In particular absolute integrability here does not require an assumed mass or a cutoff at a fixed positive frequency.

### 5. Average the expected Hessian before squaring

Let \(\Omega_{N,a}(k)\) be the extended Hessian form of YM-R358 (3). It uses plane waves at \(k,-k\) **without** the external projection. The actual form is \(M(k)=P_k\Omega_{N,a}(k)P_k\). Write \(\Omega_\infty(k)\) for the corresponding continuous internal integral at zero background. All bounds below are in a fixed finite matrix dimension.

For the one inner frequency \(p\), put \(q=p+k\), allowing sign reversals by reindexing. The five terms in that formula are the fourth action derivative with one covariance, the second log-Jacobian derivative, the ordinary and divided cubic pairing, the pairing of two divided vertices with \(Q\), and the trace of the product of two linearized divided vertices. Their summands are bounded by
\[
            C\big(d(p)^{-2}+d(q)^{-2}\big).                          \tag{6}
\]
Their first background derivatives at regular grid slots and first continuous derivatives in \(p,k\) at zero background are bounded there by the same expression with powers three instead of two. To see the estimates, the two Jacobian rows cost at most the product of two inverse radii. In a cubic term write \(d_*=\max(d(p),d(q))\). The ordinary vertex costs \(C d_*\), the divided one \(C/d_*\), and the shared quadratic operator \(C d_*^2\). There is at most one Gaussian covariance in these terms. The last trace costs \(C/d_*^2\). Differentiation adds at most one inverse of an internal radius or of \(d_*\). In particular \(\rho_k\le\rho_p+\rho_q\), and the external slots have no projection to differentiate. The bounds follow by the same factors as in Section 3. The actual bounded constant-array multipliers of the Jacobian at internal zeros obey the floored value bound. For continuum estimates use unfloored radii.

For each grid \(k\), include zero in the extended comparison. At \(k=0\) the external test is the auxiliary constant variation of YM-R358 Section 2, keeping the column spaces fixed. The internal symbols on \(p,p+k\ne0\) are exactly the same regular symbols, with external projection omitted, including the log-Jacobian rows. The ordinary zero internal slots retain the conventions in Section 3. The union of cells at distance \(O(\varepsilon)\) from either singularity in \(p\) costs \(O(\varepsilon^2)\) by (6). In the grid bound the two inverse squares are at most \(\varepsilon^{-2}\) there. In the integral the worst inverse-square integral on a ball of radius \(C\varepsilon\) is \(O(\varepsilon^2)\) uniformly in its center, by separating a ball containing the singularity from points at distance at least \(\varepsilon\). The remaining derivative sum costs \(O(1)\) by inverse-cube integration, uniformly in the separation of the two singularities. Comparing first in \(a\), then on cells, proves
\[
         \|\Omega_{N,a}(k)-\Omega_\infty(k)\|\le C\varepsilon .
                                                                         \tag{7}
\]
The same continuous comparison, using balls with radius proportional to the displacement in \(k\), gives a uniform Lipschitz bound on \(\Omega_\infty\). In this comparison remove the balls for both endpoints. Outside the enlarged balls the derivative applies throughout the connecting segment.

The needed cancellation is \(\Omega_\infty(0)=0\). By (7) it would suffice to know \(\Omega_{N,0}(0)\to0\) at any rate. We use the stronger YM-R358 (6), \(\|\Omega_{N,0}(0)\|\le C b^{-2}\). By (7), letting \(b\to\infty\) gives \(\Omega_\infty(0)=0\). Consequently
\[
       \|\Omega_\infty(k)\|\le C\rho_k,\qquad
       \|\Omega_{N,a}(k)\|\le C d(k).
\]
Now impose both external projections. At nonzero grid \(k\) they agree in the two comparisons and (7) is unchanged. At continuous nonzero \(k\) a variation of \(P_k\) costs \(C/\rho_k\), absorbed by the smallness of the extended matrix. In particular \(M_\infty\) varies by at most \(C\varepsilon\) across cells away from the enlarged zero cell.

At the regular centers \(\|G(k)-G_0(k)\|\le C\varepsilon d(k)^{-3}\). Telescoping the product in the normalized trace of (2) and using (7), its difference from the centered evaluation of (3) is at most \(C\varepsilon d(k)^{-3}\) per slot. The change across each corresponding cell satisfies the same bound. Both values individually are bounded by \(C d(k)^{-2}\) on the grid and \(C\rho_k^{-2}\) in the integral. The small cells cost \(O(\varepsilon^2)\) and the remaining average costs \(O(\varepsilon)\). This proves the comparison for (3) and completes (1).

## Not done / not checked

GAP: The coefficient comparison needs independent verification of the trace list, counting powers and the imported cancellation. No numerical value of \(\delta\) or match to a conventional perturbation normalization is asserted. A uniform local expansion, angular integration and global coverage are separate requirements. There is no physical seed or continuum conclusion.

## Resume here

Use the common term only after checking the coefficient signs in the two transports. In a ratio of boxes with equal total four-volume it should cancel exactly. Check the first coefficient separately, since its angular error is multiplied by a larger power of \(t\).
