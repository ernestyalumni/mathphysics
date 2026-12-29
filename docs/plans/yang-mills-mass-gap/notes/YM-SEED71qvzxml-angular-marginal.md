# YM-SEED71qvzxml. Angle fluctuations in a large periodic Wilson chart

## Result

Work at the coupling and on the period box of SEED71qvzxma (1)–(3). The field in this chart is \(g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\), with a pinned gauge. Write \(S_a(v)\) for the ordinary SU(2) Wilson action with face cost \(1-\operatorname{Re}U_f\), and \(\mathcal J(a,v)=\log J(a,v)\) for the **full** log volume density. Use
\[
 \begin{gathered}
 b\le N_i\le2b,\quad W=\prod_i N_i,\quad
 d=b^{-1},\quad b\asymp t^\alpha,\quad\tfrac12<\alpha<1,\\
 L=\log t,\quad\lambda=t^{-1/2},\quad\theta=d/\lambda,\quad
 r=t^{-\gamma},\qquad\alpha-\tfrac12<\gamma<\alpha/2 .
 \end{gathered}                                                    \tag{1}
\]
Take the sharp Fourier split \(v=\lambda(z+y)\) of mean-zero co-closed links. Denote by \(\mathcal A\) the angular set \(\max_i N_i|a_i|<.55\pi,\ b\,\operatorname{dist}(a,\mathcal C)<\kappa\), with \(\mathcal C\) the collinear tuples. Use the open product domains of that note, \(\|z\|_\infty<\epsilon_*\theta,\ \lambda\|y\|_\infty<d_*r\). All three chart thresholds are fixed sufficiently small constants. Define
\[
 R(a)=\log\int\exp[-t(S_a(v)-S_a(0))+\mathcal J(a,v)]\,dy\,dz .
\]

Our proposed estimate in ordinary Euclidean coordinates of the **twelve** angle parameters is
\[
 \boxed{\quad \|\partial_a^2 R(a)\|_{\rm op}\lesssim_L W r^2,\qquad
            |R(a)-R(0)|\lesssim_L b^2 r^2 .\quad}                 \tag{2}
\]
The notation \(\lesssim_L\) permits a fixed power of L. Its constants can be chosen uniformly on compact subsets of the allowed exponents. In particular the conditional angle law on the full unselected chart, of density proportional to \(\exp[-t S_a(0)+R(a)]\), satisfies
\[
      \max_{ij}|A_i A_j-A_j A_i|\ \lesssim_L\ \lambda r/b,\qquad
      A_i=e^{a_i},                                                 \tag{3}
\]
off a probability at most \(t^{-P}\) for each fixed P. The same conclusion holds except on the stated **absolute** mass inside any of the sixteen chart images under the true law. No lower bound on the probability of entering a particular image is required.

## Labels and evidence

**Conjectured**, pending independent review. Use as **Source-claims** the deterministic chart derivatives, curvature estimates and leading Gaussian cancellation cited here.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 70cfabb14 "$N" | grep -E '/YM-(R(162|326|351|358|369|373|375)-|SEED71qvzxm(a|j)-)'
~~~

The proof uses the actual product coordinates on the angle and the fluctuation in every derivative. It treats the Jacobian and action together at leading order. In particular it does not substitute the transverse Hessian in an ambient constant direction for an angular derivative of \(\log J\).

### 1. High means and conventions

Set
\[
 V=\lambda^{-2}(S_a(v)-S_a(0))-\mathcal J(a,v),\qquad
                 \Psi(a,z)=-\log\int e^{-V}\,dy .
\]
Thus \(R=\log\int e^{-\Psi}dz\). Restoring the angle factor \(\mathcal J(a,0)\) has no effect on the normalized conditional laws of SEED71qvzxma. Write \(E_H\) for expectation over the high coordinates y at fixed \(a,z\), and \(E_L\) for the probability of z proportional to \(e^{-\Psi}\) at that a. Let
\[
 m=E_H y,\quad u=y-m=A\chi,\quad w=z+m,\quad
 \zeta=\|w\|_\infty,\quad
 A=G^{1/2},\quad G=D^{-1}|_{\mathscr H},\quad \iota=\lambda+d/r .
\]
Here D is the ordinary scalar Laplacian and operators on the high space \(\mathscr H\) are extended by zero. As in SEED71qvzxma, \(d\ll r^2,\ \lambda\ll\sqrt d,\ r\ll\theta,\ \iota^2\ll d\), with strict power savings. For all z, \(\zeta\le2\epsilon_*\theta\). For fixed positive k,
\[
                 E_L\zeta^k\lesssim_L r^k .                       \tag{4}
\]
Indeed \(\|z\|_\infty\) has this bound by the centered linear tails of the low law with curvature \(cD\), inverse diagonal \(O(r^2)\) and zero means.
Also SEED71qvzxma (11) gives \(\|m\|_\infty\lesssim_L (d/r^2)(\zeta+\lambda)\), using \(\lambda\zeta+\lambda\iota+\lambda^2=O(d)\). Absorb the term involving \(\|m\|_\infty\) to prove (4).

For \(p=(h,c)\) use an ordinary low vector h and a tuple c, with \(\|h\|_2^2+|c|^2\le1\). Use subscripts p on unscaled functions \(S,\mathcal J\) for derivatives in \((v,a)\) along \((h,c/\sqrt W)\). Use \(\partial_p\) on V or \(\Psi\) for \((\partial_z,\partial_a)\) along \((h,\lambda c/\sqrt W)\), so each mark brings a factor \(\lambda\) on the unscaled function. Subscripts v after a mark denote further derivatives in ordinary link entries. In formulas for marked scores the deterministic subtraction \(S_a(0)\) does not affect variances. We abbreviate pure marks by h or c. Put
\[
      T_p=S_{pvv}(0,0),\quad T_{pq}=S_{pqvv}(0,0),\quad
      F_p=A T_p A,\quad J_p=\chi^*F_p\chi .
\]
Coordinates \((0,0)\) here and below refer to zero angular tuple and zero fluctuation. One may regard an angular c mark on the local action as a sum of bounded local coefficients with weights \(c_i/\sqrt W\) on links. Their squared sum is at most one. This interpretation does not change the order of the two exponentials in a link.

### 2. Conditional variance with an angular mark

We claim
\[
 \left|\lambda^{-2}\operatorname{Var}_H(\partial_p V)
                     -\tfrac12\operatorname{Tr}F_p^2\right|
                                   \lesssim_L d+\zeta^2 .           \tag{5}
\]
We detail the extension of SEED71qvzxma §§3,5,6 to actual angular marks. This is the step using the second integration by parts.

For a pure angle, \(T_c\) is translation invariant, with symbol bounded by \(C\rho_\ell/\sqrt W\), where \(\rho_\ell^2\) is the symbol of D at frequency \(\ell\). Indeed it is a bounded-degree trigonometric matrix with coefficients \(O(1/\sqrt W)\) and zero constant-frequency value. The latter follows by restricting all three variations to constant arrays. Any constant link configuration near identity has elementary plaquette chord of second order and action of fourth order. This gives
\[
 \|F_c\|_{\rm HS}\le C,\quad \|A F_c\|_{\rm HS}^2\le C L,
 \quad \|A T_c w\|\le C\zeta                                      \tag{6}
\]
by the normalized inverse-square and inverse-fourth sums and \(\|w\|\le\sqrt{4W}\,\zeta\). Thus SEED71qvzxma (6) and its bound on the linear term in (14) hold for \(F_p,T_p\) by addition. The derivatives \(S_{pvvv}\) have the same bounded-incidence estimates as their pure low analogs by the marked weights above. Contracting them with a standard high Gaussian covariance leaves an equivariant linear function of p on the low frequencies and the constant mode. Projecting that output to high gives zero.

Specifically, write \(\chi+U\) for the negative log score in whitened high coordinates. The derivative of U, denoted by H here, is unchanged. By (6) the estimates of SEED71qvzxma (8) hold for \(M=F_p\). So do (9)–(10) there with \(W_1=A F_p\chi\). Put \(R_1=U\cdot F_p\chi\). Then
\[
    \operatorname{sd}_H R_1\lesssim_L\iota,\qquad
        \operatorname{Var}_H J_p=2\operatorname{Tr}F_p^2+O_L(d).
                                                                    \tag{7}
\]
Indeed the two terms in its gradient are \(F_p U+H F_p\chi\). In the second, the mean of \(A S_{vvv}(0,0)[u,W_1,\cdot]\) in the Gaussian comparison is zero by translation and high projection, also for c. The true difference costs \(O_L(\iota/r)\) by the first line of SEED71qvzxma (10). The centered variance uses the two Hilbert–Schmidt estimates for the differentiated bilinear form in its §5, which apply by (6). This proves the first bound as there, with \(\lambda\iota/r\le\iota\). In the identity
\[
 \operatorname{Cov}_H(J_p,B)=E_H(F_p\chi\cdot\nabla_\chi B)
                                          -\operatorname{Cov}_H(R_1,B)
\]
take \(B=R_1\) first. The contraction uses \(\operatorname{Tr}F_p^2(I-E_H\chi\chi^*)\) and the same two local terms from H as in that proof. Their total is \(O_L(d)\) since \(\lambda\iota+\iota^2\lesssim d\). Taking \(B=J_p\) now proves (7). The negligible cutoff errors follow from the same polynomial domain and conditional tails.

For the remaining variance write, up to a constant,
\[
 \lambda^{-1}\partial_p V=J_p/2+\langle A T_p w,\chi\rangle+B,
 \quad \nabla_\chi B=(\lambda/2)A S_{pvvv}(0,0)[u,u,\cdot]+A B_1 .
\]
Here \((E_H\|B_1\|^2)^{1/2}\le C d\). For clarity, the unperturbed mixed Hessian \(S_{pv}(a,0)\) is killed by the high projection by translation. At the next order the change in cubic coefficients is \(O(d)\), and replacing x by u in the next quadratic terms costs \(O(\lambda\zeta+\lambda d)\) in second probability norm. The remaining action terms cost \(O(\lambda^2)\) by the fixed entry moments. As in SEED71qvzxma (16) the Jacobian contribution after removal of \(A\mathcal J_{pv}(0,0)=0\) costs \(O_L(\lambda(d+\lambda))=o(d)\) before the outer A. This uses the **deterministic** mixed Hessian difference in SEED71qvzxmj §3 at a random input, then the maximum moment.

Thus \(\operatorname{sd}_H B\lesssim_L\iota\) by the high variance inequality. Indeed the centered first term before its factor \(\lambda/2\) uses the Hilbert–Schmidt estimate in SEED71qvzxma §3 with coefficients from the marked weights and u. Its Gaussian mean is zero by the translation argument following (6), and its true mean costs \(O_L(d/r)\) by the local covariance estimate there. Applying the preceding covariance identity to B, the two differentiated terms cost \(O_L(\lambda\iota+d)\) by (10) of that note and the squared row sum in (6). The undifferentiated covariance costs \(O_L(\iota^2)\). The linear term in the score has standard deviation \(O(\zeta)\), and its differentiated term against \(J_p\) is zero since \(E_H\chi=0\).
Its other covariance costs \(O_L(\iota\zeta)\). These bounds prove (5), including the cross term between low and angular tests by polarization.

### 3. Matched determinant and mixed derivative

For two pure angular marks, or a pure angular and a pure low mark, set
\[
 \mathcal B(p,q)=\tfrac12\operatorname{Tr}(G T_{pq})
                   -\mathcal J_{pq}(0,0)
                   -\tfrac12\operatorname{Tr}(F_p F_q).
\]
Then
\[
             |\mathcal B(c,c)|\le C(r^2+d^2),\qquad
                          \mathcal B(c,h)=0 .                      \tag{8}
\]
The second identity follows by translation invariance, including the high cutoff. For the first identity before deleting any **nonzero** modes, \(\mathcal B(c,c)\) equals minus the normalized angle Hessian of
\[
              a\longmapsto \mathcal J(a,0)
                       -\tfrac12\log\det_{\mathscr V} S_{vv}(a,0)
\]
at zero by the trace derivative formulas. All internal lines still omit constant modes. By the collinear twist calculation in R162 (6)–(7) and R358 §3, the ordinary Hessian at zero has norm \(O(b^2)\). The weaker \(O(b^2\log b)\) estimate in R326 would also suffice in (9). In this step it suffices to use the flat determinant comparison on collinear tuples and simultaneous color rotation invariance, as in R358 §3. After the two normalizations the cost is \(O(b^2/W)\). In the first and third terms of \(\mathcal B\) each removed mode costs at most \(C/(W\rho_\ell^2)\) by (6) and the \(O(W^{-1})\) bound on the symbol of \(T_{cc}\) from bounded incidence. Their sum is \(O(r^2)\). The Jacobian retains all its columns.

In \(\partial_{pq}^2\Psi=E_H\partial_{pq}^2V-
\operatorname{Cov}_H(\partial_p V,\partial_q V)\), expand the mean term at \(v=0\) exactly as in SEED71qvzxma (18), retaining the first-order term. For both types of pair,
\[
 \partial_{pq}^2\Psi
    = \lambda S_{pqv}(a,0)[w]+\lambda^2\mathcal B(p,q)
                       +O_L(\lambda^2(d+\zeta^2)).                 \tag{9}
\]
The constant term of the action cancels in the angular pair because \(S_a(0)\) was subtracted. It vanishes in the mixed pair by translation. The second-order term uses \(E_H u_i u_j=G_{ij}+O_L(d)\), summing against an absolutely bounded list of products of two marked weights. Its changed angle coefficients cost \(O(d)\) within the factor \(\lambda^2\). The third-order term is \(O_L(\lambda^3(\zeta+\iota))\) by the third moment estimate of SEED71qvzxma (10), and the next remainder is \(O(\lambda^4)\). Since \(\lambda(\zeta+\iota)\le C d\), these costs fit. The second Jacobian derivative uses SEED71qvzxmj (1), **after** expectation. The variance uses (5).

Crucially \(S_{ccv}(a,0)[w]=0\) identically by translation and absence of a constant component in w. For the mixed derivative with \(\|h\|=1\), put \(d_h=\|D^{1/2}h\|\ge c_0 d\). Then
\[
                  |S_{chv}(a,0)[w]|\le C d_h\zeta .
\]
At zero angle use the symbol estimate of (6) on h and \(\|w\|\le2\sqrt W\,\zeta\). The angle change costs \(Cd\zeta\) by the local marked weights.

### 4. Low response and concentration of the angles

By (4), (8) and (9),
\[
 \begin{aligned}
 |E_L\partial_{cc}^2\Psi|&\lesssim_L\lambda^2r^2,\\
 \|D^{-1/2}\nabla_z\partial_c\Psi\|
    &\lesssim_L\lambda\zeta+\lambda^2(1+\zeta^2/d).
 \end{aligned}
\]
The second bound takes the supremum over h **at a fixed z**, using the uniform high estimates. Squaring and taking \(E_L\) costs \(O_L(\lambda^2r^2)\) since \(\lambda r/d\ll1\) and \(\lambda\ll r\). The low variance estimate of SEED71qvzxma therefore gives
\[
 \frac{\lambda^2}{W}
       \left|\frac{d^2}{ds^2}R(a+s c)\Big|_{s=0}\right|
    =\left|-E_L\partial_{cc}^2\Psi+
                      \operatorname{Var}_L\partial_c\Psi\right|
    \lesssim_L\lambda^2 r^2 .
\]
This proves the first estimate of (2). All integrations have fixed domains. Simultaneous color rotations force the gradient of R at zero to vanish. The segment from zero to an allowed a stays in \(\mathcal A\) by homogeneity of the cone, so ordinary Taylor integration gives the second estimate.

For the probability claim let \(B=C L^C b^2 r^2\) bound \(|R(a)-R(0)|\). The angular set has volume at most \(C b^{-12}\). The ball of radius \(c b^{-1}t^{-1/4}\) about zero lies inside and has \(t S_a(0)\le C\), by the fourth-order zero of the constant action. Thus the angle probability of \(t S_a(0)>2B+u\) is at most \(C t^3 e^{-u}\). Take \(u=(P+5)L\) and use
\[
 S_a(0)=\tfrac W2\sum_{i<j}|A_i A_j-A_j A_i|^2 .
\]
This proves (3). The true mass in a single chart is its normalized probability times the mass of its image, at most one, by injectivity. Union bounds over signs cost a fixed factor. In particular, if coverage holds outside a polynomially small probability, (3) holds in a covering representation with that additional failure cost.

For a rectangle of side lengths at most n, the purely angular comparison then costs \(O_L(n^2\lambda r/b)\) by swapping constant links. To pay a perimeter-scale bound through n of order b one may choose \(\gamma=\alpha/2-\sigma\) for a small fixed \(\sigma>0\) permitted by (1). This costs a factor \(O_L(t^\sigma)\) relative to \(\lambda\sqrt n\). This loss must be carried into the next scale.


### 5. Removing the angular loss in perimeter estimates

Here is a refinement from the independent review of §§1–4. For the moment keep r fixed as in (1). Then on the same probability convention as (3),
\[
          \max_{ij}|A_iA_j-A_jA_i|\lesssim_L
                              \lambda b^{-2}+\lambda^2 r^2 .         \tag{10}
\]
Write \(\bar a\) for a best common-axis projection. In matrix notation it is the projection of the columns \(a_i\) onto a unit top eigenvector of \(\sum_i a_i a_i^\top\), with any maximizing choice at a tie. Put \(e=a-\bar a\). The segment from \(\bar a\) to a stays in the allowed caps by convexity, with distance to the cone at most \(|e|\). Simultaneous rotations fixing the axis give \(R'(\bar a)e=0\). Thus
\[
        R(a)\le R(\bar a)+C L^C W r^2|e|^2,\qquad
                    S_a(0)\ge c W |a|^2|e|^2 .
\]
For the latter inequality, the sum of the squared cross products is the second elementary symmetric polynomial of the three matrix eigenvalues. The largest is at least \(|a|^2/3\), and the sum of the other two equals \(|e|^2\). Replacing each column by its imaginary exponential part preserves the comparison by the individual sinc factors.

On \(|a|\ge C' L^{C'}\lambda r\) the angular weight is then at most \(\exp(R_* -t S_a(0)/2)\), with \(R_*\) the supremum over the allowed collinear tuples. The angular integral is at least \(t^{-C}\exp(R_*)\). Indeed take a collinear point within one of the supremum, shrink it by the factor \(1-t^{-10}\), and integrate over an ordinary ball of radius \(t^{-14}\) about the result. This ball lies in \(\mathcal A\) for large t. On the small shift and ball the change of R is bounded by (2) and its zero gradient at the origin. The constant action vanishes at the new center and \(t S_a(0)\le C\) on the ball by its bounded local derivatives and \(W\le Ct^4\). It follows that \(t S_a(0)\le C_P L\) in the large-angle branch outside the allowed probability. On the complementary branch the elementary bound \(C|a|^2\) on the commutator suffices. These two bounds prove (10).

For any fixed \(\alpha<1\) choose \(\gamma'\ge\gamma\) with
\[
        3\alpha/4-1/4<\gamma'<\alpha/2,\qquad r'=t^{-\gamma'} .
\]
In the original fixed-angle probability, \(P_{<r'}v\) has maximum \(O_P(\lambda r'\sqrt L)\) outside a probability \(O(t^{-P})\), by the same low linear tilt bound, since it uses a subset of the low frequencies with inverse diagonal \(O((r')^2)\). Here the subscript P in the size bound denotes dependence on the chosen failure exponent. The full maximum is \(O_P(\lambda\sqrt L)\) by the high means and tails. The image is therefore in the \(r'\) chart with room at both cutoffs because \(\lambda b r'\to0\) and \(\lambda/r'\to0\) by powers.

Conversely under the \(r'\) probability the added low band \(r'\le\rho_\infty<r\) has centered conditional maximum \(O_P(\lambda r\sqrt L)\) by its high whitened variance bound for linear tilts. Its conditional mean in unscaled variables is \(o(d)\) by the strict-power estimate (11) of SEED71qvzxma at \(r'\), since the rectangular band costs at most \(C L^4\) in maximum norm by R379 §3. The full maximum bound applies as before. Hence the original cutoff domain also has probability \(1-O(t^{-P})\) in this second law. The domains use the same physical variable v, identical densities before normalization, and orthogonal decompositions with the same Jacobian. Restricting both laws to the intersection therefore changes either by \(O(t^{-P})\) in total variation and their log normalizers differ by \(O(t^{-P})\), uniformly in a. Take common small chart thresholds.

Apply (10) at \(r'\), transfer by this comparison and absorb the logarithms using the strict exponent margin. At every allowed cutoff r, including ones coarser than \(r'\),
\[
             \max_{ij}|A_iA_j-A_j A_i|
                          =o(\lambda b^{-3/2})                     \tag{11}
\]
outside any fixed polynomial failure probability. Thus on this angle event, through \(n\le 2b\), the constant background rectangle costs \(o(\lambda\sqrt n)\) uniformly. The nonconstant links still require control on the same chart.

## Checks and limits

Independent Codex reviews checked the leading matched Gaussian cancellation, the two marked score terms and their contribution after integrating the low field. The reference-width improvement in §5 uses an additional geometric comparison.

**GAP.** The result concerns the original action restricted to specified chart images. It needs a separate argument to cover the torus and to transfer local estimates to larger geometries. Neither the deterministic angular quotient alone nor a density estimate for the weighted count controls the physical absolute count.
