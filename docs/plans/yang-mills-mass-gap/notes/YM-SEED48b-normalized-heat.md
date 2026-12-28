# YM-SEED48b. Retain the true middle inner product and the signed heat direction

## Result

On a fresh pair of squares, project both predictors orthogonally in the **true** noisy middle law. The absolute error of the product integral is at most \(800\beta^{3/2}\delta\), with both mixed errors zero. Alternatively the signed correction of SEED48 costs \(4\delta\) without a density cap. Either comparison tests the whole signed heat bracket at positive time with only logarithmically many additional times per node for prescribed total error.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED6, SEED44–48. An author-side reader supplied the sharper conditional affinity calculation used for the Gram estimate and checked the interpolation constants. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED6-signed SEED44-reveals SEED45-separator SEED46-heat-tail SEED47-intermediate SEED48-wilson-projection
do
    git show 1ba96f08d:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A true conditional Gram matrix

Use the Wilson geometry, coupling, chord cutoff M and law (1) of SEED48. At each fixed pair of actual histories H,K let W,V be the next square coordinates of SEED44. Let \(p,p^*,a,a^*,b,b^*\) be as in SEED48 §4 with outcomes W,V. Take their densities in the square arguments relative to probability Haar. The middle reading may use any time \(u\ge0\).

Both fresh links have anchor distance at least two in the maximum norm from the middle anchors, also across the periodic boundary. Neither shares a plaquette with a middle link or with the opposite fresh link. Fix all links except those two links and the middle cotree links. The conditional law on the three groups factors under Wilson. In particular \(\psi_o\) of SEED48 (1) does not depend on those two fresh links. Normalizing the projection preserves this factorization and the same two fresh-link densities. The square coordinates are Haar isometries under the prefixes. Neither prefix observes the next link.

Write \(\rho\) for the W density with those other links fixed. It has bound \(D=400\beta^{3/2}\) by SEED6 §6, since each conditional exponent is linear with coefficient of length at most \(6\beta\). It is the same function in both experiments. The predictors a and \(a^*\) are averages of \(\rho\) over the two posteriors of the fixed links given the same middle reading. The reading includes only Z and its noise. In \(L^2(dw)\) the possible \(\rho\)'s have squared diameter at most \(2D\) by nonnegativity and normalization.

The integral against p of squared TV between those posteriors is at most \(\delta\) by SEED48 (4)–(5) applied with the fixed links as outcome. Mixing the same vectors changes the mean by at most their diameter times TV, by separating the common part. Thus
\[
   \int p(z)\|a_z-a_z^*\|_{L^2(dw)}^2\,dz\le2D\delta               \tag{1}
\]
and likewise for b.

At these pins and time let \(\mathcal P\) project in \(L^2(p)\) onto the ratios of SEED48 §5 with common denominator \(p^*\), numerator of total degree at most \(2M\) in tree-framed chords, restricted to square-integrable ratios. This space contains 1, and contains \(a^*(w,\cdot),b^*(v,\cdot)\) for almost every w,v. Apply the numerator argument there at fixed square density, or test against all bounded functions and use the density cap and separability. Write
\[
  C_u^{\rm G}(w,v)=\langle\mathcal P a(w,\cdot),\mathcal P b(v,\cdot)\rangle_p .
\]
Both marginals are unchanged. Since the same orthogonal projection acts on both sides,
\[
 \begin{split}
   (R_u-C_u^{\rm G})(w,v)&=
        \langle(I-\mathcal P)a(w,\cdot),(I-\mathcal P)b(v,\cdot)\rangle_p,\\
   \|R_u-C_u^{\rm G}\|_1&\le 2D\delta .                            \tag{2}
 \end{split}
\]
Use (1), optimality and Cauchy–Schwarz in the three variables. This rank is at most \(r_M\) of SEED48 (7). In an orthonormal basis beginning with 1 the constant term is exactly \(\mathsf Q\), the product of the fresh marginals conditional on **both** prefixes. All other coefficients are centered correlations under the true law. For the positive times below \(p^*>0\), so a fixed polynomial basis divided by \(p^*\) and its positive Gram matrix give measurable projections at every history.

### 2. Full integrated comparison

Let \(E_u\) denote either \(C_u^{\rm G}\) or the signed comparison \(C_u\) of SEED48 (6), and use the respective error \(e=2D\delta\) or \(4\delta\). Both kernels may be signed. Keep the original N position pairs, \(\Sigma=\sum_{j,k}E_{H,K}\), \(L,Z_2,\lambda=2/25\) and \(T_\theta=L-\lambda\theta Z_2\) of SEED46–47. The tests and the joint prefix law are fixed throughout. In particular \(|T_\theta|\le9/2\) for \(0\le\theta\le1\).

For the integrated expression alone there is a direct comparison on \([\tau,U]\). Using \(h=\theta(\tau),\omega=\theta(U)\) in SEED47 (2),
\[
     \left|J_{\tau,U}-\Sigma[E_\tau T_h-E_U T_\omega]\right|
                                                    \le9Ne.        \tag{3}
\]
Indeed the exact antiderivative of the allocated integrand is \(-\Sigma R_u T_{\theta(u)}\). This includes the change in the quadratic term. The error in (3) is per array, whereas SEED48 (8)–(9) need no array multiplier for the full unheated prediction.

### 3. Test the complete polarized derivative locally

For an individual positive time u put
\[
  d\ge2\text{ even},\quad k=d+1,\qquad
  H_k=24\mathrm e(\sqrt{mk}+k),\qquad b_u=u/(4H_k),
\]
where m counts all middle links, including the tree. Interpolate the \(d+1\) values \(E_{u+b_u x}\) at \(x=0,\ \pm\sin(j\pi/d),\ 1\le j\le d/2\) by a polynomial of degree at most d in x. Call its second derivative at zero divided by \(b_u^2\) the signed measure \(D_u\). Each time uses its own conditional derivative-free comparison from §2. Then
\[
       u^2\|\ddot R_u-D_u\|_1
                     \le16d^2 H_k^2(e+3^{-k}).                     \tag{4}
\]
In fact the order-k Taylor remainder after degree d for the **true** \(R_{u+b_u x}\) is bounded in total absolute mass by
\[
       [b_u H_k/(u-b_u)]^k\le3^{-k}
\]
from SEED47 (9). Its Taylor polynomial has second derivative \(b_u^2\ddot R_u\) at zero. Thus only nodal errors of size \(e+3^{-k}\) enter.

For completeness, the absolute sum of interpolation weights for this second derivative in x is \(d^2\). Average the opposite nodes and put \(y=x^2,\ r=d/2\). On the nodes \(y_j=\sin^2(j\pi/d)\) in increasing order, the derivative at zero of the first Lagrange basis polynomial is negative. For \(j\ge1\) the sign is \((-1)^{j-1}\), by counting negative factors in the product formula. Thus the derivative attains its absolute weight sum on the alternating values of the Chebyshev polynomial \(T_r(2y-1)\), up to a common sign. Its derivative magnitude at zero is \(2r^2\), by \(T_r(\cos t)=\cos(rt)\). The second derivative in x multiplies by two, proving the claim. This also bounds the operator for measure-valued errors by the triangle inequality.

In (4) the target is the original second derivative, including all three terms of the polarized bracket and the fully normalized middle denominator. No differentiability of the approximate Gram basis or of the signed correction is needed. All times are positive, including the additional evaluations just outside the integration interval if a stencil crosses its boundary.

### 4. Total error at the signed nodes

Take the time nodes \(u_i,w_i\) of SEED47 §4, with its quadrature error \(\eta\) and \(J=\lceil\log_2(U/\tau)\rceil\). Use
\[
         \widetilde{\mathcal A}
                  =\sum_i w_i (u_i-\tau)\Sigma D_{u_i} T_h .
\]
On each dyadic interval starting at b the weights are positive, sum to at most b, and \((u_i-\tau)/u_i^2\le 1/b\). Therefore
\[
 \left|\int_\tau^U(u-\tau)A(u)\,du-\widetilde{\mathcal A}\right|
             \le\eta+72NJ d^2 H_k^2(e+3^{-k}).                     \tag{5}
\]
For instance choose k odd with \(144 NJ d^2 H_k^2\,3^{-k}\le\eta\), and choose \(\delta=3^{-k}/4\) for the signed correction or \(\delta=3^{-k}/(2D)\) for the orthogonal version. Then replace \(\mathcal A+\eta\) in SEED47 (12) by \(\widetilde{\mathcal A}+2\eta\) as a sufficient test. One can take \(k=O(\log(2NJm/\eta))\), paying that many evaluations per time node. The total chord cutoff in SEED48 is then \(O(\sqrt\beta(c+\log(2NJm\beta/\eta)))\). The first-mask input left over is the signed value of this finite comparison under the **same** true prefixes and tests. The direct estimate (3) is a separate option if localization in u is unnecessary.

## Not done / not checked

**GAP:** This bounds approximation errors and leaves the magnitude of the retained signal open. The dimension estimate in SEED48 may be exponential, and the integrations to obtain the coefficients are still Wilson integrals. The additional times are analytic comparison points. No acquisition, subsequent-mask estimate, or gap inference is made. At physical width use the same issued couplings, cutoff first at fixed outer index and then the prescribed outer return.

## Resume here

For the true Gram version, bound the paired coefficient sum on the centered part of the retained space. The coefficients carry the transport from each end to the same middle observable. A small discarded part alone gives no bound on that product.
