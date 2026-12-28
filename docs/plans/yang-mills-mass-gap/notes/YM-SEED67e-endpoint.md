# YM-SEED67e. The mixed covariance criterion at the closer spacing

## Result

Keep the two lists of SEED67d, but allow the minimum distance \(\lfloor M^{71/64}\rfloor\) of SEED67b. Keep the all-other-probe condition on the **union**, including the opposite side. Along the ordinary periodic Wilson family as \(\beta\to\infty\), assume
\[
   H=\sum_i \tau_i^2\le H_0,\qquad S=\sum_i \sigma_i^2\longrightarrow0
\]
over that union. Write \(b_i,c_j\) for the standardized threshold bits on the two sides and \(b_I,c_J\) for their square-free products. I obtain
\[
 \boxed{\displaystyle
 G(X;Y)\to0 \quad\Longleftrightarrow\quad
 \mathcal D_d^2=\sum_{\substack{I,J\ne\varnothing\\|I|+|J|\le d}}
        |\operatorname{Cov}(b_I,c_J)|^2 \ \to0
                         \quad\text{for each fixed d}.}              \tag{1}
\]
Here G is the SEED4 mean squared posterior sign. Each d is fixed before taking the cutoff limit. No quantitative version of SEED67d (2) at the smaller spacing is claimed.

The main issue is that bounded moments of every fixed order need not determine a probability law. We prove a linear growth bound for the limiting moments of the particular coordinates used in the SEED67 representation. This argument does not assert exponential tails for arbitrary polynomials of fixed degree.

## Labels

**Conjectured** pending independent review. **Source-claims** for the listed notes. The PI also supplied a direct comparison of derivative squares in the Bernoulli and Gaussian bases. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED61-conditional-moments SEED61b-tilted-response SEED65-band SEED66-parallel SEED66b-energy SEED67-product SEED67b-simultaneous SEED67d-covariances
do
    git show e53dbe456:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The actual drift at the minimum distance

Use \(M=\lfloor\beta^{1/12}\rfloor,\ L=M^2,\ s\ge L,\ T=\min(s,\lfloor\beta^{1/4}\rfloor)\), sides \(4s,8s,8s,8s\), \(R_0\le R_i\le M^{1/4}\), \(\sigma_i=R_i^4/(\beta T),\ \tau_i=R_i\sigma_i\). Take
\(\ell=\lfloor M^{71/64}\rfloor\le d_i\le s\)
with all other probes jointly measurable in the i-th raw exterior.

On the combined bits, let P be their joint law, Q the product of their two list marginals and \(\mu\) the product of all the individual bit marginals. Write \(z_i\) for the combined list of standardized bits. For either law \(\lambda=P,Q\) define
\[
              m_i=E_\lambda[z_i\mid z_{-i}],\qquad
              M_*=\left(\sum_i m_i^2\right)^{1/2}.
\]
We need both a fixed-order estimate and a bound with controlled dependence on the order. For every fixed \(p\ge2\),
\[
 \boxed{\displaystyle
        \|m_i\|_{p,\lambda}\le C p\,\tau_i+C_p\sigma_i,\qquad
          \limsup_{\beta\to\infty}\|M_*\|_{p,\lambda}
                                  \le C p\sqrt{H_0}.}             \tag{2}
\]
The constant C in front of p is independent of p. The threshold for sufficiently large coupling may depend on p.

Here are the order checks. In this paragraph suppress the probe index. By the signed relative comparison SEED66 (1) applied to the bounded standardized bit, the raw exterior predicts it by a bounded deterministic multiple of
\[
       \Gamma_d=Z_d^\ell+\mathcal C_d W^2
\]
plus an error with p-norm \(C_p\sigma\). Indeed use Cauchy with weight the sum of the conditional and marginal laws. The bit is centered and uniformly bounded, and the polynomial Gaussian variance derivative has bounded ordinary first moment. Under P project this prediction to all other bits. Under Q project to the other bits on the same side, whose joint law with the probe is unchanged. Neither projection increases the p-norm.

For the perpendicular term use SEED66 §4. At the minimum \(\ell\) the additional gate for comparison with \(Z_d^L\) contains every fixed p after taking a fixed multiplier, since \(\ell^4/(R^2 T)\) grows at least as a constant times \(M^{15/16}\). The comparison error costs \(C_p\sigma\). The leading term satisfies
\[
             \|Z_d^L\|_p\le C\tau .
\]
Here the uniform bound is on the **ordinary** square \(\delta^2\mathcal U_n\) of SEED61b, \(\delta=\beta^{-1/2}\), before applying the centered conditional expectation of norm at most two. It follows directly from the ordinary root moment \(C/\sqrt T\) of SEED61 (1) through order \(2p\le\sqrt T\) and the deterministic \(C R^5\) matrix bound. In particular this step does not move the exterior out to L.

For the parallel term, SEED65 (5) before the lower gate on \(\ell\) gives
\[
 \|W\|_{2p}\le C\frac{R^8}{\ell^6}
         \left[\frac{\ell\log(2L)}{L\sqrt T}
                                  +\frac{\sqrt{2p}}{\ell^2}\right]
                                   \le C'\sqrt p\sqrt\tau .
\]
Indeed \(2p\le\sqrt T\) eventually for each fixed p, so use the ordinary bound with the **same** fixed multiplier one throughout. The first term divided by \(\sqrt\tau\) is \(O(M^{-11/64}\log(2M))\), and \(R^{11/2}\sqrt T/(\delta\ell^8)\) is bounded by the choice of \(\ell\). Conditional Jensen on the square now costs \(C p\tau\). This proves the first inequality of (2). Minkowski yields the second after the error \(C_p\sqrt S\) vanishes. There is no limit with a growing p in this step.

### 2. Polynomial testing under the actual bit laws

For every fixed degree d and fixed moment \(p\ge2\), bit polynomials V of degree at most d satisfy
\[
            \|V\|_{p,\lambda}\le C_{p,d}\|V\|_{2,\mu}.              \tag{3}
\]
First write them as square-free polynomials, using the two values at each site. Their coefficient norm is the second norm under \(\mu\). For the chronological drift in the last-index recursion of SEED67d §1, project each \(m_i\) onto its preceding bits. Minkowski and (2) bound the Euclidean norm of the vector of projected means in every fixed outer norm uniformly along the sequence. For clarity, at order q use a predictable sum \(\sum_i z_i V_i\) with \(V_i\) the coefficient polynomial whose last index i has been removed. The centered martingale part has q-norm bounded by \(C_q\|(\sum_i|V_i|^2)^{1/2}\|_q\) as in that section, with the same Taylor proof at any fixed q. The drift costs at most a constant times \(\|(\sum_i|V_i|^2)^{1/2}\|_{2q}\) by Hölder. Stack the coefficients in a Euclidean space and iterate at most d times. This uses only finitely many fixed orders, with unrestricted \(C_{p,d}\).

In particular (3) at order two and the dual argument of SEED67d §2 show that vanishing G implies \(\mathcal D_d\to0\) for each fixed d. We prove sufficiency below.

### 3. Concentration of the derivative for one Gaussian limit coordinate

Argue by contradiction along a subsequence with \(G(X;Y)\) bounded away from zero while all the sums in (1) tend to zero. By SEED67b, after passage to a further subsequence the bit dependence is bounded away from zero. Use a free ultrafilter on this subsequence as in SEED67. All limits below use it. All calculations involve only the bits or the Gaussian copies of their standardized product coordinates.

For a unit element of \(\mathcal R_k\) of SEED67 §3 let V be its representative homogeneous multiaffine polynomial on the standardized bits. Denote the formal multilinear derivative by \(V_i=\partial_i V\), independent of \(z_i\). We need
\[
      B_V=\sum_i V_i^2,\qquad
          \|B_V-k\|_{2,\mu}\longrightarrow0,\qquad
                    \|B_V-k\|_{q,\lambda}\longrightarrow0           \tag{6}
\]
for every fixed q. The second convergence follows from the first by (3) on a fixed degree. For \(k=1\) the result is immediate. For \(k>1\) consider first the Gaussian copy. Its derivative is \(k I_{k-1}(t(i,\cdot))\) for the symmetric off-diagonal tensor t. By SEED67 (6), the nonconstant chaos terms of the sum of squares have tensors proportional, with constants depending on k, to the symmetrizations of
\[
                     t\otimes_j t,\qquad 1\le j<k .
\]
The slot i is already contracted in the sum. Each such norm tends to zero since the corresponding flattening has vanishing operator norm by SEED67 §3 and bounded Hilbert–Schmidt norm. The constant is \(k\|V\|_{2,\mu}^2\to k\), in both models.

To transfer the second moment of \(B_V\), replace one standardized variable at a time. In the vector \((V_i)_i=A+z_j B\), the summed coefficient square norm of A is bounded by \(k\|V\|_{2,\mu}^2\) and that of B equals
\(t_j=(k-1)\|V_j\|_{2,\mu}^2\), by counting the other positions of each monomial containing j. In the intermediate product laws the fourth norms of the Euclidean lengths of A and B are at most \(C_k\) and \(C_k\sqrt{t_j}\), respectively. Apply the scalar fourth norm bound of SEED67 §2 to each component and sum second norms of their squares. In expanding \(|A+z_j B|^4\), the terms of orders zero through two cancel between the two models. The remaining cost is at most \(C_k(t_j^{3/2}+t_j^2)\). This sums to a vanishing quantity by (5) of SEED67 and \(\sum t_j=O_k(1)\). Thus (6) holds, without taking an increasing-dimensional weak limit of the gradient itself.

The PI's alternative avoids the replacement step. Expand the derivative square in products of \(1,x,x^2-1\) at each coordinate before specializing the input. These are sufficient because every derivative is multiaffine. For independent standard Gaussians they are orthogonal, with squared norms at least one. For a standardized bit, \(z_i^2-1=\kappa_i z_i\) with uniformly bounded \(\kappa_i\). Nonconstant terms either vanish or keep exactly their support. Each resulting monomial collects at most \(2^{2k}\) patterns with bounded factors for fixed k. Cauchy and product orthogonality thus bound the centered bit second norm by a constant depending on k times the centered Gaussian second norm.

### 4. Exponential integrability in the limiting directions

For each even integer \(p\ge2\) put \(x_p=\lim\|V\|_{p,\lambda}\), finite by (3). I claim
\[
                          x_p\le C_{H_0} p                           \tag{7}
\]
for unit elements as above. In particular the constants of (3), which can be large at high order, will not appear in (7).

Euler's homogeneous identity gives
\[
 k E_\lambda V^p
    = E_\lambda\sum_i m_i V_i V^{p-1}
      + E_\lambda\sum_i(z_i-m_i)V_i V^{p-1}.
\]
The first term has absolute value at most
\(\|M_*\|_{2p,\lambda}\|\sqrt{B_V}\|_{2p,\lambda}
                 \|V\|_{p,\lambda}^{p-1}\).
In the second term subtract \((V-z_i V_i)^{p-1}\) from \(V^{p-1}\) for each i. This is exact because the subtracted power and \(V_i\) depend only on the other bits. For \(C_0\) a uniform upper bound on \(|z_i|\), the absolute cost is at most
\[
       2 C_0^2(p-1)
          E_\lambda\left[B_V(|V|+C_0\sqrt{B_V})^{p-2}\right].
\]
Use Hölder with exponents \(p/2,p/(p-2)\) and the triangle inequality, with the second power absent at \(p=2\). By (2) and (6) we obtain
\[
 k x_p^p
 \le C p\sqrt{H_0}\sqrt k\,x_p^{p-1}
       +C p k\,(x_p+C_0\sqrt k)^{p-2}.
\]
For a bound uniform in k one can use \(\max_i |V_i|\) instead of \(\sqrt{B_V}\) **inside the parentheses** before passing to the limit. In fact
\[
 E_\lambda\max_i |V_i|^4\le C_k\sum_i\|V_i\|_{2,\mu}^4\to0
\]
by (3), vanishing maximum slice and bounded total. It tends to zero in each fixed \(L^p\) by interpolation with \(\sqrt{B_V}\) in a larger fixed norm. Thus the last parentheses can be replaced by \(x_p\), retaining power zero as one. If \(x_p>0\), divide by \(k x_p^{p-2}\) to get
\(x_p^2\le C p\sqrt{H_0/k}\,x_p+C p\),
which proves (7). Zero causes no difficulty.

### 5. Why matching bit moments now suffices

Write \(f=\sqrt{dP/d\mu}\), \(g=\sqrt{dQ/d\mu}\) on the finite bit products. Both satisfy SEED67 (2). Indeed, each coordinate is binary and the local affine space is full. Its conditional density relative to the bit marginal is exactly \(1+m_i z_i\), since the mean and normalization determine a two-point law. The cost of the root off constants is at most \(E_\lambda m_i^2\) by using 1 for the local conditional square root as in SEED67b §1, with \(|\sqrt l-1|\le|l-1|\). The sum is bounded and maximum tends to zero by (2) at fixed order and the scales of SEED67b.

Use §§1–5 of SEED67 up to its equation (9), on a single copy of the standardized product bits. There is no observation channel at this step. To detail the conclusion, both roots admit second-norm approximations of vanishing error as the degree increases, by (4) there. Each fixed-degree approximation together with any finite list of the chosen orthonormal \(\mathcal R_k\) coordinates converges under \(\mu\) to functions of the same countable Gaussian family Z and its corresponding entries. The multiaffine replacement, tensor products and joint Gaussian diagram argument of that note apply unchanged. Write F and G' for the limiting root functions in \(L^2(Z)\). Then
\[
             \lim 2\,{\rm TV}(P,Q)=E|F^2-(G')^2|.                 \tag{8}
\]
Against any bounded continuous test of finitely many selected coordinates, the laws P and Q converge on these coordinates to the laws weighted by \(F^2\) and \((G')^2\). Indeed replace each square root by its degree truncation before using weak convergence, at first-norm cost bounded by twice the second-norm approximation error. This also shows both weights integrate to one.

For each finite list, convergence of its polynomial moments under both laws follows from uniform integrability by (3). The moments agree in the two limits. To see this, any fixed monomial in the selected coordinates is a polynomial W of the bits of some fixed degree d. Reduce it to square-free form and note that \(\|W\|_{2,\mu}\) is bounded by the product fourth norm estimate iterated to higher fixed moments, or by (3) with zero drift for \(\mu\). Then
\[
       |E_P W-E_Q W|\le \mathcal D_d\,\|W\|_{2,\mu}\longrightarrow0.
\]
Pure-side entries cancel exactly. By (7), each coordinate has a finite exponential moment of its absolute value at a positive argument under both limiting weights. Indeed the p-th norms grow at most linearly, and \(p!\ge(p/e)^p\). Hölder gives joint exponential integrability near the origin for each finite list. Its polynomial moments therefore determine its law, by the convergent moment generating function near zero. This uses exponential integrability of the generating **coordinates** only, even for polynomial tests of high degree.

The two weights agree on all finite cylinders, hence agree almost surely on the Gaussian space they generate. By (8), \({\rm TV}(P,Q)\to0\) along the ultrafilter, contradicting the fixed bit dependence by SEED67b (5). This proves (1).

## Not done / not checked

**GAP:** The argument requires the complete covariance sums at every fixed degree and gives no estimate of them in the Wilson family. The H and S conditions still restrict how many probes fit. The joint raw exterior requirement, overlapping probes and all remaining interface directions still matter. The sequence takes the issued cutoff first, with p and d fixed in their respective estimates, and preserves the later outer returns. No continuum gap conclusion follows.

## Resume here

Try to bound the low-degree covariance sums on a fixed fitted geometry by exploiting the locations of their supports. The product reference used for the argument does not replace the actual joint marginal in a covariance.
