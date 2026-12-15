# YM-R496. A sampled-path obstruction in the Gaussian Maxwell control

A stochastic coarse observation can be exactly normalized
and have the same linearized mean as deterministic path
averaging. In four-dimensional lattice Maxwell theory the
two observations can nevertheless have sharply different
holonomy expectations. The distinction persists when
the sampled path is followed by independent heat-kernel noise.

Use the real Gaussian coexact link field on the periodic fine
torus of side \(N\ge 4L\), with gradients and constant modes
removed. Its covariance is \(G/\beta\), where \(G\) is the
inverse scalar lattice Laplacian on the coexact sector.
Let \(j_r\) be the oriented current of a positive-axis
square loop of side \(L\) in the 01 plane translated to
transverse position \(r\) in an \(L\) by \(L\) square in
directions 2 and 3. Its divergence and displacement sums
are zero. Different translated loops have disjoint edges.

## Deterministic average

For \(J=L^{-2}\sum_r j_r\), denote its angle variance by
\(v_{\rm av}\). Write \(S_L(p)=\sum_{j=0}^{L-1}e^{ijp}\)
and \(\kappa(p)=4\sum_\mu \sin^2(p_\mu/2)\).
The direction-zero contribution to \(\beta v_{\rm av}\)
is the normalized full-grid sum of
\[
 \frac{|S_L(p_0)|^2\,|1-e^{iLp_1}|^2}{\kappa(p)}
       \frac{|S_L(p_2)S_L(p_3)|^2}{L^4}.
\]
It is at most one. Replace the denominator by
\(4\sin^2(p_1/2)\), using the removable numerator bound
at zero, and apply Parseval separately in all four
coordinates. The factors are \(L,L,1/L,1/L\).
The direction-one part gives the same bound. Thus
\(v_{\rm av}\le2/\beta\), uniformly in \(L,N\).
The expected averaged holonomy is at least \(e^{-1/\beta}\).

## Random path with the same mean

For any single translated loop, coexactness makes the
covariance lower bound \(G\ge (4d)^{-1}I\) applicable.
Its squared current norm is \(4L\), so its angle variance
is at least \(L/(d\beta)\). For \(K\) sampled paths, take
their arithmetic mean as a real angular variable before
exponentiation. For each realization, the squared norm
of the averaged current is \(4L\sum_r n_r^2/K^2\), where
\(n_r\) counts this transverse translate, and is at least
\(4L/K\). Therefore
\[
 0\le {\mathbb E}\,e^{i\langle J_K,A\rangle}
     \le e^{-L/(2dK\beta)}.
\]
This bound is valid for arbitrary dependence among the
samples when the sampling law is independent of the
Gaussian field. Independent symmetric heat-kernel noise
can only reduce the first-character expectation.

For uniform independent sample positions the expected
conditional variance is exactly
\[
 {\mathbb E}\operatorname{Var}(\langle J_K,A\rangle
                              \mid J_K)
      = K^{-1} v_{\rm line}+(1-K^{-1})v_{\rm av},
\]
where \(v_{\rm line}\) is the common one-loop variance.
In \(d=4\), \(v_{\rm line}\le C L/\beta\): in the
direction-zero Fourier contribution retain the 1D
Parseval sum in \(p_0\), bound the loop difference by
four, and use the bounded normalized three-dimensional
sum of the inverse transverse \(\kappa\) away from zero.
The missing transverse zero has zero numerator. The
three-dimensional bound follows by radial shell counting
near zero. Jensen then gives a matching scale for a
lower bound on the annealed expectation.

In particular, when \(\beta\to\infty\) but
\(L/(K\beta)\to\infty\), the averaged holonomy tends to
one and this sampled holonomy tends to zero, even
though the uniform random current has the deterministic
average as its first moment. If \(L/(K\beta)\to0\) for
independent samples, the first character instead tends
to one. This is a constraint on replacing transverse
averaging by a fixed number of random thin paths in a
linearized, exactly normalized coarse channel. It
concerns a solely Gaussian gauge model and invokes no
non-Abelian group mean or nonlinear Wilson transfer.
