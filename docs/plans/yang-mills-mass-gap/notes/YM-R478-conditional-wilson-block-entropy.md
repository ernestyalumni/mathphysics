# YM-R478. Conditional Wilson block entropy without a label-count defect

Use the actual fixed-boundary Wilson block law \(\mu_y\) of R475.
Let \(p_y\) be the conditional probability of a plaquette angle
above \(r\) somewhere in the closed block. Fix a finite likelihood
family \(h_i\ge0\), \(\pi_i>0\), with \(\sum_i\pi_i h_i=1\)
pointwise. The individual conditional means need not be one.
The functions are smooth and physical for the interior gauge.

If \(b^{7/2}r\) is sufficiently small, choose
\(\theta=C_db^3/\beta\) with a large enough constant.
Then the proposed bound is
\[
 \sum_i\pi_i\operatorname{Ent}_{\mu_y}h_i
 \le \theta\sum_i\pi_i\int |d\sqrt{h_i}|^2d\mu_y
  +C_d p_y b^d
       [1+\beta+\theta\beta^2+\log^+(1/\theta)+\theta/r^2].    \tag{1}
\]
The chord gradients and entropy conventions are the same as
in R475 and R231. No bound on the number of likelihoods or
their individual supremum norms enters.

## A global defective inequality on the chord product

Write the conditional law on the compact product as
\(d\nu=e^{-V}dg/Z\), with \(dg\) product probability Haar.
Here \(\operatorname{osc}V\le C_d\beta b^d\) and
\(\|\nabla V\|_\infty^2\le C_d\beta^2 b^d\), by bounded
face incidence. These estimates hold for every fixed exterior.

The Haar heat kernel on SU(2) has supremum at time \(t\)
bounded by \(C(1+t^{-3/2})\). This follows from the
eigenvalue multiplicities and a sum against the Gaussian
of the spectral degree. On a product of \(N=O(b^d)\)
chords its bound is \(K_t=[C(1+t^{-3/2})]^N\).
The elementary heat inequality is
\[
 \operatorname{Ent}_{dg}f^2
      \le t\int|df|^2dg+\log K_t\int f^2dg .
\]
For a bounded positive density \(v\) of mean one, the
\(L^2\)-to-\(L^\infty\) bound on half heat gives
\(\|M_{\sqrt{v/K_t}}P_{t/2}\|\le1\).
Multiplying by its adjoint then gives
\(P_t\preceq M_{K_t/v}\). Operator monotonicity of
the logarithm and its quadratic expectation in \(f\)
with \(v=f^2/\int f^2\) prove the inequality.
Regularization handles zeros and the lower spectral
endpoint. This is the full-product case of the operator
argument in R271.

Apply the Haar inequality at \(t=\theta/2\) to
\(f e^{-V/2}/\sqrt Z\). Differentiating the density square
root and using \(|a+b|^2\le2|a|^2+2|b|^2\) gives
\[
 \operatorname{Ent}_{\nu}f^2
 \le \theta\int|df|^2d\nu +
  C_db^d[1+\beta+\theta\beta^2+\log^+(1/\theta)]
                                      \int f^2d\nu .        \tag{2}
\]
The additional entropy term in the change of measure is
\(\int f^2(V+\log Z)d\nu\), bounded above by the
oscillation of \(V\) times its mass. No exponential
density-comparison factor is needed.

## Localize the entropy for the entire ensemble

For \(p_y\le1/2\), choose the radii and affine face
constraints of R475 with slack between a good configuration
and the boundary of the convex chart \(\mathcal C_y\).
The lower bound on the negative-log-density Hessian gives
an ordinary log-Sobolev inequality on that chart with
coefficient at most \(\theta\), using the Bakry–Émery
criterion for a convex domain. Round-metric and log-chord
coordinate derivatives have uniformly bounded distortion
on the chart.

Choose real smooth \(w_0,w_1\) with \(w_0^2+w_1^2=1\),
with \(w_0\) supported inside the chart and \(w_1=0\)
on every good configuration. The cutoff can be constructed
by summing nonnegative smooth tests on the scaled link
radii and scaled affine face logarithms. Each test is zero
with slack on the good set. A violated outer constraint
makes its test one. Map the sum through an angle cutoff
from zero to \(\pi/2\), and take its cosine and sine.
Extend the link-log inputs with a smooth cutoff inside
the exponential chart. Bounded plaquette incidence gives
\(\sum_j|dw_j|^2\le C_db^d/r^2\), and these gradients
vanish on the good set. The fixed exterior coordinates
have zero derivatives in this estimate.

For any \(h\) of finite mass,
\[
       \operatorname{Ent}_{\mu_y}h
           \le\sum_{j=0}^1\operatorname{Ent}_{\mu_y}(w_j^2h).
\]
After subtracting the total mass times its log, this
inequality is concavity of the binary entropy of the two
weights, averaged under the normalized law \(h\,d\mu_y\).
Use the chart log-Sobolev bound for the \(j=0\) term.
Converting back from the normalized chart adds
\(\log(1/\mu_y(\mathcal C_y))\int w_0^2h\,d\mu_y\).
Use the global defective inequality (2) for \(j=1\).

After averaging over labels, the bad mass is
\(\int w_1^2d\mu_y\le p_y\). The good normalizer term
is at most \(2p_y\). The energy localization identity
adds \(\int\sum_j|dw_j|^2d\mu_y\) to the original
ensemble energy. The cross terms cancel because
\(\sum_jw_jdw_j=0\), and the remaining cutoff term
uses \(\sum_i\pi_i h_i=1\). Its product with
\(\theta\) is at most \(C_d\theta b^dp_y/r^2\).
These estimates prove (1) for \(p_y\le1/2\).
For other exteriors apply (2) to the whole ensemble
and use \(1\le2p_y\). Approximation handles zero
likelihoods in the energy form.

## Coarse-channel interpretation

R473 controls the averaged defect in (1) by a polynomial
in \(b,\beta,r^{-1}\) times \(e^{-c\beta r^2}\).
In particular it tends to zero on the R475 mesoscopic
scale. For a tiling with fixed skeleton, the block
interiors are conditionally independent. Entropy
tensorization and the pointwise mean condition give
(1) on their product with the defects summed over blocks.
This is the conditional entropy term of the R231
decomposition with skeleton as the observation. The
observed information on the skeleton is a separate
quantity. Summing over a full physical torus can introduce
a growing number of blocks. A small per-block defect does
not establish the whole-volume budget at logarithmic
bare coupling.

**Status.** Author proof with the compact-group heat inequality
from the method of R271 and the chart from R475. A separate
model-family proof review is still needed. This is an entropy
statement about conditional ultraviolet fluctuations, without
an infrared gap or a continuum Wilson estimate.
