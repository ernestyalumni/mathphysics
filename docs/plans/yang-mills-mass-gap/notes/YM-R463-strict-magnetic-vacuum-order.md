# YM-R463. Strict magnetic vacuum ordering at a fixed Wilson mesh

Consider fundamental SU(2) Wilson theory on an indexed periodic
four-dimensional rectangle with all extents at least two. Fix three
spatial sides, let the original time period p grow, and take fixed
finite positive couplings by orientation. Let \(m\) consist of the
three spatial center-twist bits in the original time slicing, with
no electric insertion. Write \(\lambda_m\) for the top physical
transfer eigenvalue in the original time direction with these
magnetic signs. For a spatial axis i incident to a nonzero bit, let
\(m'\) delete all bits containing i and preserve the other bits.
Then
\[
                         \lambda_m<\lambda_{m'}.                 \tag{1}
\]
The argument gives a strict ordering under successive such deletions
and in particular \(\lambda_m<\lambda_0\) for every nonzero m.
This compares vacua of different magnetic backgrounds at the same
spatial regulator.

The classical non-strict partition inequality follows from center
insertions and reflection positivity. See the conventions of
de Forcrand and von Smekal, arXiv:hep-lat/0107018, §2, and the
relation discussed by Kanazawa, arXiv:0808.3442, §2. Here the
additional step is a positive lower bound on a selected odd
electric heat weight in a different slicing, uniform in the
growing original period p. The argument establishes a sufficient
bound without asserting priority.

## Rotate the time direction and remove one winding loop

Use direction i as Euclidean time for this comparison. Its period
\(\ell=L_i\) is fixed. The shared spatial magnetic background in
the rotated slicing is m'. The deleted bits become an insertion
\(R_z\) of the corresponding product of electric cut involutions.
The canonical seams give
\[
 Z_m=\operatorname{Tr}_{\rm phys}(R_z A^\ell),\qquad
 Z_{m'}=\operatorname{Tr}_{\rm phys} A^\ell,\qquad
 A=\sqrt D\,W\sqrt D,                                      \tag{2}
\]
up to one normalization common to the two partitions. This is the
usual site gauge average and seam-to-boundary change of variables
as in R107, Lemma 1. Here D is the product of normalized one-link
electric convolutions and W is the positive multiplication by
rotated spatial plaquette weights. The signs of m' are time
independent in this slicing. The convolution, W and the physical
projection commute with the electric involutions. The odd trace
is taken on the -1 eigenspace of this particular product \(R_z\).

Pick a spatial axis j in the original slicing with \(z_j=1\).
In one rotated spatial slice choose a straight closed loop
\(\gamma\) winding in j at fixed values of the other two slice
coordinates. Its length \(k=L_j\) is independent of p. Erase
from W every rotated spatial plaquette containing a link of
\(\gamma\). With F the sum of the positive couplings of the
erased faces, this gives
\[
 e^{-F} A_{\rm cut}\le A\le e^F A_{\rm cut},
 \qquad A_{\rm cut}=\sqrt D\,W_{\rm cut}\sqrt D .          \tag{3}
\]
The ordering is a quadratic form inequality for compact positive
operators. The erased set has at most 4k faces and stays bounded
as p grows. Both operators preserve the physical and electric
subspaces. The min-max principle compares the ordered eigenvalues
on each subspace, and hence the period traces, with factors
\(e^{\pm\ell F}\). This step uses eigenvalue order and does not
use operator monotonicity of the power function.

Before gauge projection, \(A_{\rm cut}=A_{\rm out}\otimes D_\gamma\)
on exterior and loop link coordinates. Let
\(Z_{\rm out}=\operatorname{Tr}_{{\rm phys,out}} A_{\rm out}^{\ell}\).
The gauge projection in this exterior trace uses all vertices,
including any shared with the erased loop. For each site gauge
variable g in the Haar projection, the exterior factor
\(\operatorname{Tr}(\Gamma_{\rm out}(g) A_{\rm out}^{\ell})\)
can be evaluated by cyclically moving the two square roots of D:
\[
 \operatorname{Tr}(\Gamma_{\rm out}(g) A_{\rm out}^{\ell})
    =\operatorname{Tr}(\Gamma_{\rm out}(g)
                  (D_{\rm out}W_{\rm cut})^{\ell}) .
\]
Cyclicity and commutation of the gauge action with each factor
justify the equality, and the expression on the right has a
positive kernel from D and W. Each loop link's separate gauge
factor is the trace of a unitary times \(D_e^\ell\), hence
has absolute value at most \(\operatorname{Tr}D_e^\ell\).
Those traces are the convergent series
\[
 K_e=\sum_{n\ge0}(n+1)^2 a_{e,n}^{\ell}.
\]
The unchanged Haar site projection therefore gives
\[
 \operatorname{Tr}_{\rm phys} A_{\rm cut}^{\ell}
      \le Z_{\rm out}\prod_{e\in\gamma} K_e.                 \tag{4}
\]

In the loop coordinates use either the constant or the
fundamental character of the oriented loop holonomy. Both are
separately invariant under every site gauge transformation at
the loop vertices. The first is electric even with D eigenvalue
one, and the second is odd with D eigenvalue
\(r_\gamma=\prod_{e\in\gamma}a_{e,1}\in(0,1)\).
Take an exterior physical eigenbasis diagonal in the electric
involution. Tensor the odd exterior states with the loop
constant and the even exterior states with the fundamental
character. The resulting orthonormal physical odd eigenvectors
of \(A_{\rm cut}\) give
\[
 \operatorname{Tr}_{\rm odd} A_{\rm cut}^{\ell}
       \ge r_\gamma^{\ell} Z_{\rm out}.                      \tag{5}
\]
Equations (3)–(5) show that the fraction of odd states in the
rotated period trace is at least
\[
 c=\min\left(\tfrac14,
      e^{-2\ell F} r_\gamma^{\ell}/\textstyle\prod_{e\in\gamma}K_e\right)>0.
                                                                  \tag{6}
\]
There is no p dependence in this constant. The strictly
positive Wilson path integral and (2) give
\(0<Z_m/Z_{m'}\le1-2c\) for every original period p. With fixed
original spatial sides the original-time Wilson transfers
have a simple top eigenvalue, since the gauge-projected kernels
are strictly positive. If their top multipliers were equal
the ratio of traces would tend to one. A strictly larger
multiplier in m would force the ratio to grow without bound.
This proves (1).

## Optional explicit finite-mesh lower bound

In the original time direction let S be the sum of one step's
positive couplings, counting one representative of each spatial
plaquette and each electric link across the step. The ratio of
the lower to upper uniform bounds on the normalized
gauge-projected symmetric Wilson kernel is \(d=e^{-2S}\).
Normalized Haar and the constant trial function give
\(\operatorname{Tr}T_{m'}/\lambda_{m'}\le d^{-1}\).
The ground-function Markov transform dominates d times the common probability measure with density
proportional to the positive ground function. Its oscillation contraction gives
\(\lambda_{m',2}/\lambda_{m'}\le1-d\). Thus any integer p
satisfying \((d^{-1}-1)(1-d)^{p-1}\le c\) gives
\[
 \log(\lambda_{m'}/\lambda_m)
             \ge -\frac{\log(1-c)}p .
\]
For these explicit bounds S and d belong to the original-time
single step. They can deteriorate extensively with the spatial
cutoff. The magnetic vacuum comparison leaves the first excited
state inside the ordinary magnetic background and the continuum
mass gap open.

Status: author derivation, pending independent source review of
axis rotation, the gauge trace in (4), the odd embedding
in (5), and scaling of the minorization.

## Cross-family review

Kimi K3.1 independently reviewed source pin `0f9a04ce`. The reader
reconstructed the common normalization, odd-sector interval and
straight-loop embedding, including the use of the same shared
site gauges in the exterior trace. It agreed with the positivity
argument through the ordinary Wilson kernel and the finite-mesh
minorization. Its verdict is scoped to the cited seam identity and
standard Wilson transfer construction. A zero-spatial-coupling
test makes the magnetic background invisible and confirms the need
for a nonzero coupling through the selected winding direction.
This review does not use the R463b two-sided thermal claim. The
independent review response has SHA-256
`17561b3ed164956daa9c0a7b40700694dcb8d01edaed0841113cd3c16f7a332e`.
