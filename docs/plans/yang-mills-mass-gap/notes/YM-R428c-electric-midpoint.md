# YM-R428c L6i. A lower bound at the electric time cut

## Statement

The smaller counts in [L6h](YM-R428c-wilson-electric-counts.md)
come from placing a projection at a different time cut.
We now address necessity there. Take
\(A=\sqrt{D_{\rm el}}V\sqrt{D_{\rm el}}\) in the same
untwisted periodic spatial system as L6d. Assume
\(\beta\ge1\), L even and at least four. Use either
its vacuum or its normalized full physical heat
density at any **even** period \(t\ge2\).
Take an m-link forest S as in
[L6a](YM-R428c-wilson-schmidt.md).
The following is a proposed estimate for the reduced
state \(\rho_S\) in the original extended link tensor product:
\[
 \|\rho_S\|\le (C\beta^{-3/2})^m,\qquad
 S_q(\rho_S)=\tfrac32 m\log\beta+O(m)\quad(1\le q\le\infty).
                                                                    \tag{1}
\]
A subspace on the block retaining probability at least
\(0<f<1\) needs \(f(\beta^{3/2}/C)^m\) states. A space
of size \((C_f\beta^{3/2})^m\) suffices. For the vacuum
this is the squared overlap criterion. In particular
the order of the L6e block estimate is unavoidable
also at the electric cut, under this definition of
block dimension.

Write \(E=3L^3\). For a common rectangular cutoff J,
if \(\log E\le a\beta\) for fixed finite a, the
least \(J+1\) retaining f has order
\(\sqrt{\beta\log E}\). The conclusion applies both
to a single insertion and to the full repeated
trace at even \(t\le E^c\), for any fixed c. The
initial constants need not be small.

The proof requires the untwisted total action moment
in [R83d](YM-R83d-uniform-plaquette-curvature.md)
and the positive convolution root described below.
No identification of the position distributions of
the two vacua by isospectrality is made.

## 1. A Wilson convolution bridge

Let \(f(g)=e^{-\beta\phi(g)}/J_\beta\) denote the
one-link Wilson density, \(\phi=1-\mathrm{Tr}/2\).
Use its symmetric probability convolution root K with
multipliers \(\sqrt{I_{n+1}(\beta)/I_1(\beta)}\).
Existence is a consequence of
[Kent's spherical infinite divisibility theorem](https://doi.org/10.1112/plms/s3-35.2.359)
and the heat-mixture roots described by
[Baringhaus and Grübel, Remark 17](https://doi.org/10.1007/s00362-023-01393-5).
On \(S^3\) the radial convolution is the central SU(2)
one. Indeed multiplying a fixed quaternion and an
independent conjugation-invariant quaternion uses just
the scalar coordinates and a uniform transverse angle
for the new scalar coordinate. The normalized zonal
characters are \(\chi_n/(n+1)\). The heat-mixture
root has nonnegative coefficients. The repo's
[K3a proof](YM-R428c-wilson-jumps.md) gives an
alternative construction.

Let \(\theta(g)\in[0,\pi]\) be angular distance to
the identity. We need
\[
 \|K\|_\infty\le C\beta^{3/2},\qquad
 \Pr_K\{\theta>s\}\le C e^{-c\beta s^2}.                        \tag{2}
\]
For the first claim shift the Fourier integral for
\(I_d(\beta)\) by imaginary angle of magnitude
\(1/\sqrt\beta\) with the decaying sign. It gives
\[
 I_d(\beta)\le e^{-d/\sqrt\beta} I_0(\beta\cosh(1/\sqrt\beta))
       \le C e^{-d/\sqrt\beta} I_0(\beta).
\]
The ratio \(I_0/I_1\) is bounded for \(\beta\ge1\)
by monotonicity of the tilted circle mean (derivative
equal to its variance). Therefore the density series
for K converges absolutely and is bounded by
\(C\sum_{d\ge1}d^2 e^{-d/(2\sqrt\beta)}\).

For the tail let X and Y be independent with law K.
Their product has law f and hence a Gaussian angular
tail by \(J_\beta\asymp\beta^{-3/2}\) and the radial
Haar density. Also
\(\mathbb E\phi(Y)=1-\sqrt{\mathbb E_f(1-\phi)}
 \le \mathbb E_f\phi\le C/\beta\).
For \(s\ge C_1/\sqrt\beta\) this gives
\(\Pr(\theta(Y)\le s/2)\ge1/2\).
On this event \(\theta(X)>s\) implies
\(\theta(XY)>s/2\). Independence proves (2).
Below that range enlarge C.

Condition on a product XY equal to g. The density of
X is then \(K(x)K(x^{-1}g)/f(g)\). Since \(f>0\),
(2) and the bound on \(J_\beta\) imply
\[
 \Pr(\theta(X)>s\mid g)
 \le C\exp(\beta\phi(g)-c\beta s^2).
\]
Reduce c if needed. Taking any \(0<\delta<1\),
the minimum of one and the right side is bounded by
that right side to power \(\delta\). Integrating the
tail gives, for \(0<h<c\delta\),
\[
 \mathbb E[e^{h\beta\theta(X)^2}\mid g]
 \le C_{\delta,h} e^{\delta\beta\phi(g)} .                       \tag{3}
\]
This small adjustable exponent is important when
many simultaneous bridges share the same slice.

## 2. Transferring local exponential moments

On the even spacetime torus, for every set B of
distinct plaquettes of arbitrary orientations,
\[
 \mathbb E e^{\alpha\beta\sum_{b\in B}\phi_b}
 \le e^{C|B|}                                                    \tag{4}
\]
for an absolute \(\alpha>0\). To verify it, use
the R83d bound \(\mathbb E e^{\beta S_0/2}\le e^{C W}\)
on total spacetime cost with \(W=tL^3\).
Apply site reflection as in L6a on spacetime unit
cubes. For one orientation and one of four transverse
parities an alternating face template is copied with
multiplicity at most four. At exponent \(1/8\)
its full product is bounded by \(e^{\beta S_0/2}\).
Each chosen face can use a distinct cube from its
class. Hölder over the 24 classes gives, for example,
\(\alpha=1/192\). When an extent is two, the two
oriented positive edges around that cycle are distinct
links. Reflection swaps the open halves, reversing the
edges and fixing the common site planes. The same
closed-block proof applies.

Write \(T=SS^*\) with \(S=\sqrt V\sqrt{D_{\rm el}}\).
For this paragraph S denotes the operator. The diagonal
of \(A^t=S^*T^{t-1}S\), with the gauge projection in
the unmarked part, has the following probability law.
Choose temporal gauge with the seam on an unmarked bond.
On the marked bond between slices U and W insert a
midpoint Y on every spatial link, splitting the Wilson
kernel into two K factors. Integrating Y recovers the
ordinary Wilson integral. Given U and W the midpoints
are independent bridges, with \(U_e^{-1}Y_e\) having
the conditional distribution in (3) at
\(g=U_e^{-1}W_e\). The costs \(\phi(g)\) are temporal
plaquette costs in this gauge. Their joint law with
the spatial face costs is the ordinary gauge-invariant
one. Thus (4) applies.

For a spatial plaquette b,
\[
 \phi(Y_b)\le C_2\left(\phi(U_b)+
       \sum_{e\in b}\theta(U_e^{-1}Y_e)^2\right)
\]
by the bi-invariant triangle inequality and equivalence
of squared angle and cost. In a set F of spatial faces
each link occurs at most four times. Apply (3) with
\(\delta\le\alpha\), then choose \(\gamma>0\) with
\(C_2\gamma\le\alpha\) and \(4C_2\gamma<c\delta\).
Conditional independence and (4) applied to F and the
at most \(4|F|\) associated temporal faces give
\[
 \mathbb E_{\rho_t^A}\exp[\gamma\beta\sum_{b\in F}\phi(Y_b)]
 \le e^{C_3|F|}.                                                \tag{5}
\]
The constants are uniform in t and L. At each fixed
L and beta, even powers converge after normalization
to the simple vacuum projection, by the common
positive spectrum and the strict positivity for T.
The bounded insertions in (5) pass to this limit.

## 3. Local dimensions and rectangular cutoffs

Return to the forest S of links. The reduced kernel
is nonnegative by its bridge representation and
invariant under a transitive action on the block
variables. Its norm equals the constant row sum,
or the expectation of the constant-function projector
on S. To use (5) in the mixed state, purify the
density by its eigenvector list. Apply the weighted
Cauchy–Schwarz estimate from L6a to this vector-valued
function, integrating the same m transverse parent
faces. This bounds the row sum by
\(e^{C_3m} J_{\gamma\beta}^m\).
Alternatively one may take the limit of these norms
to get the vacuum estimate.

For the upper dimension expand the direct single-link
moment of [L6h](YM-R428c-wilson-split-twist.md) at
\(\tau=0\). There is no boundary loss in a thermal
state or in the vacuum. Since the mean square of a
uniform weight from \(-n,-n+2,\ldots,n\) is
\(n(n+2)/3\), one gets
\[
 \mathbb E n(n+2)\le3\beta.
\]
One can use \(\cosh(2\tau j)\ge1+2\tau^2 j^2\)
before taking the limit, avoiding any assumed moment.
The shifted bound with \(r=2\tau/7\) at \(t\ge3\)
improves this to \(15\beta/7\), and \(r=\tau/4\)
at \(t=2\) gives \(9\beta/4\). The Casimir budget,
Gibbs entropy comparison and lower min-entropy
argument of L6a prove (1).

For rectangular cutoffs apply the many-cap proof
of L6b to (5), using purification as above. It gives
the same lower order for one insertion whenever
\(\log E\le a\beta\). Repeated trace retention is at
most the single-insertion fraction by L6d's Jensen
argument applied to A. For sufficiency, (3) of L6b
with \(6\beta(\cosh\tau-1)\) replaced by
\(\beta(\cosh(2\tau)-1)\) follows from the direct
column of L6h. At least a quarter of weights have
\(j\ge n/2\). Choose
\(\tau=\min(x/(8\beta),1/2)\) with \(x=J+1\);
the tail is at most \(4\exp[-c\min(x^2/\beta,x)]\).
The link union bound and trace tangent suffice at
\(x\ge C_{a,c,f}\sqrt{\beta\log E}\) for polynomial
time as stated. This argument does not extend the
fixed-beta, arbitrarily large-volume lower estimate
of L6c to A. No claim is made about general gauge-fixed
variables or arbitrary tensor factorizations.
