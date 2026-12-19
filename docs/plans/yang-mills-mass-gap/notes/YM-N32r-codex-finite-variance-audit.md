# YM-N32r. Finite graph audit and a directed SU(2) trial contraction

## Verdict and scope

REVIEW accept, scoped Codex paper audit of N32d at
b3a224a5d93759e97e1e0793a39770939e39dec2 and N32b at
083fa68b7. The component counts used by N32d are the
pinned exact records of two independently written
reducers in N32cr; I checked both records at the pin.
This is an additional review in the same model family
as the analytic author. It does not substitute for
another model family's end-to-end paper review.
No calculation program or GPU was run.

The finite discrete low-temperature exponent and weak
defect power are correct for the outgoing-link vertex
updates of the specified open Z2 unit four-cube, given
those exact component counts. The conditional
reciprocal expansion of N32b has the stated positive
matrix inequalities. The last three sections give
a concrete way to extend the trial-space calculation
to finite SU(2), including a sharper uniform
conditional-partition bound and pointwise positive
polynomial enclosures. These are proposed analytic
design inputs, not measured results.

## 1. N32d conductance and geometric path

The conditional resampling probability from \(x\) to
\(y\) in a coset \(C\) of an update is exactly
\(r^{d(y)}/\sum_{z\in C}r^{d(z)}\). Multiplying by
\(r^{d(x)}/Z\) gives the symmetric conductance printed
in Section 1 of N32d. An undirected edge contribution
is counted once in the Dirichlet form
\((1/2)\sum_{x,y}c(x,y)(f(x)-f(y))^2\) for each
update. One may choose one such update occurrence
for an edge repeated in several cosets.

If \(z_C\) has minimum defect in its coset,
\(\sum_{z\in C}r^{d(z)}\le m r^{d(z_C)}\).
Thus a star edge \(x,z_C\) has conductance at
least \(r^{d(x)}/(mZ)\). Replacing an original
coset edge by its two star legs never increases
the maximum endpoint defect. Hence \(H_x\) in
the full graph equals that in the star graph.
A simple path uses at most \(N-1\) edges, each
of height at most \(H_x\), and its weighted ratio
\(\pi(x)/c\le m r^{d(x)-H_x}\le m r^{-\Gamma}\).
The path Cauchy--Schwarz inequality contributes
a factor \(N\), and summing the at most \(N\)
starting states yields the advertised
\(mN^2r^{-\Gamma}\) inverse gap bound.

For the minimum-height cut, a crossing edge
has at least one endpoint at defect \(H_x\)
or higher. Its denominator is at least the
weight \(r^{d_{\min}}\) of its coset minimum,
so \(c\le r^{\max(d(a),d(b))}/Z\le r^{H_x}/Z\).
At most \(BNm\) directed transitions can cross
the cut. The ratio of their flow to
\(\pi(S)\pi(S^c)\) is at most \(BNm Z r^{\Gamma}\),
and \(Z\le N\). Thus the upper constant
\(BN^2m\) is valid. The variance comparison
with a fixed value at the vacuum is valid
regardless of its probability. Omitting
states at defect \(\ge D\) in that comparison
costs at most \(Nr^D\operatorname{osc}(f)^2\)
since \(Z\ge1\), and the retained states
can still use paths in the full graph.
This proves the claimed weak bound with
no implicit restriction on the energies
along those paths.

For the six uniform-face fields in Section 2,
each chosen negative i-link at \(v_j=1\)
belongs to just one ij plaquette, giving
four negative ij faces for the full
spectator square. For an outgoing vertex
update of \(s\) links, each link is incident
to three faces on the unit four-cube, and
each pair of distinct outgoing links shares
exactly the one face based at that vertex.
There are no triple intersections. Therefore
the number of flipped face bits is
\(3s-2\binom{s}{2}=s(4-s)\).
Among the flipped bits at most one is an
ij face: if both i,j links are selected
they share that face, flipping it twice.
Thus for \(s=1,2,3\) the defect strictly
increases, at least by \(s(4-s)-2\ge1\).
Four outgoing links occur only at the
all-zero vertex and their simultaneous
toggle is exactly a gauge transformation.

In the spectator square, the subset \(A\)
of remaining negative i-links contributes
\(|A|\) ij faces and just one negative
spectator face for each edge of the square
crossing \(A,A^c\); other faces are positive.
Removing one vertex, then a neighboring
vertex, leaves an adjacent pair, then a
singleton, then empty. The five defect
values are exactly \(4,5,4,3,0\), with all
steps legal single-link toggles. The
minimum escape height is consequently 5.

I read both exact JSON summaries under
ledger/evidence/YM-N32/zero-primary-{2,3,4}.json
and zero-opus-{2,3,4}.json at the pinned
commit. They agree on every numerical
field, including:
* dimension 2: two components and one closed vacuum;
* dimension 3: five components and one closed vacuum;
* dimension 4: 69,219 components, 131,062 downhill
  states, one closed vacuum and six closed singletons
  of defect four.

The equality-component argument now works exactly as
in N32d. From a nonclosed component, equality moves
can reach a downhill state, followed by a strict
defect decrease. The positive integer defect
can decrease only finitely often. Every terminal
component is in the recorded list, and the only
extra height needed is one above defect four.
Hence the worst barrier exponent is one in
dimension four, zero in the other two dimensions.
For the four-dimensional traps their singleton
indicator has variance of order \(r^4\) and
Dirichlet energy of order at most \(r^5\).
With a fixed uniform weak constant and the finite
number of block oscillation charges, a defect
\(o(r^4)\) cannot dominate this witness.

This check uses the numerical component result as
a finite exact input. I did not rerun its reducers,
and the two JSON reports are not expected to have
identical bytes since their field order differs.

## 2. N32b conditional replica bounds

Let \(A(z)=\int W(x,z)\,dx\) with \(0<W\le1\).
The conditional law has density \(W/A\) and
the exterior marginal \(R A/Z\). Thus the
two independent conditioned copies in the
conditional variance leave exactly one
reciprocal \(1/A\) after integrating the
exterior. For
\(R_m(A)=\sum_{j=0}^{m}(1-A)^j\),
\[
                  AR_m(A)=1-(1-A)^{m+1}.
\]
Replacing the reciprocal gives the exact
identity \(D-D_m=\mathbb E[(1-A)^{m+1}
\operatorname{Var}(f\mid z)]\), with
monotone scalar and polarized Loewner bounds.
The first-rejection identity
\[
        1-\prod_{i=1}^K w_i
          =\sum_{i=1}^K(1-w_i)\prod_{h<i}w_h
\]
is pointwise correct, telescoping successive
products. It provides a nonnegative factor
in the original group-variable integrand.
It does not make every coefficient in a
signed representation basis nonnegative.
Tensor coefficient truncation and arithmetic
still need directed enclosures.

The averaged error split at \(A<\eta\) follows
from \(\operatorname{Var}(f\mid z)
\le\operatorname{osc}_x(f)^2/4\).
The exact alternative prefactor is obtained
by maximizing \(u(1-u)^{m+1}\) over \(0\le u\le1\);
its maximum at \(u=1/(m+2)\) is the printed
\((m+1)^{m+1}/(m+2)^{m+2}\).
For a feature vector, the corresponding
matrix conditional variance is half of the
two-copy feature-difference outer product.
If its squared norm is bounded by \(B_v(z)\),
then the matrix remainder is bounded in
operator order by the printed scalar
\(\tfrac12\mathbb E[(1-A)^{m+1}B_v]\).
The normalized Ritz minimum is only an
upper bound on the full generator gap.

## 3. Small SU(2) geometry and sharper partition bound

Consider the ordinary open four-dimensional unit
cube and its outgoing-link vertex updates, as in
N32. An optional second geometry joins two such
cubes along one spatial three-face. The first
has 16 sites, 32 links and 24 plaquettes; the
second has 24 sites, 52 links and 42 plaquettes.
The second follows by taking axis lengths
2,1,1,1 in cells. The update at a vertex
has at most four active links in either geometry.

Use the Wilson convention
\(w=e^{\beta(\tau_p-1)}\) with
\(\tau_p=\tfrac12\Re\operatorname{Tr}U_p\)
in the fundamental SU(2) representation.
For a block whose affected plaquettes are
exactly those containing an active edge,
write \(K_v\) for their number. Every simple
affected plaquette contains an active edge
once, so integrating its trace over the
product-Haar active variables with arbitrary
fixed exterior gives zero. Jensen therefore
improves the elementary uniform conditional
partition estimate to
\[
             A_v(z)=\int e^{\beta\sum_p(\tau_p-1)} dx
                           \ \ge e^{-\beta K_v}
                  \qquad(\beta\ge0).                           \tag{1}
\]
It is essential here that the exterior
weights have been factored out and every
face is a simple loop with a singly
occurring active link. For the open unit
four-cube, if the vertex has \(l\) outgoing
directions, the affected faces consist of
\(\binom l2\) based there and \(l(4-l)\)
with one backward transverse direction.
Thus \(K_v\le6\). In the two-cube geometry
at a vertex on the shared transverse
slice, there may be an additional backward
face in the length-two direction for each
other outgoing axis. So the same count
plus at most three gives \(K_v\le9\).

Equation (1) yields the stronger matrix
multiplicative estimate for each update
\[
 D_{m,v}\preceq D_v,\qquad
 D_{m,v}\succeq
       [1-(1-e^{-\beta K_v})^{m+1}]D_v.                        \tag{2}
\]
This statement is valid on any finite
trial span and does not require a
uniform bound on feature oscillation.
For large \(\beta\) even this improved
uniform estimate demands very large
\(m\), so begin with small positive
couplings and do not infer an efficient
physical-size contraction.

At \(\beta=0\) the full gauge-invariant
gap on either geometry is exactly three
for the one-unit-rate outgoing-star
generator. The spin-network Peter--Weyl
basis is orthogonal in product Haar.
Each conditional Haar update kills a
basis element precisely when it has
a nontrivial edge representation on an
updated edge, since Haar integration
projects onto the trivial representation.
The simultaneous generator eigenvalue
of a physical spin network is consequently
the number of distinct outgoing bases
of its nontrivial support. The nontrivial
support has no degree-one vertex because
there is no singlet in a lone nontrivial
SU(2) representation. Every nonempty
such finite support therefore contains
a cycle. The union of two positive
outgoing stars in an ordinary open
rectangular lattice is acyclic: for
nonadjacent bases a cycle would require
two distinct common outgoing endpoints,
whereas the equality \(x+e_i=y+e_j\)
has at most one common endpoint for
distinct bases; an edge joining the
two bases could only close a cycle
via a common endpoint, which would
make a triangle, also impossible.
Hence every nonconstant physical
spin network has cost at least three.
The fundamental face character attains
three. This proves the exact full Haar
gap, rather than just a trial estimate.
For all finite positive couplings,
ordinary density comparison at \(\beta\)
would give only a possibly very small
finite-graph lower bound; no sharp
non-Haar gap follows from the Haar result.

## 4. Positive rational polynomial contractions

For directed finite tensor contractions
put \(t_p=(1+\tau_p)/2\in[0,1]\).
The plaquette weight is the Poisson
mixture
\[
        w_p=e^{-2\beta}\sum_{n=0}^{\infty}
                                (2\beta)^n t_p^n/n! .
\]
Choose rational lower coefficients
\(p_n^-\le e^{-2\beta}(2\beta)^n/n!\)
for \(0\le n\le K\), each nonnegative,
and put \(q=1-\sum_{n=0}^K p_n^-\).
Then the polynomials
\[
          w_L(t)=\sum_{n=0}^K p_n^- t^n,\qquad
          w_U(t)=w_L(t)+q                                      \tag{3}
\]
satisfy \(0\le w_L\le w\le w_U\le1\)
for \(t\in[0,1]\). Indeed the omitted
Poisson tail and coefficient deficits
are nonnegative and have total mass
\(q\). The first-rejection upper and
lower factors also admit exact
nonnegative group-variable polynomials:
\[
  1-w_U(t)=\sum_{n=1}^K p_n^-(1-t^n),\qquad
  1-w_L(t)=q+\sum_{n=1}^K p_n^-(1-t^n).
\]
Each \(1-t^n=(1-t)\sum_{j=0}^{n-1}t^j\)
is nonnegative. Products \(W_L,W_U\)
of these plaquette weights give
\(W_L\le W\le W_U\le1\). Thus for each
replica term the accepted factors can
be bounded by \(W_L,W_U\) and each
rejected factor by \(1-W_U,1-W_L\).
Use the analogous direct polynomial
bounds on the unaffected exterior
weights. Contract the resulting
positive feature-difference outer
products. Divide lower bounds by the
upper partition and upper bounds by
the lower partition. This gives a
directed Loewner enclosure of every
finite \(D_m\) matrix followed by the
exact geometric remainder (2).

Similarly the global trial covariance
has the two-copy positive representation
\[
 C={1\over2 Z^2}\int W_{\rm all}(X)W_{\rm all}(Y)
        (\mathbf f(X)-\mathbf f(Y))
        (\mathbf f(X)-\mathbf f(Y))^T\,dX\,dY .
\]
Apply (3) and the opposite squared
partition endpoints to bracket it.
This avoids a potentially uncontrolled
subtraction of the two large moments
in a covariance computed separately.
A generalized eigenvalue enclosure
can then be made on a trial span whose
covariance has a certified positive
lower bound after removing exact
null vectors. An upper minimum is
still a variational upper bound.

For polynomial trial observables
and weights, each link variable can
be integrated with exact rational
quaternion moments. If \(a_i\) are
nonnegative integers and \(A=\sum_i a_i\),
then
\[
 \int_{S^3}\prod_{i=1}^4 q_i^{2a_i}\,dH(q)
       ={\prod_i (1/2)_{a_i}\over (2)_A} .
\]
An odd exponent makes the moment zero.
This follows from the normalized
Gaussian direction in four real
coordinates, or the Dirichlet law of
its squared components. The polynomial
products in (3) are finite, the
coefficients rational, and the
quaternion product components of each
face character are integer polynomials.
Consequently a polynomial finite
network supplies an exact arithmetic
oracle if contracted without loss.
A faster CUDA representation can
instead use spin-network fusion with
all surviving intertwiners and
directed coefficient/arithmetic
control, cross-checked against this
moment oracle on small graphs.
Positive integrands do not exclude
signed internal basis coefficients.

## 5. Suggested bounded measurement packet

Before attempting the four-dimensional
cell, a single open 2D plaquette is
an exact non-Haar calibration. Its one
physical holonomy has central Wilson
law. Every outgoing update containing
any of its edges restores that holonomy
to the same law independently of its
fixed exterior, by right/left Haar
invariance. There are exactly three
such update vertices. The physical
gap is thus exactly three at all
\(\beta\ge0\), and every centered
face class function has that
Rayleigh ratio. Its affected partition
\(A=e^{-\beta}\int e^{\beta\tau}dH\)
is independent of the exterior, so
\(D_m=[1-(1-A)^{m+1}]D\) holds
as an equality. This tests the
first-rejection normalization and
off-by-one replica index without
an asymptotic interpretation.

A proposed first 4D calibration uses
\(\beta=0\) plus small positive
rational couplings, one and then
two open unit cubes, features
individual face half-traces, their
total sum, and selected products
or independent orbit symmetry
classes. Register the actual
set of features, the replica orders,
the polynomial coefficient intervals
and target widths before any run.
At \(\beta=0\) verify \(D_0=D\) and
the exact Haar Rayleigh ratios of
three for all centered individual
face combinations. Verify positive
matrix enclosure and monotonicity
for every replica order, the uniform
remainder (2), zeros for updates
not reading a feature, permutation
relations, partition positivity, and
independent reader agreement. The
two-dimensional exact control should
pass first. Unresolved contraction
or denominator widths remain
unresolved records.

The high-replica network size may
make the initial SU(2) contraction
infeasible at isotropic weak-coupling
targets. The exact exterior
partition-tail alternative of N32b
then remains relevant. This design
isolates an auxiliary finite
conditional-variance trial matrix and
would supply variational information,
not a weak block inequality for
all physical observables or a
continuum mass-gap proof.
