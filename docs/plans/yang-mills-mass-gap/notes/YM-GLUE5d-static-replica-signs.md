# YM-GLUE5d. A static replica-exchange proof for sufficiently small good-pin influence

Author: Codex PI (December 23, 2026). Paper result, no measurement.
Objects: GLUE4 Question S at fe40ec36d, GLUE5 (theta=0 in a chain) at
ab02cabe1, GLUE8 at e80ad3508, and GLUE5c at 3d15fd80a.

## 1. Statement

Let G be a finite interaction graph of maximum degree at most D >= 2.
The fields have a strictly positive finite density relative to a product
probability reference. Its logarithm is a sum of finite local functions
on cliques of G. Finite alphabets and compact groups with finite,
strictly positive Gibbs weights are included. The following conditions
are uniform in the volume.

- A site x has good pins when its surrounding configuration lies in a
  measurable set depending only on its neighbors.
- The total variation diameter of the RAW conditional rows at x over
  good pins is at most delta. The good set and the rows can depend on x.
- For every set of distinct sites A the static simultaneous bad-pin
  probability satisfies P(all sites of A bad) <= z^|A|.

Write B = 1+D+D^2+D^3. For a > 0 set

    epsilon = 2 delta,
    Z(a) = 2^D [2(D+1) z + epsilon + 2 epsilon/(1-exp(-a))],
    b(a) = 2^D a + Z(a),
    lambda(a) = D b(a)^(1/B).                            (1)

If lambda(a) < 1 for some a > 0, then for any bounded real local f,g
with disjoint supports S,T at graph distance n >= 1,

    |Cov(f,g)| <= (osc f)(osc g) |S| lambda(a)^n / 2.     (2)

At delta=0 the conclusion also holds with b=2^(D+1)(D+1) z,
including z=0 by a limit. In particular, for sufficiently small
positive z, the zero-influence case is solved on every such graph,
in any spatial dimension. There are also strictly positive delta,z
for which (1) holds, since one can first take a small, then delta,z
small at fixed a. The constants are very conservative.

This applies to single-variable heat baths without an interior gauge
adjustment, or to disjoint supervariables whose *raw conditional law*
satisfies the stated hypotheses. GLUE4's incoming good row diameter
is at most the sum of its coefficients over the site's neighbors
(at most D theta for one-site blocks). Therefore this gives a
small-theta, small-z static version of Question S in that setting.
It does not assert the result for arbitrary theta < 1, overlapping
blocks, or a modulo-gauge block comparison in place of raw TV.

## 2. Exact exchange-sign law

Take independent X,Y with law mu. Conditional on the unordered pair
at every site, choose measurable representatives and encode which
replica gets which representative by a sign sigma_x. At a tie add
an independent fair dummy sign. Equivalently integrate exchange
orientations on the finite cube with weights proportional to
w(X_sigma) w(Y_sigma), where w is the product-reference density.
This description follows by the product-reference invariance of
every coordinate swap. For standard Borel spaces the needed
disintegrations exist.

Its log density L(sigma) satisfies L(-sigma)=L(sigma). Fourier
expansion on the finite sign cube gives

    L(sigma) = constant + sum_A J_A product_{x in A} sigma_x,       (3)

where each A is even, |A| >= 2, and lies in a clique of G since the
original local potentials have that property. The sign conditional
log odds at x are

    l_x(sigma_N(x)) = L(+1,sigma_rest)-L(-1,sigma_rest)
      = 2 sum_{A containing x} J_A product_{y in A minus x}sigma_y.

Call x strong at level a if max |l_x| > a over the neighbor signs.
This event is determined by unordered pairs. If x is weak,
orthogonality of the sign characters gives |J_A| <= a/2 for every
A containing x. There are at most 2^D such subsets.

At each fixed unordered configuration augment the sign law by one
indicator for each nonzero interaction. The identity

    exp(J_A sigma_A)
      = exp(|J_A|) [(1-p_A) + p_A 1{sigma_A = sgn J_A}],
    p_A = 1-exp(-2|J_A|),                               (4)

where sigma_A is the product of its signs, makes these indicators
conditionally independent given the signs. An interaction can be
open only when its constraint is satisfied, with probability p_A.
Given the open sets, the signs have uniform weight subject to the
open constraints. Flipping all signs of one connected component
of the open hypergraph preserves every constraint, since every open
set has even cardinality. Isolated vertices are components too.

The covariance identity for two independent copies reads

    Cov(f,g) = E[(f(X)-f(Y))(g(X)-g(Y))]/2.              (5)

On configurations of open sets with no component meeting both S
and T, flip every component that meets S. This swaps entire
replica readings on S, leaves T fixed, and preserves the
conditional sign law. The conditional integrand of (5) averages to
zero. Consequently (5) in absolute value is at most
osc(f) osc(g)/2 times the probability of an open hypergraph
connection between S and T. All conditional signs and open
indicators here have the original independent-pair marginal.

## 3. Local witnesses for a strong site

For a site y use the following reversible kernel on the *pair*:
if both pin configurations are good, propose swapping X_y,Y_y
and accept by the exact Metropolis density ratio for the pair law.
Otherwise do nothing. The goodness condition depends only on the
unchanged exterior. Thus this kernel leaves mu tensor mu invariant.
It changes only site y and consults its neighbors.

Given all other pair variables and both pins good, the two site
variables are independently drawn from conditional rows p,q with
TV(p,q) <= delta. For the swap the pair densities are P=p tensor q
and Q=q tensor p. TV(P,Q) <= epsilon by the triangle inequality
and preservation under tensoring a probability. Hence, under P,
the expected Metropolis rejection probability is TV(P,Q) <= epsilon.
For the actual local log ratio L=log(P/Q), also

    P(|L|>a) <= 2 epsilon/(1-exp(-a)).                  (6)

Indeed on L>a, P-Q >= (1-exp(-a))P, and on L<-a the
opposite density difference obeys the same lower bound. Integrate
each using the positive and negative variation masses. The absolute
log ratio in (6) is the absolute local sign odds of section 2,
with a convention-dependent sign. These uniform conditional bounds
hold on both-good exteriors.

Fix x and order its D_x <= D neighbors. Traverse the 2^D_x
assignments of their orientation changes by a predetermined
Gray code starting from all unchanged. At each transition attempt
the preceding pair kernel at the one neighbor to be flipped.
At each code position inspect the pin goodness of x and all its
neighbors in both replicas and inspect the absolute local sign
odds at x if both pins are good. If x is strong, at least one
of the following witnesses must appear:

    (B) a bad site, in either copy, at x or a neighbor;
    (R) a rejected swap attempt with both pins good;
    (L) both pins good at x, with absolute log odds > a.

If no witness appears, every prescribed neighbor swap occurs,
every assignment is visited, and all local odds are <= a.
That contradicts the definition of strong. Tied representatives
do not affect the conclusion because their log ratio is zero
and swapping them has no effect on the underlying values.

There are at most 2^D choices of examination time for each
type, 2(D+1) choices of bad site/copy for (B), and one tested
vertex for (R) or (L) at its chosen time. Each sequence prefix
leaves the pair law invariant. The argument uses an auxiliary
finite collection of pair kernels only for this probability bound.

## 4. Joint strong-site bound

Let x_1,...,x_m be centers at pairwise graph distance greater than
3. Give them independent Gray-code-kernel randomness. A sequence
at x_i changes only neighbors of x_i. Every pin examination,
log odds and acceptance test in that sequence consults only
coordinates within distance 2 of x_i. Consequently other
sequences neither change these inputs nor alter the path of
that sequence. All such permutations of the local operations
produce the same selected witness events.

For each center select a witness type and examination time, and,
for type B, also the site and replica. Run just the selected
prefix for each center before testing the witnesses (leave the
selected R attempt to be tested by its independent uniform
random number). The law at the end of all prefixes is exactly
mu tensor mu. The witness events agree with the ones when each
sequence was run separately.

Let b centers have type B, and k_R,k_L the other counts. The
chosen bad sites are distinct. The test sites for R,L are
distinct, not adjacent to each other, and their variables are
not consulted by any chosen type B pin event. Given all the
other pair variables, the pair variables at those test sites
are mutually independent by local factorization. Both-good
events depend on this exterior. The independent test uniforms
and (6) therefore bound the probability of the selected
simultaneous witnesses by

    z^b epsilon^k_R (2 epsilon/(1-exp(-a)))^k_L.         (7)

Here the factor z^b follows by applying static domination to
the chosen distinct bad sites separately in each independent
replica. The two bad events may concern either replica.
Invariance permits this estimate after the prefixes as well.
Union over the designated witnesses at each center yields

    P(x_1,...,x_m all strong) <= Z(a)^m.                (8)

Equation (8) works for any subset of the separated centers.
For delta=0, the accepted swaps at both-good pins have ratio
one almost surely. Only B witnesses can occur, so (8) then
holds at a=0 with Z=2^(D+1)(D+1)z.

The density-ratio and conditional equality uses no pointwise
versions on null sets. In finite volume the pair law is
equivalent to the product reference, each of the finitely many
orientation changes preserves that reference, and we may discard
the union of those finitely many exceptional sets. The invariance
of the reversible kernels also preserves almost-sure statements.

## 5. Connection estimate

Conditional on the actual pair (unordered data and signs), at
a weak x the probability of any open hyperedge meeting x is at
most 2^D a from (4), since 1-exp(-2|J_A|) <= a. At a strong x
use bound 1. Separated centers have disjoint sets of incident
hyperedges, and conditional open indicators are independent.
With (8) and expansion over subsets of centers,

    P(every separated center incident to an open hyperedge)
      <= E product_i (2^D a + 1{x_i strong})
      <= b(a)^m.                                       (9)

At a=0 and delta=0 the same derivation has no weak-star
contribution. A connection from S to T contains a simple path
in G of length at least n=dist_G(S,T), each pair of successive
vertices in a common open hyperedge. Take the first n edges and
their first n vertices. Greedy selection of vertices at distance
greater than 3 selects at least n/B centers (each selection
removes at most B vertices of the list). Each selected vertex
is incident to an open hyperedge. For every fixed candidate
path use (9). There are at most |S| D^n candidate prefixes.
Since b(a)<1 under (1), the connection probability is bounded
by |S| [D b(a)^(1/B)]^n. This proves (2).

For fixed finite spatial torus and temporal period p, assume
the Gibbs weights and hypotheses hold uniformly in p and the
interaction graph moves at most R_0 lattice time units per edge.
For fixed t<p/2 the slice supports at times 0 and t are
separated by at least t/R_0 graph steps. Assume the normal
positive transfer representation with simple vacuum at fixed
spatial torus, and use bounded functions f of the spatial slice
links, dense after multiplying by the vacuum. Taking p to
infinity first in (2) bounds their connected transfer
correlations by C_f exp(-t log(1/lambda)/R_0). The spectral
theorem gives a lattice transfer gap at least
log(1/lambda)/R_0 uniformly in spatial volume. Any continuum
application still needs the physical scaling, existence and
operator convergence. No Wilson good-pin or z estimate at
the target or running coupling is claimed here.

## 6. Boundaries of applicability

- This bypasses the lifetime of a bad cluster in heat-bath
  time using a stationary two-replica exchange construction and
  simultaneous static domination. No uniform-start escape
  estimate is assumed.
- For clean local rows delta=0, an active interaction in the
  conditional sign law forces a nearby bad-pin witness after
  one of finitely many measure-preserving swap maps. This
  settles the strictly positive, raw one-site variant in any
  dimension for the explicit (very small) z range.
- For small positive delta, the exact accept/reject swap is
  needed. A direct swap on good pins would generally change
  the law. The expansion (4) works for signed, even and
  possibly multi-site interactions without ferromagnetism.
- The constants are not a usable numerical bound for Wilson
  SU(2) at beta=11949/5000. In particular GLUE5c rules out
  the simpler staple-norm-threshold single-link G+E strategy
  there. The corresponding static hypotheses for some
  effective block variables are unverified.
- Needed follow-up: optimize the neighborhood exploration
  penalty, extend to general theta < 1 or give a countermodel,
  and establish a block reduction preserving both locality
  and raw row closeness. Modulo-gauge closeness alone does
  not supply the raw conditional TV diameter.


## 7. Improved thresholds from independent reviews

A tool-free Kimi K3.1 mathematical review independently recovered
the pre-test composition of section 4, including the tied-coordinate,
conditional-independence and open-component arguments. It supplied
the following two quantitative improvements. A separate Codex
reader supplied the pairwise-potential improvement below.

First, for the pair densities P and Q of section 3 let r=Q/P.
The swap involution interchanges P,Q, so
P(r>exp(a))=Q(r<exp(-a)) <= exp(-a) P(r<exp(-a)).
Using TV(P,Q) >= (1-exp(-a)) P(r<exp(-a)) gives

    P(|log r|>a) <= epsilon coth(a/2).                  (10)

There are at most 2^(D-1) even Walsh subsets containing a
given vertex, since the remaining subset must have odd cardinality.
For a weak vertex use the exact bound p_A<=1-exp(-a).
Consequently the proof of (9) works with

    Z_new = 2^D [2(D+1)z + epsilon + epsilon coth(a/2)],
    b_new = 2^(D-1)(1-exp(-a)) + Z_new.                 (11)

When delta=0 use a=0 and set the epsilon terms to zero as before.

Second, replace the simple-path count of section 5 by a connected
animal count. Write B_3 for the maximum cardinality of a graph
ball of radius 3, and D_7 for the maximum degree of the graph
connecting any two distinct vertices of G at graph distance <=7
(use D_7>=1 as an upper bound). Both constants can be bounded
independently of volume by the original degree D.

If an open component joins s in S to t in T, choose a maximal
subset C of its vertices separated by graph distance >3. Their
radius-3 balls cover the component. Associate each component
vertex with a center within distance 3, associating each center
with itself. Two adjacent component vertices belong to centers
of mutual distance <=7. It follows that C is connected in the
radius-7 graph. If m=|C|, there is a center within distance 3
of s and one within distance 3 of t, so

    n <= dist_G(s,t) <= 3 + 7(m-1) + 3 = 7m-1.

Every center is incident to an open hyperedge, and all centers
are separated as required by (9). Each candidate set C therefore
costs at most b_new^m. The number of connected m-vertex sets
containing a specified root in a degree-D_7 graph is at most
(e D_7)^(m-1). For m>=2 label the root 1 and assign labels to
the other vertices arbitrarily. Every connected set has a spanning
tree. There are m^(m-2) labeled trees by the Prüfer encoding,
and each rooted labeled tree has at most D_7^(m-1) embeddings
with fixed root. Divide by (m-1)! for the labelings. The estimate
m^(m-2)/(m-1)! <= e^(m-1) follows from
(m-1)! >= ((m-1)/e)^(m-1) and
(1+1/(m-1))^(m-1)<=e for m>=3. Cases m=1,2 are immediate.
Alternatively a depth-first tree walk gives the elementary count
(4 D_7)^(m-1).

Union over a root within distance 3 of S and over
m>=m_0=ceil((n+1)/7). Set k=e D_7 b_new. When k<1,

    P(open connection) <= |S| B_3 b_new k^(m_0-1)/(1-k). (12)

The covariance bound follows from (5), and gives graph-distance
exponent log(1/k)/7. Because D_7 is at most a polynomial of
degree 7 in D, the smallness requirement on b_new is polynomial
rather than the initial D^(-B) requirement. For bounded-degree
lattice graphs the actual ball size can be used throughout.
This improves only the sufficient constants, not the scope of
the conditional row or the unverified physical estimates.

### Pairwise potentials

If the original log density uses only one- and two-site
potentials, (3) contains only pair interactions. Define strong
x by the existence of y adjacent to x with |J_xy|>a/2. One
successful exchange at y changes x's log odds by magnitude
4|J_xy|>2a. Thus if x is strong, for the selected y there
must be at least one of: bad pin at x or y in either copy
before the attempt; bad pin at x in either copy afterwards;
a failed both-good attempt at y; or both-good high odds at
x before or after the swap. If none occurs, both odds are at
most a despite their difference exceeding 2a. There are
D choices of y, six bad-site/copy/time choices, one rejection
and two odds examinations. The same separated-center proof
now gives

    Z_pair = D [6z + epsilon + 2 epsilon coth(a/2)],
    b_pair = D(1-exp(-a)) + Z_pair.                    (13)

In the zero-diameter case this costs only 6Dz at a=0. Use
b_pair in (12). This avoids the exponential exploration
factor for pair potentials, but the Wilson plaquette weight
is not a pair-potential model on the link variables.

### A limitation of directly using individual row influence

The following exact two-site control, supplied by independent
Codex, explains why replacing p_A in the sign expansion by
a uniformly small original conditional TV coefficient would
fail. Give binary x,y the strictly positive weights

    w_00=1, w_01=w_10=t, w_11=t^k, 0<t<1, k>2.

All pins may be called good. The difference between the two
conditional Bernoulli rows is at most t, in each direction.
Nevertheless on unordered-pair data {0,1} at both sites,
same-orientation weights are t^k and opposite-orientation
weights t^2. The exchange-sign interaction is
J_xy=(k-2)log(t)/2. Its activation parameter is
p=1-t^(k-2), which tends to one as k grows. The unordered
data enabling this effect can be rare in the true law.
Thus this is an obstruction to a pointwise coefficient
replacement, not a counterexample to static clustering or
to all-A domination.

The current results are independently checked paper reductions.
A generic-math cross-family review accepted the original mechanism
and derived (10)-(12); the improved constants and pairwise variant
remain subject to ordinary final proofreading. No numerical test
or claim of physical Wilson inputs is made.

