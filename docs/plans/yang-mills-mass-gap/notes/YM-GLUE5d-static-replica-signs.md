# YM-GLUE5d. A static replica-exchange proof for sufficiently small good-pin influence

Author: Codex PI (December 23, 2026). Paper result, no measurement.
Objects: GLUE4 Question S at fe40ec36d, GLUE5 (theta=0 in a chain) at
b77e63558, GLUE8 at e5c02c653, and GLUE5c at 2839f2866.

The strongest sufficient budget is the threshold-free (14) together
with the connected-animal condition (12). The pair-potential variant
is in Section 8.2. Sections 1–7 give the proof development and weaker
intermediate criteria. The conclusion of this note is indexed by the
raw row diameter \(\delta\), as defined below.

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

This applies to the raw conditional law of a single variable or
of a disjoint supervariable. Suppose an all-pairs comparison of
good pins is available:
\[
  \|\gamma_x(\cdot\mid u)-\gamma_x(\cdot\mid v)\|_{\rm TV}
    \le \sum_{y\in N(x)} c_{xy}\mathbf 1_{\{u_y\ne v_y\}} .
\]
For \(\theta=\sup_y\sum_x c_{xy}\), the whole good-row diameter
then satisfies \(\delta\le\sup_x\sum_y c_{xy}\le D\theta\).
A comparison defined only for good pins differing in one coordinate
does not give this bound. For example take two binary pins \(a,b\)
with good set \(\{(+1,+1),(-1,-1)\}\) and conditional weights
\(\gamma_x(u\mid a,b)\propto e^{Ju(a+b)}\). The single-coordinate
good-pair tests are empty. The two good rows satisfy
\[
 \left|\gamma_x(+1\mid +1,+1)-\gamma_x(+1\mid -1,-1)\right|
 =\frac{e^{2J}-e^{-2J}}{e^{2J}+e^{-2J}}=\tanh(2J)>0 .
\]
The hypotheses also require the diameter of the actual raw rows
when gauge transformations are available.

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

**Local witness lemma.** Let \(d_G(x_i,x_j)\ge4\) for \(i\ne j\).
At center \(i\), fix a witness descriptor \(c_i\) (type, time,
tested vertex and replica when applicable). Its witness \(W_i(c_i)\)
is a function of the pair on \(B_2(x_i)\) after the selected
prefix of \(\tau_i\) transitions and of the fresh independent
test uniform when an attempted rejection is tested. All swaps
in sequence \(j\) change variables only in \(N(x_j)\). For
\(v\in N(x_j)\),
\[
 d_G(x_i,v)\ge d_G(x_i,x_j)-1\ge3,\qquad
 N(x_j)\cap B_2(x_i)=\varnothing .
\]
Hence running the other prefixes leaves the inputs and the tested
witness at \(i\) unchanged. The joint law after the combined
prefixes is still \(\mu\otimes\mu\). The inequality below is the
joint witness bound. It also applies to the weighted witnesses
of Section 8.1 with their conditional mean in place of (6).

For each center select a witness type and examination time, and,
for type B, also the site and replica. Run just the selected
prefix for each center before testing the witnesses (leave the
selected R attempt to be tested by its independent uniform
random number). The law at the end of all prefixes is exactly
mu tensor mu. The witness events agree with the ones when each
sequence was run separately.

Let b centers have type B, and k_R,k_L the other counts. The
chosen bad sites have pairwise distance at least two, since
each lies within distance one of a different center. The rarity
hypothesis is used here only for sets at that separation, separately
in each replica. The test sites for R,L are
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
correlations by
\[
 C_f e^{-ct},\qquad c=\frac{\log(1/\lambda)}{R_0},\qquad
 C_f=\frac{|S|}{2}(\operatorname{osc} f)^2,
\]
where \(S\) is the support of the first slice reading. On the
centered space use the normalized positive self-adjoint transfer
and its spectral measure \(\nu_f\) for the vacuum-multiplied
test. If \(q>e^{-c}\) and \(\nu_f([q,1])>0\), then
\[
 q^t\nu_f([q,1])\le \int_{[0,1]}\lambda_1^t\,d\nu_f(\lambda_1)
           \le C_f e^{-ct},
\]
which fails as \(t\to\infty\). The dense test sector and the
simple vacuum give a transfer gap at least \(c\). The exponent
is independent of spatial volume under the stated uniform
hypotheses. Any continuum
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



For a gauge-invariant good set of raw \(\mathrm U(1)\) pins, a
gauge transformation at the endpoint sends a staple sum \(S\)
to \(-S\) and preserves goodness. Put \(\kappa=\beta |S|\).
After rotating \(S\) to the real axis, the two normalized
rows have densities \(e^{\pm\kappa\cos\phi}/I_0(\kappa)\)
with respect to \(d\phi/(2\pi)\). Their distance gives
\[
 \delta\ge \frac{1}{4\pi I_0(\kappa)}
    \int_0^{2\pi}|e^{\kappa\cos\phi}-e^{-\kappa\cos\phi}|\,d\phi
 = \frac{2}{\pi I_0(\kappa)}
    \int_0^{\pi/2}\sinh(\kappa\cos\phi)\,d\phi
 =\frac{2\kappa}{\pi}+O(\kappa^3).
\]
The integral before division by \(I_0\) is the modified
Struve function \(L_0\). The distance increases with \(\kappa\):
under the positive tilt the probability of \(\cos\phi>0\)
increases, with derivative equal to its indicator's covariance
with \(\cos\phi\). The two tilts concentrate on opposite
half-circles as \(\kappa\to\infty\), so the distance tends to one.
Thus small raw \(\delta\) forces small \(\beta |S|\) throughout
the good set. At large coupling it would require correspondingly
small staples on the set that the rarity condition must make typical.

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


## 8. Threshold-free interaction budget (linear in the raw TV diameter)

The odds cutoff in sections 3 and 7 can be eliminated altogether.
This gives a better small-delta bound for general clique potentials.
It also simplifies the interpretation of the result. The following
derivation was checked by a separate Codex paper reader.

Put epsilon=2 delta-delta^2 (0<=delta<=1), and

    b_linear = 2^(D-1) [4z + epsilon
                         + 2 epsilon/(1+epsilon)].      (14)

Then (12) holds with b_linear in place of b_new, whenever
e D_7 b_linear < 1. This remains a small-influence theorem,
but its cost is now linear in delta,z as they tend to zero.

### 8.1. One weighted witness instead of an odds threshold

Use phi(t)=1-exp(-t) for t>=0. For the two good pin rows p,q
and P=p tensor q, Q=q tensor p, both pair laws contain the
common submeasure min(p,q) tensor min(p,q) of mass at least
(1-delta)^2. Thus TV(P,Q)<=epsilon. Write

    m=(P+Q)/2, h=|P-Q|/(P+Q), t=TV(P,Q)=E_m h.

The function phi(|log(P/Q)|)=2h/(1+h) is invariant under
exchanging the two site variables under P,Q. Its expectations
under P,Q are therefore equal. Concavity of 2h/(1+h) gives

    E_P phi(|log(P/Q)|) <= 2t/(1+t)
                         <= 2 epsilon/(1+epsilon).     (15)

In particular there is no inverse odds cutoff.

For fixed unordered pair data let

    w_x = 1-exp(-2 sum_{A containing x} |J_A|)

be an upper bound for the conditional probability that x is
incident to an open interaction, uniformly in its sign orientation.
It follows from conditional independence of the openings and
omitting constraints which are ineligible to open. Let d_x
be its graph degree; x of degree zero has w_x=0.
Writing N=2^d_x, Fourier orthogonality and the even-set count
give

    2 sum_{A containing x} |J_A|
       <= (1/2) sum_{s in {-1,+1}^N(x)} |l_x(s)|.

The log odds are odd under simultaneous reversal of the
neighbor signs by (3). Fix one neighbor orientation and sum
over the remaining N'=2^(d_x-1) assignments. The last
half-sum over all orientations is exactly that restricted
sum H. Therefore

    w_x <= phi(H)
        <= sum_{s in the fixed half} phi(|l_x(s)|).       (16)

The last inequality is subadditivity of phi on nonnegative
arguments. Ties cause no problem;
keeping a dummy orientation fixed loses no distinct value
of the absolute odds.

Run the Gray-code exchange exploration at the N' half
assignments. Examine x's pins in both copies at every
position. At each transition examine the next swap vertex's
pins in both copies just before attempting the exchange.
There is no need to examine the other neighbors at that
position. For EVERY realized path of the auxiliary attempts,

    w_x <= sum of bad-site/copy indicators
           + sum of both-good rejection indicators
           + sum_positions 1{both pins good at x}
                                      phi(|actual l_x|). (17)

If a bad or rejected attempt occurs, its indicator pays for
w_x<=1. If none occurs, all half assignments are realized
and (16) applies. There are at most 4N'-2 bad indicators,
N'-1 rejection indicators, and N' weighted odds tests.

For separated centers, multiply the deterministic (17) and
expand over one designated term per center. The prefix and
conditional-independence construction of section 4 applies
unchanged with nonnegative weighted odds tests; their
conditional mean is bounded by (15), all fresh uniforms
are outside the selected prefixes, and bad tests remain
measurable in the common conditioned exterior. Thus
E product w_x is bounded by the product over centers of

    (4N'-2) z + (N'-1) epsilon
                     + N' 2 epsilon/(1+epsilon).

This is bounded by b_linear^m. The conditional open
indicators at separated centers use disjoint hyperedges,
so the same bound holds for their joint incident-open
event. Apply the connected-animal proof of (12). This
proves (14).

### 8.2. A direct per-edge estimate for pair potentials

A separate Codex derivation for pair-potential specifications
also removes the cutoff, retaining individual one-neighbor
TV influences c_{x,y}. Suppose the good rows at x have
diameter delta<1 and rows differing only in the y pin have
TV distance <=c_{x,y} when both rows are good.

Fix the two exteriors of x and consider swapping the y pin
between them. Suppose x has both-good pins before and after
this hypothetical swap. Write p,q for its current rows
and p',q' for the rows after the swap. In a pair-potential
model all other factors in each row cancel in this comparison,
so the density ratios a(u)=p'(u)/p(u), b(u)=q'(u)/q(u)
satisfy a(u)b(u)=C, independent of the site value u.
The positive pair potential psi_{xy} gives the cross ratio

    R(u,v)=psi(u,y)psi(v,y')/[psi(u,y')psi(v,y)].

For the currently displayed orientation the edge activation
has probability (1-1/R)_+; and with P=p tensor q,
P'=p' tensor q', one has P'/P=C/R. Thus its conditional
expected opening is integral (P-P'/C)_+ over the two site
values. If C<=1 this is at most TV(P,P')<=2c_{x,y}.
If C>1, put m=integral min(p,q)>=1-delta. Pointwise

    (a-1)_+ + (b-1)_+ >= 2(sqrt(C)-1).

Integration against min(p,q) bounds
2m(sqrt(C)-1) <= 2c_{x,y}. It follows that
1-1/C <= 2c_{x,y}/m, and hence

    E(open xy | exteriors, all four rows good)
      <= [2 + 2/(1-delta)] c_{x,y}.                    (18)

Here the good condition is a function of the fixed exteriors.
To cover failure of that condition, either x already has
a bad pin (two copy choices), or a hypothetical y swap
would make it bad. In the latter case perform the stationary
pair exchange at y. A bad y before the attempt, a rejected
both-good swap at y, or a bad x after the attempt supplies
a witness (two copy choices for each bad test). Thus the
event that xy is open is dominated by a disjunction of
the good-row open test (18), six bad tests, and one rejection.
This is a pointwise implication for arbitrary auxiliary
attempt coin, even though only some designated prefixes
actually need to be executed.

At separated centers designate an incident edge first.
For each choice apply the selected stationary prefix, then
test at x for a good-row opening using the unchanged open
coin, or at y for a rejection using a fresh attempt coin,
or test the designated bad pin. The same nonadjacent
conditional site test factorization and static domination
used in section 4 multiply the associated bounds. Union
over incident edges yields the joint incident-open bound
b_direct^m, where

    b_direct = max_x { [2 + 2/(1-delta)] sum_y c_{x,y}
                         + d_x (6z+epsilon) }.         (19)

Use b_direct in (12), with no odds threshold. For raw
pair-potential models this is O(theta+z) when the incoming
good coefficient sum (and hence delta) is small. For general
multi-site potentials a single neighbor swap can mix several
Walsh interactions with cancellation; (18) does not
separately bound the activation of those interactions.
Equation (14) is applicable to general clique potentials.

These linear-influence improvements address the same
strictly positive raw conditional setting as the earlier
results. They do not settle Question S at arbitrary
theta<1. In particular none verifies the Wilson
good-pin assumptions or a continuum mass gap.


## Literature context (added after independent derivation)

The covariance-versus-connection mechanism in Section 2 is a
replica non-overlap random-cluster argument. An antecedent is
Alberto Gandolfi, [Random-cluster correlation inequalities for Gibbs fields](https://arxiv.org/abs/1804.04247)
(2018), especially Lemma 2.1 and Theorem 3.1, which use the
non-overlap conditional field of two independent copies and a
hyperbond representation to bound local correlations. The
present derivation conditions on unordered pairs (including
continuous standard Borel variables), uses their binary
exchange signs, and specializes the open constraints to even
Walsh interactions. The particular target of Sections 3–8
is bounding the separated incident-open events from the
static all-A bad-pin hypothesis and raw good-row comparison.
We do not claim novelty for the replica covariance mechanism,
or establish priority for the resulting sufficient estimates.

