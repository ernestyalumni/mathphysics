# YM-GLUE5h. Disjoint gauge-block quotients and a crossing-plaquette obstruction

Codex paper derivation, December 23, 2026. Inputs: GLUE5d at 9285fd166
(sections 2–8, particularly (12), (14) and (19)), GLUE5f at 12f6c24c3,
GLUE5g at 8cd071737 and the original GLUE4 block comparison. Independent
cross-family review of this packet is requested. No measurement.

A disjoint block partition gives an exact local Gibbs specification on
products of interior-gauge orbit spaces. Hence a raw conditional TV
criterion on those orbit spaces could be applied without gauge fixing.
There is, however, a native obstruction to the very small uniform good
row diameter required by GLUE5d. Every crossing plaquette tests a
remaining boundary-center rotation. Gauge-invariant good pins and
stationary bad-pin rarity would force its mean to be small. On isotropic
even hypercubes an elementary partition-function bound contradicts the
GLUE5d budget at the benchmark coupling.

## 1. Product of local gauge quotients

Use a nondegenerate periodic four-dimensional lattice, with positively
oriented link set E and normalized product SU(2) Haar reference.
Partition E into nonempty, pairwise disjoint blocks W_i. In block i
let I_i consist of the vertices whose entire incident star lies in
W_i. Let K_i be the product of site gauge groups on I_i, acting on the
links in W_i. It acts trivially on all links outside W_i. Since the
blocks are disjoint, the groups have disjoint vertex supports and act
on separate link coordinates.

Write X_i = SU(2)^(W_i)/K_i for the compact orbit space, with quotient
map pi_i. The compact group action is continuous, so the quotient is
compact metrizable, for example by quotienting the sum of a compatible
bi-invariant link metric. Write h_i for the pushforward by pi_i of
product Haar on W_i. The joint reference on the quotient variables
is the product of the h_i, because the map to the orbit tuple acts
separately on disjoint independent link variables.

Each plaquette potential w_p = ReTr(U_p)/2 is invariant under *every*
K_i, including when p meets more than one block. It therefore descends
to a continuous function of the orbit variables of the blocks met by p.
The exact pushforward of the Wilson Gibbs law is

    d nu(X) = Z^(-1) exp(beta sum_p w_p(X)) product_i dh_i(X_i).   (1)

The potential on a plaquette is a function on a clique of the
interaction graph G_B, whose vertices are blocks and whose edges
join distinct blocks met by a common plaquette. No interaction ranging
along a gauge-fixing tree is introduced. No orbit section or choice
of representatives is involved in (1). It is a strictly positive
finite density on a product probability reference, of precisely the
form required by GLUE5d. Local disjoint partitions of uniformly
bounded interaction degree D give the graph-degree input there.

## 2. Conditional rows, good sets and Hamming cost

Let dW_i consist of the exterior links sharing a plaquette with W_i.
The conditional law gamma_i given all exterior links u depends only
on u restricted to dW_i. Its density relative to product Haar on
W_i is the normalized exponential of the potentials meeting W_i.
For fixed exterior quotient variables the pushforward of this row
by pi_i is exactly the conditional row in (1).

In fact, a gauge in any K_j for j distinct from i changes only
exterior links for this conditional law. Every potential meeting W_i
is invariant when the W_i links are kept fixed and those exterior
links are transformed by K_j. Thus the row does not depend on the
representatives of the exterior orbit variables. In particular the
pin tuple need not consist of whole exterior blocks.

Let a good-pin set for W_i be a Borel set of tuples on dW_i that is
invariant under the action induced by K_j for each exterior block j.
This is sufficient for descent to the quotient specification.
Invariance merely under K_i, whose action on the pins is trivial,
would not suffice. The obstruction in section 4 assumes the stronger
condition that the good set is invariant under the restrictions of
every ambient site gauge to dW_i, including gauges at vertices outside
all the I_j. Although an adjacent K_j may change only some of
the pins, the restriction of its action is well-defined: multiplication
at the endpoints of the pin links does not require the values of
any other edges. The good indicator is therefore constant on the
exterior product of orbits. It is a Borel function of the adjacent
quotient variables. For example a Borel section of each compact
orbit map exists by measurable selection on its compact fibers,
and evaluation on that section defines the descended indicator.
It does not depend on the section.

Suppose that between every pair of good pin configurations for W_i
there is a coupling with expected cost at most delta, where the cost is

    d_i(U,V) = min_{g in K_i} #{e in W_i : U_e != (gV)_e}.        (2)

The minimum exists by compactness and lower semicontinuity.
The indicator of distinct orbits is bounded by d_i pointwise,
because this is *unnormalized* integer Hamming distance. Push
the two coupled variables through pi_i. The probability that their
orbits differ is at most delta, and hence their quotient conditional
rows have TV distance at most delta. If the coupling infimum of (2)
is at most delta, the same conclusion follows by taking a sequence
of nearly optimal couplings. This step does not convert a small
continuous-metric cost or a block-normalized disagreement fraction
into a small TV diameter.

If, in addition, the original stationary bad-pin events for distinct
blocks satisfy P(all blocks in A bad) <= z^|A|, exactly the same
inequality holds after pushforward. It concerns single block variables
in (1), even when their original link pin sets overlap. Thus the
hypotheses of the raw static GLUE5d criterion are proved from these
two quotient-block inputs and the degree bound. The partition into
disjoint variables is essential to the product reference argument.
There is no claim for an overlapping family.

## 3. Physical observables and scale

Every fully gauge-invariant bounded test of a link set S descends
to a test of the orbit variables of the blocks meeting S. Gauge
invariance under the full groups on the vertices includes invariance
under the product of the K_i. To define the descended test one may
choose representatives of just the blocks meeting S. Its value
is independent of those choices and of all other blocks.

Suppose the input estimates in section 2 and a degree bound hold
uniformly on period-compatible tori, including arbitrarily long time
periods at fixed spatial torus. If the temporal anchor diameter of
each block is at most R_B lattice units, a path of n block-graph edges
between two tests at spatial slices separated by t has

    min(t, P-t) <= (n+1) R_B + n,                               (3)

where P is the time period. Indeed choose a pair of links on a shared
plaquette for each connecting edge. Their anchor times differ by at
most one. The movements within the n+1 intervening blocks each cost
at most R_B. With a uniform nonwrapping block geometry the same
estimate holds in circular time distance. Thus an exponential
covariance bound with rate log(1/lambda_B) in block-graph distance,
lambda_B<1, gives temporal rate at least

    log(1/lambda_B)/(R_B+1).                                    (4)

The factor from the first or last block is only a prefactor.
Take the fixed-spatial-volume time return and use bounded gauge-invariant
functions of the spatial slice links in the physical positive transfer
representation. The simple positive vacuum and density of these
test vectors then give the corresponding elementary lattice gap.
This argument uses the physical transfer representation, not
positivity of a block-orbit transfer representation. Uniformity over
spatial volumes requires (4) and the inputs uniformly over those
volumes. At cutoff spacing a the physical lower rate is (4) divided
by a. A uniform positive physical lower bound and convergence to
the reconstructed vacuum theory would still be needed. No such
orbit-row input or scaling estimate is supplied here.

## 4. Boundary-center test of a crossing plaquette

For this section and the obstruction below, assume good-pin invariance
under the restriction of every ambient site gauge to dW_i. In
particular a gauge at a shared boundary vertex, which belongs to no
I_j, must preserve goodness. Invariance under the local quotient
groups alone does not imply this stronger hypothesis.

Now return to the benchmark beta=11949/5000. A crossing plaquette
p has a nonempty proper subset of its four links in some block W_i.
There is a vertex v of p where exactly one of its two incident
plaquette links belongs to W_i. This vertex is not in I_i because
another incident link lies outside the block.

For fixed exterior pins u of W_i, define F_u on W_i by completing
the plaquette with those frozen exterior links and taking its
normalized trace. It is invariant under K_i, so is a function on
X_i with values in [-1,1]. Apply the center gauge -1 at v only.
The gauge at this boundary vertex commutes with K_i, since their
site supports are disjoint, and induces an action sigma on X_i.
On W_i variables the action flips exactly one edge of the test
plaquette, with the pins in the test itself held fixed. Thus

    F_u(sigma X_i) = - F_u(X_i).                               (5)

This does not assert a sign change of the fully transformed
gauge-invariant plaquette. It is the partial transformation of
a block variable with one fixed test. Simultaneously transform
the actual exterior pins u to u^g by the same site gauge. By
gauge covariance the quotient row at u^g is sigma-pushforward
of the quotient row at u. If u is good, u^g is good by the
exterior gauge invariance assumed in section 2. The TV diameter
of good quotient rows is at most delta. Applying the range-two
test F_u to the two rows and using (5) gives

    | E(w_p | exterior of W_i = u) | <= delta                 (6)

at every good boundary, or almost everywhere for conditional
density versions. If the stationary bad-pin probability of this
block is at most z, the unconditional plaquette mean satisfies

    | E w_p | <= delta(1-z) + z <= delta+z.                     (7)

This is an obstruction from a remaining boundary center, not the
full global winding symmetry of GLUE5g. It depends neither on a
choice of orbit representatives nor on estimates for a continuous
cost. It requires a crossing plaquette, good-pin gauge invariance,
small raw quotient-row diameter and small stationary bad probability.

## 5. A volume-independent lower plaquette mean on even hypercubes

Use isotropic Wilson action on an even hypercubic torus of side at
least four, with V sites and 6V elementary plaquettes. This choice
preserves direction and position symmetry of the original Wilson
law regardless of the proposed block partition.

Fix an orientation (mu,nu). Select the plaquettes of this orientation
with both their mu and nu anchor coordinates even, and arbitrary
transverse coordinates. There are V/4 selected plaquettes P_0,
with mutually disjoint link sets. All unselected plaquettes have
at least one link not used by this family. In the selected orientation,
an odd mu anchor gives an unused mu link and an odd nu anchor
gives an unused nu link. Every other orientation has a link in
a direction outside {mu,nu}.

Let Z_1(beta)=E_Haar exp(beta t) where t is the real coordinate
of a unit quaternion. The normalized Haar expectation of a single
plaquette factor is Z_1(beta), since its four links are distinct
and their product is Haar. Introduce the trial probability with
density

    product_(p in P_0) exp(beta w_p)/Z_1(beta)

relative to product Haar. The selected link sets are disjoint,
so the density is normalized. Every unused link remains an
independent Haar variable. Every unselected plaquette has zero
trial mean by integrating one such link. Jensen's inequality
therefore gives

    Z_W(beta) = Z_1(beta)^(V/4)
               E_trial exp(beta sum_(p notin P_0) w_p)
             >= Z_1(beta)^(V/4).

By convexity and log Z_W(0)=0,

    sum_p E_beta w_p = (log Z_W)'(beta)
                     >= (log Z_W(beta))/beta.

All plaquettes have the same mean u at the isotropic hypercube.
It follows that

    u >= log Z_1(beta)/(24 beta).                              (8)

This uses only finite Wilson weights and normalized Haar, with no
numerical or external thermodynamic input.

At beta=11949/5000, 19/8 < beta < 12/5. Haar symmetry and
E t^2=1/4 give Z_1(beta)>=1+beta^2/8>17/10.
Since exp(1)<11/4<(17/10)^2, log Z_1(beta)>1/2.
For example the bound exp(1)<11/4 follows by summing terms through
degree three and bounding the remaining positive series by
(1/24)/(1-1/5). Thus (8) gives the strict rational bound

                  u > 5/576.                                 (9)

There is no assumption about plaquette monotonicity when other
couplings are changed. This is a bound on the homogeneous isotropic
Wilson law, using only convexity in its common coupling.

## 6. Obstruction to the direct static diameter budget

The threshold-free general-clique condition (14) of GLUE5d with
its improved animal count (12) is

    epsilon = 2 delta-delta^2,
    b_linear = 2^(D-1)[4 z + epsilon + 2 epsilon/(1+epsilon)],
    exp(1) D_7 b_linear < 1,                                   (10)

where D>=2 is an upper bound on the interaction-graph degree and
D_7 is the maximum number of other block vertices within distance
seven.

The original link graph connected by sharing plaquettes is connected
on the periodic lattice. For example one can shift a parallel link
in a transverse direction, switch its orientation within a plaquette,
or use those two operations to move along its own direction. Contracting
each link block to a vertex therefore gives a connected graph.
With more than one nonempty block there must be a crossing plaquette.
On any connected graph with at least nine vertices, D_7>=8.
If its diameter is at most seven all vertices are within seven of
one another. Otherwise use the midpoint of a geodesic with eight
edges, which sees all its nine vertices within distance four.

Suppose (10) passes at such a partition. Then b_linear<1/(8 exp(1))
<1/16 and epsilon<=b_linear/2, so delta<=epsilon<1/4. For this
range epsilon>=7 delta/4 and epsilon<1/2. Consequently

    epsilon+2 epsilon/(1+epsilon) >= 7 epsilon/3 >= 4 delta,
    b_linear >= 8 (delta+z).

Condition (10) would imply delta+z<1/(64 exp(1)).
This is less than 5/864, since exp(1)>27/10 already by summing
its terms through degree four. It contradicts (7) and (9).

The same contradiction applies even if one uses the exact
degree-dependent count of witnesses in the proof of (14) rather
than b_linear. A connected graph with at least nine vertices has
a vertex of degree at least two, so the maximum exact budget b
is at least 6 z + epsilon + 4 epsilon/(1+epsilon). If the
connected-animal test exp(1) D_7 b<1 passes, then again delta<1/4.
For epsilon<1/2 the last two terms are at least
11 epsilon/3>=77 delta/12>6 delta. It follows that delta+z
<1/(48 exp(1))<5/576, again impossible.

For pair-potential specifications there is a further qualified
obstruction to the alternative linear-influence test (19) of GLUE5d.
Suppose here the available per-neighbor coefficients c_ij bound
the quotient-row TV for ANY two good exterior tuples by the sum
over their differing neighbors, not just a comparison of adjacent
good tuples. Replace the supplied delta by the actual largest good
row diameter, which cannot increase the criterion (19).
Then delta is no larger than the maximum incoming sum of the
c_ij. At a block attaining that maximal incoming sum the degree
is at least one (the graph is connected with at least nine
vertices). Hence the maximum direct budget in (19) satisfies

    b_direct >= 4 delta + epsilon + 6 z.

If exp(1) D_7 b_direct<1 then delta<1/4, so
b_direct>= (23/4)(delta+z). This gives delta+z<1/(46 exp(1))
<5/576, also incompatible with (7)-(9). This last step requires
the arbitrary-pair good comparison. Single-neighbor comparisons
alone need not bound a diameter if good pin tuples are separated
by bad intermediate tuples.

Every proposed disjoint coarse block partition with bounded graph
degree and uniformly local block sizes on all sufficiently large
compatible even hypercubes has at least nine blocks there. The
obstruction applies to this direct, raw-TV, gauge-invariant-good
input for the stated static budgets, regardless of the shape of
the interior gauges or the computational precision. It complements
GLUE5f's obstruction to the native one-link escape criterion and
GLUE5g's obstruction to the maximal-tree chart. It does not
invalidate the quotient representation (1), or address general
averaged transport, overlapping updates, nonsymmetric good sets,
other block criteria, the physical mass gap, or the continuum
problem. If one studies only a fixed rectangular volume family not
including these hypercubes, the homogeneous plaquette lower
bound (8) has not been established there by the argument above.
