# YM-GLUE7 — Enlarged outcome cones and a Haar-cell upper certificate

**Status.** Conditional paper derivation, December 23, 2026.
Independent mathematical review requested. This note uses the deterministic
block schedule of YM-GLUE4, the common-history repair of YM-GLUE5 and
the global quotient criterion of YM-GLUE6 at 236776ce2. It supplies a
finite sufficient upper test and a directed approximation budget. Neither a
strict Wilson contraction at beta = 11949/5000 nor a numerical run is
obtained here.

A finite coupling test may allow some updates outside the original
disagreement cone to have different outcomes. Their descendants must then
be included. The remaining common history is autonomous and can still be
disintegrated exactly. This gives monotonicity in the chosen enlargement.
A separate discretization uses cells of SU(2) with actual conditional Haar
draws inside the cells. Its raw Hamming cost is rigorous in the continuum
group, including the equality events.

## 1. Deterministic enlarged outcome cone

Links are anchored at their positive initial vertex and distances between
anchors use the maximum norm. A stage \(j\) draws translated disjoint
blocks \(W\), each from the exact conditional Wilson law with pins
\(dW\), independently given the start of that stage. No plaquette meets
two blocks within a stage. The schedule has translation period
\(\ell_0\), covers every link in one round, and is run for \(T\geq 1\)
rounds. Let \(n=qT\) be the number of stages and write

\[
 h_j=1+\operatorname{diam}(W_j),\qquad
 R_j=\sum_{i=1}^j h_i,\qquad R=R_n=rT .
\]

For a family of block shapes within a stage, take the largest such
diameter. The one-step dependency distance from a block pin to any
of its outputs is at most \(h_j\).

Take two starting fields \(U,U'\) differing only at link \(l\).
Let \(A\) be a finite, deterministic set of update nodes \((j,W)\).
It may depend on \(l\) and the periodic schedule. It does not depend on
values of the fields or on sampled outcomes. A separate set can be
chosen for each translation class of \(l\). Define structural reachable
sets \(D_j^A\) recursively, starting from \(D_0^A=\{l\}\). At stage
\(j\), call a block active if its node belongs to \(A\) or if its pins
intersect \(D_{j-1}^A\). Copy the links of \(D_{j-1}^A\) that are not
updated, and then put every output of every active block into \(D_j^A\).
All other updated links are removed from the reachable set.

Let \(H_A\) be the full history of active block outputs, and let \(C_A\)
be the full history of all remaining block outputs. The latter may
be required to agree exactly across the two runs. Every path from
the initial changed link or from an active output to a descendant
update is structurally active. Consequently a common update has no
active ancestor and reads the same initial roots in the two runs.
Its law is autonomous. The active set includes the original cone
when \(A\) is empty.

Use the radius

\[
 R_A=\max\left\{R,\quad
    \max_{(j,W)\in A}
       \left[\max_{e\in W}|x(e)-x(l)|_\infty+R-R_j\right]\right\}.
                                                        \tag{1}
\]

For empty \(A\) omit the inner maximum. Every active output and every
reachable link at every stage has anchor distance at most \(R_A\)
from \(l\). This follows by adding the remaining stage ranges along
a path from \(l\) or from one of the marked nodes. In particular,
two histories sharing \(C_A\) give terminal fields agreeing outside
\(F_A\), the set of all links with anchors in the radius-\(R_A\)
box about \(l\).

Allow a terminal gauge transformation supported on the endpoints of
\(F_A\). Write \(\mathcal L_A\) for all links incident to these endpoints
and \(M_A=|\mathcal L_A|\). Their anchors lie within \(R_A+1\) of \(l\).
The cost is

\[
 \delta_A(Y,Y')=\min_{g:\operatorname{supp}(g)\subset V(F_A)}
       \sum_{e\in\mathcal L_A}1\{Y_e\ne(gY')_e\}.          \tag{2}
\]

The whole incident collar is included, so any mismatch created by
the gauge at the cut is charged. Outside the collar the two histories
agree and the gauge acts trivially. Thus (2) is also the corresponding
global Hamming sum with the stated support restriction.

Include every active output, every terminal coordinate of
\(\mathcal L_A\), and their complete backward dependency closures,
denoted jointly by \(\mathcal N_A\). A needed output at stage \(j\)
traces to a pin at stage \(j-1\) by a step of length at most \(h_j\).
When only one coordinate of a block is needed, include all its
outputs and all its pins. The extra distance for its other outputs
is at most \(h_j-1\), and that for its pins at most \(h_j\).
Starting from the terminal collar and tracing backwards, an anchor
at stage \(a\) is within \(R_A+1+R-R_a\) of \(l\). Incorporating
its whole generating block and its pins stays within
\(R_A+R+1\). The ancestors of intermediate active outputs obey the
same upper bound. All endpoints lie within \(R_A+R+2\). It suffices
to use schedule-compatible torus periods at least

\[
                         2R_A+2R+8 .                     \tag{3}
\]

Period compatibility means divisibility by \(\ell_0\). With this
margin the relevant coordinates, pin incidences and block nodes lift
without identifications to the chosen box. In particular, if a
representative anchor of every marked node lies within \(2R\), (1)
is at most \(3R\) and periods at least \(8R+8\) suffice.

## 2. Disintegration and monotonicity

Let \(B\) be the common block outputs in \(\mathcal N_A\), so \(C_A\)
contains \(B\). Block draws have a product-of-conditional-kernels
history law. There is no dependency edge from an active node to a
common node. One may therefore topologically order all common draws
first. The law of the active history given the common history is
a kernel \(K_U(dH_A\mid B)\) depending on the common history only
through \(B\) and on the start only through the included initial roots.
The common marginal is the same for \(U\) and \(U'\). Terminal
coordinates in the collar are read from their last block draws,
since every link has been updated at least once. Hence the cost in
(2) is a function \(\delta_b(H,H')\) of common outputs \(b\) and
active histories. There is no remaining dependence of this cost
function on deterministic initial link values.

For a particular start pair let

\[
 c_A(U,U')=\inf_{\substack{\pi\ \text{couples the two histories}\\
                               \text{with common }B}}
                \int\delta_b(H,H')\,d\pi .
                                                        \tag{4}
\]

Here only the histories in \(\mathcal N_A\) are needed. Any coupling
sharing the full common history restricts to one admitted by (4).
Conversely, disintegrate a coupling of (4) over \(B\), sample the
full common history from its law conditional on \(B\), and attach
the coupled active histories. This gives the correct two full
marginals because \(K_U\) and \(K_{U'}\) use only \(B\). Its terminal
cost is unchanged. This construction also extends to every torus
satisfying (3).

Define \(R_{T,A}\) to be the supremum of (4) over the initial roots
of the box and over the one-link start pairs and translation classes.
The global cost \(\rho_T\) of YM-GLUE6 restricted to tori satisfying
(3) then obeys

\[
                    \rho_T\ \leq\ R_{T,A}\ \leq\ R_T .   \tag{5}
\]

For the first inequality extend the local coupling and permit all
global gauge transformations in its cost. For the second, a coupling
of the original cone shares all \(C_{\varnothing}\) and in particular
shares the smaller common set \(C_A\). Its original permitted
gauge is also permitted in (2), and the costs count all affected
cut links. Thus enlargement can only decrease the exact infimum.
The same argument is monotone for \(A\subset A'\), because (1) and
the allowed gauge supports increase while the required common set
decreases. The original \(R_T\) is recovered by empty \(A\). The
global supremum over smaller tori whose sizes do not meet (3) is not
claimed to satisfy the enlarged bound.

## 3. Stability of the common-conditioned cost

Two finite-history experiments, each itself a pair of starting runs,
are to be compared on the same coordinates. Write \(P_i,Q_i\)
for their joint laws of \((B,H_A)\), \(i=1,2\). The common marginal of
\(P_1,P_2\) is \(\mu\), and that of \(Q_1,Q_2\) is \(\nu\). Suppose
the local cost function is the same in both experiments, as it is
here. For fixed \(b\), (2) is a pseudometric on read-out terminal
fields, restricted to a fixed common history, and is bounded by
\(M_A\). Let \(c(P)\) be the infimum of its expectation over pair
couplings sharing \(B\), and similarly for \(Q\).

Write \(p_i(\cdot\mid b)\), \(q_i(\cdot\mid b)\) for conditional
active laws. The conditional transport cost is measurable and one
may integrate its infimum over \(b\). In the present application,
these laws are given by finite products of positive continuous
heat-bath densities or by the piecewise-constant kernels below.
More generally this follows by compactness of the spaces, lower
semicontinuity of (2), and measurable selection of optimal
couplings. The minimum over the compact group of site gauges in
(2) is attained and is lower semicontinuous. For any fixed \(b\),
costs between two conditional pairs differ by at most
\(M_A\sum_i \mathrm{TV}(p_i,q_i)\), by gluing and the bound on the
cost of a maximal coupling of each replaced marginal.

Let \(\mu\wedge\nu\) be the measure with the smaller of the two
densities relative to any common dominating measure. Its mass is
\(1-d\), where \(d=\mathrm{TV}(\mu,\nu)\) and
\(\mathrm{TV}(P,Q)=\tfrac12\|P-Q\|_1\). The residual common masses
contribute at most \(M_A d\) to the absolute change of the
integrated cost. For either \(i\), using the common dominating
measure and denoting its two densities by \(a,b'\), the pointwise
measure inequality

\[
 \min(a,b')\|p_i-q_i\|_1
       \leq\|a p_i-b' q_i\|_1+|a-b'|
\]

gives, after integration,

\[
 \int\mathrm{TV}(p_i,q_i)\,d(\mu\wedge\nu)
      \leq\mathrm{TV}(P_i,Q_i)+d .
\]

Together these estimates give the valid bound

\[
 |c(P)-c(Q)|
 \leq M_A\left[\mathrm{TV}(P_1,Q_1)
                 +\mathrm{TV}(P_2,Q_2)+3d\right]
 \leq 5 M_A \max_i\mathrm{TV}(P_i,Q_i).
\]

The last inequality uses \(d\leq\min_i\mathrm{TV}(P_i,Q_i)\).
A separate reader of the first pin 5b1fe452c supplied the following
stronger argument, which is the bound used in the certificate.

Let \(\varepsilon_i=\mathrm{TV}(P_i,Q_i)\), and let
\(r_i=d(P_i\wedge Q_i)/dP_i\), a Radon–Nikodym factor between zero
and one on the \(i\)-th marginal history space. Begin with a nearly
optimal coupling \(\pi_P(db,dh_1,dh_2)\) sharing the common value \(b\).
Retain the submeasure

\[
          d\bar\pi =\min(r_1(b,h_1),r_2(b,h_2))\,d\pi_P .
\]

Its two marginals \(\bar P_i\) satisfy
\(\bar P_i\leq P_i\wedge Q_i\leq Q_i\). The mass discarded is at most
\(\int[(1-r_1)+(1-r_2)]\,d\pi_P=\varepsilon_1+\varepsilon_2\).
Moreover the \(B\) projections of both \(\bar P_i\) agree, since
\(\bar\pi\) still shares \(b\). The residuals \(Q_i-\bar P_i\) are
nonnegative subprobabilities of equal mass with identical \(B\)
projections. Couple them by disintegrating over this common
projection. Appending this residual coupling to \(\bar\pi\) gives
an admissible coupling for the two \(Q_i\). Deleting mass cannot
increase the cost because it is nonnegative, and replacing the
residual mass costs at most \(M_A(\varepsilon_1+\varepsilon_2)\).
Take the original near-optimal cost to its infimum and reverse the
roles of \(P\) and \(Q\) to obtain

\[
 |c(P)-c(Q)|\leq M_A\left[\mathrm{TV}(P_1,Q_1)
                               +\mathrm{TV}(P_2,Q_2)\right]
              \leq 2M_A\max_i\mathrm{TV}(P_i,Q_i).       \tag{6}
\]

This overlap argument only needs the same nonnegative bounded
measurable cost function on both experiments. No inverse
common-history density or cost of a rare conditional event occurs.
All statements of this section also hold for the identity gauge,
with raw Hamming cost.

### Uniform start grid

Use the chord distance \(d_c\) between unit quaternions. Telescoping
a plaquette product and taking its scalar part bounds the difference
of its normalized trace by the sum of the changed-link chord
distances. A link belongs to at most six plaquettes in the
four-dimensional Wilson lattice. If a block is drawn with pins
\(z,z'\), the difference in its unnormalized log densities is bounded
in absolute value by

\[
                      a=6|\beta|\sum_{e\in dW}d_c(z_e,z'_e).
\]

The ratio of normalized densities is between \(e^{-2a}\) and
\(e^{2a}\). By bounding \(|p-q|/(p+q)\) pointwise one obtains

\[
               \mathrm{TV}(\gamma_W(\cdot\mid z),
                      \gamma_W(\cdot\mid z'))\leq\tanh a\leq a .
                                                        \tag{7}
\]

For two nearby starts \(U,V\), couple the draws in \(\mathcal N_A\)
in chronological order by maximal couplings until the first
unequal output. On the event that previous outputs agree, every
remaining pin difference is a copy of a deterministic initial
root difference. Let \(k_e\) count the reads of initial root \(e\)
through such copies by the included nodes. It is fixed by the
dependency graph. A union bound on the first unequal draw proves

\[
 \mathrm{TV}(P^U,P^V)
       \leq\min\left(1,\ 6|\beta|\sum_e k_e d_c(U_e,V_e)\right)
                                                        \tag{8}
\]

for the local joint history laws. Apply (6) to two start pairs.
For a chord grid of radius \(\eta\) on the initial coordinates,
round the common off-\(l\) initial roots identically and round
the two values at \(l\) independently. The rounded pair still
differs at most at \(l\). Its value differs from the exact cost
by at most \(2 M_A\,6|\beta|\eta\sum_e k_e\). This is a uniform
finite-grid error bound for (4), even though the link mismatch
cost itself is discontinuous.

## 4. A finite approximation with genuine equal-output couplings

Take a finite measurable partition of \(SU(2)=S^3\) into cells
\(E_i\) of chord diameter at most \(\eta\), with Haar masses
\(m_i>0\) and representatives \(u_i\in E_i\). A convenient family
is the rectangular angular partition under

\[
 u=(\cos\alpha,\ \sin\alpha\cos\vartheta,\
       \sin\alpha\sin\vartheta\cos\varphi,\
       \sin\alpha\sin\vartheta\sin\varphi).
\]
Use \(\alpha,\vartheta\in[0,\pi]\), \(\varphi\in[0,2\pi)\).
Assign boundary and degenerate-angle values by deterministic
coordinate conventions. The norms of the three coordinate
derivatives are at most one, so the sum of the widths of a
box bounds its chord diameter. Its Haar mass is the product
integral of \(\sin^2\alpha\sin\vartheta/(2\pi^2)\). In particular
it can be enclosed using elementary trigonometric expressions.
Such partitions cover every possible initial link value,
including the measure-zero angular boundaries.

For each pin cell tuple and output cell tuple \(I=(i_e)_{e\in W}\),
define

\[
 \widehat w(I\mid z)=
       \left(\prod_{e\in W}m_{i_e}\right)
       \exp\!\left[\frac{\beta}{2}
             \sum_{p:p\cap W\ne\varnothing}
                   \operatorname{ReTr} P_p(\hat z,\hat u_I)\right].
\]
The hats indicate replacement of every link by its cell
representative. Normalize these weights over \(I\) to obtain a
finite probability row \(\widehat p_W\). The approximate continuum
kernel first draws \(I\) and then draws each \(Y_e\) independently
from normalized Haar on \(E_{i_e}\).

The density of this lifted kernel relative to Haar product is
constant on each output cell box. Let \(n_p(W)\) count the
plaquettes meeting \(W\), including the ones using pins. The log
density potential differs from the exact one by at most

\[
                          a_W=4|\beta|\eta n_p(W),
\]

since every plaquette has four link slots. This comparison applies
for every true pin configuration. By (7) with this potential
bound, the total variation distance of the exact kernel to the
lifted \(\widehat p_W\) kernel is at most \(\tanh a_W\).

One may further replace \(\widehat p_W\) by a rational probability
row \(\widetilde p_W\) with a certified total variation error
\(\xi_W\) uniform over its finitely many pin symbol tuples.
For example, enclose all positive weights in rational intervals
\([L_i,U_i]\) with \(\sum L_i>0\). The true normalized row has
each entry between \(L_i/\sum U_j\) and \(U_i/\sum L_j\).
Choose any normalized nonnegative rational row whose sum of
maximum absolute entry errors relative to these endpoints,
divided by two, is at most \(\xi_W\). Both the Haar masses and
the exponential weights have directed elementary enclosures.
Lifting the rational row by the same independent within-cell
Haar laws preserves its row total variation error exactly.

The resulting kernel differs from the original Wilson law in
total variation by at most \(\tanh a_W+\xi_W\). Compare the
successive draws in \(\mathcal N_A\), coupling their true and
approximate full outputs maximally until the first disagreement.
Whenever all earlier outputs agree their pins are identical,
so summing the uniform row bounds yields

\[
 \epsilon_A=\min\left(1,\
             \sum_{(j,W)\in\mathcal N_A}
                       [\,\tanh a_W+\xi_W\,]\right),\qquad
 \mathrm{TV}(P^U,\widetilde P^U)\leq\epsilon_A .          \tag{9}
\]

A rational upper bound may replace \(\tanh a_W\), for instance
\(\min(1,a_W)\). Neither a sampling assumption nor a continuous
approximation to the mismatch indicator is needed.

## 5. Finite transport computation and its lift

For the approximate law, the initial root cell symbols determine
the entire finite cell-history distribution. All transition rows
are the rational rows above. Conditional on the entire cell
history, the continuous values of **all** output link coordinates
are independent normalized Haar draws in their assigned cells.
Indeed, the probability of each cell history is the product of
its finite rows, as those rows depend only on preceding pin
symbols. The remaining density is the product of the within-cell
Haar densities. This holds for the common and active histories
jointly.

Fix a pair of initial symbol configurations agreeing off \(l\).
Let \(p_1(c,h),p_2(c,h)\) be the rational probabilities of the
common cell history \(c\) and active cell history \(h\) in the two
runs. The common \(c\) marginal is the same. Use a finite
transport array with nonnegative rational entries
\(\pi(c,h,h')\) and constraints

\[
 \sum_{h'}\pi(c,h,h')=p_1(c,h),\qquad
 \sum_h\pi(c,h,h')=p_2(c,h').
                                                        \tag{10}
\]

These are unnormalized constraints for each common history.
They require no reciprocal of a small conditional probability.

For the identity gauge, charge each terminal link whose two
cell symbols differ by one, and the others by zero. Only the
terminal active coordinates need this comparison. The read-out
nodes are fixed by the schedule. The minimum expected cost of
this finite transport problem equals the minimum *raw Hamming*
cost of the approximate continuum pair with common outcomes. For
the lower bound, every continuum coupling projects to an array
of (10), and differing symbols imply distinct actual link values.
For the upper bound, given a sampled pair of coupled cell histories,
draw every common continuous output from its within-cell Haar
law and set the two common values equal. At an active output
coordinate where the two terminal symbols agree, use one shared
within-cell Haar sample. At an active coordinate with different
symbols one may draw independently. This pairs corresponding
update-node/link coordinates one to one and uses independent
samples among distinct coordinates. Each marginal still has the
product of within-cell Haar laws conditional on its full symbol
history, and the entire common output history agrees. The raw
terminal mismatch count is exactly the symbol cost. The
continuum values really are equal in the first case, regardless
of the cell diameter.

One need not find an optimal array. Every feasible rational array
and its exact expected symbol cost furnish a directed upper
certificate. Representative distances by themselves would not
provide such a certificate for Hamming.

For a gauge improvement, one may choose a fixed permitted gauge
\(g\) for each pair of cell histories, depending only on their
symbols. Match an active terminal coordinate at edge \(e=(x,y)\)
if the relation

\[
                 g_x E_{i'_e} g_y^{-1}= E_{i_e}
                         \quad\text{modulo Haar-null sets}
\]

is certified. Normalized Haar on one cell pushes forward to
normalized Haar on the other under this map, so draw this pair of
values by that identity. The gauge is fixed when the cell history
is fixed. Independent per-coordinate pairing still preserves both
within-cell marginal products. For common terminal outputs the
values must remain shared in the two histories. Count a possible
mismatch there unless the prescribed gauge action fixes the value
throughout its cell up to a null set. Every other potentially
unmatched edge in the full gauge collar is charged one. In
particular a convenient allowed class is gauges supported at
vertices whose whole star consists of terminal active links.
Gauge matching of representative points, without the cell
pushforward condition or another exact coupling argument, is
insufficient. The identity gauge is always available.

Let \(B_A^{\mathrm{fin}}\) be a certified upper bound on the
largest cost of the chosen feasible transport arrays, over all
initial root symbol tuples and possible one-link replacements,
and over translation classes of \(l\). All of these sets are
finite. The costs may be raw or the guaranteed gauge costs just
described. The conditional cost stability estimate (6) and the
joint-history error (9), with the same common-history
constraint and gauge objective, imply

\[
               R_{T,A}\leq B_A^{\mathrm{fin}}+
                                     2M_A\epsilon_A .    \tag{11}
\]

All initial configurations are covered. If the two initial values
at the changed link fall in the same cell, their finite history
laws are identical, so the diagonal coupling has zero symbol
cost. The approximation error in (11) covers the original
continuous pair as well. A strict right side below one meets
the hypothesis of GLUE6 by (5), with minimum torus periods (3).
It gives an elementary lattice gap at least
\(\log[1/(B_A^{\mathrm{fin}}+2M_A\epsilon_A)]/(rT)\)
at the chosen coupling for a positive right side. The zero case
has the finite-range correlation consequence in GLUE6.

There is also a convergence statement for the raw criterion.
Define \(R_{T,A}^{\mathrm{raw}}\) by the same local-history
constraint and the identity gauge. Use optimal finite arrays
with the raw cost in (10). Their maximum equals the raw
criterion of the approximate continuum kernels, since every
initial symbol tuple is realized by an actual root configuration
and the lifted minimum is exact. Estimate (6) applies to both
directions of the raw cost comparison. For fixed block schedule,
\(T,A\), by taking the mesh and row errors to zero one therefore gets

\[
 \left|R_{T,A}^{\mathrm{raw}}-B_A^{\mathrm{fin,raw}}\right|
                         \leq2M_A\epsilon_A\longrightarrow0 .
\]

Consequently a strict raw contraction at a finite schedule and
enlargement admits a finite certificate of this kind in
principle. This convergence claim assumes exact optimization of
the finite arrays or a certified optimization error tending to
zero. No corresponding completeness claim for arbitrary gauge
optimizers is supplied.

## 6. Controls, limitations and next test

At beta zero the exact block law is a product of Haar samples
independent of pins. A complete covering round can share every
draw and has zero terminal mismatch. It is an exact control for
the cone and the lifted symbol program. With exact Haar-cell
masses the approximation also has this property. If rational
rows are used, they may be chosen independent of pins and their
row errors paid as in (9).

For a nonzero coupling, each enlargement trades a weaker exact
coupling constraint against a larger finite history problem and
collar. The directed error budget grows with the larger history problem,
so the final upper certificate may worsen despite the exact
monotonicity (5). The history state count grows rapidly with
the number of links and stages. The finite tests (10) are a
sufficient, computationally expensive specification of what has
to be enclosed, and a starting point for certified dynamic
reductions or explicit nonoptimal couplings.

The first missing physical result remains a strict value below
one in (11) for one schedule, one deterministic choice of
enlargements, and beta = 11949/5000. No such value is asserted.
A future computation should register the schedule, marked nodes,
finite partition, rational row error budget, coupling objective,
and decision rule before its run, with independent verification.
The running coupling and physical-stride requirements for a
continuum consequence remain those of GLUE6.
