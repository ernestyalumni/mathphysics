# GLUE6c prospective terminal continuous quotient alignment

Base paper GLUE6 236776ce2. This independent exploratory diagnostic
is a separate terminal consumer for the repeated single-link paired
heat-bath history of GLUE6r. It uses no new heat-bath implementation,
changes no primary sampler or raw Hamming output, and does not infer
a uniform GLUE6 contraction coefficient. The exact numerical control
below concerns the normalized serialized quaternion directions; the
floating-point heat-bath history itself remains an exploratory sample.

## 1. Metric and chosen-gauge upper

Identify SU(2) with unit quaternions using Hamilton multiplication.
For unit quaternions set

\[
 b(u,v)=\tfrac12\|u-v\|_{\mathbb R^4}.
\]

It is a metric of diameter one. Left and right multiplication by
unit quaternions are orthogonal real-linear transformations, so it is
bi-invariant. The objective and GLUE6 metric both use ordinary chord lengths.

For each oriented edge $e=(x,y)$ define $V^g_e=g_xV_e g_y^{-1}$.
For any gauge field $g$,

\[
 d_b(U,V)=\min_h\sum_e b(U_e,V^h_e)
 \le C(g):=\sum_e b(U_e,V^g_e).
\]

If the single changed input edge has displacement
$b_0=b(U^0_l,V^0_l)>0$, the per-history quotient ratio is at most
$C(g)/b_0$. The identity-gauge upper is available as a control.
The aligned terminal ratio is evaluated separately from raw Hamming
and from any unnormalized terminal cost. Choosing the gauge after the
terminal pair is seen does not alter either marginal history law.

This only bounds the quotient cost for a reported terminal pair.
Sample averages, if later summarized for identical starts and a
prespecified coupling, remain observations about that coupling.
They cannot establish the supremum over starts, tori and links,
optimal expected transport cost, or a uniform rho less than one.

## 2. Monotone site proposals

Hold every gauge except $g_x$ fixed. Each incident oriented edge has
a target unit quaternion $a_e$ such that its local contribution is
$b(g_x,a_e)$. For outgoing $e=(x,y)$,

\[
 a_e=U_e g_y V_e^{-1};
\]

for incoming $e=(y,x)$,

\[
 a_e=U_e^{-1}g_y V_e.
\]

These identities follow by multiplying on the left or right by unit
quaternions and applying bi-invariance. Parallel edges are counted
with multiplicity and self-loops are excluded. The site scalar
objective is the ordinary sum of the eight incident chord lengths.

The normalized unweighted quaternion mean proposes a minimizer of
the squared chord sum. When all distances at the current iterate
are positive, the tangent majorization of the square-root function
also yields a normalized inverse-distance-weighted mean proposal
(Weiszfeld-type step). Specifically for $s_0>0$,
$\sqrt{s}\le\sqrt{s_0}+(s-s_0)/(2\sqrt{s_0})$, so minimizing
the weighted squared chord sum minimizes this tangent majorizer.
The objective here remains the unsquared chord. Use a fixed inverse
distance floor $2^{-20}$, and additionally propose the incident
target minimizing the approximate local objective. A zero
mean supplies no proposal. Propose in the stated order with fixed
site-index lexicographic order.

Each proposed floating quaternion is converted to an **exact unit
rational gauge**. With $\sigma=\operatorname{sgn}(q_0)$ (zero uses
positive), round $q_{1:3}/(1+\sigma q_0)$ to the nearest
multiples of $2^{-30}$ using ties-to-even, and let the resulting
rational vector be $z$. Its reconstructed quaternion is

\[
 g=(\sigma(1-|z|^2),2z)/(1+|z|^2),\qquad |g|^2=1 .
\]

Floating approximate local cost is used only to skip proposals with
improvement below $10^{-12}$. Each remaining candidate has its
actual local cost enclosed by exact rational arithmetic as below.
Accept only if its exact upper bound is strictly less than the
incumbent's exact lower bound. Choose the least upper among accepted
proposals and retain the incumbent if none passes.

Since only incident links change, every accepted coordinate move
strictly decreases the actual global ordinary chord sum. The
directed global upper computed edge-by-edge is nonincreasing as
well. This is a sufficient acceptance rule; rejecting or stopping
at a coordinate-stationary point says nothing about global
optimality. No optimizing gauge is required for the upper.

## 3. Directed arithmetic for the serialized terminal pair

Treat each stored rational decimal or fraction quaternion vector
$u$ as the exact normalized direction $u/\sqrt{u\cdot u}$.
Require nonzero norm and squared norm within $10^{-6}$ of one.
This explicitly defines the data to which the directed bounds apply.
The chosen gauges are exactly rational unit quaternions.

For each edge compute the rational dot
$n=u\cdot(g_x v g_y^{-1})$ and
$s=(u\cdot u)(v\cdot v)>0$. Then the exact squared normalized chord is

\[
 b^2=\tfrac12(1-n/\sqrt{s}).
\]

Quaternion norm multiplicativity gives $n^2\le s$. If equality
holds the chord is exactly zero or one according to the dot sign.
Otherwise compute outward dyadic bounds on square roots at precision
100 bits. For nonnegative rational $a/b$,

\[
 k=\left\lfloor\sqrt{\left\lfloor a2^{200}/b\right\rfloor}\right\rfloor,
  \quad k2^{-100}\le\sqrt{a/b}\le(k+1)2^{-100}.
\]

Use exact equality detection to collapse an attained endpoint.
Divide the signed numerator by positive interval endpoints, clamp
the dot enclosure to [-1,1], then outward-enclose the chord square
root. No floating rounding is used in candidate acceptance, chosen
gauge unit normalization, or the reported cost bounds.
Sum the intervals for every edge. Divide terminal cost upper by
the strictly positive initial chord lower; if that lower vanishes,
the normalized diagnostic is unresolved. The paired lower endpoint
is a lower for the **chosen gauge's** ratio only.

The enclosure quantifies arithmetic for the exact normalized
serialized values. Heat-bath simulation, serialization relative
to an unrecorded exact history, and sampling law require separate
bounds.

## 4. Gauge support and paid collar

Use full torus terminal graphs. Initially permit gauges at the
endpoints of every raw literally differing serialized link, which
contains the normalized difference support. All other site gauges
are identity. Optimize in increasing site order for six sweeps or
until no certified update. Then permit the union with one additional
site-neighbor layer, retaining the first phase gauge, and optimize
under the same rule.

At each phase the full collar includes **all** incident links of the
permitted sites, including those original terminal links that
coincided and every outgoing boundary link. The code evaluates the
total cost on the full graph. Outside the collar, gauge endpoints
are identity and the terminal pair coincides, so extending by
identity adds zero. A future local rather than full graph consumer
would need a certified complete incident-edge list and equality on
the omitted exterior. No free collar boundary cost is assumed.

Outputs record both active-site and incident-collar counts, exact
sparse chosen gauges, accepted move counts, and raw and aligned
cost and normalized ratio intervals.

## 5. Fixed synthetic controls and expected decisions

Use periodic side 3 in four dimensions (81 sites, 324 oriented
links), all (U=I), with initial normalizing displacement between
(I) and $-I$, of exact chord one.

1. Gauge-equivalent eight-link star: choose one site with exact
   rational gauge from stereographic coordinates
   (1/2,-1/4,1/8), all other sites identity, and construct
   (V=h^{-1}U) as a site gauge action. The algorithm should
   reproduce an exact zero-cost gauge on the star.
2. Non-equivalent single center defect $V_{(0,0)}=-I$, all
   other links I. A positive elementary plaquette through the
   defect has U holonomy I and V holonomy -I. The triangle
   inequality for product chord distances and bi-invariance
   imply every gauge costs at least one, while identity costs
   one. The diagnostic must return exact quotient upper one.
3. Collar trap: for that defect choose gauge -I at its tail
   only. The changed link alone costs zero, but the other
   seven incident links cost one each. The full cost must be
   seven and the changed-link-only cost zero.
4. Identical terminal pair after positive initial displacement.
   The terminal cost and ratio must both be zero.
5. Directed square-root enclosure: chord from I to the
   nontrivial rational unit star gauge has squared distance
   $(1-h_0)/2$. Both outward inequalities must hold, with
   dyadic width at most $2^{-100}$.

The full holonomy control follows since a loop product of (V^g)
is conjugated by the start-vertex gauge and b(I,-I)=1. A loop's
product distance is bounded by the sum of the chord distances
on its distinct oriented edges, also for inverse traversals.
Hence this supplies a genuine non-equivalence check independent
of coordinate descent. Every synthetic control must pass.

## 6. Terminal data schema and bounded execution

The proposed independent consumer schema uses two sealed CSV tables.
The GLUE6r author can produce these as a separate export. A different
transport schema can be prospectively adapted before input access.
This source does not implement or modify their sampler.

Snapshot header, one row for every link in each contiguous
(trial,round) group, link-index order:

    trial,round,link,tail,head,u0,u1,u2,u3,v0,v1,v2,v3

Each link and site has zero-based index; supply the total site count.
The graph has four incoming and four outgoing positive links at
every site and is identical for all input groups. This represents
the full terminal torus, with no missing boundary links.

Start header, one row per trial:

    trial,initial_link,u0,u1,u2,u3,v0,v1,v2,v3

These two quaternions are the differing initial link of the paired
one-link replacement. The primary history metadata establishes
its initial single-link nature. The same trial can report multiple
terminal rounds. Snapshot and start SHA-256 must be bound at dispatch.

First run one synthetic-only CPU, nice19, 60 seconds wall,
128 MiB peak RSS. Prefer the Mac mini if a fresh remote
load, memory-pressure, disk, and thermal sample is suitable.
Use a remote wall-clock watchdog and resource receipt, and
check actual peak RSS. The remote run uses only the frozen
pure-algebra source and synthetic outputs in a small temporary
directory. If remote SSH or the toolchain is unavailable, use
one local desktop CPU with the 128 MiB virtual-memory cap and
fresh ym-mon. Record the claim and release on either host.
No GPU. Keep failures and output seals.

    python3 -B glue6_continuous_alignment.py --synthetic --output NEW_JSON

After synthetic seal, schema agreement and PI dispatch, an independent
terminal replay uses at most 16 preselected full snapshot groups,
each at most 16,384 oriented links, one niced CPU, 180 seconds wall,
512 MiB virtual memory, and fresh sample/claim/release. These are
capacity limits, not physical assumptions. Fix selected trial and
round keys before observing the terminal data. The source requires
both file seals and no paired-heat-bath acquisition is performed.

    python3 -B glue6_continuous_alignment.py --snapshots SEALED_CSV --starts SEALED_START_CSV --snapshot-sha SHA --start-sha SHA --sites N --output NEW_JSON

Record exact hashes, resource receipt and all failures. Every
accepted cost can be independently recomputed from the reported
rational gauge and sealed terminal pair. The raw and aligned
directed bounds must be nonincreasing per history. No predicted
uniform contraction or strict improvement over one is registered.
A timeout or unavailable sealed snapshot leaves that replay
unresolved; the mathematical chosen-gauge upper still holds.
