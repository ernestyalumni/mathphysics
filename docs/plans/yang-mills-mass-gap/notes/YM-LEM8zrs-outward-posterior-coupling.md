# YM-LEM8zrs. Outward adaptive coupling of one-step native posteriors

## Proposed result

The adaptive exploration of LEM8z, under its hereditary local TV
and ordinary joint-tail hypotheses, also yields a **single coupling**
of the actual finer posteriors of a coarse heatbath pair, with
exponentially small probabilities of disagreement at distant fine
cells. Run the exploration outward from the changed observed coarse
cube, rather than inward from the exterior of an observed collar.
No posterior independence of the actual tag variables is assumed.

The resulting averaged agreement probabilities pay the localized
coupling premise of the reverse fine variance comparison CMV2
(at the dependent packet tip 17628c2d4), for an ordinary Wilson
one-step native kernel at fixed \(L,J\).
It can replace the separate hereditary score or tail conditional
information premises CMV3/CMV4 in this one-step setting.
The posterior and coarse variance hypotheses of CMV2, and
generalization to actual multilevel induced input laws, remain open.
No measurement or Lean execution. Paper candidate pending review.

## 1. Coarse heatbath pair and joint tails

Fix the ordinary Wilson fine input with mesh \(a_{k+1}\)
and the actual native kernel with odd integer
\(L=a_k/a_{k+1}\ge3\), patch order \(J\ge4\),
and fixed positive noise penalty. Use the same ordinary
tree-gauge coordinates and tag representation as LEM8y and
the exact partially observed posterior audit in LEM8zr
(d4593d1ce). Here the two fine posteriors are fully observed:
sample \(Y,Y'\) conditionally independently under the ordinary
coarse output law \(\nu_c\), agreeing off a coarse cube
\(W\) of side \(v\). Then \(Y,Y'\) each have marginal law
\(\nu_c\), and their fine-and-tag posteriors are
\[
     \pi_1=\operatorname{law}(U,t\mid Y),\qquad
     \pi_2=\operatorname{law}(U,t\mid Y').
\]
All local observation factors supported off \(W\) agree in the
two versions, whereas observations inside \(W\) can differ
arbitrarily. In particular, around a comparison block whose
entire neighborhood avoids \(W\), the reference chart is the
same for the two posteriors. The fully observed laws are
a special case of the local TV comparison of LEM8z (2)
with the support and conditioning clarifications in LEM8zr.
The comparison holds on such an observed-good patch
uniformly under common small fine pins in the enlarged window,
arbitrary farther fine pins, and no affected tags pre-exposed.

The coarse observed bad-face joint bound (LEM8yr (7))
applies to either fully observed field and hence to the
goodness tests on their common exterior. For the intrinsic
fine-deviation witnesses away from \(W\), the local reset
(LEM8y (4)) conditional on the full corresponding observed
field supplies the joint tails for each eventual recovered
posterior sample. These are the exact joint tails in
LEM8z Sections 2, 4, without any assumption that the two
posterior fields sampled in a coupling are independent.
In particular on the full experiment averaged over the
heatbath pair, \((U_1,t_1,Y)\) and \((U_2,t_2,Y')\) have
the ordinary actual fine-output joint law respectively.

## 2. A single outward exploration coupling

Let \(\ell=\lceil K\beta\rceil\) as in LEM8z, with \(K>0\)
fixed large. Partition the entire fitting periodic coarse torus
in each coordinate into intervals with lengths between
\(\ell\) and \(2\ell\), by taking intervals of length \(\ell\)
and appending the final remainder to the last interval.
Take products of these intervals as exploration blocks.
For \(m\) coarse sites per side, assume the period large
enough to permit the indicated block margins.
This periodic partition has a bounded degree neighbor graph,
using periodic max block-grid distance. Its minimum side
\(\ell\) is large enough to make every factor and every local
branch-witness support intersect only blocks of graph diameter
at most one. The comparison estimate of LEM8z (2) is unchanged
up to its constants for rectangular blocks of these sizes:
the free comparison block is at most \((2\ell)^4\) cells,
with windows padded by fixed multiples of \(\ell\).
The two shell distances remain of order \(\ell\), the
union bound is \(O(\ell^4)\), and the convex covariance
comparison only uses the support distances and bounds on the
number of shell cells.

Take \(R,q\) as in LEM8z, with \(R\) large enough for
the full observed-test window, any reset neighborhoods and
branch-witness supports, and \(q\ge5\).
Let \(I_0\) be the blocks meeting \(W\) enlarged by
a fixed number of block steps (for example \(R+2\),
increasing \(R\) if necessary). This covers all blocks whose
entire local comparison window could read an observation
changed in \(W\). It has physical enlargement at most
\(C_R\ell a_k\) beyond \(W\), with constants fixed at
\(L,J\). Start the infected set \(I=I_0\), with no fine
variables or tags initially revealed anywhere. The test
regions of subsequent blocks outside \(I\) depend only on
identical observations.

Repeat the following adaptive construction over the *entire*
periodic block graph. Choose an unclassified block \(B\)
outside \(I\) within distance \(q\) of \(I\). If its
observed-goodness test fails, classify it as a seed and
add its radius-\(R\) neighborhood to \(I\), without revealing
its fine variables. Otherwise its enlarged comparison window
contains no previously revealed bad seed: \(B\) lies outside
the radius-\(R\) expansion of every such seed. The only
previously prescribed fine values there are identical pins
inside the common-good threshold. Use LEM8z (2) to couple
the actual marginal conditional law on that block's free fine
coordinates, given each marginal's own fine reveal history.
The comparison estimates keep all affected local tags
unexposed. A mismatch is a random-failure seed. An equal
draw failing the common-pin smallness threshold is an
intrinsic-failure seed. Both failure cases expand \(I\)
by the same radius-\(R\) neighborhood. Other queried
blocks are classified common-good without expansion.

Unlike the inward proof there is no protected outer
boundary and no termination on crossing a predetermined
radius. Continue until every block in the exterior
\(q\)-band of \(I\) is classified common-good
(the band can also be empty once \(I\) fills the torus).
The construction stops after finitely many classifications
with monotone \(I\). As in LEM8zr Section 4, every chosen
next block is selected measurably from the combined history,
and the prescribed marginal conditional kernels given
their own previous pins imply the martingale identity for
each marginal's remaining assigned expectation. Completing
both hidden fields by any coupling of their remaining laws
preserves their individual full posterior distributions.

Let \(I_{\rm fin}\) be the final infected set. We can
complete this coupling so that all fine coordinates in blocks
of distance greater than \(q\) to \(I_{\rm fin}\) agree.
Indeed if such blocks exist, the layer of distance three
separates them from \(I_{\rm fin}\). Every block in the
layer and its fixed neighboring supports consists of common
small fine pins with the same observed-good neighborhood.
Exactly as in LEM8zr Section 4 and Patch.lean 142–149,
165–174 at November pin
c1bb5a5566b2bad9d593980d470439f815895317,
the tags based in the middle layer are dummy uniform
variables, since their incident frame and predictor factors
are on the complete good branches. They can be sampled
identically. The remaining factors on the outer side of that
separator have all observations equal, and every previously
revealed fine pin there is common-good. Thus the two
remaining conditional laws on the entire separated outer
part agree by finite-range factorization with the full
separator pinned. Sample that entire outer part identically
and complete any remaining inner conditional variables.
If there is no region beyond distance \(q\), the asserted
outer equality is vacuous and completion still preserves the
marginals. This argument does not condition on a selected
success radius or optimize the coupling separately for each
target block.

In particular a mismatch in a target fine-variable block
\(B\) can occur only if \(B\in I_{\rm fin}^{+q}\).
The auxiliary gauges removed by the per-cell tree gauge
can be coupled identically afterward. In the finer ordinary
law the fixed root tree gauges are independent product Haar
coordinates once active link variables are used. The
integrated observation kernel is invariant under the
transformations that are identity at the coarse roots,
so these auxiliary coordinates remain independent of the
active field and observations in each posterior.
Restoring them with the same draw in both marginals
makes original tree links agree everywhere and makes every
original active link agree wherever its tree-gauge
representative agrees, even for links crossing a cell
interface. Hence the coupling conclusion is about exact
original fine-link coordinate equality (apart from the
coarse-cell assignment of their bases), as required by
CMV2, not merely equality modulo gauge.

## 3. Joint seed bound and reach probability on the torus

For any deterministic set of \(s\) distinct exploration
blocks, the probability that all become seeds in the
outward construction is bounded by
\[
               \mathbb P(\text{all \(s\) blocks seeds})
                                    \le e^{-c_1\beta s}.         \tag{1}
\]
This is the same proof as LEM8z (3), with the two
actual fully observed marginals just described. For
observed-bad seeds, the enlarged comparison neighborhoods
can be greedily separated by retaining a fixed fraction
at the block-grid scale. There are \(O(\ell^4)\)
possible witness faces per selected block. The joint
ordinary observed-tail bound applies to their deterministic
choices. For intrinsic seeds, the recovered full hidden
marginals, the common observed-good tests and the unpinned
reset at the intrinsic threshold give product suppression
after the analogous packing. For random-failure seeds,
the conditional probability is at most \(\epsilon_\beta\)
given every past joint history at the moment of an
eligible query. The ordered marked-query supermartingale
of LEM8zr Section 5 gives \(\epsilon_\beta^s\) on any fixed
set of such seeds. Then allocate into the four categories,
use Holder and sum over at most \(4^s\) partitions.
The fixed packing losses and polynomial-in-\(\ell\) factors
are absorbed into (1) for sufficiently large \(\beta\).
The maximum block width \(2\ell\) changes these constants
by bounded factors only.

For each new seed, its chosen block was within distance
\(q\) of the infected set just before its classification.
It consequently has either a link to \(I_0\) of length at
most \(q\), or an earlier seed-parent within \(R+q\)
block-grid steps. Any seed-ancestry chain is simple by
chronology. If \(I_{\rm fin}^{+q}\) reaches a block with
distance \(d\) from \(I_0\), there is such a chain with
length at least \(d/(R+q)-C\) for a fixed endpoint cost.
More specifically, the final enlargement and band can
cover at most \(R+q\) additional steps after the last
seed, and each successive seed adds at most that many
steps. These statements use graph distance on the
periodic block graph and continue to hold if the infected
set wraps around the torus.

There are at most \(C(v/\ell+1)^4\) first seed blocks
within the initial boundary neighborhood of \(I_0\);
its coarse-coordinate width is at most \(v+C_R\ell\)
in each axis. The enlarged neighbor degree is bounded
independently of \(m\). For \(d\) larger than a fixed
constant, a connecting path contains a prefix of length
at least \(\lfloor c d\rfloor\), with \(c>0\) decreased
to absorb the endpoint cost. Union over the starting
blocks and possible prefix paths, and apply (1) to their
distinct seed sets. Thus
\[
 \mathbb P(I_{\rm fin}^{+q}\text{ reaches block distance }d
                                       \text{ from }I_0)
           \le C(v/\ell+1)^4\exp(-c_2\beta d)                   \tag{2}
\]
for sufficiently large \(\beta,d\). If the torus permits
no such path the probability is zero. The prefactor is
a count at the initial cube, not a count of all targeted
far blocks; (2) controls the maximum radial extent of the
same single coupling.

## 4. Physical near cube and CMV2 averaged premise

Choose the near fine cube \(V_0\) of physical side
\(U=u a_{k+1}\) to contain the changed observed coarse cube
and its link endpoints with a fixed physical inner margin
\(b>0\) in every coordinate. The fine coordinates compared
in CMV2 are their original link-coordinate base cells.
The near fine cube can be chosen with the aligned offset
\(Ly-d_0\) used there, allowing integer rounding.
Assume the fine and coarse cubes fit the torus with
this margin, and \(U\) and \(v a_k\) lie between common
positive constants. For any disjoint far piece \(T_j\subset
V_j\) from CMV3 with \(r=\|j\|_\infty\ge1\), the geometric
argument of CMV3 (4) gives its physical distance from the
changed observation region at least \(b+(r-2)_+ U\).
The region \(I_0\) extends beyond the observation cube
by at most \(C_R\ell a_k\).
In the centered \(L\)-cell tree gauge the base site of
a fine link is assigned to a coarse-cell center at distance
at most \(a_k\) in max-distance. This adds only a fixed
one-cell margin when translating the far fine piece to
its possible coarse exploration blocks.

Each block side is at most \(2\ell\) coarse cells, so
physical distance from the initial infected set yields
block distance at least
\[
             \frac{b+(r-2)_+U}{2\ell a_k}-C_R'
\]
for a fixed endpoint correction. In fact a shortest
periodic block-grid path of length \(d\) can span at most
\(2\ell(d+1)a_k\) in max-distance, and the initial
\(O(\ell a_k)\) enlargement was already paid.
For sufficiently fine physical cutoff with
\(\ell a_k=o(b)\), decrease the positive constant in
(2) to absorb this endpoint correction. This is possible
uniformly in \(r\ge1\).
The event that any original fine coordinate of \(T_j\)
is mismatched is contained in the event that
\(I_{\rm fin}^{+q}\) reaches this distance.
Using \(\beta/\ell\ge1/(K+1)\) for \(\beta\ge1\)
therefore gives
\[
 \mathbb P(F|_{T_j}\ne F'|_{T_j})
 \le C(v/\ell+1)^4
          \exp\!\left[-c_3\frac{b+(r-2)_+U}{a_k}\right].         \tag{3}
\]
The probability is on the actual coarse heatbath pair and
the coupled ordinary finer fields, recovered by shared tree
gauges as above. The path count in (2) already controls
reaching any such target, so no extra target-size union or
factor equal to the distant physical volume enters (3).

Choose any fixed \(\alpha>0\).
For sufficiently small \(a_k\) with \(U\) bounded below,
\(c_3 U/a_k\ge2\alpha\). Thus (3) is bounded by
\[
           \delta_k e^{-2\alpha r},\qquad
   \delta_k=C e^{4\alpha}(v/\ell+1)^4 e^{-c_3 b/a_k}.             \tag{4}
\]
The power prefactor is at most a constant times \(a_k^{-4}\)
for \(v a_k\) bounded above. Along fixed-stage logarithmic
running \(\beta=O(\log(1/a_k))\), one has
\(\ell a_k\to0\); (4) is smaller than every mesh power at
fixed \(L,J\), with \(b>0\) fixed. This is precisely the
averaged local posterior coupling input of CMV2 (5), in its
partition-piece form established in CMV3. It is not a
worst-observation coupling bound, since both the observed
and intrinsic seed probabilities used their actual joint law.

## 5. Remaining variance and native-history issues

The construction supplies an averaged one-step fine posterior
comparison for the actual noisy channel with **ordinary Wilson**
finer input, under LEM8z's local reset and convex-chart TV
hypotheses. If a coarse inequality has a nonzero *worst*
oscillation defect, CMV2 still needs its separate pairwise
conditional-mean oscillation bound, or the period-weighted
alternative in CMV5. The two variance hypotheses of CMV2
are substantive additional inputs. In particular small
probabilities of local posterior defects need not alone give
a uniform block gap on a physical-size posterior cube.

The constants of (1)–(4) can depend on small chart thresholds,
\(L,J\) and all fixed kernel parameters. The actual intermediate
induced native laws require a genuine analogue of LEM8y's
reset/coercive conditional comparison and joint tails before
the argument can be repeated for them. A one-step ordinary law
cannot be substituted for a selected intermediate law in the
full native history. There is no unconditional fine weak
inequality or continuum spectral conclusion in this note.
