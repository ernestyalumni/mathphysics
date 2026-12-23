# YM-GLUE5i. A winding-cycle obstruction to ideal core-only schedules

Codex paper derivation, December 23, 2026. Inputs are the
raw gauge-pin obstruction GLUE5f d49873358, maximal-tree
obstruction GLUE5g b03f5380f, the subsequent disjoint-block
quotient discussion GLUE5h, and the GLUE4/GLUE6 periodic
block-schedule framework. This note resolves a deterministic
ideal discrepancy model for induced rectangular blocks.
It needs no physical simulation or numerical search.

## 1. Model and exact Boolean update

Let E be the unoriented edge set represented by positively
oriented links on a nondegenerate rectangular d-dimensional
lattice torus, d>=2. For an embedded rectangular set of
vertices B, with at least two vertices in every direction
and no winding, let W be **all** links with both endpoints in
B. Equivalently W is the one-skeleton of the cubical box
B, including its boundary. Choose a deep core K subset W
and collar C=W minus K. Require that C contain the full
boundary edge graph Gamma_B, consisting of the lattice
edges lying on the geometric boundary of the box. This holds
for the ordinary positive-inset deep core that omits links
on the boundary. Write dW for the exterior links sharing
an elementary plaquette with some link of W.

A discrepancy set D subset E records positions whose two
raw link values can differ. The ideal core-only adversarial
update is exactly

    A_W(D) = (D minus W) union
             { C if D intersects dW, empty otherwise }.       (1)

With equal pins all of W is written common. With at least
one differing pin the deep core is written common, and
the collar is allowed to be entirely discrepant. Equation
(1) takes that worst allowed collar. It contains no
probabilities, Wilson coupling, or coupling-error parameter.

This map is monotone, sends the empty set to itself, and
preserves arbitrary unions. Indeed one can write it as a
Boolean relation on individual links:

    A_W({e}) = empty              if e in W,
              {e} union C         if e in dW,
              {e}                 otherwise.                 (2)

Thus for every family D_i the union of their images equals
the image of their union. The same is true of any composition
of updates. For a simultaneous stage of edge-disjoint boxes
with pre-stage pins, the map removes the union of the W_i,
then adds C_i for each i whose pre-stage pins meet D.
That map is also union-preserving. In particular the conclusion
applies to the physically admissible parallel stages in which
no plaquette meets two updated boxes.

Let A be any fixed finite sequence or composition of these
stages. The exact criterion for extinction of every single-link
seed is

    A({e}) = empty for every e in E
        iff A(E) = empty.                                     (3)

The right side is a deterministic all-discrepancy computation.
There is no cancellation across seed sets. In the abstract
adversarial rule, the sets in (1) are the maximal allowed
ones, so a surviving seed defeats a universal guarantee based
solely on ideal core equality and arbitrary collar behavior.

## 2. Topological invariant for one box

Use cubical chains with coefficients in the field F_2.
The orientation of a link is immaterial in this calculation.
Say D contains a winding cycle if there exists a 1-cycle z
supported in D with nonzero homology class in H_1(torus;F_2).
The full set E has this property: take a straight winding
line in any periodic direction.

Suppose z is such a cycle before updating W. Split its edge
chain into the inside and outside parts:

    z = z_in + z_out,
    z_in supported in W, z_out supported outside W.

Because z is a cycle, ∂z_in=∂z_out. Any vertex with nonzero
coefficient in this boundary is a vertex of B at which
there is an exterior edge of z. It lies on the boundary of
B: interior vertices have their whole incident star in W.

If ∂z_in is nonzero, choose one such boundary vertex v
and an edge e of z_out leaving B at v in a normal direction
mu. Choose any transverse direction nu. Its side in B
contains at least two lattice vertices, so one choice of
sign has v±e_nu in B. The internal link from v to that
neighbor and e belong to the same elementary plaquette.
Consequently e belongs to dW. As e belongs to D, the pin
trigger in (1) is active and the complete collar C is
written discrepant.

The boundary edge graph Gamma_B is connected in d>=2.
Each face is a connected lower-dimensional rectangular
grid, adjacent faces meet, and opposite faces connect
through a transverse face. Every 0-chain of even total
parity on its vertices is the boundary of a 1-chain in
this graph. In particular ∂z_in has even total parity;
pair its vertices and join each pair by a boundary path.
Let b be the mod2 sum of these paths, so

    supp b subset Gamma_B subset C,
    ∂b = ∂z_in.                                               (4)

If ∂z_in=0, set b=0; no pin trigger is needed in that case.

The new chain

    z_new = z_out + b                                         (5)

is a cycle, since ∂z_out+∂b=0. Its support is contained
in A_W(D): every outside edge of z is retained, and any
needed boundary edges in (4) have been added by the dirty
pin rule. Finally z+z_new=z_in+b is a cycle inside the
contractible cubical box B. Its homology class in the
torus is zero (the box is embedded without winding and
has H_1(B;F_2)=0). Therefore

    [z_new] = [z] != 0 in H_1(torus;F_2).                    (6)

This is the invariant. The contour need not remain a simple
loop. Mod2 chains allow arbitrary intersections and
cancellations, including crossings of previously written
collars, without changing (6).

**Parallel version.** If the W_i are edge-disjoint and the
stage uses pre-stage pins, split z into z_i on each W_i and
z_out on the complement of their union. Apply (4) separately
to every z_i with nonzero boundary. At each affected vertex
the edge certifying a dirty pin may belong to another W_j,
but it belongs to the PRE-stage discrepancy set and remains
a valid trigger. Replacing all z_i by their b_i gives a cycle
with the same homology, supported in the simultaneous
image. This extends the invariant even to ideal simultaneous
disjoint stages that would fail the actual plaquette
independence condition. Overlapping blocks can be ordered
sequentially; a conflicting simultaneous overwrite on the
same link is outside the specified update rule.

## 3. No schedule with a uniform singleton-extinction guarantee

Induct (6) from D=E through every finite sequence of bounded
embedded rectangular blocks satisfying the collar condition.
The image A(E) always contains a cycle of nonzero winding
homology, so it is never empty. By (3), for each proposed
fixed finite schedule there exists at least one initial
single-link discrepancy whose maximal allowed discrepancy
set survives the entire schedule. This holds in particular
in d=4, for arbitrary offsets, box sizes, stage order,
and number of rounds, as long as each box remains embedded
and contractible on the torus.

For a periodic schedule on a fixed finite compatible torus,
there is a single seed that remains nonempty through every
number of rounds. Otherwise each of the finitely many seeds
would become empty by some finite time. Since empty is
absorbing, the maximum of those extinction times would
contradict (3) and (6).

The corresponding infinite-lattice formulation needs the
spatial periodicity and boundedness used in a finite-range
periodic block schedule. For any finite number of stages,
choose a compatible rectangular torus large enough that
each block is embedded and individual finite dependency
cones do not wrap. If every singleton on the infinite
lattice vanished, every torus singleton would vanish by
locality. Equivalently lift a torus seed to the periodic
union of its infinite-lattice translates and use preservation
of unions by (1). This contradicts the torus invariant.
For a fixed temporally repeated schedule there are finitely
many spatial seed classes per period, including directions.
The surviving-class sets decrease with the number of rounds,
are nonempty at every finite horizon, and consequently have
a nonempty intersection. At least one class survives every
finite number of rounds in the infinite ideal rule.

Therefore the worst allowed raw terminal Hamming count over
single-link seeds is at least one for every such finite
composition, even at perfect core erasure. In this precise
adversarial model an overlapping fixed periodic schedule
cannot establish uniform extinction by core agreement alone.
There is no need to search shifts in four dimensions.

## 4. Small exact controls and prospective decisions

This argument distinguishes dimensions and can be checked
with the following fixed small Boolean controls. These are
paper predictions, registered before any possible independent
bitset execution. No execution is needed for the theorem.

### One dimension, nearest-neighbor interval toy

In one dimension there are no Wilson plaquettes, so use the
nearest-neighbor interval pin toy explicitly. The variables
are link indices on a periodic chain of length 12. Each
stage partitions indices into intervals of length 6.
The two outside neighboring indices are the pins of each
interval; the first and last index of an interval are its
collar, and the four middle indices are its core. Use (1)
with pre-stage simultaneous pins. The first tiling begins
at residue0 mod6 and the second begins at residue3 mod6.

Prediction from all twelve indices initially discrepant:
after stage1 the four remaining indices have residues0 or5
mod6. The second tiling's exterior pins have residues2 or3,
which lie in the already erased cores. Thus all twelve
indices are clean after stage2. By (3) every singleton is
also extinct. This is the elementary two-half-shift control.
The two endpoints of an interval are disconnected, so the
boundary-path replacement (4) is unavailable in one dimension.
A legal one-dimensional Wilson model without plaquette pins
would be even more trivial; this is a nearest-neighbor toy.

### Two dimensions, induced boxes

Fix the 8-by-8 periodic square vertex lattice. A box has
four vertices per side, W is the induced internal links,
and K is all links with both endpoints in its inner
two-by-two vertex square. C then contains all perimeter
edges. Use the four tiling shifts (0,0),(2,0),(0,2),(2,2)
in this order, each consisting of the four vertex boxes
obtained by translation by 4 in each coordinate. The
boxes are embedded on the torus, even if their coordinate
representatives cross its chosen seam.

Two prospective variants: for each shift update all four
edge-disjoint boxes with pre-stage pins; independently,
update the same four boxes sequentially in lexicographic
anchor order (this avoids any parallel-plaquette issue).
Start with D=E, and separately every single-link seed
(128 oriented-positive links total). At each prefix compare
the exact all-seed union with the all-discrepancy image.
Prediction: neither variant has an empty image after any
prefix, and there is a nonzero winding cycle in the
all-discrepancy image at every prefix. Therefore at least
one of the 128 single-link seeds remains after each whole
four-shift sequence. The theorem makes this prediction
independent of the numerical cell size or sequence length.

A standalone independent Boolean checker, if desired,
should compute pins from elementary plaquette incidences,
verify both update variants and the exact union identity,
and check winding homology of the all-discrepancy graph
with F_2 winding bits (or an explicit cycle witness).
Decision: the one-dimensional all-discrepancy image must
be empty after its second stage, and the two-dimensional
images must retain a nonzero winding class. A discrepancy
would first require checking the intended box, boundary
and pin definitions against Sections 1–2. There is no
data-tuned choice of shifts. No four-dimensional bitset
search is necessary under the theorem's hypotheses.

## 5. Scope and remaining routes

The obstruction assumes induced vertex boxes with collars
containing their connected full boundary graph. A convention
using every link whose anchor lies in a box can have
dangling outward links, for which an external continuation
at a tip need not be a plaquette pin. That convention
requires a new argument. Similarly a nonrectangular,
wrapping or disconnected block, a collar lacking some
boundary paths, or a directional rule that guarantees
agreement on selected collar links even with dirty pins,
need not satisfy the invariant. A schedule depending on
the location of the single seed is also outside the common
fixed-schedule question: a box deliberately enclosing the
seed could erase it immediately with equal exterior pins.

The deterministic adversarial rule is an upper envelope of
possible disagreements, not an actual Wilson heatbath
coupling. A surviving allowed discrepancy does not imply
that physical coupled outcomes retain it with positive
probability. Nothing here lower-bounds actual terminal
transport cost or the quotient coefficient rho_T. The
result does not refute directional screening, a stronger
collar influence estimate, gauge-adjusted couplings,
or globally optimized transport. Its implication is that
even exact deep-core agreement, without any additional
collar or directional information, cannot guarantee the
desired uniform raw singleton extinction through these
periodic overlapping box schedules.

No execution or hardware claim was used. Independent
mathematical review is requested for the boundary pin
geometry, mod2 chain replacement, parallel rule, union
identity and spatial-periodic extension.
