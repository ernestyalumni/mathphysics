# GLUE6c held-out GLUE6r collar adapter and geometry gate

Prospective amendment to the independently verified GLUE6c
source c9d370eb4 and synthetic receipt b2e7d370e, using the
frozen primary held-out snapshot design 998220fe3. The primary
author confirmed this exact schema and execution choice before
any snapshot acquisition. No primary source modification,
primary terminal read, or physical acquisition occurred while
preparing the adapter.

## Fixed history and metric convention

Exactly trial 0, round 1, seed 7326060600, beta 2.3898, mixture
coupling, Haar start, root class (3,1), anchor (1,0,0,0),
direction 3. The root's replacement is its central negative.
These are the one preselected held-out history, distinct from
the raw primary Hamming sample cells. No trial selection by
observed cost or second history is permitted.

The native GLUE3 quaternion coordinates use the Pauli
negative-cross-product convention. For scalar and vector
coordinates (a,v), (b,w), native multiplication has vector
a*w+b*v-v cross w. The mapping

    phi(a,v)=(a,-v)

is a group isomorphism from these native coordinates to the
Hamilton convention used by c9d370eb4. It preserves ordinary
chord length and sends inversion to inversion, so it maps
the native gauge action to exactly the implemented Hamilton
gauge action. Convert every raw and initial quaternion before
any Hamilton gauge product. Emit the exact chosen gauge in both
conventions, and recompute every chosen edge cost independently
with the native negative-cross multiplication formula. The
exact directed intervals must coincide edge-by-edge.

Before any input read, check native i*j=-k and j*i=k, and a
separate noncommuting rational gauge control with distinct
i and j endpoint gauges and a generic rational unit edge.
Its converted Hamilton gauge must align exactly while omitting
the convention conversion fails.

The primary reports ordinary full Euclidean S3 chord lengths.
The GLUE6c metric is one half of that chord, giving diameter
one. The normalized terminal-to-initial ratio is unchanged by
the factor one half. The negative replacement has initial
normalized chord exactly one.

## Pure geometry gate

Independently derive the full structural T1 forward supports
from the adjacent plaquette boundaries and the deterministic
eight update classes. An updated link can differ only if one
of its retained staple neighbors differs, since identical
conditional fields share the draw in the registered coupling.
The fixed terminal forward support F_T has 1549 links as in
the prior T1 primary geometry receipt.

The permitted gauge sites V are precisely the endpoints of
every F_T link. Derive the complete collar C as every positive
orientation edge incident to V, including all incoming,
outgoing and crossing boundary edges. Gauge sites outside V
are fixed at identity. Unlike the earlier full-graph synthetic
consumer, this adapter does not increase V by another layer:
the primary snapshot specifically pays the complete fixed
structural collar and no enlarged support is authorized.

Independently reconstruct the reverse update closure of C and
every required stage forward counter; retain full link and
ordered staple-path inventories. The reader constructs adjacent
plaquette boundaries as unordered sets and walks each remaining
three-edge path from the underlying link tail to head. Check
the exact geometry.txt header/root, every global coordinate/
link index, every ordered staple path, all event and forward
sets at all eight stages, all collar links in link ID order,
vertex coordinates and free flags, and the exact geometry.json
counts/bounds/nonwrapping even periods. Require the primary
500000 global-link cap and the prior diagnostic's 16384
collar-link cap. Any missing, altered or extra key is unresolved.

The geometry gate opens only the frozen pure geometry directory
and records every file SHA-256, full collar row keys, free site
IDs and F_T IDs in a new sealed JSON, plus the noncommuting
control. Execute once on one niced desktop CPU, 120 s wall,
512 MiB virtual memory, fresh ym-mon and claim/release, no GPU:

    python3 -B glue6r_alignment_adapter.py geometry SEALED_GEOMETRY_DIRECTORY NEW_GEOMETRY_RECEIPT

This receipt must seal and be reported before primary GPU
dispatch of the held-out sample. The geometry producer is
separate from this verifier.

## Prospective terminal replay

Use exactly the primary collar snapshot and single start row
headers in 998220fe3. Accept the sealed geometry receipt,
terminal CSV, start CSV and their separate exact SHA-256.
Check the single trial/round, seed, beta as the registered
binary64 value, mode/start, initial geometry root ID, and
negative-replacement pair. Parse the primary %.17g fields
as round-tripped binary64, then use their exact rational
binary values as normalized directions. Check both the
primary floating squared-norm tolerance 1e-12 and a
conservative exact binary squared-norm tolerance 2e-12.

Verify the declared initial Euclidean chord is within 2e-12
of two and of the independent outward interval for the
unnormalized binary input distance. Its normalized half-chord
must be exactly one. Require each terminal row matches the
sealed collar key order and every actual serialized difference
lies in F_T. The actual binary Hamming count must exactly
equal the declared count. Recompute the full unnormalized
raw Euclidean chord sum with the 100-bit directed square-root
arithmetic, comparing the declared floating raw sum to its
independent interval with a fixed numerical replay tolerance
1e-9*(1+declared raw chord). This tolerance is only a floating
summary consistency check. It does not enter the exact
normalized chosen-gauge cost.

Start the exact rational gauge at identity and run just the
single registered six-sweep coordinate phase on V. Use the
frozen mean, regularized weighted mean and selected incident
target proposals and exact acceptance/interval rules of
c9d370eb4 unchanged. All 8 incident links of every permitted
site must be present. Recompute total cost on all collar
links after each sweep. Check no gauge variable outside V
was changed. The primary structural equality off F_T and
complete incident collar imply zero additional cost on omitted
edges for the identity extension; no collar cost is free.
Return rational interval endpoints for the raw and aligned
normalized costs and ratios, sparse exact native and Hamilton
gauges, accepted moves, and exact convention-replay control.

The only a priori cost decision is a nonincrease of the
chosen-gauge upper relative to the identity-gauge upper.
No below-one threshold or strict improvement is predicted.
The quotient ratio upper is rigorous for this normalized
binary serialized history given structural outside equality.
It does not bound the errors of the floating heat-bath
simulation, the expectation across unobserved seeds, or the
uniform supremum required in GLUE6.

After both geometry and primary snapshot seals, one niced
desktop CPU, 180 s wall, 512 MiB virtual memory, fresh
ym-mon and claim/release, no GPU. No remote physical payload
transfer. One attempt, preserve all errors and partial data:

    python3 -B glue6r_alignment_adapter.py align --geometry-receipt SEALED_JSON --geometry-receipt-sha SHA --snapshot SEALED_CSV --snapshot-sha SHA --start SEALED_CSV --start-sha SHA --output NEW_JSON

The primary GPU execution is a separately dispatched stage.
Passing the terminal replay provides only the exploratory
upper for this one fixed held-out paired-history outcome.
