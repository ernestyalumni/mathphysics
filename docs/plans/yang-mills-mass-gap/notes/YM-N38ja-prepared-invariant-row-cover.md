# YM-N38ja. Prepared invariant signed row cover

## Result

A complete independently verified invariant-domain cover proves the
full-spin N38g row criterion on the fixed open three-face SU(2)
Wilson corner at beta_t=beta_s=11949/5000. Its row-variance coefficient
is less than .124799. The N35 comparison follows at q=.483
(and hence q=.5), at one elementary time step, for every early
slice pin and terminal time 2<=t<=P-1 in a P-step ring.
At t=2 the second ancestor is the pin and K2 is the projection
on constants.

Stage A reduced the 1838 Cartesian feature terms to 349 rational
invariant terms and reconstructed all 47 primitive features.
Stage B certifies both orientation charts, using the full-spin
tail and both equivalent signed polynomial expressions. It has
470 accepted leaves, no uncovered boxes, and a cross-family
proof audit at c4b3ced29 accepting revision 0c144e217.

## Labels

- **Completed directed arithmetic**, with independently generated
  Grok-family certificate replay at bc9ec48c7.
- **Cross-family reviewed natural-language proof**, accepted by
  Claude Opus at c4b3ced29. The plan's status for such proofs
  remains conjectured until formal verification.
- **Open extensions**: connected spatial gluing, pinned lateral
  boundary estimates, and a continuum bound at a fixed physical stride.

## Evidence

Mathematics: YM-N38j Sections 1--3 and N38i's signed row proof,
using the actual exponential magnetic Gram and the full spin
tail d=7116/10^6. The independently verified N38j dictionary
has SHA-256
777ab980542e324ef884b38153ac63fd4d8943e75642f0e74d461281f5ae936b.
Use that exact file; the independent checker may verify each
invariant-to-Cartesian expansion as an additional guard.

Registration at 17703e626, primary source at d447c0713.
Command (from the evidence directory):

    python3 -B invariant_cover.py GRAM_CSV N38E_DIRECTORY INVARIANT_DICTIONARY OUTPUT_JSON

The two signed representations differ by exact determinant
and unit-sphere polynomial identities. Both evaluate a^p
(1-a²)^(q/2) with sharp stationary magnitude-square candidates
and outward square roots, signed dot powers and the
normalized Gram determinant. The maximum of their interval
lower bounds is an enclosure. The registered traversal
uses two orientation charts, closed dyadic widest-first
subdivision, 12000 nodes, depth 36, 240 s wall time and a
512 MiB address-space cap on one niced CPU. An upper
determinant below zero is the only exterior discard;
every other terminal disposition remains in the prefix
certificate. A complete independently checked partition with
only valid pass or exterior leaves is necessary for global PASS.
Checkpoint at the registered frequency, preserve a wall-time
stop and do not extend the cap. Source syntax was parsed
without importing or executing the numerical module.

## Not done / not checked

The complete arithmetic cover is independently verified and the
paper argument has passed cross-family review. No formal proof
has been produced. The separate N38i Cartesian cover has 891
verified accepted leaves and other pending trees, and remains
partial. No gluing theorem for corners sharing an edge follows
from the verified whole-corner result.

## Resume here

The connected two-corner shared-edge graph requires control of the
relative frames, including its six-link loop that is absent from the
product of separate corner invariant algebras (N40). A tighter
single-corner row bound would increase the available margin, but
cannot replace this connected-graph calculation. Future cover runs
need separate preregistration and independent source freeze.

## Stage B primary acquisition

Registration 17703e626 and source d447c0713 preceded all
acquisition. Another model-family verifier was independently
frozen by the PI before output. The registered command ran once
with one niced monitored CPU, wall cap 240 s and 512 MiB address
cap. It completed within the cap with exit status zero. No
threshold, coefficient representation, parameter grid, source,
or resource limit was changed and no retry was performed.

The complete primary JSON is
`ledger/evidence/YM-N38ja/cover-primary.json`, SHA-256
`95941f133e2ee97db663b3c73b981f04049757832972f48f432bb761744a2b94`.

| Factor-preserving terms | Symbolically reduced terms |
|---:|---:|
| 4075 | 1359 |

| Processed nodes | Pass leaves | Exterior | Depth stops | Pending |
|---:|---:|---:|---:|---:|
| 938 | 470 | 0 | 0 | 0 |

The primary result is a complete positive cover of both
orientation-root rectangles, subject to its directed arithmetic
and chart proof. The minimum pass lower is the strictly positive
integer 264754015809073596163 divided by 2^80 (about 0.000219).
All 470 leaves pass using the symbolically reduced polynomial;
455 also pass using the factor-preserving representation.
There are 224 leaves in mask zero and 246 in mask one; maximum
depth is 14. The original N38i Cartesian cover's pending trees
are separate, and are not silently reclassified. This new
cover is the prospectively distinct invariant-polynomial test.

The independent verifier subsequently checked every accepted leaf
and both complete prefix trees. The finite proof is recorded below.
The primary CPU slot has been released.

## Independent verification and strict conditional bound

The Grok-family reader was frozen at 19837eb13 before the
primary acquisition. Its independent reconstruction and
ARM64 replay completed at bc9ec48c7, with the verdict in
`ledger/evidence/YM-N38jar/verdict.json`. The sealed primary
hash above matched, as did the N39d Gram, invariant feature,
and state hashes. The independent evaluator regenerated
both signed expansions (4075 and 1359 terms) and verified
all 470 accepted leaves, covering both root rectangles in
full. The prefix count was 938 processed nodes, with no
pending, exterior, depth-stop, or erroneous rows. Its
minimum directed lower was the strictly positive integer
264754015809075499243 divided by 2^80. Thus the independently
verified complete invariant-domain conclusion is P>0.

Here is an explicit strict margin in the physical row
criterion. Use the notation of N38g, equation (1), and let
u and V be the truncated row mean and variance. The
registered outward tail is d=7116/10^6. The cross-family
proof audit (c4b3ced29) observes that the earlier N38d kernel
floor is unnecessary. Since P>0 and V>=0, u-4d never vanishes.
The sign is constant on the connected configuration space
SU(2)^3, and its Haar mean is 1-4d>0 by orthogonality of
nonconstant Haar features to the constant. Thus u-4d>0
and sqrt(8V)<u-4d. If mu and sigma are the full row mean and
standard deviation under the true magnetic one-slice
probability, N38g (3) gives mu>=u-d and sigma<=sqrt(V)+d,
so

    mu-sqrt(8)*sigma > (3-sqrt(8))*d > 17*d/100.

The last inequality uses sqrt(8)<283/100. The full mean
also has the global upper

    mu <= 217171594615585727904125/151115727451828646838272
       < 3/2.

This is the mean_hi column at coupling 11949/5000,
case global, line 50 of
`ledger/evidence/YM-N38h/row-control.csv`. The generating
source is `ledger/evidence/YM-N38h/row_bounds.py`, lines
131 and 170-174 (absolute mean-departure bound with the
tail added). The global unresolved flag of that older
row refers to its ratio test, for which the signed cover
is now supplied. It does not invalidate its outward
mean bound.

This strict margin alone proves e<=1/8, hence v<=4/7 and
the N35 comparison for q>=16/33. The directed global mean
upper permits the additional improvement below.

Dividing the strict margin by mu and squaring now gives
a uniform upper for the N38g row coefficient e,

    e <= E = (1-17*d/150)^2/8
      = 155998076626561/1250000000000000
      < 124799/1000000 < 1/8.

N38g bounds each conditional direction's row diameter by
v(e)=(sqrt(e*(1+e))+e)/(1-e), increasing for 0<=e<1.
For vstar=57069/100000, the exact rational comparisons
vstar*(1-E)-E>0 and
(vstar*(1-E)-E)^2>=E*(1+E) show v(e)<=vstar.

In the notation of N35/N38g, centered K1<=vstar^2 I and
K2>=0, with both fixing constants. Consequently the
one-stride comparison (1+q)K1-K2<=qI follows for any
q at least vstar^2/(1-vstar^2). This sufficient threshold
is exactly 3256870761/6743129239<483/1000. In particular
the original q=1/2 target and the stronger q=483/1000
hold at the isotropic benchmark under the stated N38g/h
finite analytic premises. This is one sufficient
constant; no optimality is asserted.

This establishes a full-spin conditional comparison for
the ordinary Wilson ring on the fixed open three-face
SU(2) spatial corner at beta_t=beta_s=11949/5000, for
stride one, the permitted early pin and time indices.
Spatial gluing, a uniform full-slice estimate along a
running-coupling sequence, and the continuum mass-gap
proof remain open. The primary calculation and its
independent cross-family replay are complete. Both
machine slots are released.
