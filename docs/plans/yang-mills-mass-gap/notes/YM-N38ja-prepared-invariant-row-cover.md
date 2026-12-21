# YM-N38ja. Prepared invariant signed row cover

## Result

Stage A of N38j reduced the 1838 original Cartesian feature
terms to 349 rational invariant terms and independently
reconstructed all 47 primitive physical feature polynomials.
A fully specified Stage B signed interval cover now uses this
verified dictionary and the original N38i full-spin tail.
Both the factor-preserving and symbolically reduced polynomial
representations are retained, with exact scalar-factor ranges
on the normalized-dot Gram domain. The source is frozen.
No Stage B data have been acquired.

## Labels

- **Design and source freeze**, motivated by the verified partial
  primary cover N38i and the exact Stage A dictionary.
- **Derived conditional test**: if the complete invariant domain
  is certified nonnegative, the N38g true normalized Wilson
  row criterion passes at the fixed isotropic three-face corner.
- **Unresolved** at the whole-corner level. No sign, continuum
  estimate or new measurement is asserted at this checkpoint.

## Evidence

Mathematics: YM-N38j Sections 1--3 and N38i's signed row proof,
using the actual exponential magnetic Gram and the full spin
tail d=7116/10^6. The independently verified N38j dictionary
has SHA-256
777ab980542e324ef884b38153ac63fd4d8943e75642f0e74d461281f5ae936b.
Use that exact file; the independent checker may verify each
invariant-to-Cartesian expansion as an additional guard.

Registration at 389ea202b, primary source at cd76a6bcb.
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

No independent Stage B verifier is frozen yet, no arithmetic
or coverage result, and no hardware claim. No code or
parameter should be silently corrected after acquisition.
The parent Stage A dictionary and the 891 checked primary
Cartesian leaves are valid separate results; neither
certifies the invariant-cover conclusion.

## Resume here

Send the generic mathematical registration and input schemas
to another model family for a fresh independent evaluator and
prefix checker. Freeze it before executing the primary under
the registered resource discipline. Check coefficient
identities, determinant domain and scalar stationary ranges.
Keep every partial or failed disposition, verify all accepted
leaves, and require complete verified coverage before
reporting the finite-corner sign.

## Stage B primary acquisition

Registration 389ea202b and source cd76a6bcb preceded all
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

The independent verifier must check every reached leaf and
both complete prefix trees before program reliance on the
global sign. If that succeeds, the signed polynomial criterion,
together with the previously stated finite N38g/h analytic
premises and full-spin tail, gives the actual ordinary-Wilson
isotropic one-stride N35 comparison at q=1/2 on this fixed
open three-face corner. The finite analytic premises and the
spatial-volume and continuum gaps remain separate obligations.
The primary CPU slot has been released.

## Independent verification and strict conditional bound

The Grok-family reader was frozen at 5b625ff97 before the
primary acquisition. Its independent reconstruction and
ARM64 replay completed at 8575f826e, with the verdict in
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
registered outward tail is d=7116/10^6. The full electric
kernel's positive floor 307147677/10^9 from N38d, used in
N38h, exceeds 5d. Thus u-4d>0 and P>0 implies
sqrt(8V)<u-4d. If mu and sigma are the full row mean and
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
