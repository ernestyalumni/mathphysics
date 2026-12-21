# YM-N41F11 independent cap-two uniform sign certificate

**Prospective source freeze.** This is the independent exact verifier of
the F11 cap-two stereographic signed proof. It reads the separately sealed
six Fourier moment tables and sign certificate; it does not generate
physical moments or import primary chart, subdivision or Bernstein
code. The F1b complete Cartesian-verified basis map is pinned at
3005e76d0 and its independent identity source at d637b3450, with map
SHA-256 e90b64c570e147c21da1aa6a1bceec5dd0b9d2498dc75b22b0fde9df179f549c.
The independent affine falling-factorial proof at e7f2dadd9 and the
simplex design at 80690015b provide the representation. C0s e25827f52
and C0t 95f581768 fix the three five-test finite allocations, with separate
pointwise rounding error 2e-14. C0u 7fd19b2cd fixes an additional
three-test combined allocation before physical input.

## Exact independent checks

1. Read all 8,154 Gaussian-rational Fourier entries and the entire
   13,943-entry sparse F1b map, check fixed headers, keys, row order,
   cardinalities, rational reduction, mean degree, all map columns,
   triangle/color bounds and the map digest. Independent exact sparse
   multiplication reconstructs all six invariant moments. All resulting
   imaginary coefficients must vanish. Compare every one of the 8,154
   real invariant positions, including zeros, against the primary table.
2. Square M plus/minus epsilon directly in invariant monomials before
   opening the stereographic parametrization. The oriented volume
   factor may appear squared in this intermediate polynomial. Evaluate
   it by its explicit Cartesian triple product, with no chart-side
   reduction or approximation. Each local total degree is at most
   four in quaternion coordinates. Every cleared positive denominator
   is a power of 1 plus a sum of coordinate squares. By C0s,
   M_K >= .559576, hence rounded M minus epsilon >= .559576-2epsilon
   > 0. These are assumptions on the separately established physical
   finite coefficient error and mean bound. The verifier does not
   independently establish that error or identify the supplied physical
   Fourier table with the Wilson law.
3. Build each signed lower polynomial with exact rational thresholds
   and directed rounding allowances. The three budgets, in target order
   e0,e,u,w0,w, are (.03,.04,.06,.025,.22),
   (.045,.09,.05,.07,.22), and (.04,.06,.07,.04,.24).
   For e0,e,u, use (1+t)(M-epsilon)^2 minus the appropriate raw
   moment minus epsilon. For w0,w use U+Z-V-3epsilon
   minus (1-t)(M+epsilon)^2, with U0,V0 in the w0 test.
   Denominators clear to a positive common multiple of the fourth
   powers of the three stereographic denominators. For C0u, use combined
   targets u=.074, ell=.245 and S=.171. Its other two lower tests are
   .245(M-epsilon)^2+Z-.6V-.4V0-2epsilon and
   (1.75+.171)(M-epsilon)^2+Z-1.75U0-.85V0-.15V-3.75epsilon.
   The corresponding upper tests use M+epsilon and plus error charges.
4. Independently form the 12 initial product-simplex cells of each
   chart by permutations of coordinate-order vertices. Reconstruct the
   exact binary midpoint children from preorder tokens. A P leaf
   is never accepted from a claimed inherited minimum. Directly
   compose the original cleared power polynomial with the affine
   vertices of that leaf. With degree 8 in each group, apply the
   falling-factorial formula from e7f2dadd9 and count all 66,825
   coefficients. For efficiency this is a positive-denominator integer
   tensor transformation. If v clears the vertex denominators and
   m=8, the affine powers have common scale v^m and the falling
   factorial matrix has scale m!. Three integer matrix contractions
   compute all exact coefficients, including zeros. An accepted
   leaf requires minimum >= 0.
5. A FAIL needs a six-coordinate exact rational witness within its
   initial simplex and the strictly negative *upper* signed expression
   computed directly at the original un-cleared invariant arguments.
   Check its reported exact value and positivity of the actual
   directed mean endpoint. Every root and tree must obey the frozen
   limits, counts, identities and manifest input digests. Unresolved
   leaves remain visible. A target passes only when all 96 roots
   across all eight charts pass. A budget passes only if all of its required targets
   pass (five separate, or the three combined). Partial chart collections produce unresolved
   whole-domain targets unless a valid witness establishes failure.

## Frozen interface and resource plan

The independent verifier uses Python 3.10 or later and the existing
python-flint integer matrix library. No installation or model call
is needed. The CLI is

    python3 f11_independent_certificate.py FOURIER.csv J4.csv NEW_RECEIPT.json CHART_DIR [CHART_DIR ...]

Each directory contains its manifest, complete invariant.csv and
all root files for the manifest's nonempty selected budget and target
lists. Inputs and certificate files are read-only. The receipt
reports exact smallest leaf-control values and upper witness values,
chart statuses, whole-domain target statuses and allocations.

Root certificate names are root-{budget}-{target}-{chart}-{root:02d}.json.
The root contains budget, target, chart, root, bound, status, tokens,
witness, nodes, certified_leaves, unresolved_leaves, max_depth. The
manifest includes fourier_sha256, conversion_sha256, invariant_sha256,
epsilon, budgets, targets, chart, max_nodes=64, max_depth=10, statuses
and complete. Precreated U leaves count as unresolved yet need not
have been visited. Each split [group,i,j] replaces vertex j on the
left and i on the right. A witness carries parameters and upper as
canonical rational strings. The checker separately derives status
from the certificate itself.

Before any physical input is opened, run the frozen independent
synthetic affine controls in f11_independent_controls.py under a
separate CPU claim. These compare exact weighted evaluations at
an interior and boundary probe of full/nested cells, constant
positive and negative certificates, and seven scalar orientation
components. Prediction is all pass and the deliberately negative
constant is rejected. Use 120 s/512 MiB for this pure algebra control.
A later certificate replay may be staged by chart with a prospective
per-chart 900 s/1 GiB, one low-priority CPU cap and a fresh resource
sample. If a stage exceeds the cap, retain the output/status and leave
its sign unresolved until a separate reviewed resource/design
amendment. No physical-table reads, controls or validator execution
occurred before this freeze. Another model family must independently
review the physical sign certificate before relying on it.

A successful replay establishes only the corresponding finite
cap-two directed inequalities conditional on the physical constant
and moment inputs. It does not prove the full-spin or continuum gap.


## C0u paper check

The common-rotation terms in N41 (16) obey B^2 <= b_A b_B, where
b=e^0+(3/5)e^perp, since (3/5)^2>1/3; likewise J^2<=j_A j_B.
Then (B+J)^2 <= ell_A ell_B by Cauchy--Schwarz. Young's inequality
with lambda=1/4 and u<=.075 bounds the A axis by
a_A=1.25e_A^0+.375w_A^0. Using ell<=.25 gives the weights
(2.75,.15,1,.15) of S=2a+.25ell on the four mutually orthogonal
(e^0,e^perp,w^0,w^perp) projections. The weighted projection norm
has difference at most sqrt(2.75)h; ell uses h and u uses m.
From the exact ANOVA raw ratios, e^perp+w^perp=(V-V0)/M^2,
ell=(.6V+.4V0-Z)/M^2, and
S=(1.75U0+.85V0+.15V-Z)/M^2-1.75. The sums of absolute
raw-coefficient charges are 2 and 3.75. C0u's rational square
ceilings propagate strictly below its specified full upper bounds.
The resulting true-row comparison is conditional on completing all
three finite signs and verifying the separately supplied cutoff and
rounding premises. No broader spatial or continuum statement follows.

Pre-data interface amendment: separate directories may cover disjoint
(budget,target) selections in the same chart. Every supplied directory
is still checked in full and duplicate chart/budget/target triples
are rejected. The aggregate uses the distinct eight chart identities.
The same rational monomial image is reused across base polynomials
to reduce repeated expansions; no formula or threshold changes.

Pre-execution environment amendment: the default Python installation
does not provide python-flint. The existing native FLINT 2.8.4 library
and its C headers do provide the necessary exact fmpz matrix API.
The separate minimal ctypes adapter f11_native_flint.py adopts
that ABI and the same integer matrix multiplication, with one thread.
No installation is requested. In the prospective control script,
compare a 2-by-3 times 3-by-2 product with direct signed Python
integer dot products on values including 2^513 and -2^449.
All four entries must agree before the other controls. The affine
formula, signed polynomial inputs and resource caps are unchanged.
This is an environment dependency fix before any execution.

Shared pre-execution fixture for the separately implemented homogeneous
FLINT root converter: exact sparse polynomial coefficients
(0,0,0,0,0,0)=5/7; (8,0,0,0,0,0)=-3/5;
(1,3,5,2,1,5)=2/11; (4,2,1,4,2,2)=13/17;
(0,0,8,0,8,0)=-2; (2,0,0,1,1,2)=3; (7,0,4,0,0,7)=-19/23.
Roots 0 and 7, all 66,825 exact controls in lex product order.
Emit SHA-256 of canonical rational strings, one per line, with no
raw scale factor; expect byte-identical normalized hashes from the
independent affine and primary homogeneous paths. Also test combined
u=.074 using M=1,Z=2 and other moments zero, expecting a negative
companion upper at the lower root vertex, and M=Z=1 expecting strict
positive lower Bernstein coefficients on root 0. No physical data.

First control run at 5ddf6ebef exited 1, after both shared hashes and
all preceding controls succeeded (6.26 s, peak RSS 44,676 KiB).
The final test incorrectly predicted that a positive rational
constant M=Z=1 would have strictly positive degree-eight
controls after multiplication by the three positive fourth-power
denominators on a coarse simplex. A Bernstein certificate is
sufficient, and a positive polynomial can have a negative
coefficient before subdivision. The exact validator correctly
refused that fixture. Preserve its original failure. For a
separate corrected test use M=1 and
Z=(1+.074)(1-epsilon)^2-epsilon-product_i((1+a_i)/2)^4.
On chart +++, (1+a_i)/2=1/D_i. Therefore the cleared lower signed
polynomial is the constant 1 identically, with every degree-eight
control exactly 1. Predict the explicit power identity and controls
both pass. The independent verifier and all other fixtures are
unchanged. Re-run only under a new resource sample/claim with the
same 120 s/512 MiB limit. This correction is to the synthetic test
prediction, not the proof algorithm or the physical targets.

## Mandatory physical held-out gate

Before any chart root or physical certificate can be read, compare
all six new invariant polynomials evaluated at the old E2d independent
physical cap-two grid20 fixture. The fixture is the three unit
quaternions (1,2,2,4)/5, (2,1,-4,2)/5, (2,-4,2,1)/5.
Independent dot products and oriented determinant yield
(a1,a2,a3,p,q,r,omega)=(1/5,2/5,2/5,2/25,0,-2/5,-18/25).
The sealed old six-moment CSV has SHA-256
6120ac80092a7462a62ba0ac5529d01f305d3bac53b07d0a8510fd82a9ae05c4
and strict Gaussian-rational rows M,Z,U,V,U0,V0. It was generated
and independently checked through E2d 3283e9b17 and 2bd6ee7fc.
Require exact equality in all six moments and zero imaginary parts.
No error tolerance is used since both inputs use precisely the same
rational central coefficients. This gate checks a complete held-out
physical evaluation, not the whole all-ancestor Fourier table.
The independent checker adds a mandatory --heldout-moments OLD.csv
CLI option and includes the gate digest in its sealed replay receipt.
The gate source is frozen before opening any physical Fourier table.

The standalone precheck f11_independent_precheck.py invokes the same
frozen independent Fourier and E2d comparison functions before any
primary chart directory is needed. It verifies the complete new exact
coefficient table and predicts all six exact fixed-ancestor matches.
The only output is a digest/coverage receipt. A separate 180 s/512 MiB
one-CPU claim is sufficient for this stage, with failure retaining
logs and blocking reliance on physical sign results. CLI:

    python3 f11_independent_precheck.py FOURIER.csv J4.csv OLD.csv NEW_PRECHECK.json

No execution or physical input opened before this source freeze.
