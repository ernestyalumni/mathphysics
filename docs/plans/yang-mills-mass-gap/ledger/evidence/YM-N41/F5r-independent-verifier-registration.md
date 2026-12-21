# F5r independent original-basis exact candidate verification

Prospective source freeze on 9deb05f01. The primary candidate search and
verification source was independently frozen at d9b70e63e / 3179c609b.
This reader uses the public registrations F4r d61645699, F5 51193e2cc and
F5r 9deb05f01 and sealed reference hashes only. No candidate implementation,
candidate values or physical reduced tables have been inspected for this
source. No physical acquisition is involved.

## Exact inputs and method

The sealed F4r forward and inverse value maps, reduced singlet mean and
same-color center pair tables have hashes in 225b9d7e5. The 594 reference
invariant chart coefficients are the D0d independently solved table whose
hash is 22fb865898ed7ff048330f9d6e633f2164d839ace9f491a9885dc09f9ebeaa53,
already independently reproduced from F2 and F1. Verify all five input
seals, the registered schemas, complete key coverage, nonzero map supports
and raw pair supports. Verify both exact compositions of the 125-dimensional
sparse maps.

Restore every allowed magnetic pair of each reduced center coefficient
using the coefficient-side ratio

    (-1)^(A-R/2) binom(R,R/2) / binom(R,A).

Expand both total-color value functions through the sealed inverse map
into the raw matrix-entry basis. At cap one these expansions have exact
rational coefficients. Check the complete raw pair matrices for reality
and symmetry. Independently expand the original fundamental entries
U=[[q0+i q1,q2+i q3],[-q2+i q3,q0-i q1]] in the twelve scalar and vector
quaternion coordinates. The scalar coordinate squared on each rim can
be eliminated by the monic equation q0^2=1-q1^2-q2^2-q3^2. Products of
these separate equations provide an exact polynomial reduction on the
three unit spheres. This procedure compares the complete six evaluated
moment polynomials with independent expansions of the 594 chart
coefficients, including the oriented triple product. Equality includes
all logical zero coefficients.

Each raw entry has conjugate partner (n,n-p,n-q) with sign (-1)^(p-q)
per rim. Verify all 125 signed partner relations as polynomial identities
and verify the eight sector sums of squared moduli exactly modulo the
sphere equations. Also evaluate these identities at the three registered
triples (I,I,I), (Q,I,i), and (Q,Q,Q), where Q=(1,2,2,4)/5 and
i=(0,1,0,0). The sector sums are prod_i(n_i+1).
For the bilinear matrix B, independently form its real symmetric
Hermitian representative Q=(J^T B+B^T J)/2. Compare both the bilinear
and Hermitian evaluations with the signed lower chart input, by the
same exact Cartesian polynomial reduction.

Use delta=2/10^20 and epsilon=6*8*delta*5^5+5^6*((1+285*delta)^11-1).
The fixed known targets (name, threshold, moment) are

- closed, 3/100, U0
- open, 1/25, U
- u, 3/50, Z
- w0, 1/40, U0
- w, 11/50, U
- negative_w, 1/10, U
- negative_u, 1/20, Z

For closed, open, u and negative_u, the directed polynomial is
(1+t)(M-epsilon)^2-(specified moment+epsilon).
For w0, w and negative_w, it is (specified moment-epsilon)+(Z-epsilon)
-(V0 or V+epsilon)-(1-t)(M+epsilon)^2, with V0 paired with U0.
The previously verified positive lower mean is a premise of the signed
ratio transfer.

## Candidate validation

The primary supplies one JSON object with a tests list covering the seven
names once each. Each entry has target, bound (exact fraction string),
decision (CERTIFIED or UNRESOLVED), shifts (list of eight exact fraction
strings ordered by lexicographic original label triple, or null), reason,
and iterations. Only accepted rational certificates are tested for matrix
positivity. Solver diagnostics have no mathematical role here.

An UNRESOLVED entry must have null shifts. A claimed CERTIFIED entry
must pass the weighted identity sum d_n lambda_n=0. Rebuild the corrected
Gram in the original basis and verify its exact polynomial equality to
the directed lower chart input. Perform rational Schur-complement LDL
congruence using exact Fraction arithmetic. Split only by the connected
components of the exact nonzero off-diagonal graph (simultaneous row
and column permutation in the original basis), using fixed increasing
indices within each component. Every one of the 125 diagonal pivots
must be strictly positive. The code uses no primary solver, color-block
metric or fraction-free elimination. Independent synthetic controls are
an identity matrix with a nontrivial rational 3-by-3 principal block
whose exact pivots are 2, 1, 3/4, and the same block with its last
diagonal changed to 1/8, giving a negative final pivot. Both controls
must pass even if the physical scout has no accepted candidates.

Any claimed certification of either negative control is a failure of
the verification packet. A positive control may be UNRESOLVED, as
predicted prospectively for at least one in F5r. Nonpositive LDL pivots,
input mismatches, invalid shift identities, resource failures and
unresolved status cannot supply a Gram certificate or invalidate
the established Bernstein signs.

## Execution and receipts

Source only until both independent freezes and PI dispatch. One niced
desktop CPU, 300 s wall and 512 MiB virtual memory. Fresh ym-mon and
recorded claim/release. No GPU, no new acquisition, no higher cap.
The candidate file may be read only after primary output seals. Inputs
and report remain private. No retry without a prospective amendment.
Preserve failures, incomplete report, stdout and resource receipt;
record source and report seals and the exact candidate file hash.

    python3 -B F5r-independent-verifier.py --forward FORWARD_CSV --inverse INVERSE_CSV --mean MEAN_CSV --pairs PAIRS_CSV --chart D0D_COEFFICIENTS_CSV --candidates CANDIDATE_JSON --report NEW_REPORT_JSON

A successful reader verifies the signed cap-one polynomial and any
supplied strict rational Gram-shift certificates. It makes no statement
about untested higher-spin feasibility, all-ancestor full-spin bounds,
or continuum limits. Both search and verification readers are written by
Codex, so this is an independent implementation within one model family.
