# N41F11 cap-two finite signed simplex certificate

Prospective source only. No physical cap-two Fourier moment or pair
table has been read in writing this code. The independent verifier
must freeze separately and both sources receive the exact physical
Fourier hash after its acquisition and independent reduction. Do not
run a sign or a physical apply before PI dispatch. This is finite
cap-two algebra with a pointwise rounding allowance; omitted-spin
propagation and physical mass-gap conclusions are separate.

## Inputs and exact reconstruction

The complete 8,154-row Fourier CSV must have key order given by all
1359 degree-four invariant Fourier keys (j1,j2,j3,R1,R2,R3) in
lexicographic order, each followed by M,Z,U,V,U0,V0. Header extends
these six labels by moment,re_num,re_den,im_num,im_den.
Use canonical reduced Gaussian-rational values. Verify whole physical
Fourier SHA supplied by PI. The sparse F1b conversion table has
13,943 nonzero Gaussian-rational rows and SHA-256
e90b64c570e147c21da1aa6a1bceec5dd0b9d2498dc75b22b0fde9df179f549c,
already independently checked on every Cartesian column. It has the
registered F1b header; require all Fourier columns, correct separate
degree and all resulting invariant polynomials exactly real.
Reconstruct all 1359 weighted invariant monomials
(a1,a2,a3,p,q,r,omega), omega=0 or 1, with weights
(a1+p+q+omega,a2+p+r+omega,a3+q+r+omega)<=4.
The linear M must have separate weighted degree at most two including
its input Fourier support. Archive invariant.csv with header
a1,a2,a3,p,q,r,omega,moment,num,den and full lex monomial x moment
order, including zeros; seal its hash in the manifest.

## Signed lower and upper formulas, mean precondition, allocations

The raw approximate moment error is exactly epsilon=2/10^14,
a rational pointwise allowance for each moment. Verify the
physical source's error premise before dispatch. From C0s
and its reviewed K2 h,m arithmetic, the exact finite mean
M_K >= 14/25-424/10^6=.559576. Hence the reconstructed rounded
M minus epsilon is at least .559576-2epsilon>0, making directed
squaring valid. The driver checks this inequality at every
exact moment evaluation; the global mean precondition is the
C0s theorem, not inferred from these samples.

For thresholds t, form signed lower polynomials for e0,e,u:
(1+t)(M-epsilon)^2 - raw - epsilon, raw=U0,U,Z respectively.
Companion upper polynomial (1+t)(M+epsilon)^2 - raw + epsilon.
For w0,w the lower is U0/U+Z-V0/V-3epsilon-(1-t)(M+epsilon)^2,
upper U0/U+Z-V0/V+3epsilon-(1-t)(M-epsilon)^2.
The lower nonnegative implies the exact finite ratio upper <=t.
A strict negative companion upper establishes failure at that
rational ancestor point. A negative Bernstein control alone does
not establish failure. All three predeclared allocations:

- hybrid: .03,.04,.06,.025,.22
- N38k: .045,.09,.05,.07,.22
- relaxed: .04,.06,.07,.04,.24

The relaxed full-spin arithmetic was independently specified by the
PI, in addition to C0s's first two allocations. The driver verifies
each finite target separately. It does not assert the physical
full-spin propagation from the relaxed allocation merely by
introducing it here.

## Exact positive-denominator charts

Use D0d's six coordinates (s,u,v,w,z,h), groups (s),(u,v),(w,z,h).
Root bounds [0,1],[-1,1],[0,1],[-1,1],[-1,1],[-1,1].
Three independently chosen scalar signs in lex product of "+-"
yield eight charts. Denominators D_i=1+sum of coordinate squares
in its group, positive everywhere. Scalar numerators are
sign_i*(1-sum squares). Dot numerators are 4su,4sw,4(uw+vz);
orientation numerator 8svh with the stated order. M has common
denominator product(D_i)^2, and raw moments / signed expressions
product(D_i)^4. Group total degree of signed numerator at most 8.
The driver expands the mixed dot power by its binomial coefficients
and uses product group polynomials for all other terms. It works
in an exact common integer coefficient denominator including epsilon.
It compares all used numerator polynomials with direct invariant
rational evaluations at a degenerate origin and a fixed held-out
rational chart point.

Use the unchanged independently verified F3 simplex kernel with
source SHA-256 defa70aa4118b933eae93d4f948f9b52128abfdbba09692aac4c07d42642b9d2.
The normalized cube is partitioned into the 1!*2!*3!=12 product
simplices per chart, ordered by lex permutations of coordinates
inside each group. Vertices cumulatively replace the lower
coordinate by the upper in permutation order. Degree 8 gives
66,825 Bernstein controls per product root/leaf.
The exact signed numerator controls are formed by integer linear
combinations of the controls for the squared shifted mean and
the directed raw expression, so budgets share the transforms.
Each root's lower signed controls are checked at the first
product vertex, with a further barycenter equality at root zero,
against exact rational moment evaluation times product(D_i)^4.
Exact midpoint bisections use the F3 kernel with deterministic
longest normalized edge across the groups, ties by group,i,j.
Maximum 64 visited nodes per root, depth 10 (smaller permitted
within these caps). At a negative-control leaf, test the
rational barycentric control-index grid point and barycenter
for a strictly negative companion upper. Otherwise bisect or
retain an unresolved leaf at limits. No unregistered criterion
or floating comparison.

## Checkpoint and independent interface

One chart invocation, budgets selectable (default all three),
one or more target selections. Prefer one target across budgets
per invocation if needed to respect 512 MiB memory. More target
grouping reuses the mean and chart expansion but requires the
same caps. Use a new output directory, 300 s wall/512 MiB
virtual memory and one niced CPU per invocation, fresh
ym-mon and local claim/release. Cap is per invocation, not per
root; an interruption leaves explicit unresolved placeholders.
No unregistered retry or increased resource caps. No GPU.

    python3 -B F11-cap2-simplex-cover.py --fourier SEALED_FOURIER --fourier-sha256 SHA --conversion SEALED_F1B --chart +++ --target e0 --output-dir NEW_DIRECTORY

Output root file root-{budget}-{target}-{chart}-{root:02d}.json,
where root index 0..11. Each has budget, target, chart, root,
bound (fraction string), status PASS/FAIL/UNRESOLVED, tokens,
witness, nodes, certified_leaves, unresolved_leaves, max_depth.
Tokens are preorder: P (nonnegative entire leaf), U (unresolved
leaf), or [group,i,j] midpoint split then left/right subtrees
(left replaces vertex j, right vertex i; zero-based indices).
Every root initially has tokens ["U"], nodes=0, unresolved_leaves=1,
certified_leaves=0, max_depth=0, witness=null. The node count is
visited count, while P/U counters count the complete current
tree including unresolved placeholders. At each visited node
completion write an atomic checkpoint, including split parent
before processing child placeholders. Witness on FAIL is
{parameters:[six exact fraction strings], upper: exact
un-cleared companion signed fraction string}, valid chart
point in its root. A witness may coexist with unresolved
placeholders, and remaining roots of that budget/target may
remain U. Root PASS requires every leaf P; root FAIL requires
the rational witness, otherwise UNRESOLVED.

Manifest.json fields fourier_sha256, conversion_sha256,
invariant_sha256 (null before conversion), epsilon,
budgets and targets lists, chart, max_nodes,max_depth,
statuses (nested budget/target map of chart aggregate status),
complete Boolean (invocation finished, including bounded
unresolved decisions). Root files are authoritative during
interruption; all selected roots precreated. Entire finite
target PASS requires all 96 roots (eight charts x twelve),
verified independently; FAIL any exact rational witness;
otherwise unresolved. Independent verifier reconstructs
invariant coefficients and chart forms separately and directly
rebuilds affine leaf simplices and all falling-factorial
Bernstein controls; no recursive primary kernel use in replay.
No reliance on an unresolved root or on a reported status
without that check.

Predeclared predictions: known physical signs for the hybrid
budget may be certifiable at cap two, but no sign prediction
is promoted to a result; the two other budgets may differ.
All exact conversion, degree, mean and chart controls must
pass or the run is a failure. Preserve partial outputs and
all failed attempts. No full-spin inference until independent
cover/point verification and the separately checked tail
and rounding allowance. No continuum conclusion.
