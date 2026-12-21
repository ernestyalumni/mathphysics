# N41F3 independent synthetic affine/falling-factorial reader

The primary F3 source and registration at 92e3dfb70 contain the fixed six-term degree-four rational power polynomial, all twelve coordinate-order chart roots, two barycentric probes, degree-eight constant 7/13 and nonconstant first-axis orientation control. This reader duplicates only that declared synthetic input. It imports no primary code, reads no primary output, and has no physical input.

For each group simplex construct the direct affine map x=v0+sum_l (v_l−v0)u_l, multiply its sparse ordinary power polynomials, and convert each resulting monomial u^alpha to its degree-m simplex Bernstein coefficient using the falling-factorial ratio

    product_l (k_l)_(alpha_l) / (m)_(sum_l alpha_l).

Form the product-group controls by direct tensor-vector multiplication and summing the six terms. Construct subdivided vertices directly by replacing j for child zero, i for child one, at their rational midpoint. Recompute the affine map and controls for both children. Do not use any recursive Bernstein subdivision. Verify exact polynomial/array equality at the registered rational probes. All twelve root arrays, both children of all ten edges of root 7 (zero-based), and the degree-eight constant on root 0 enter the comparison. Independently verify all three groupwise product sizes at degrees 4,8,12, and the degree-one first-axis orientation where left endpoint-at-vertex-j is 1/2 and right is 1. Swapping those child labels changes the exact value and the digest.

The primary counterpart emits canonical normalized coefficient hashes in the independently agreed CSV schema

    case,root,group,i,j,child,degree,count,sha256

Rows are root cases for root indices 0 through 11 and all other index fields -1, then the twenty child cases for root 7 in group order then i<j and child 0,1, then constant with root 0 and all other index fields -1. The coefficient order is lexicographic group composition indices, group zero major and group two fastest. Each exact rational coefficient contributes its canonical Python Fraction string in ASCII followed by a newline to SHA-256. All 33 row keys and complete digests must agree. Root/child size is 2625, constant size is 66825, independent degree-twelve count 538265. No guesses for nontrivial digests. This compares every control in the registered arrays, rather than only the probe values.

One niced desktop CPU, 180 s wall, 512 MiB virtual memory limit, fresh sample and recorded claim/release. Run once only after both hash-output sources freeze and PI dispatch:

    python3 -B f3_independent_affine.py NEW_OUTPUT_CSV

Preserve failures and partial output. No execution of a physical coefficient or signed mass-gap cover is authorized. Passing this synthetic check supports only the finite exact Bernstein basis and edge normalization kernel at the checked input and degree.
