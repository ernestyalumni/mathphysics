# F7c independent cap-two invariant Haar norms and CRT arithmetic

Prospective source freeze on primary registration and source
cdd697a01. The independent F7b pure map agreed completely with the
primary at 3207df94e. The adapter uses unchanged independently
frozen F1/F4r closed-binomial sources and F7b center-key/schema
functions from 6f7040ec9. This registration has no access to the
primary F7c implementation, unpublished physical arrays or
private preflight results. It independently computes the combined
arithmetic given the separately verified pair-only input sums
and denominator lcms. The pair-only reader at 4b18bb63d is the
independent physical-array scan, not this adapter.

## Inputs

Accept the sealed cap-two F7b complete canonical pair-to-Fourier
CSV with exact SHA-256

    848b7c729a86d126f9aa0f5010ded7e4928a12c87d856f0d72f36b77a00d7d89

which was already produced twice independently before F7c.
Check all 678,690 nonzero rows, 84,312 nonempty columns, the exact
schema, order, center and Fourier key admissibility, canonical
fraction reduction and zero omission. Stream its actual rational
denominator inventory and lcm D(S). The verified common F7b
receipt covers all the unlisted logical zero entries.

The only other input is the sealed independent pair-only
preflight.json from 4b18bb63d. Bind its exact SHA supplied at
PI dispatch. Its input_denominators and row_component_norms
contain exact strings keyed by H, PH, Wy, G, W0, my, mg.
The scalar_clearings and raw_component_bounds use M,Z,U,V,U0,V0.
Independently compute the six products for denominators and
component upper bounds using the registered monomial formulae.
Compare each to the corresponding pair receipt field, together
with the input lcm, common reduced clearing, scaled reduced
bound and complete pair-only prime inventory. An inconsistency
is unresolved. The source reads no H/PH, Gram/mean or physical
pair payload and performs no contraction on this input.

## Full magnetic Haar norm calculation

For every local spin j=0,...,4 generate all local color value
inverse coefficients using the independently frozen closed
binomial embedding and metric dual. For each raw forward entry
(a,b) its Haar squared norm is binom(j,a)/(binom(j,b)(j+1)).
This follows by changing the E0 averaged basis to its orthonormal
basis and applying matrix-element Schur orthogonality. Different
raw entries are orthogonal. Use a direct weighted dot product of
every pair of local inverse value vectors of the same j.
This gives 979 exact local Gram entries with 55 positive
diagonal values, all off-diagonal values zero. Verify the
additional local identity h(j,R,A)=binom(R,A)h(j,R,0).

For each of all 1,359 invariant Fourier keys construct the exact
normalized three-color singlet **dual** from the independent F1
source, using all magnetic positions. Independently sum the
squared dual coefficient times the three exact local Haar norms
at those positions. This computes the actual squared Haar norm
of the invariant basis value function by the complete magnetic
sum, without using a highest-weight shortcut for its calculation.
As a secondary identity check, compute the explicit singlet
embedding norm in the E0 metric and check the formula

    norm_squared = h(j1,R1,0) h(j2,R2,0) h(j3,R3,0) / singlet_embedding_norm.

All 1,359 exact squared norms must be positive and agree.
Record the full ordered norm table, the minimum and every
attaining Fourier key, taking the lexicographic first key as
the canonical minimum key. Norm table schema is

    j1,j2,j3,R1,R2,R3,num,den

with all 1,359 sorted exact rational entries.

## Integer range and primes

The six rational clearings are calculated by direct exponent
products of the input denominator lcms. Let D_red be their lcm,
D_pair the five quadratic clearings' lcm, and
D_F=lcm(D_M,D_pair*D(S)). The exact directed reduced range B_red
is the ceiling of D_red times the largest of the six registered
component upper bounds.

Take 245 as the reviewed absolute raw-grid finite moment bound
from the F7c registration. Use the exact smallest independent
Haar squared norm h_min, and determine the least integer B_F
such that B_F^2*h_min >= (245*D_F)^2. Verify minimality via the
strict reverse inequality for B_F-1. The exclusion lcm includes
all actual input denominator lcms, D(S), D_red, D_pair and D_F.
No extra center dimension or chart transform denominator enters.

The independent prime proof uses a small Eratosthenes sieve up
to sqrt(2^31-1) and segmented Eratosthenes over consecutive
descending windows of 32,768 integers. Every yielded prime is
strictly greater than 2^30, odd and coprime to the complete
exclusion lcm. Use the minimal prefix of this single descending
admissible sequence for each of the Fourier-only, reduced-only
and combined bounds, retaining exact prime products and strict
margins over twice the respective bound. Also independently
recompute the original pair-only inventory using only its
applicable exclusion and compare it to the sealed pair receipt.

## Execution and comparison

After all source and input seals and PI dispatch, one niced
desktop CPU, fresh ym-mon and private claim/release, 300 seconds
wall and 512 MiB virtual memory. Use installed Python 3.11
(the source uses hashlib.file_digest and exact integer strings).
Only one attempt; preserve partial outputs and failures.

    python3 -B f7c_independent_norm_crt.py --pair-receipt SEALED_INDEPENDENT_PAIR_JSON --pair-sha EXPECTED_SHA --map SEALED_F7B_MAP_CSV --output NEW_DIRECTORY

The output directory contains haar-norms.csv and preflight.json
with all exact rational inputs as strings, product clearings,
component bounds, original and Fourier scaled integer ranges,
denominator lcms, minimum norm and key, local Gram count,
map/table hashes and the three exact prime inventories.
Compare every corresponding arithmetic field to the primary
combined F7c output after both seals. Any mismatch, missing
key, norm or prime check, failed bound or resource limit is
unresolved. No physical pair execution, moment evaluation,
GPU, pair output, data transfer, or prospective production
prime selection is authorized in this adapter.
