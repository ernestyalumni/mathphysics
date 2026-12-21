# N41 E1a recoupled cap-one moment regression

E0 rational spin-product primitive passed all low-pair
reference data (92684b287) and separately registered
higher-spin and inverse controls. Replace the D0b
reducible Casimir moment algorithm by this primitive
for complete sparse open-corner construction and
compact common projection. This regression is cap
one only. The exact D0b Cartesian and spin reference
tables were both frozen and sealed before this source;
they give independent fixed reference values. No
new physical coefficients, GPU or higher cutoff
are part of this run. The PI must authorize the
predeclared regression before execution.

Source common_frame_recoupled.py uses the E0
rational intertwiners and product_terms from
56280ab03, the unchanged D0a Gaussian fraction
helpers, and the D0b fixture list. No D0b moment
construction is reused.

## 1. Sparse label-polynomial algorithm

Every variable carrying a spin coefficient is
indexed by forward (n,i,j) in the unnormalized
average-symmetric spinor basis of E0. The determinant
one inverse entry is obtained from E0's exact
signed orientation map. A monomial over the
six variables (g,n2,n3,Y12,Y13,Y23) uses one
spin-matrix label per variable. Multiplying two
entries of the same variable recouples with the
E0 sparse product-term map, retaining all possible
channels. No new reducible Casimir tensor enters.

Expand the three cap-K rim traces with fixed input
matrices D^n(x), using a separate word of spin
matrix factors for the three rims:

    12: Y12^-1 g^-1 n2^-1
    13: Y13^-1 g^-1 n3^-1
    23: n2 g Y23^-1 g^-1 n3^-1

Prepend X and take the trace in every case. Keep
the electric weight (n+1)*alpha_n^2 once per rim.
An inactive rim is one. Multiply the 12 and 23
factor polynomials while eliminating n2 by its
exact central Gram. Use conserved magnetic weight
difference i-j to skip two-factor n2 products
whose integral must vanish. Recouple any shared
g entries using E0, and repeat for the 13 factor
while eliminating n3. This gives sparse H
coefficients of Y12,Y13,Y23,g in the forward
basis. Independent output and nonshared frame
laws are accounted for before any later shared
frame or common rotation is integrated.

The local central Gram, forward basis and sparse
generator functions also specify the future cap-two
host ABI. The cap-one CPU implementation is
not claimed to be an efficient cap-two host
exporter yet; it may retain its entire sparse H
dictionary. Cap two and larger must measure
assembly size and tile if needed before GPU work.

Apply W_y by successive one-chord axis convolutions,
with the same local Gram and mean vector on all
three Y axes. Apply G_g as the fourth axis for a
same-shared-frame moment. Compute the correct
bilinear dot with no complex conjugation; the
kernel itself is real. The means average the
relevant axis using c_n delta_ij rather than
forming a full Gram.

For U0,V0 apply the rational local color transforms
and project onto the common singlet as derived in
E1-cap2-cap3-streamed-moment-design.md section 2.
The color-forward coefficients use C_R/t_j,
and the inverse B_R*t_j, where t_j=(-1)^j binom(n,j).
A color triple R1,R2,R3 has an invariant only when
R3 is allowed in R1 tensor R2, with one common
singlet. Construct its vector I by composing E0
embeddings and the invariant metric dual J.
The compressed PH coefficient is sum_A h_A I_A
with its final g label still open. This first
cap-one regression expands PH back to the original
output basis for the same factored Gram. Because
the common Haar projection is idempotent and
self-adjoint in the central magnetic bilinear
form (change r to r^-1), U0 and V0 can contract
two projected tables; this is identical to one
projected and one unprojected table in D0b.
The central formal functionals used in the
registered algebraic fixture are conjugation
invariant by their construction, so this identity
does not require their positivity.

## 2. Immutable cap-one regression

Use the D0b 3 regimes and exact 10 ordered fixture
rows, without modification. See
D0b-three-rim-cap1-registration.md section 2.
Output RAW_CSV columns
K,regime,subset,fixture,moment,numerator,denominator
with exact reduced rationals, in the identical
D0b key order. Expect 180 fields. Compare exactly
to both the primary and independently reproduced
D0b-sealed table (SHA-256
e1f06008958533b9a5600ab71370b386215353562aeea6ed3cb9e09e004a5513).
The new engine does not read the reference values
until after its output seals. Require all keys
and all rational values match without tolerance.

A second STATS_CSV records
regime,subset,fixture,H_nonzeros,PH_compact_nonzeros,PH_expanded_nonzeros
for all 30 fixture/regime rows. These exact
occupancies help size the later host exporter.
No prediction of their actual values, except
the following upper bounds for all 30 rows:
H and expanded PH at most 125*55=6875,
compact PH at most 27*55=1485, all positive.
Every integrated value is required real.
All Haar-temporal values equal one, Haar-magnetic
M=Z=1, and full rational gauge-conjugated and
detour-swapped rows are identical in every regime.

These predictions specifically test staged n2/n3
elimination, correct g recoupling, magnetic axis
contractions, and the compact common-color
basis at cap one. Agreement does not establish
the runtime or sign of higher-cap work. Preserve
any failure and all data; no silent source changes.

Command:
python3 -B common_frame_recoupled.py RAW_CSV STATS_CSV
One low-priority CPU, 300-second wall and 512 MiB
virtual-address limit. Fresh resource sample and
claim/release before and after. One run, no GPU,
no cap extension, no rerun without a registered
repair. Subsequent physical-grid regression or
cap-two exporter requires separate registration.

## 3. Result

The frozen recoupled engine ef7a2696d executed once
within the registered CPU caps, exit zero, 126/126
internal controls. Elapsed 5.56 s and peak RSS
18688 KiB. Its exact 180 raw fields in E1a-primary.csv
compare byte-for-byte with the already independently
validated D0b-primary.csv, SHA-256
e1f06008958533b9a5600ab71370b386215353562aeea6ed3cb9e09e004a5513.
The 30 occupancy rows in E1a-stats.csv have SHA-256
d9f0664734024ad308d2b2de87e56030f783d0713a85d74f817c3065270d5459.
Maximum observed H support was 771 coefficients,
compact PH 96, expanded PH 309. These counts describe
the cap-one algebraic fixture table and are not
asymptotic bounds at cap two or above. CPU released.
No cap extension, physical coefficient run, GPU,
retry or source change. Known D0b outcomes were the
registered regression reference, not a new blind
test of this implementation. Agreement confirms
the sparse irreducible H construction and common
color projection against that external algebraic
reference on the full three-rim fixture set.
