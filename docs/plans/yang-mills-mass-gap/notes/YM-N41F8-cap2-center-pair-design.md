# YM-N41F8. Exact cap-two total-center pair CUDA/host design

## Result and labels

**Design only.** F4/F4r compress the five quadratic ancestor
coefficient tensors into seven common-total-color matrices; F6
provides all 630 center rows. The proposed resident CUDA
consumer contracts opposite magnetic-weight sectors using the
verified modular CSR-axis and GEMM primitives. It emits all
96,068 logical pairs per quadratic moment, the invariant mean,
and independently certified CRT inventory. A bounded 1-prime
complete matrix pilot precedes the full inventory.

The design reuses exact finite formulas and source conventions.
No private coefficient data were opened, no source or kernel
executed, no physical preflight or pair value calculated, and
no new field acquired. Analytic dimensions and conservative
memory bounds below use the public receipts. Pair contraction,
F7 direct product projection, signed physical/omitted-tail
proof, and any continuum result are distinct.

## 1. Pinned dependencies and exact input conventions

F4 theory 3ac27a2f1, F4r independent cap-one reconstruction
2dd00fdff, F6 registration 4ca63c57fd and verified complete
export 0935027e0 are the ancestor dependencies. The E2d
verified modular axis/packing source is on the separate
cap-two fixed-ancestor branch at 2ae8cac99. This design
does not import that physical H fixture. Its local-map and
CUDA implementation pins are cross-lane dependencies to
be gathered or pinned explicitly by PI before implementation.
The independent pair-reader registration 4de2b8c1b fixes
the sample, global CRT budget and exact output convention.

Use both complete input seals:

- F6 global manifest SHA-256 c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29.
- E2c ordinary cap-two bundle manifest SHA-256 eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4.

Use only center-H and center-PH from F6 and the five local
maps Wy,G,W0,my,mg from E2c. The latter depend on the same
coefficient grid, not the particular E2d rational ancestor.
Check physical-grid20 through n=16, same coefficient list
and independently sealed lower-grid reference SHA-256
e6945ff9884915f324c0b9ad0ad3be97510bf51c1d02398c28462f9a74672897,
all 27 complete F6 block manifests and file hashes,
global center map and exact row coverage, local-map
hashes/dimensions, strict sparse keys, support counts and
canonical reduced rational components. F6's prior independent
full center reduction remains a distinct input gate.
No data access from partial manifests.

The fixed source order is E0 averaged-symmetric-power
forward matrix basis. H has y=14, g=285, shape
[Y12,Y13,Y23,g] with g fastest. PH has compact common-three-Y
invariant label P=99 with g fastest. Local Grams are
bilinear, symmetric and physically real, with exact
averaged-basis metric already included. The exporter
mean maps are columns, and are transposed exactly once
to row maps. Require F6 H original rim-label triple and
PH compact original-spin triple match their ancestor
label. Keep all cross-original-n and local color coupling
entries allowed by the local bilinear maps. No separate
single-Y projection.

The F6 center keys are the globally lexicographic nine-tuples

    mu=(n1,n2,n3,r1,r2,r3,ell,R,A),

with color labels in **twice-spin notation**, R even and
A=R/2. Use global center_flat and for each R its lexicographic
subsequence C_R. The seven sizes are

    R=0,2,4,6,8,10,12,
    m_R=99,204,183,99,36,8,1,
    sum m_R=630, sum m_R^2=96068.

The output is the **plain center coefficient**
C_(R,0,mu;R,0,nu) in the exact F4r coefficient-dual
normalization. The dimension factor R+1 (2R_ordinary+1)
belongs once to the later F4 (5) direct product projection,
and is excluded from this pair calculation.

## 2. Complete bilinear pair identities

For each supplied center row H_mu, PH_mu, define the reduced
row arrays

    a_mu[g] = (my tensor my tensor my) H_mu,
    b_mu[Y] = H_mu mg^T,
    c_mu[P] = PH_mu mg^T.

The mean and five same-R pairs are

    M_mu   = a_mu mg^T,
    Z_munu = a_mu G a_nu^T,
    U_munu = b_mu (Wy tensor Wy tensor Wy) b_nu^T,
    V_munu = H_mu (Wy tensor Wy tensor Wy tensor G) H_nu^T,
    U0_munu= c_mu W0 c_nu^T,
    V0_munu= PH_mu (W0 tensor G) PH_nu^T.

Flatten the row arrays in the fixed axis order. These are
ordinary transpose products, without complex conjugation.
Apply the Gram on the right rows, then GEMM with flags
TransposeB=2. This is the direct pair analogue of the E2
six-moment resident interface. Exact symmetry follows by
exchange and Gram symmetry, but both orientations are
computed and retained in the first implementation, and
verified exactly wherever symmetry applies. No averaging
of discrepancies. Compute mean for all 630 center rows,
requiring the 531 non-R0 means vanish, retaining all 99
R0 values and the zero check. Each pair moment has all
96,068 logical entries; output structural zeros explicitly.

## 3. Exact magnetic-charge partition

The independent reader registration requires exact support
checks implied by the F4 simultaneous conjugation identity.
Let ordinary output magnetic weight of (n,p,q) be p-q.
Every center H nonzero has the sum of the four Y12,Y13,Y23,g
weights zero. PH has g weight zero since compact PH's common
Y projection is invariant. Each nonzero Wy/G joins opposite
weights; means join weight zero only. Verify these controls
on **all raw-zero and center H/PH** rows and exact local
maps. This is an exact preflight condition, not a conjectured
sparsity shortcut. Do not discard entries based on a modular
residue or cancellation.

For y through n=2, weight k=-2,...,2 has dimensions

    d_y(k)=(3-|k|)(4-|k|)/2 = (1,3,6,3,1).

For g through shared degree 8,

    d_g(k)=(9-|k|)(10-|k|)/2,  -8<=k<=8.

Thus d_g(0)=45. Within each charge list order the local
matrix-entry labels as their global lexicographic subsequence.
Enumerate right charge tuples (k1,k2,k3,kg), where
kg=-(k1+k2+k3), in lexicographic order of the first three.
There are 125 sectors with size

    s(k)=d_y(k1)d_y(k2)d_y(k3)d_g(kg).

Their total dimension is 92,484 (full H length 782,040);
largest s=6^3*45=9,720. This is an analytic dimension
count, not a measured row support. V pairs right charge k
only with left -k. Apply Wy and G slices whose column
list is the source weight and row list the opposite
target weight. The shape is preserved by charge symmetry.
After applying some axes their weights have flipped;
do not incorrectly enforce total weight zero at an
intermediate Gram stage.

- Z and M: the three Y means select all-zero Y weights
  and therefore g weight zero. a has size 45.
- U: g mean uses g weight zero, leaving Y triples of
  total weight zero (19 charge tuples, total dimension
  630). Pair opposite Y triples via three Wy blocks.
- U0: c has size 99; use the full supplied compact W0.
- V0: compact P times g0 has dimension 99*45=4,455;
  apply W0 and G weight-zero. Compact modes retain
  all original labels and multiplicities.

The charge partition is complete at the coefficient
level. A logical dense V contraction count across all
same-R pairs falls from 75,129,018,720 (96,068*782,040)
to 8,884,752,912 (96,068*92,484) per prime before further
exact support compaction. Actual work, map sparsity and
performance will be preflighted, not inferred directly
from these arithmetic counts.

## 4. Independently aligned denominator and range bounds

Use **global** per-array LCMs of all real and imaginary
reduced denominators in the seven physical arrays,
d_H,d_PH,d_W,d_G,d_0,d_y,d_g. Zero arrays have LCM one.
Define |z|_c=|Re z|+|Im z|. Let h and phi be the maximum
exact row L1 component norm across the respective 630
H/PH rows. Let w,g,w0 be the maximum column component-sum
norm of Wy,G,W0, and my_max,mg_max the maximum component
norm of the mean row entries.

For every individual same-R pair, or any of the 630 linear
means, apply L1 norm multiplicativity of each axis and
the bilinear dot bound. The array LCM products and rational
component bounds are precisely the independent reader's
generic E2d-style preflight:

| Moment | Clearing s_m | Rational bound b_m |
|---|---|---|
| M | d_H d_y^3 d_g | h my_max^3 mg_max |
| Z | d_H^2 d_y^6 d_G | h^2 my_max^6 g |
| U | d_H^2 d_g^2 d_W^3 | h^2 mg_max^2 w^3 |
| V | d_H^2 d_W^3 d_G | h^2 w^3 g |
| U0 | d_PH^2 d_g^2 d_0 | phi^2 mg_max^2 w0 |
| V0 | d_PH^2 d_0 d_G | phi^2 w0 g |

Every entry denominator divides its corresponding s_m,
and its individual real/imaginary component magnitude
is at most b_m. Choose

    D=lcm(s_M,s_Z,s_U,s_V,s_U0,s_V0),
    B=ceil(D max_m b_m).

This is the whole-input bound, regardless of the sample
values or individual zero rows. Stream all exact rational
rows to calculate the actual global inventory and maxima.
Independent preflight matches the complete canonical
denominator, norm and range fields, using the agreed
global D and B with no row-specific optimization.

Choose the first descending odd primes from p=2^31-1,
strictly above 2^30, excluding all input denominator
factors and D. Use prior trial-division primality on
primary; independent exact sieve/integer checks supply
the same list. Stop only once distinct-prime product
Q>2B. Record all primes in order, Q and strict margin
Q-2B, exact array/grid/source hashes and denominator
fields. The actual list remains unknown until separately
assigned preflight. E2d's 52 primes for a different
fixed-ancestor input are not an assumed pair budget.

Efficient per-prime packing: after global LCM preflight,
stream each exact row into a sealed host spool of
integer-cleared coefficients d_H H, d_PH PH and local
d_X X, plus flat key and offsets. A prospective binary
serialization uses uint32 little-endian flat key followed
by each signed integer as sign byte (0 zero, 1 positive,
2 negative), uint32 little-endian magnitude byte count,
and minimal big-endian unsigned magnitude (zero has
length zero). The separate row directory contains center_flat,
nonzero count and uint64 byte offset indexed in global
center order for H and PH respectively. Freeze the spool
hashes and exact convention with the implementation. Check each
division exact. Original rational files remain immutable.
Read spool in bounded buffers, reduce integers modulo p,
and pack canonical uint32 Gaussian pairs. Applying the
scaled maps gives s_m times the raw coefficient;
multiply by s_m^{-1} mod p using six inverses per prime
before output. This makes emitted residues **unscaled**,
compatible with the independent reader and later F7.
The physical inputs are real and the imaginary outputs
must vanish at each prime. Synthetic complex controls
retain and compare both components.

For CRT, multiply raw residues by D modulo each prime,
reconstruct signed x in (-Q/2,Q/2), verify |x|<=B and
the moment-specific ceil(D b_m) bound, and return x/D as
a reduced fraction. The M bound covers all 630 means,
so all-prime zero residues outside R0 certify exact
zeros within that bound. Do not extend or adapt the prime
list after coefficient data are seen.

## 5. Streamed CUDA/host schedule

Use the exact modular Residue (two uint32), checked sizes,
31-bit mul/add/sub arithmetic, matrix_product and csr_axis
kernels of YM-N41D1/modular_contract.cu and the resident
map/axis pattern in YM-N41E2/axis_moments.cu. A new
source wrapper can retain tensors on device and call the
same kernels; the small validation ABI that allocates and
transfers on each inner call is unsuitable for the
resident pipeline. Add only a simple deterministic
column-gather primitive and the host orchestration.
All resident buffers use checked lengths, canonical
residues and supplied byte caps. No floating arithmetic,
count-based approximations, atomics or nondeterministic
pair reduction.

For each p, stream cleared coefficients into compact
row offsets/indices and Gaussian residues. Using the
F6 public support counts, one sparse numeric payload
is (371459+23700)*12=4,741,908 bytes before offsets.
No all-row dense tensor and no all-row Fraction heap.
Prepare the reduced a,b,c row arrays using the exact
axis means. Even fully packed across all 630 rows at
45,630,99 reduced features they occupy 3,900,960 bytes
as complex residues. Keep these per prime, preferably
host compact until needed. Check all M means at this
prime and retain their R0 values.

For V, for each R and right sector k in order, select
right rows with exact support there and left rows with
exact support at -k. Pack the right as a dense **charge
sector** batch [rows,d_y(k1),d_y(k2),d_y(k3),d_g(kg)].
All missing entries are canonical zero, including any
modular-zero entries of otherwise nonzero exact support.
Apply the four opposite-weight CSR blocks in a fixed
axis order; the row batch is part of the outer index.
Ping-pong two work buffers.

Then form sorted S, the union of original exact
nonzero coordinate supports of the active left rows
in -k. Pack left rows directly on S; gather transformed
right rows at the same target-sector coordinates. This
is exact because any coordinate outside S has zero
left coefficient for every active left row. For the
mean-reduced arrays use structural reachable support
from the exact input and mean maps, irrespective of
cancellation. No numerical screening. If S or either
active row list is empty, the sector contributes exact
zeros. With A shaped [n_left,|S|] and B [n_right,|S|],
matrix_product m=n_left,n=n_right,k=|S| flags=2
returns the complete active block. Add entries to the
full canonical same-R host accumulator, using explicit
row identifiers, modulo p. Repeat sector k in fixed
order; both orientations appear independently. For U
use three Y Gram blocks after g mean; for Z use its
single g0 block after Y means; for U0 use W0; for V0
use W0,G restricted g0. The same GEMM packing and
gather strategy applies to all five.

Maximum group 204 rows, maximum charge sector 9720
features. Even before compact gathering, allocate at
most four complex buffers sized 204*9720: right
original, two axis ping-pong buffers, and one compact
left buffer. After axis computation, the original right
buffer can be reused for compact right gather while
the final transformed work buffer stays live. Use a
separate GEMM result of at most 204*204. Process one
charge sector/one R at a time.

| Conservative explicit device allocation | Bytes |
|---|---:|
| Four complex residue buffers 204*9720 each | 63,452,160 |
| One full group result 204*204 complex | 332,928 |
| Sorted gather indices, 9720 uint32 | 38,880 |
| Conservative CSR slots, fixed maps | 2,097,152 |
| Total | 65,921,120 (62.87 MiB) |

The CSR allowance exceeds E2d's full dense local-map
bound of 1,101,492 bytes. Reuse map slots as needed.
Actual implementation must account for every added
device buffer and check explicit cap before allocation.
Proposed cap 512 MiB, host RSS monitored, no virtual
cap for CUDA driver contexts. A 512 MiB host-only
address cap remains appropriate for prospective exact
preflight. The dense host sector buffers, reduced rows
and one prime accumulator are bounded, but actual RSS
and integer spool sizes require later checks.

Preflight freezes logical sector dimensions, active
row counts, local restricted CSR nnz, exact support
union sizes, launches/transfers and count of
structural-zero sectors. Each axis has outer*inner*nnz
complex products. Each GEMM has logical n_left*n_right*|S|
products and its tiled padded work is
(16 ceil(n_left/16))*(16 ceil(n_right/16))*(16 ceil(|S|/16)).
Report both; no performance extrapolation from the
fixed-ancestor E2d result. One-prime pilot timing
governs later full-inventory feasibility.

## 6. Output and streamed CRT schema

Maintain exact F4r output field conventions:

    reduced-mean.csv:
    n1,n2,n3,r1,r2,r3,ell,R,A,re_num,re_den,im_num,im_den

The full reduced-pairs.csv has one header line

    moment,l_n1,l_n2,l_n3,l_r1,l_r2,l_r3,l_ell,l_R,l_A,
    r_n1,r_n2,r_n3,r_r1,r_r2,r_r3,r_ell,r_R,r_A,
    re_num,re_den,im_num,im_den

Order M in its R0 lex list, pairs by moment Z,U,V,U0,V0,
ascending even twice-R, left and right lex. Every
logical pair (both orientations) and every exact zero
is emitted. Canonical reduced rational components,
positive denominators, zero displayed 0,1. There are
480,340 pairs and 99 means, no dimension weighting.

Write each prime as a private binary little-endian
file of 480,439 ordered raw uint32 real/imaginary
residue pairs; fixed length 3,843,512 bytes. The
zero-based canonical slot of pair moment q (0..4),
color-group index r, local i,j is

    99 + q*96068 + sum_{s<r} m_s^2 + i*m_r + j.

The first 99 slots are the M values. A per-prime
manifest records p/inventory position, raw SHA-256,
length, actual timing, source/preflight/plan hashes,
device cap, status, full group/count/symmetry checks
and 531 means verified zero. A partial or nonzero
status retains failure output with no completed
marker. Preserve every completed raw prime file
privately for independent comparison and F7.

Stream CRT reconstruction in canonical stripes of at
most 4096 entries. For each stripe read the corresponding
contiguous interval from every sealed prime file,
reduce with the D factor, and incrementally reconstruct
signed arbitrary-precision integers using the fixed
prefix products/inverses. Verify global and per-moment
bounds, reduce the fractions, append complete exact
CSV rows and final manifest. No in-memory all-prime
residue matrix. Preflight checks actual inventory
count times 3,843,512 bytes, plus the integer spool
and rational output extent, against available mounted
Expansion space. Raw data and outputs never go in
the root workspace or git.

## 7. Independent sample and staged testing

Use exactly the independent 4de2b8c1b upper key selection
before any moment value is seen: for each lex C_R take
first and last diagonals, first-last upper offdiagonal
if distinct, lex first upper pair with unequal original
n triple, and lex first upper pair with equal n triple
but different coupling labels if present. Deduplicate.
The independently fixed count is five pairs for each
R=0,2,4,6,8,10 and one for R=12, 31 pairs total,
155 pair values over five moments. Independent reader
also reverses every selected offdiagonal and checks
exact equality. It emits sample-pairs.csv in F4r fields,
moment,R,left,right lex order, upper keys only;
reduced-mean.csv contains all 99 R0 means after direct
checking of the entire set of 630. Compare primary
full pair output on these upper keys and their
transposes, both as rational fractions and reduced
mod each frozen prime. This verifies precisely those
samples, not the whole all-prime table by itself.

The following gates are prospective, with independent
sources and PI dispatch before execution:

1. **Synthetic and cap-one controls.** Freeze an exact
   toy charge-sector reader with y=g=3, weight lists
   (-1,0,1), compact P=2, two R0 and two R2 rows,
   indices k=0..3. Use H flat u equal to
   [r_7(5u+1+2k)+i r_5(3u+4+k)]/3 only for charge-zero
   tuples, zero elsewhere, r_m(x)=x mod m-floor(m/2).
   Set the all-zero-charge coordinate to zero for the
   R2 rows so their means vanish. For PH at compact
   flat v and g weight0 use [r_5(4v+3+k)+i r_5(3v+2+2k)]/3,
   zero at other g weights. Synthetic Wy,G use E2's symmetric
   A_s entry formula with seeds 1,2 restricted to opposite
   local weights (do not apply the E2 distance-one
   tridiagonal cutoff here, as it would delete the
   (-1,+1) block). Thus the nonzero opposite-weight blocks
   explicitly test charge pairing. W0 uses the unmodified
   E2 seed3 symmetric size-two formula; my,mg E2 seeds4,5
   restricted to weight zero. This is a manufactured complex toy,
   with independently supplied PH. Enumerate its
   direct exact expected pair coefficients before
   kernel execution. Also test all-zero G (Z,V,V0
   vanish), empty sector, transpose versus conjugation,
   wrong charge pairing, invalid prime/shape/cap, and
   exact zero output coverage. Independently compare
   all cap-one F4r mean/pair coefficients against
   its sealed reference without the R+1 factor.
   Freeze source, oracle and all budgets before
   these prospective tests.
2. **Host-only physical preflight and exact sparse
   sample.** Under the independently frozen 4de2b8c1b
   source, separate primary preflight, and dispatch,
   verify F6/E2c seals/charge controls and compare the
   exact denominator, norm, bounds and prime inventory.
   Preflight also freezes the schedule counts, memory,
   spool and output layout. The independent exact
   155 sample values, their reversals and all630 means
   are computed under its own bounded claim. Seal
   them before GPU output. If resource or data integrity
   checks fail, preserve failures and stop for review.
3. **One-prime full logical matrix pilot.** After (1),(2)
   and explicit dispatch, use exactly the first prime
   of the sealed inventory. The primary GPU yields
   the complete 480,439-slot table. A separate,
   independently frozen CPU modular reader evaluates
   every slot at this same prime with sparse right-axis
   maps and inverted left supports, independently of
   the primary's charge-sector GEMM layout. Seal both
   files before comparing every real and imaginary
   residue, all symmetry/M/ordering checks and exact
   rational samples reduced at this prime. Measure
   elapsed time, actual scheduling work, RSS and device
   footprint. No extrapolated result from partial pilot.
4. **Complete inventory and stripe CRT.** Only after
   pilot and rational sample agreement, PI cost review,
   and a separate full-sweep dispatch, stream every
   remaining frozen prime. The pilot first-prime
   file can be reused if exactly the same source,
   preflight and schedule seals apply. Check each
   prime's symmetry, mean and complete logical coverage,
   exact source seals and sample residues. Reconstruct
   all exact rational rows by bounded stripe CRT.
   Preserve failure or interruption logs; do not tune
   primes or retry silently.
5. **Independent full-inventory CPU verification.**
   Use the pilot timing to decide feasibility and
   separately preregister actual execution resources,
   prime inventory and completion target before an
   all-prime CPU replay. If feasible, compare every
   field, including signed exact CRT. Until this is
   done, full one-prime agreement and sparse all-prime
   rational controls are the scope of independent
   verification. F7 sparse map may subsequently
   accumulate 1,359 invariant Fourier coefficients
   per prime from retained raw pair residues with a
   new independently checked denominator/CRT budget.
   No full all-ancestor sign follows from the pair
   pilot alone.

All executions remain unlaunched. Each later stage requires
fresh ym-mon, recorded claims/releases, exact input and
source freezes, separately dispatched limits, retained
failures and private Expansion storage. No laptop GPU.

## Not done / not checked

The actual F6 coefficients, local-map values, maximum row
norms, common clearing, prime inventory and sparse pair
sample values have not been read or calculated on this
lane. No kernel build, code execution, timing claim,
physical pair matrix or direct invariant Fourier result
has been generated. Feasibility of the complete prime
sweep follows only from its prospective measured pilot,
and the physical sign/omitted-tail/continuum work remains
separate.

## Resume here

PI/independent reader review the common bound, charge-sector
convention, sample and full pair ordering. Freeze actual
host/GPU source and synthetic oracles. Only when dispatched
perform the sealed host preflight and one-prime pilot.
