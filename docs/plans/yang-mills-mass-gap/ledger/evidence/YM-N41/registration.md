# N41 proposed independent verification and connected-corner controls

This registration precedes any numerical acquisition. N41 sections
1--3 give a paper proof; their exact rational inequalities can
be checked in a single bounded CPU run. The two-square spin basis
and the actual-return argument use the earlier R72, R80a and N38g
notes. The double-corner rank and contraction in sections 4--5
are additional finite regulator tests. No result is supplied for
the full double corner.

## A. Exact scalar proof verification

Input beta=11949/5000. Use rational arithmetic only. Recompute the
normalized Bessel coefficient bounds for n=1,2,3 from the positive
series, summing k=0,...,48 with a first-omitted-term bound by the
decreasing consecutive-term ratios. Alternatively derive tighter
intervals by another rigorously bounded series. Separately check
the hand proof inequalities using w bound [1427/1000,357/250],
k=0,...,4, including each term and geometric remainder. The
following exact comparisons are preregistered.

1. 19/10 < H_0 < 1907/1000, 1567/1000 < H_1 < 1575/1000,
   H_2 < 71/50, H_3 < 133/100.
2. 49/100 < alpha_1 < 1/2, alpha_2 < 9/50,
   alpha_3 < 1/20, and the factorial ceiling formula.
3. Using the stated n=2,3 ceilings and factorial geometric
   series from n=4, A2<1/100, B2<19/1000, G<143/50.
4. Axis variance fundamental bound below (77/100)^2,
   two-axis standard-deviation upper below 151/1000.
   Mixed rectangle variance upper at most one, higher channel
   pair contribution at most 65/1000, all additional mixed
   standard-deviation sum below 29/1000.
5. Mean departure of axis pairs below 2536/10000,
   mixed a=b=1 below 241/10000, and other mixed below 25/10000.
6. Final bound (245/719)^2 < 581/5000, the vstar=27/50
   squared radical comparison, and 729/1771 < 21/50.

Prediction: All comparisons pass, including the individually
rounded term and tail bounds. If the latter fail, retain and
report the failed comparison as well as the successful broader
sum. No floating-point approximation decides any pass.

Independent author receives the mathematical definitions,
bound targets, and formulae, without any primary checker code.
Freeze both sources before the single primary execution. One
niced CPU for at most 60 seconds and 128 MiB address space on
each primary or independent machine is sufficient. Claim and
release before and after acquisition. Save every exact rational
margin and a decision column.

## B. Connected graph fusion-rank and local contraction pilot

This is a prospective second stage. Freeze primary and
independent sources in a separate commit after Stage A.
No GPU run is authorized by this document.

Input reduced graph path order (01,02,03,04,05,12,13,23,14,15,45),
lengths (1,1,1,1,1,2,2,2,2,2,2).
Physical label caps K=0,1,2. Produce rows for each admissible
labeling with all allowed pairs (k_A,k_B) at vertex 0 and
(ell_A,ell_B) at vertex 1, including fusion labels up to 2K.
The second implementation should obtain the dimension of
each invariant space directly via SU(2) character-polynomial
multiplication or binary-spinor singlet multiplicity, independent
of the primary pair enumeration. Require equality on every
labeling's product multiplicity and aggregate rank.

Controls and predictions:
- K=0 has rank one.
- At K=1, n=(0,1,1,1,1,1,1,0,1,1,0) has multiplicity four.
  A deliberate cutoff of its fusion channels at K would
  return one and must be detected.
- The subspace with n_02 and n_04 or the corresponding
  other-corner face edges active can be restricted to two
  square faces sharing edge 01. Construct the actual
  face fixture by choosing faces (01,12,02) and (01,14,04)
  in the reduced graph, setting n_03,n_05,n_13,n_23,n_15,n_45=0.
  The surviving label count must coincide with
  a,b,J admissible by the triangle rule and parity for
  detour lengths 3,1,3 at each K.
- With s=0, the normalized magnetic Gram is the identity
  in the full retained physical space. In the two-face
  restriction the fundamental J=0 rectangle coefficient is
  alpha_1^6 and its conditional Haar conjugation projection is
  chi_1(A)chi_1(B)/2. It has a nonzero component outside the
  separate trace algebra.
- A single fixed path-label state has the same electric
  coefficient for every distinct endpoint fusion choice.
- For all K use the same untruncated beta=11949/5000
  electric coefficients. No spin between 0 and K is dropped.
  Compute the bounded tail (7) with rigorous union remainder
  at N>=K, with N frozen before the run. A large tail or
  unresolved sign is a valid outcome.

First stage B rank-only execution on a niced CPU may be
registered under a five-minute wall and 512 MiB cap.
For exact magnetic Gram coefficients, primary CUDA C++
can use rational binary-spinor tensors, common denominators,
and modular primes, with a reconstruction bound from sums
of absolute numerator products. No CRT result is uniquely
signed unless the product of moduli exceeds twice that
bound. Independent CPU implementation should either use
rational tensors or exact Cartesian Haar moments after
expanding one feature pair, and separately recover
all selected contraction coefficients and Gram entries.
Stage B execution registration must fix the selected
input pairs, output schema, cap, prime list, reconstruction
bound and predictors before any acquisition. A CPU pilot is
enough to determine whether a GPU calculation is needed.
No double-corner isotropic sign will be credited from rank,
coefficient or subset controls alone.

## C. Shared-frame conditional tensor route (prospective)

N41 sections 6--7 derive the common-frame representation.
Before any application, independently check identity (9),
including the common-link radial density once, each of six
bivalent integrations, and the simultaneous final conjugation.
Check (11), including use of the same relative rotation in
both corner factors for the exact second moment.

A small CPU arithmetic preflight should evaluate (13) and the
associated rational outward tail (12) for rim caps K=2,3,4,5
at beta_t=beta_s=11949/5000. Use positive series for c_n,
and freeze the outer summation cap and tail bounds before
execution. Record L_K, L, Delta_K, and the resulting cutoff
allowance for every tested K. Prediction: the error decreases
monotonically under this bound, and the positive series tail
is much smaller at K=5 than at K=2. No row sign prediction
is inferred before this tail test.

For a future finite tensor pilot, compare explicit rational
spin-matrix frame integration to a Cartesian Haar-moment
implementation at a small fixed rim cap, with covariances
computed before conditioning, for all-zero chord spins and
central and noncentral fixture rows. The physical two-face
subgraph and electric Haar law are mandatory controls.
Freeze the fixture rows, spin cap, arithmetic representation,
schema, machine and independent reader before any execution.
There is no GPU reservation from this design alone.

### C1. Single-corner interface sufficient targets

As an alternative to the complete two-corner row test, first
enclose e0(x) and t(x) of N41 section 6a on a single open
three-face corner. For each fixed input x, compute the
mean mbar, independent-g second moment, and same-g
second moment by the two-replica contraction. The target
is **both** uniform e0<=1/25 and t<=1/25, with signs
and omitted rim tail charged before forming ratios.
By (14) this implies the connected two-corner e<1/8.
A direct enclosure of the cross-corner residual norm
from its signed covariance product can replace t if
both separately uniform bounds are too strong. No
claim that these targets pass is made. The fixed
e0 value .035 seen in earlier numerical rows cannot
supply either certified supremum.

### C0. Bounded exact rim-tail arithmetic (ready for source freeze)

This narrows the earlier Stage C preflight. Coupling beta_t=beta_s
=11949/5000; rim caps 2,3,4,5; outer retained pair indices
0<=n,m<=10. All central coefficients through r=20 use the
positive Bessel series with k=0,...,48 and a geometric upper
for the first omitted term. Round each normalized coefficient
outwards to the fixed 2^-80 grid, then form all products and
sums in exact rational arithmetic.

For a retained range n,m in [a,b] define the positive
double sum in (13), using the admissible intermediate r.
For L^2 the retained range is [0,10], for Delta_K^2 it is
[K+1,10], and for L_K^2 it is [0,K] (no further tail).
Let S be the retained upper of sum_(n=a)^10 d_n^2 alpha_n^2.
The omitted single-index sum U is bounded by the factorial
majorant starting at n=11, whose consecutive ratio equals
(x/(n+1))^2 and decreases, x=beta/2. Add 2SU+U^2 to
the retained pair upper. The retained pair lower is itself
a lower for the complete pair sum. This is a rigorous bound
because the total dimension of the admissible coupled spins
is d_n d_m and 0<=c_r<=1.

Take each square-root upper on the 2^-80 grid by outward
integer square root. Report 6 Delta_K L^5 as the proposed
uniform L2 row loss allowance; all sixth-order multiplication
is rational with no extra rounding. The CSV columns are
cap,L2_lo,L2_hi,LK2_lo,LK2_hi,delta2_lo,delta2_hi,loss_hi.
The prediction is that loss_hi strictly decreases with K.
No sign on the full connected graph is predicted from these
four rows. No cap is changed if the first result is too
large. A second registration can raise the caps.

This is an exact bounded arithmetic preflight. It requires its
own independent reader freeze and separate fresh machine claim.
One niced CPU, at most 60 seconds and 128 MiB address space.
Independent implementation should regenerate each normalized
Bessel enclosure (or a strictly tighter one), all four pair
sums and the omitted majorants, checking the published
intervals contain the independently derived intervals or
returning the explicit rational discrepancy and its cause.
Require no issues and all four monotonic decisions before
using the certified cutoff allowances. No GPU involved.

Additional analytic negative control for C1: at s=0 and the
same temporal coupling, the shared-frame variance t(x) is
strictly above .08 (N41 section 6b). A computation suggesting
that t<=.04 uniformly at s=0 fails this control. This is not a
prediction of failure at s=beta_t.

### C2. Orthogonal moment alternative

If C1 fails, section 6c supplies a sharper target. Directed
uniform bounds on five open-corner moments suffice:

    e_closed<=.04, e_open<=.05,
    w_invariant<=.04, w_total<=.12, u<=.01.

At every row compute the actual same-frame and independent-frame
T, T0, and m(g)^2 integrals. T0 contains one common conjugation
of the second three-chord word. Their signed differences
determine the five moments as in section 6c. Prediction only
conditional: if all five pass, full two-corner e<.1162 and
q=.42 follows. No prediction that they pass at the isotropic coupling was made.

Use single-corner rim error delta=3 Delta_K L^2 from C0,
uniform even before averaging the common shared frame.
The signed two-replica unnormalized moment error is at most
2 delta L^3 per moment; add these before taking any quotient.
The existing N38h mean lower >14/25 applies equally to open
and closed row mean under the central magnetic probability.
The arithmetic implementation must freeze its exact
contraction and row-cover specification and independent reader
before any acquisition.

### B0. Frozen rank-only first pilot

This fixes the first Stage B command and decision rule, without
magnetic Gram acquisition. The three physical path-label caps
are K=0,1,2. Enumerate every lexicographic tuple of the eleven
twice-spins n in [0,K]^11, in the path order stated above. For
each tuple compute the two endpoint fusion-pair lists by the
trivalent rule, and the four remaining vertex triangle/parity
indicators. Keep even the zero-rank label rows. An admissible
fusion pair has each channel in its full Clebsch--Gordan
interval up to 2K, and the two channels together with n_01
must be able to fuse to zero. The two endpoint lists are
independent choices, so the multiplicity is their product
when all four trivalent rules hold.

The primary writes a new per-label CSV with columns

    cap,labels,trivalent_mask,M0,M1,rank,channels0,channels1,mutation_rank

where labels is the fixed eleven-character twice-spin string
including leading zeros. Bit i of trivalent_mask records
admissibility at vertex i+2, in order 2,3,4,5. The channel
fields are ordered pairs serialized as a comma-separated
pair of nonnegative integers, with semicolon between pairs
(an empty list is the empty field). The explicit mutation
deliberately discards internal fusion labels>K at both
endpoints, preserving all other choices, and is a negative
control only. Write a second, three-row aggregate CSV with

    cap,label_rows,admissible_labels,rank,mutation_rank,
        theta_labels,theta_rank,max_fusion0,max_fusion1,
        control_rank,control_mutation

The theta restriction keeps the two faces (01,12,02)
and (01,14,04), setting 03,05,13,23,15,45 to zero.
The scaled fusion control sets 01,23,45 to zero,
all other path spins to K. At cap K its allowed
equal pair channels are 0,2,...,2K at each endpoint.

Preregistered predictions, all required:

- Cap zero has rank one and one accepted labeling.
- Number of label rows equals (K+1)^11.
- At cap K the scaled control has rank (K+1)^2
  and mutation rank (floor(K/2)+1)^2, in particular
  four vs one at K=1 and nine vs four at K=2.
- For each cap the largest fusion label among admissible
  labelings is 2K at both endpoints.
- Both rank and admissible-label count grow strictly from
  K=0 to 1 to 2. Mutation rank is strictly smaller than
  rank at both nonzero caps.
- The physical theta ranks and admissible-label counts
  coincide, with values 1,4,11 at K=0,1,2, respectively.
  These are the admissible triples a,b,J each <=K
  by direct SU(2) triangle/parity counting.
- No positive label multiplicity exceeds (K+1)^4,
  since there are at most K+1 choices in each pair
  tensor product.

Independent source should compute the invariant multiplicity
at all six vertices by repeated SU(2) character polynomial
multiplication (the coefficient of spin zero), avoiding
the primary endpoint-fusion enumeration for its rank check.
Require agreement on every label multiplicity and on all
aggregate ranks. A separate check of the explicit fusion
lists and mutation counts from the defining triangle rule
can be performed against the primary table. The independent
source must be frozen first.

Command: python3 -B rank_only.py LABEL_CSV SUMMARY_CSV
Use new output files and one niced CPU, 300 seconds wall
limit, 512 MiB address limit. Register and take fresh
machine sample and claim before any execution. No GPU.
Preserve a wall-time failure and partial data if necessary.
No restart, cap extension, or silent source correction.
No assumption about runtime for a subsequent magnetic
Gram or uniform row-domain cover is inferred from ranking.

### A result

Primary Stage A source 5a179c56b executed once after independent
source freeze 15e6488d7, under the registered CPU limits.
The original unmodified CSV is scalar-primary.csv,
SHA-256 9fa25d4cbf565a69f54dff3e3edddf80d573db1473dbbd41b4ceef999f3af975.
Exit one; 71/76 passes, five zero-gap failures in strict checks
at the artificial interval endpoints (H0 lower k=1 and H0--H3
upper k=1). This predicted all-pass criterion fails; preserve
it as recorded. Since w lies strictly inside those endpoints,
the corresponding terms at w satisfy the intended strict
paper bounds. The 48-term coefficient checks and all later
scalar inequalities passed. No retry. Independent local
Qwen-assisted reader 15e6488d7 returned 58/58 exact passes
at 171d5b9e0 (`../YM-N41r/verdict.json`), with pre-data
repairs documented. No further acquisition was made.

### C1/C2 analytic obstruction and revised moment targets

Section 6d establishes at the actual isotropic benchmark
sup_x t_C>.0576 and sup_x u_C>.0138 by input-Haar projections
and the N38h magnetic mean upper. These are exact negative
controls on the earlier C1 t<=.04 and C2 u<=.01 thresholds,
so neither corresponding sufficient package can pass.
No acquisition was used. Treat those earlier thresholds
as failed analytic design targets, not as a negative Wilson
sign.

Revised sufficient sets using the same formula (16):
- e_closed<=.03, e_open<=.04, w_invariant<=.04,
  w_total<=.12, u<=.04 implies e<.1162 and q=.42.
- e_closed<=.035, e_open<=.05, w_invariant<=.04,
  w_total<=.12, u<=.03 implies e<1/8 and q=.5.

Both revised packages require new uniform directed bounds.
No empirical or analytic pass of either package is claimed.
The true joined moments without these separate inequalities
remain an alternative.

### B0 primary result

Primary 71cc3b44a executed once, after the independent
local Qwen-assisted character-convolution source and independent
incidence driver froze at a2f9a5191. Exit zero under the
registered 300 s wall, 512 MiB address cap, one niced CPU.
All registered predictions passed. No cap change, retry,
GPU or Gram contraction. The complete per-label table is
retained in the private evidence archive. Its 179196 data
rows (excluding header) comprise 6277032 bytes with SHA-256
99a58ed42185a098683bf8fd5b782887b5d154c83f461a63f9b3128db6b30af7.
The small public aggregate rank-summary-primary.csv is
224 bytes, SHA-256
a016a5c12f5ce34f7e0742bcaf742ede9dcdd14d8e17c197cf7a39e02e63b7b0.
The machine slot is released. Independent exact rank and
channel-list replay is pending at this checkpoint.

### B0 independent result

Final independent reader receipt f22a95856: the separate
character-weight singlet recurrence and graph-incidence driver
with Qwen-generated core reconstructed every tuple and rank
on the Mac. The 179196-row label output agreed byte-for-byte
with the primary (6277032 bytes and matching SHA-256), as did
the aggregate CSV, including both negative mutation controls.
This completes the rank-only B0 acquisition. Both CPUs were
released. C0 and the magnetic Gram/common-frame contractions
remain unexecuted.

### C0 primary result

Primary source 60a900dea and the independent positive-character
checker b26975863 were frozen before the single C0 execution.
It exited zero within the registered one-CPU 60-second /
128 MiB limit. The four cap rows are in rim-tail-primary.csv
(9152 bytes), SHA-256
e0ba967128d95f5f3b03c427563b331eb9327189fea3df6d044d3d0e5b390c5a.
The three consecutive monotonic loss comparisons passed.
There was no retry, cap change, Gram run or GPU. Independent
replay pending at this checkpoint.

### C0 independent result

The independently frozen reader b26975863 used a separate
Qwen-assisted positive Bessel recurrence and unordered
pair-sum driver. Its Mac replay at 5cd6c5c5e matched all
28 exact rational result fields across the four caps.
The Bessel and all omitted-tail enclosures were separately
regenerated. Both CPU slots are released. The directed K=5
six-rim error is below .000072745, and its three-rim row
error below .000008969. No numerical magnetic row moment
was acquired.
