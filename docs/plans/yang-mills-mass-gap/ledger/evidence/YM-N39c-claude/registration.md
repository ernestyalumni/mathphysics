# YM-N39c-claude registration. Directed GPU evaluation of the order-2 reciprocal positive-polynomial Gram on the 600-cell cubature

Dependencies (cited, not redone): N38e (47-state raw basis, norms), N39 (complete raw Gram S, 93fe015d9),
N39b (constant-ratio pencil and its 108 fixtures, ea494071d), N39c design and cubature check (cb2c51878,
registered da5d9d3ef), N36b (directed interval layer and its erratum), N35Cr section 2 item C2 (centered
test). Registered before any run of this packet. Before this commit nothing was executed except reading
the above sources.

This is a finite-geometry computation on the fixed three-face SU(2) open corner, temporal degree two,
spatial degree one, fixed pins. It evaluates the order-2 positive reciprocal polynomial law. It makes no
ordinary Wilson, volume-uniform or continuum claim.

## 1. Quantities (as in N39b; no redefinition)

Raw features F_0=1,...,F_46 (N38e), raw Gram S=int h^2 F F^T, norms N_i, C_i the diagonal electric
coefficient of N39b, A_l=C(SC)^(l-1), pin b (three unit quaternions), c_l=h(b) A_l F(b), Z=h(b) F(b).c_P,
P in {9,18}, t=P/3, stride 1. h(x)=prod_k (1+beta/2 (1+q_k,0)). The exact S enters only through the
verified N39 file; here S is converted outward to binary64 and the chain A_l, c_l, Z is carried in
directed intervals (no new exact arithmetic is claimed for it).

Weights (all common to the 47x47 entries, positive):

    G' = int h^2 F F^T  N_G p(g_G),   N_G=c_{P-t}.F,  g_G=c_t.F
    J'_1 = int h^2 F F^T N_1 p(g_1),  N_1=c_{t-1}.F,  g_1=c_{P-t+1}.F
    J'_2 = int h^2 F F^T N_2 p(g_2),  N_2=c_{t-2}.F,  g_2=c_{P-t+2}.F

with the order-2 reciprocal p(g)=kappa(2-kappa g), kappa a binary64 number near 1/c_{n,0} (the constant
coefficient of the denominator vector). The numerators are kept exactly (not replaced by constants as in
N39b). Then 1-g p(g)=(1-kappa g)^2. Range: with L_i the sum of absolute coefficients of F_i (so |F_i|<=L_i),
eps_n = (|1-kappa c_{n,0}| + kappa sum_{i>=1}|c_{n,i}| L_i), evaluated upward. If eps_n<1 then
0 <= 1-g p <= eps_n^2 and p>0; set delta=eps_n^2 for the corresponding matrix. Positivity of the numerator
is certified separately by sum_{i>=1}|c_{m,i}| L_i < c_{m,0}. Gram/Z: Ghat=G'/Z, Jhat_j=J'_j.
Then (1-delta)G <= Ghat <= G and (1-delta_j)J_j <= Jhat_j <= J_j, so the relative-form chain of N36b (1)
holds with these delta (the lower side 1/(1+delta_2) is kept, as in N39b, instead of the sharper 1).
Per-chord polynomial degree of every integrand: h^2 (2) + F_iF_j (4) + numerator (2) + p(g) (2) = 10 <= 11.

## 2. Monomial exactness of the cubature (registered, before any measurement)

Rule: the 120 vertices of the 600-cell, equal weights 1/120 per chord, product rule 120^3 on the three
chords (exact on every product of chord monomials of degree <= 11 in each chord).

(a) CPU exact check in Rust (standard library only, exact integer arithmetic in Z[phi], phi^2=phi+1, no
floating point): enumerate the 120 nodes as 8 signed axes, 16 points (+-1/2)^4 and 96 even permutations of
(0,+-1,+-phi,+-1/phi)/2 with independent signs; verify 120 distinct nodes of norm exactly 1; for all 1365
exponent vectors (e0,e1,e2,e3) with sum <= 11, the node average of q^e equals the Haar value
prod (2k_i-1)!!/2^K /(2)_K for all e_i=2k_i even, K=sum k_i, and 0 otherwise. Pass rule: all 1365 equal,
zero exceptions. This is independent of the earlier Python check (different language, different
arithmetic, different enumeration code).
(b) GPU moment table: the CUDA program evaluates the same 1365 node averages in directed binary64
intervals with its own node table (sqrt 5 enclosed by directed rounding, see 4). Pass rule: for each
exponent vector the exact Haar value (converted outward to binary64) intersects the GPU interval, and
the interval width is at most 1e-13. A failure stops the packet before any Gram run.

## 3. Tiling and resources

The 120^3=1,728,000 chord-node triples are processed in tiles of 32768 consecutive triples (53 tiles, the
last has 24,064). Per tile: the 47 feature intervals (24.6 MB), the four weight intervals per job
(h^2, G, J1, J2) and the per-block partial Gram sums are the only large buffers. The untiled feature
table (1.3 GB) is never allocated. Device memory under 4 GB (estimate: stage with 18 jobs under 0.5 GB,
stage with 36 jobs under 1 GB). Host resident memory under 0.5 GB; the GPU program streams the final
47x47 intervals only. One CPU core at nice 19 for every Rust step, address-space cap 512 MiB.

## 4. Directed evaluation

CUDA C++17, `nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false`, no `-use_fast_math`, no flush-to-zero, correctly
rounded division and sqrt. All arithmetic uses the explicit directed intrinsics `__dadd_rd/ru`, `__dmul_rd/ru`,
`__ddiv_rd/ru`; no fused operation is used. Node coordinates of the 600-cell are intervals: with s the
IEEE square root of 5 the endpoint pair is tightened by the exact FMA sign of s^2-5 so that it brackets
sqrt 5 rigorously; phi, 1/phi and halves follow by directed operations. Feature intervals are sums of
integer-coefficient products of monomial intervals; weights N and g are interval dot products with the
interval vectors c; weights are clamped to [0,inf) (legitimate, the exact weights are positive). Gram
entries are sums over the triples in a fixed order (fixed per-thread strides, fixed-order block tree, fixed-order
slice and tile accumulation), so the output is deterministic. The normalization 1/120^3 and the division
by the interval Z are applied afterwards in directed intervals on the host. Output: lower and upper
endpoint bit patterns (16 hex digits each) for every upper-triangular entry of the four matrices of
every job.

## 5. Loewner enclosure and integer lower PSD floor (host, Rust, directed intervals + exact integers)

For a computed symmetric interval matrix X (intervals on the upper triangle, mirrored): X_c the matrix of
midpoints (binary64), rad_ij an upward-rounded bound of max(hi-mid, mid-lo), e=max_i sum_j rad_ij (row
sum bound of the operator norm of the error). Then X <= X_c+eI and X >= X_c-eI in Loewner order.
G_U=G_c+e_G I, J_{1,U}=J_{1,c}+e_1 I, J_{2,L}=J_{2,c}-e_2 I (diagonal entries rounded outward). Define
(all coefficient matrices C, A_2=CSC as intervals from the outward-rounded S)

    Bbar_U = Z[(1+q0)/(1-delta_1) C J_{1,U} C - 1/(1+delta_2) A_2 J_{2,L} A_2],
    Q(eta) = (q0+eta)(1-delta_G) G_U - G_U Bbar_U G_U           (N36b (1), N39c design)

evaluated in directed interval matrix arithmetic. Hence the exact Q (for all exact quantities consistent
with the enclosures) lies in an interval matrix; Q_m its midpoint, r its row-radius bound. Test T_full:
Q_m - r I positive definite. Integer step (as in N39b): M=floor(2^80 Q_m) entrywise as exact integers,
R=ceil(2^80 r)+47. Since 2^80 Q_m = M+E' with 0<=E'_ij<1 (operator norm of the symmetric part at most 47 in
absolute value), every exact Q satisfies 2^80 Q >= M-R I in Loewner order. The symmetric integer matrix M-R I
is declared positive definite iff all fraction-free (Bareiss) pivots are strictly positive, computed in
exact multi-limb integer arithmetic (self-written big integer, standard library). A failed test is
UNRESOLVED, never a refutation.

Centered test T_cen (N35Cr C2): restrict to the hyperplane u.c_t=0 with u=G_U x, i.e. x.nu=0 with
nu=G_U c_t (interval vector, nu_c its midpoint, rho an upward bound of its 2-norm radius). For all x in
that hyperplane (x.nu_c)^2 <= rho^2|x|^2, hence Q is nonnegative on it if Q+mu nu_c nu_c^T - mu rho^2 I is
positive definite for some mu>=0. Registered mu=2^30/(nu_c.nu_c), evaluated upward. This test is then run
by the same integer floor and Bareiss pivots. No exact-null-vector assumption is used: the hyperplane is
defined with G_U, which is what the inverse-order chain needs.

Both T_full and T_cen are reported for every row. The eta ladder (descending, stop at the first failure
because Q is monotone in eta): eta in {1/50, 1/1000, 1/10^5, 1/10^7, 0}, q0 in {1/2, 1/15}.

## 6. Fixtures and order of tests (Haar first)

beta=beta_t=beta_s in {0, 1/10, 1/2}; P in {9,18}; pins: the eight central sign triples ((+-1,0,0,0)^3) in
the order +++, ++-, +-+, +--, -++, -+-, --+, ---, then the generic pin ((1/2)^4, (3/5,4/5,0,0),
(0,1/3,2/3,2/3)) last. 54 pin/period/coupling fixtures, 108 rows with the two q0 (as in N39b).

Stage 1 (Haar, beta=0), then Stage 2 (beta=1/10), then Stage 3 (beta=1/2). Each stage is one GPU launch with
its own jobs file. A stage does not start before the previous stage's gates (section 7) have passed and
the result was written. Within a stage rows are read in the pin order above.

## 7. Guard columns (chosen to catch an error invisible at Haar, N36b erratum)

G1 (nonzero coupling, h and node/feature path): in every launch an extra weight h^2 alone is summed; the
resulting S_gpu must contain, entry by entry, the exact N39 S (outward-rounded rational) for the stage's
beta, with width <= 1e-11. At beta=0 this is diag(N_i). A missing or doubled h factor, a wrong beta or a
wrong node or feature changes S.
G2 (reciprocal and Z): |(Ghat c_t - m)_i| <= eps_G^2 sqrt(Ghat_ii/(1-eps_G^2)) sqrt(m.c_t) for every i, with
m=S c_{P-t}/Z (this follows from 0<=G-Ghat<=eps^2 G and Cauchy-Schwarz), and the analogous
|(Jhat_j c_{P-t+j} - S c_{t-j})_i| <= eps_j^2 sqrt(Jhat_ii/(1-eps_j^2)) sqrt(c_{P-t+j}.S c_{t-j}). Violation
means interval disjointness with the bound. A wrong Z power, a wrong index or a missing weight fails here at
nonzero coupling.
G3 (constant identities of N39b in intervals): m.c_t contains 1; A_j m contains c_{P-t+j}/Z;
A_j S c_{t-j} contains c_t, j=1,2.
G4 (null-vector defect of N36b): defect_j = max_i |(Z A_j Jhat_j A_j Ghat c_t - c_t)_i| / max_i|c_t,i|
must be <= 20 (eps_G^2+eps_j^2) (consistency tolerance, reported as a column).
G5 (positivity): every eps_n<1 and the numerator lower bounds positive; otherwise the row is UNRESOLVED.
G6 (hardware replay): the byte stream of the desktop RTX 3060 and of the laptop RTX 3070 are identical.
A violation of G1, G2, G3 or G4 is a bug until proven otherwise: it stops the packet, is reported, and no
later stage runs.

## 8. CPU oracle (frozen before the GPU run)

`ym_n39c_oracle` (Rust, standard library): (i) the monomial exactness check of section 2(a); (ii) a nodal
re-evaluation of selected jobs on one core, with its own feature evaluation from the exponent strings,
its own node enumeration and coordinates (f64, correctly rounded sqrt), Neumaier-compensated sums, and
a different loop order; pass rule: every one of the 1128 upper entries of the four matrices of each
selected job lies inside the GPU interval widened by 1e-10 times the absolute sum of the entry. Selected
jobs: beta=1/10, P=9, pin +++; beta=1/10, P=18, generic; beta=1/2, P=9, pin --+ ; beta=1/2, P=18, generic;
and the Haar job. (iii) an f64 evaluation of the whole-ring Hellinger budget of N39b.

## 9. Whole-ring charge

For every row the N39b decision is repeated: c_ring=[p2(2 beta)^9(1+beta)^6 exp(-24 beta)]^P with
p2=1+2beta+2beta^2, H budget c_ring^(-1/2)-1<=1/20. Evaluated in binary64 logarithms with a safety
margin (decisions are far from the threshold) and compared to the H_budget column of N39b
(`ledger/evidence/YM-N39b/pencils.csv`) row by row; equality required. It is pin independent but
reported for every pin.

## 10. Comparison with N39b and decision rule

Reported per (beta,P,pin,q0): eps_G^2, eps_1^2, eps_2^2 (12 decimals, upward) next to the N39b
delta_G, delta_1, delta_2; the least ladder eta passing T_full and T_cen next to the N39b value 1/50.
Rule: a row is RESOLVED-PASS at (q0,test) if the test passes at eta=1/50; ZERO-DEFECT if it passes at eta=0;
the least passing ladder value is recorded. A row is UNRESOLVED at (q0,test) if the test fails at 1/50,
or any eps_n>=1, or a guard of section 7 other than G1-G4 failed. The packet is "improved over N39b" for a
quantity if every ceiling is below the N39b ceiling at the same beta. Failure of a test refutes nothing.
The polynomial-law pass says nothing about ordinary Wilson beyond what the H budget of section 9 allows.
Degree one is code validation only (N35Cr Lemma C); any statement about the angle comes from these degree-two
runs, at fixed pins only, with no pin cover (N35Cr Lemma B not implemented).

## 11. Predictions (committed before any run)

1. Monomial exactness: all 1365 pass; 120 distinct nodes of norm 1 (confidence very high).
2. GPU moment table contains every exact Haar value, width <= 1e-13 (high).
3. G1 passes at all three couplings with width <= 1e-11 (high); this guard is the one that would catch an
   error invisible at Haar.
4. Haar: eps=0 and delta=0 exactly; Ghat=diag(N); T_cen passes at eta=0 at both q0; T_full fails at eta=0 and
   passes at 1/10^7 (the constant mode is saturated; N35Cr C2).
5. Residuals: since eps_n <= the N39b relative delta of the same matrix, the new ceilings satisfy
   delta_new <= delta_N39b^2 (up to rounding): at beta=1/10 all three <= 3e-11 (N39b ceilings 2.2e-7, 2.2e-7,
   4.7e-6); at beta=1/2 delta_G, delta_1 <= 2e-7 and delta_2 <= 6e-6 (N39b ceilings 3.9e-4, 3.9e-4, 2.4e-3).
6. T_cen passes at eta=1/50 in all 108 rows (already implied at that level for T_full by N39b's smaller
   error); T_cen passes at eta=0 at q0=1/2 in all 54 rows (high) and at q0=1/15 at beta=1/10 (medium); at
   beta=1/2, q0=1/15 at least 3/4 of the rows pass at eta=0 (low confidence, the degree-two angle at that
   threshold is not known).
7. T_full: eta=0 fails in all 72 nonzero-coupling rows (constant-direction floor, about
   q0 delta_G+(1+q0)delta_1+delta_2); the least passing ladder value is <= 1/10^5 at beta=1/2 and <= 1/10^7 at
   beta=1/10.
8. Whole-ring H budget: passes at beta=0 (36 rows) and fails at all 72 nonzero-coupling rows, equal to N39b.
9. Oracle: all selected jobs agree within the registered tolerance.
10. Resources: GPU memory under 4 GB and host under 0.5 GB; each stage under 30 min on the RTX 3060; the RTX 3070
    stream is byte identical to the RTX 3060 stream (G6).

## 12. Hardware and replication

`ym-mon -1` before each GPU use; CLAIM and RELEASE lines in the coordination file; desktop RTX 3060 for the
runs (selected by UUID, CUDA 13.0), laptop RTX 3070 (CUDA 12.6) only for the byte replay after a
temperature check. Another model family must reduce the stored GPU output independently before the program
relies on these numbers; the raw output hashes are recorded for that purpose.

## 14. Addendum A2 (two corrections found while running stage 3; disclosed, no result used)

Stages 1 and 2 had been reduced under the A1 reducer (9629f6cc7). The first reduction of stage 3 (beta = 1/2)
stopped with "matrix entry too large for the integer floor" and printed, for job 0, qc = 2.5e-8 with the
control pair marked unavailable. Two corrections, both written before any stage-3 row was produced:
(i) the penalty of the centered test is mu = 2^30 G_{U,00}/|nu_c|^2 (it was 2^30/|nu_c|^2, which for
G_00 = r_G/Z of order 1e-5 exceeded the integer range; the registered value was meant relative to the scale
of the form); the test is unchanged in kind. (ii) A1.2 contained two inconsistent thresholds (1e-7 and "the
certifier floor 1e-9"); the control pair is attempted whenever q_c >= 1e-8, ten times the penalty floor
(error of the penalty method is about 1e-9 of G_00). Because (i) changes the centered tests of stages 1 and
2, all three stages are reduced again with the final reducer; the earlier stage-1 and stage-2 reductions are
discarded and only the final ones are reported.

A3 (same stage, before any further reduction). With the penalty 2^30 the control pair of stage 3 could not
be resolved: job 0 gave q_c = 2.5444e-8 (uncertified), the uncertified eigenvalue at 2 q_c is +5e-9 of G_00,
and the certified centered test failed there, as expected for a margin of the size of the penalty-method
error (about G_00/2^30 = 1e-9 G_00). The penalty exponent is raised from 30 to 40 (error about 1e-12 G_00)
and the guard on the integer matrix entries to 1e38 (the i128 range). Nothing else changes. All three stages
are reduced again with this reducer; only those reductions are reported. At stage 3 the centered test had
passed at eta = 0 for the first twelve rows under the weaker penalty; that is recorded here for completeness.

A4 (same stage, before any further reduction; supersedes the penalty of section 5, A2(i) and A3). The debug
print of the integer floor showed that with the penalty mu nu nu^T the interval radius of the penalty term
itself was 7e-4 of G_00 (entries of size 1e12 times 2^-53 times 47), so the penalty method cannot resolve
margins below about 1e-8 whatever mu is, and the failing-control pair of stage 3 (q_c = 2.5e-8) cannot be
certified with it. The centered test is therefore done as in N36b: restrict to the hyperplane x . nu = 0 by the
basis b_i = e_i - (nu_i/nu_k) e_k (k = argmax |mid nu|), with nu_i/nu_k an outward interval quotient, so that
the interval matrix P^T Q P (46 x 46, no large numbers, directed arithmetic) contains the restriction of the
exact Q to the exact hyperplane for every exact nu in the interval box nu. The integer floor and Bareiss
pivots are then applied to this 46 x 46 matrix exactly as for the full test (floor 2^80, allowance 47 plus the
row-radius bound). A pivot component nu_k containing zero aborts. Both directions (G_U c_t and m) use the
same routine. All three stages are reduced again with this reducer; only those reductions are reported.

## 13. Addendum A1 (requested by the acting PI after the N36b review; registered before any reduction)

Order disclosure. The commit before this addendum froze the CUDA program, the oracle and the host reducer.
The Haar GPU run (stage 1) and the GPU moment check had already been executed when this addendum was
written; their raw outputs were not opened and nothing was reduced. The addendum changes the host reducer
only (the CUDA program and the oracle are unchanged); the reducer is re-frozen by the next commit, before
the first reduction of any stage.

A1.1 Guard against exchanged ancestors (G7). The null identity B_j (G c_t) = c_t of G4 holds for j=1 and
j=2 separately, so it does not see an exchange of B_1 and B_2. G7 therefore tests the very matrices used in
the assembly of Q: with u=Ghat c_t, def_1=|Z (C J_{1,U} C) u - c_t|_inf/|c_t|_inf and def_2 likewise for
Z (A_2 J_{2,L} A_2) u, both at most 20(eps_G^2+eps_j^2)+1e-9; and the two exchanged products
Z (C J_{2,L} C) u and Z (A_2 J_{1,U} A_2) u must differ from c_t by more than 100 times that tolerance at
every nonzero coupling (the shifts c_{P-t+j} versus c_{P-t+j'} and the growth rate of the transfer make this
asymmetric: the exchanged defect is of order 1/lambda^2-1 with lambda the per-step growth of c_l, about 1.3
at beta=1/10). A failure of either requirement stops the packet. At Haar the exchange is invisible (c_l is
constant in l) and G7 is reported there only as def_1, def_2.
A1.2 Failing controls (uncertified double precision, then certified). For every job the centered test at
eta=0 is evaluated in uncertified binary64 (generalized to the hyperplane basis, symmetric Jacobi
eigenvalues) as a function of q0. Its crossing q_c = inf{q0 in [1e-12,1/2]: lambda_min >= 0} is found by
geometric bisection. Registered expectations: the certified centered test at q_hi=2 q_c passes, and at
q_lo=q_c/2 fails (the sufficient test cannot certify an indefinite form). If lambda_min>=0 already at 1e-12
(this is the case at Haar), q_c is recorded as 0 and no pair is tested; instead the certified centered test
with q0=1/2 and eta=-1 must fail (Q is then negative definite on the hyperplane). Further, at every row
the certified centered test with eta=-2 q0 must fail. A certified pass where the uncertified eigenvalue is
negative, or a certified pass for a registered must-fail case, stops the packet; a certified failure at q_hi
with margin larger than 1e-6 of the matrix scale is recorded as an unresolved control. If q_c<1e-7 the
control pair is declared unavailable for that job (below the certifier floor of the penalty method, 1e-9).
A1.3 Preconditions enforced in code (abort, exit status 4): any eps_n>=1 (delta>=1) or numerator not
certified positive; any non-finite GPU or intermediate interval endpoint; any nonzero interval entry of
the chain, of c, of G, J or of the assembly matrices with magnitude below 1e-250 (a possible underflow of a
directed operation, which the layer of N36b does not cover); NaN in either triangle of a matrix handed to
the integer floor (hull is taken with explicit NaN checks).
A1.4 Direction of the centered test. Primary (used for every decision): x orthogonal to nu = G_U c_t, with
G_U the upper Loewner bound used in the test and c_t interval-enclosed. This follows directly from the
inverse-order chain, without the lemma below: centered functions are u with u.c_t=0 for the exact c_t, and the
chain bounds u^T B u by (q0+eta)(1-delta_G) u^T G_U^{-1} u for every u, so with u=G_U x the condition is
x^T Q x >= 0 on {x: x.(G_U c_t)=0}. Secondary, reported separately and labeled conjectured: x orthogonal to
m = S c_{P-t}/Z = G c_t, the plain Gram direction of Lemma H of the N36b review (not yet checked by another
model family). Both are reported; no decision uses the secondary one.
