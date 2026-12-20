# YM-R552bx — Independent cross-family review of the slice-martingale and thermal-bridge chain

Reviewer: Claude Opus 5.5 session `claude-opus55-r552rev`. Reviewed tip 4086decd3 (R552bx), which
contains R552bo b24e693e4, bp f970b8e86, bq 6b43a7bb9, br 0a27a2685, bs 300f718e4, bt 314ecc902,
bu 6364ef893, bv 5dda909af and bw 826019783. Same-family audits read for comparison only after my own
derivations: 1c9b8422f (R552bor) and d428f26cb (R552btr). "Verified" means rederived line by line by
this reviewer.

## 1. Verdicts

| Note | Claim reviewed | Verdict |
|---|---|---|
| R552bo | slab weak variance above g_r = 1 - cos(pi/(2r)) on r full slices, right end free, implies exclusion (0, log z/(2h)) | **ACCEPT** (conditional) |
| R552bp | two-slice comparison D_2 <= (1+q) D_1, and the angle rho_* < 1/sqrt2 that implies it | **ACCEPT** |
| R552bq | force criterion (1)–(2) for the R552bp angle | **ACCEPT** for Sections 1–2; calibrations of Section 3 onward not checked |
| R552br | short trace (2 tau < h) implies single-pin weak irreducibility (2) | **ACCEPT** (superseded in range by BT and BX) |
| R552bs | trace + two-ended three-step angle rho < 1/2 imply exclusion (0, arcosh(1/(2 rho))/h) | **ACCEPT** (conditional) |
| R552bt | the same with tau < 2h, by Hilbert–Schmidt convergence | **ACCEPT**; scope as in BTr |
| R552bu | hierarchy of binary overlap tests replaces the trace | **ACCEPT** |
| R552bv | Poisson identity, A < 1/2 implies angle < 1/2 | **ACCEPT** |
| R552bw | certified trial currents (1)–(4); Taylor dictionary (5) | **ACCEPT WITH CHANGES** (scope of Section 3, change W1) |
| R552bx | tau < 4 h_P with the short angle; formula (3); length rules | **ACCEPT WITH CHANGES** (statement-level changes X1–X2) |

**No step in this chain uses a bound on the trace at the full period as a bound at the shorter
duration.** The trace S_N(tau) enters only through the uniform energy tail
(i+1) e^{-tau E_{N,i}} <= C and the Hilbert–Schmidt identity ||k_t||_HS^2 = S_N(2t), always at
durations t with 2t > tau. The full-period normalizer S_N(P) enters only as a denominator, through
S_N(P) >= 1. I found no error and no counterexample to any stated implication. The open inputs are
Wilson estimates: the uniform short-bridge angle (or the slab variance) and the short trace.

## 2. R552bx (4086decd3), checked in detail

**Likelihood (BU (2), BX r), verified and independently computed.** Given the full exterior W, the
inner pair (U,V) has density K_a(x,U) K_b(U,V) K_c(V,y)/K_d(x,y); the conditional marginals give
r = K_b(U,V) K_d(x,y)/(K_{b+c}(U,y) K_{a+b}(x,V)), and the reference factors sqrt(D) cancel. At the
root x = y and d = P.

**Formula (3), verified.** Under R the joint density of (x, y, U, V) against four references is
k_e(y,x) k_a(x,U) k_{b+c}(U,y) k_{a+b}(x,V) k_c(V,y)/(S_N(P) k_d(x,y)). On
{k_{b+c} <= H, k_{a+b} <= H, k_d >= epsilon} and with S_N(P) >= 1 it is at most
(H^2/epsilon) k_e k_a k_c, and integrating x, y composes k_c k_e k_a into k_{a+c+e} = k_{P-b}. At the
root drop k_e and integrate the single pin; a + c = P - b. On the same event r < gamma forces
k_b(U,V) < gamma H^2/epsilon. Hence (3) and the display after it.

**Discarded events, verified.** R{k_d < epsilon} <= epsilon uses only int k_e d mu^2 <= 1, which
holds for every aligned e > 0 because K_e is a contraction on L^2(dx) and int D dx = 1; no trace
bound at e is used. The upper tails of k_{a+b}(x,V) and k_{b+c}(U,y) are controlled by uniform
integrability of the actual pair densities k_t k_{P-t}/S_N(P), products of two strongly L^2
convergent kernels; this needs t > tau/2 and P - t > tau/2, which is exactly condition (1).

**Limit, verified.** k_{P-b} converges in L^1 and k_b in probability on the common space of BT
Section 1; by BT Section 2 both limits are positive exactly on the active class squares (a.e.), so
the limiting mass of {k_b small} under k_{P-b} vanishes. This gives (2), and BU (3) then gives the
binary implication BU (1).

**Length rules and the n = 4 throat, verified and independently computed.** With pieces s, n - 2s,
s the six durations are n - 2s, m - n + 2s, n - s, m - n + s (twice). Rule 1 (s = k, n >= 3k) and
rule 2 (s = 1, k + 2 <= n < 3k, m >= 4k) make all six at least k, so tau < 2k h_P suffices. For k = 2
the binding case is the n = 4 node with middle piece b = 2 h_P (the throat), which requires exactly
tau < 4 h_P; the only separately supplied node length is n = 3, which is the R552bs angle.

**Strongest failure case tested.** The BTr product family (n independent bits, one-step kernel
1 + e^{-t E_n} s s') was evaluated at the BX nodes by hand:

- At tau = 2h (E_n = log n/(2h)), every BX middle piece has b >= 2h, so q_b = n^{-b/(2h)} <= 1/n and
  log r = sum_i [q_b U_i V_i + ...] tends to zero in R-probability; (2) holds. The BTr obstruction
  concerns adjacent pairs at stride h, which BX never uses with the trace. BX's claim at tau = 2h
  is therefore not contradicted by the known counterexample.
- At equality tau = 4h (E_n = log n/(4h)), the throat kernel has q_b = n^{-1/2}; log r converges to a
  Gaussian of bounded variance under R, so (2) still holds in this family. The Hilbert–Schmidt proof
  fails at equality, as BX states, but this family does not refute the statement at equality either.
- The reset family of BTr (one constant mode, floor(e^{sigma n}) modes at energy n, tau < sigma < P)
  has S_n(P) -> 1 and S_n(tau) -> infinity. Any attempt to supply BX input 1 from a full-period
  observable (seed, purity or free energy at the issued period) is refuted by it.

**Requested changes for R552bx.**

- **X1.** State in the Result that input 1 is a trace at a duration below four *sample strides* on the
  same spatial torus and coupling, and that no quantity at the issued period P implies it (BTr reset
  family). The present text ("the trace cap can depend arbitrarily on the period") is correct but
  invites the confusion.
- **X2.** Record that equality tau = 4 h_P is open in both directions: the proof fails there, and the
  BTr product family, which satisfies (2) at equality, does not refute it.

## 3. R552bt and the BTr scope

**BT Section 1, verified.** b_{N,i} = sqrt(s_N) e^{tau E_{N,i}/2} z_{N,i} is bounded for each finite
limit energy and converges in probability, hence in L^2; the tail of T_{N,t} has operator norm at most
e^{-t E_{N,J+1}}, and E_{N,J} -> infinity uniformly by (i+1) e^{-tau E_{N,i}} <= C. Positivity
preservation passes to the norm limit. For 2t > tau the Hilbert–Schmidt tail is
sum_{i>J} e^{-2t E_{N,i}} <= C e^{-(2t - tau) E_{N,J+1}}.

**BT Section 2, verified.** The dichotomy for <f, T_t g> (f, g >= 0): positivity at s gives
v = min(f, T_s g) != 0 with <f, T_{s+d} g> >= <v, T_d v> > 0, and analyticity moves the positive value
below any prescribed time. Classes from kernels at times above 2 tau are preserved by every T_t, and the
row argument k_t(x,.) = T_{t-s} k_s(x,.) gives strict positivity a.e. on class squares for every
t > tau/2.

**BT Section 3, verified.** Cyclic products are bounded by products of Hilbert–Schmidt norms
(||AB||_HS <= ||A||_HS ||B||_HS), so the full cycle converges in TV when every spacing exceeds tau/2.

**Scope.** BT proves R552br (2) at each fixed period under S_N(tau) <= C, tau < 2h, with no rate and
with constants depending on the period. The TV mechanism is sharp at tau = 2h (BTr product family).
BX extends the conclusion to tau < 4 h_P without TV convergence of the cycle, at the price of the
n = 3 angle. Neither note gives anything at a duration defined by the period alone. I agree with BTr
Sections 1–5; its direct defect delta_N = 4 sqrt(E e) was rederived.

## 4. R552bu, R552bs and R552br

**BU Section 2, verified and independently computed.** Given (W, U, V) the two wings are independent
and each depends only on its own inner endpoint and W, so A - p is orthogonal to B - q and to p - q,
giving E|A - B|^2 = E|A - p|^2 + E|B - q|^2 + E_J|p - q|^2. Under R,
E_R|p - q|^2 = E Var(p|W) + E Var(q|W) + E(E[p|W] - E[q|W])^2, so the node test forces
E Var(p|W) -> 0 and the induction closes. At the root this is R552br (2) with one pin. The binary
reduction from [0,1] tests by common thresholds and the converse were also checked. The bound
E_J|p - q| >= (1 - rho) E_R|p - q| - 2 E e from the angle was rederived.

**BS Sections 2–4, verified.** (3): with f = F - E[F | rest outside the pair], Q_i F = f - P_i f, and
the conditional law of the pair is the bridge (1). (4): d/dt ||Q_i F_t||^2 = -2 sum_j <Q_i F_t, Q_j F_t>;
nonadjacent cross terms are ||Q_i Q_j F||^2 >= 0 by conditional independence; on an edge,
(b_i + b_{i+1}) r_i r_{i+1} = 2 cosh(kappa) y_i y_{i+1}. (7): weighted Cauchy–Schwarz with
b_i^{-1} <= e^{-2 kappa d} on the support of G and D_0 <= s_F; the constant does not depend on the
period. The order is cutoff, heat time T, period, early pin M, delay D. The bound
e^{-2 kappa D/h} on <(1 - X) u, X^D (1 - X) u> excludes (0, kappa/h). The Gaussian calibration
rho = zeta/(1 + zeta^2) = 1/(2 cosh(m h_0)) recovers the mass exactly.

**BR Sections 1–4, verified** at the level of the compactness argument; superseded by BT and BX for
the range of tau.

## 5. R552bo, R552bp, R552bq

**BO (3)–(7), verified.** M_i = E[w|B, X_i] is a martingale because two full spatial slices cut the
torus into two arcs. u - W_1 M_a = sum_i W_i Delta_{a+i}, hence (3). The midpoint predictor costs
(d_{a+j} + d_{a+j+1})/4 and the last neighbor d_{a+r}, hence (4). The cosine vector gives
(1/2) sum_{j<r} (W_j - W_{j+1})^2 + W_r^2 = g_r sum_j W_j^2 (checked at r = 2: both sides 0.2929).
The weighted summation (5), with partial sums at least min(c_1, C(z)) because the c_j decrease, and
the disposal of M_A by the returned reflection Gram bound 2/(mh + 2), were rederived. The pairing
E[vw] does not depend on the auxiliary pin position A, by stationarity. The premise (1) is a slab
estimate with the right end free; for a massless Gaussian walk it holds with g = g_r exactly, so
strictness above g_r is the whole content.

**BP (1)–(4), verified.** D_1 = d_t, D_2 = d_{t-1} + d_t, iteration gives (3). The angle reduction
q = rho_*^2/(1 - rho_*^2) and the periodic Gaussian family with lambda_i -> 1 showing that strictness
of rho_* < 1/sqrt2 is necessary were checked.

**BQ (1)–(2), verified.** grad g = p_u[(f - g) S] and Var_mu(g) = int <grad phi, grad g> d mu with
L phi = g - mu g give Var_mu g <= q int Var_{p_u} f d mu. The Bochner form (3) and the tensorization
remark were checked for consistency, not rederived in full.

## 6. R552bv and R552bw: the Poisson-current candidate

**BV (1)–(4), verified.** Only the source groups l, r contribute to <f - g, L_w phi> and
<L phi, L_{w^2} phi>. The cross identity (2) holds on the product of spheres because the two groups
are different factors. In temporal gauge the only mixed potential is -beta sum_e U_{i,e} . U_{i+1,e},
so -<L_i phi, L_{i+1} phi> <= B_i. Minimizing over the weight drops gives 4 A_* ||F||^2, and
Cauchy–Schwarz in (1) gives (1 + c)/(1 - c) <= 1 + 4 A_*, i.e. c <= 2A/(1 + 2A). The massless 3n-step
Gaussian bridge gives c = 1/2 and A_* = A_lin = 1/2 (covariance min(i,j)(3n - max(i,j))/(3n beta)).

**BW (1)–(4), verified and independently computed.** <f, D_i> = 0 for i != l because D_i integrates
to zero over group i; completing the square gives (2); the matrix form (3) is the quadratic form of (2)
in the source coefficients. In (4) the recursion r_p^2 <= C + 2^{1-p} epsilon r_{p+1} follows from the
algebraic expansion of ||D_v||^2, the 2^p-Lipschitz bound for x -> x^{2^p} on [-1,1], and
D - F orthogonal to F; with sup_p r_p finite at a regulator it gives sup r_p <= R. The cross-term
formula and the charge b_{ij} (which vanishes for gradient fields) were rederived.

**BW Section 3, verified with a scope correction (W1).** The truncation error is
delta_d = P(Poisson(2 beta M_s) > d), and 0 <= K - K~ <= 2 delta_d K gives (5). But delta_d is small
only when d exceeds 2 beta M_s by several multiples of sqrt(2 beta M_s), where M_s is the number of
spatial links on a slice. At fixed physical slice M_s grows as the cube of the inverse mesh, so no
dictionary of fixed degree survives the cutoff limit, and even a 4^3 slice (M_s = 192) at beta = 2.5
needs degree near 1000 in each endpoint. The weighted multipliers A a/m and B a/n require the full
outer legs. Section 3 is therefore an existence statement at one regulator, not a computable
certificate. **W1:** state this in Section 4. Sections 1–2 (trial currents with a certified residual)
remain the realistic candidate; their cost on the Wilson slab is the open question.

## 7. Independent computation (BX-X1, registered at 85305c3bf before running)

Command: `nice -n 19 taskset -c 0 ./target/release/examples/ym_r552bxr_chain_check` with
`ulimit -v 500000`, under 2 s. Output:

    part1 k=2 node-lengths-visited=1697 fails=0 separately-supplied-lengths=[3]
    part1 k=3 node-lengths-visited=1311 fails=0 separately-supplied-lengths=[3, 4]
    part1 k=4 node-lengths-visited=1177 fails=0 separately-supplied-lengths=[3, 4, 5]
    part1 k=5 node-lengths-visited=1133 fails=0 separately-supplied-lengths=[3, 4, 5, 6]
    part1 k=6 node-lengths-visited=1122 fails=0 separately-supplied-lengths=[3, 4, 5, 6, 7]
    part2 likelihood cells tested=69600 mismatches=0
    part3 decomposition worst relative error=3.043e-15
    part4 trials=199710 max(||D_w||^2/||F||^2 / upper)=0.648351464241 min relative lower slack=4.660e-1
    verdict: part1=true part2-3=true part4=true

All predictions held. Part 2 is exact (i128 cross-multiplication) on two-state cycles of eight slices
at the nodes [1,5], [1,7], [3,8] and the root [0,8] with repeated endpoint. Parts 3–4 are floating
point. The random search in part 4 did not approach the BW upper bound (largest ratio 0.65), so it
tests validity, not sharpness.

## 8. The conditional implication of this chain

As stated, the chain proves: at each sufficiently late fixed issued period, if (i) the
ground-normalized Wilson trace at some duration tau < 4 h_P is bounded through the cutoff and (ii) the
two-ended three-step angle on full spatial slices is at most a common rho < 1/2 with mean defect
tending to zero through the cutoff, at every position, then, under the native return and determining
list inputs of R552ak–am, bd and bf, the returned native centered spectrum has no point in
(0, arcosh(1/(2 rho))/h). No uniqueness of the vacuum and no continuum transfer follow. The chain uses
the original fine Wilson law and does not depend on the signed gas, the UV synthesis CMV7 or the
gas-chain estimates. Its first unproved premise is (ii): a uniform conditional angle below 1/2 for the
running Wilson law at a fixed physical stride, on full spatial slices of unbounded transverse size,
which in the Gaussian calibration is equivalent to a positive mass at scale h (the massless value is
exactly 1/2). Input (i) is a separate ultraviolet trace-class statement for the lattice Hamiltonian at
a short physical time; it is also unproved.

## 9. Not checked

BQ Section 3 onward (fixed-coupling calibrations); BR Section 4 hybrid paths beyond agreement with
BTr; the native inputs R552ak–am, bd, bf (reviewed separately); the source facts on reflection and
aligned translations; any Wilson estimate. No Lean run, no hosted model, no measurement.

## 10. Resume here

The decisive open item is a proof or disproof of the uniform short-bridge angle rho < 1/2 for the
Wilson law (BS input 2), for example through a certified trial current (BW Sections 1–2) whose cost
can be controlled uniformly in the cutoff. The short trace at tau < 4 h_P is the second input; it must
be posed on a short-period geometry, not inferred from the issued period.
