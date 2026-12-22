# YM-R552cc-opus-review. Independent cross-family review of the physical-angle chain R552by–cc

Reviewer: Claude Opus 5.5 session `claude-opus55-astrarev`. Reviewed pins: R552by 09a7513f0,
R552bz 52516334d, R552ca f27c8784b, R552cb 16110a56b, R552cc 244d85b18 (which also edits R552bm,
R552bw and R552bx). Prerequisites used: R552bp c151818d2, R552br 56c18be0c, R552bs 25757c353,
R552bt 687988a55, R552bu 8f0d86629, and the earlier review 71ec264fc of R552bo–bx by the same model
family as this reviewer. On master the five notes were added at bc592a2e2, 6b488a9c7, 080dd09db, aebd9cac7
and f68b83ddd; the texts agree with the reviewed pins except for re-cited hashes. "Verified" means
rederived line by line by this reviewer. The authors' same-family reviews of these notes were not read
before the verdicts below were committed.

## 1. Result

| Note | Claim reviewed | Verdict |
|---|---|---|
| R552by | with a trace cap at a limiting duration below three strides, the weak three-step angle is equivalent to positive finite tables of cutoff-independent size | **ACCEPT** |
| R552bz | the same below four strides under a clipped-wing integrability test; a biased product defeats every one-wing clipping from 7/2 strides on | **ACCEPT** |
| R552ca | the weak angle is equivalent to a trimmed second-singular-value test, and to signed trace powers on a schedule | **ACCEPT WITH CHANGES** (scope sentence, change A1) |
| R552cb | first-crossing trace bound with exponent (3/2) R log beta + O(R); O_P(log r / r) power error under a cap below three strides | **ACCEPT** |
| R552cc | precision items BM 1–3, BW W1, BX X1–2; exact against limiting four-stride trace | **ACCEPT WITH CHANGES** (one word in the R552bx Result, change C1) |

I found no false step. Three points matter for the program.

1. **Trace durations and conditional kernels are handled correctly** (Section 7).
2. **An induction over physical cells fails in every form I could formulate** (Section 8). R552ca itself
   contains no such induction.
3. **The retained sign is strictly stronger than the spectral exclusion it yields** (Section 9). A single
   two-state semigroup with an arbitrarily large gap, trace at most two and strictly positive kernels
   violates it for every rho < 1/2 by a fixed, cutoff-independent amount. One product semigroup with a
   uniform gap violates it at every stride. The premise is a bound for almost every pin pair of the
   limiting finite-period theory, and it is not a consequence of a mass gap. The averaged comparison
   R552bp (1) does follow from a gap when the traces of the two long arcs tend to one (9.4).

## 2. Labels

The rederivations and the counterexamples of Sections 8–9 are paper arguments: **conjectured** until a
second family accepts them, as for the reviewed notes. The finite evaluations of Section 11 are
**reproduced** by the registered program. Lean locations in Section 6 were opened at the November pin
`c1bb5a5566b2bad9d593980d470439f815895317`: **source-claims**, confirmed.

## 3. R552by (09a7513f0)

| Step | Status |
|---|---|
| Law H J / S(P) against the diagonal reference; 0 <= H <= s for d >= tau; Schatten identity S(4a) | verified |
| (2): 2 e^2 <= L <= 2 e, by scaling the larger deviation down; mean version by Jensen | verified |
| (3): constant 16 = 1+1+4+2+4+4, center restricted to [-2,2], coefficients (1-rho)/2 + (1+rho)/2 = 1; valid for unequal masses | verified |
| (4): the test may depend on both pins because the absolute value of the kernel of T_y is taken before the y integral | verified; independently computed (largest ratio 0.9988 in 3000 trials) |
| (5): cell-mean replacement of tests given both cell labels; wing errors d_A, d_C in total variation; averaging H on pin rectangles is free | verified |
| (6)–(7): L^3 band bounds, exponent t - 2 tau/3 > 0 exactly for tau < 3 h_P at t = 2 h_P | verified |
| Projected square: 0 <= BQB <= B^2 in operator order, both kernels nonnegative, cube inequality by Schur products; factor 4 | verified; independently computed (largest ratio 0.19 of the bound) |
| \|\|R\|\|_4^4 <= 16 [S(4b) - Tr (QBQ)^4] | verified |
| Cell counts, eigenfunction bound s^{1/2} e^{tau T/2}, rank times operator norm for d_A | verified |
| Section 5 control: Theta >= z^6 (n - rank Q)^2 and the actual defect tends to zero | verified |
| Section 6 equivalence at each fixed late period | verified |

**Strongest failure cases tested.** Tests chosen after both pins (handled in (4)); pins of zero or tiny
mass (handled by the homogeneous functional L and by (3)); a middle error with small fourth moment but
large mixed weight (this is the reset control at three strides, where (7) correctly stops). Setting
C_0 = C in R552bz gives the threshold (1 - 1/q) tau < 2h with q > tau/(4h - tau), that is tau < 3h, so
the two notes agree on where the unclipped argument ends.

**Exact conditions.** m >= 8 strides; the *limit* of tau_N strictly below 3 h_P; an eventual cap on
S_N(tau_N) at that period, not uniform in the period. The error bound (5) is at one regulator and needs
no cap. The cell counts are finite but doubly exponential in the energy cut, so this is an existence
statement and not a feasible certificate, as the note says.

## 4. R552bz (52516334d)

| Step | Status |
|---|---|
| (1): signed error split, 2 delta for the clipped part through \|R\| <= B + QBQ | verified |
| (2): delta^2 <= s^{1/2} e^{tau T/2} ell + e^{-cT} | verified; independently computed (largest ratio 0.57) |
| Existence of p: (q+1)/(2q) tau < 2h is exactly q > tau/(4h - tau) | verified |
| (4): band norms with the smaller rank, interpolation exponent b - (1-1/p) tau/2 | verified |
| (5): Hölder with exponent 2q/(q-1) and interpolation between L^2 and L^p | verified |
| One-bit conditional correlation z d(x) d(y) | verified; independently computed exactly |
| Actual pin mass of a common one: n(p_1+z^3)(p_1+z^{m-3}) -> 0 | verified |
| (6): D bounds, loss e ell, lost projection of rank at most r_0, two-draw measure with weight (D D')^{1/2} | verified |
| Power count z^4 · z · p_1^{-2} = n^2 z^7, bounded below exactly for tau >= 7h/2 | verified |

**Strongest failure case.** The trivial clipping C_0 = 0 makes Theta_0 vanish. The budget (1) needs a
small delta, and ell <= delta by Cauchy–Schwarz, so ell <= ell_* holds for every clipping the budget can use
and (6) covers all of them. It concerns the budget only: the weak defect of that family tends to zero.

**Exact conditions.** The limit of tau_N strictly below 4 h_P; for each deletion tolerance a clipping
with small ell and eventually bounded L^q norm of C_0 C_0^* for one fixed q satisfying (3). The biased
family shows that this hypothesis is genuinely restrictive: it fails there for tau in [7h/2, 4h).

## 5. R552ca (f27c8784b) and R552cb (16110a56b)

### R552ca

| Step | Status |
|---|---|
| (1): T has density BZ/(DF) relative to the two true conditional marginals; contraction fixing constants | verified |
| e <= 6 Psi_infinity: two-dimensional compression, cross entries at most ell^{1/2}, \|z\| <= sigma_1 sigma_2 + 2 ell, return cost 4 ell | verified; independently computed on 240 random semigroups (largest excess 2e-15) |
| (3): Gaussian rounding with clipping cost 4(1+rho) Delta_M | verified |
| Diagonal majorant: d_i >= 0, sum d_i = Gamma, h^T H h <= sum d_i h_i^2 from the second variation | verified |
| Rank-one difference between restricted prediction and restricted covariance; optimization 2 Gamma^{1/2}; refinement limit | verified; upper side of (2) independently computed, no violation |
| (4)–(5): exterior power sum; rectangle ratio e^{4 beta M_s} from the first crossing; x^{1-1/r} - x <= 1/r | verified |
| (6): equivalence on schedules with (1 + beta_N M_{s,N})/r_N -> 0; replacement by one iterated limit under tightness | verified |
| Section 4: both old controls pass at power two with true marginals; interlacing for rank one plus diagonal | verified |
| Section 5: z -> 1 needs deletion; duplicated bits defeat any predetermined power | verified |
| (7) with paid deletion is equivalent to the weak angle | verified |

**A1 (requested).** Section 6 says that (7) "identifies the missing weak-angle input exactly". That is
correct for the weak angle. Add that the weak angle is sufficient and *not necessary* for the
exclusion, with the example of Section 9 below, so that a reader does not take (7) as equivalent to a
mass gap or expect it to follow from one.

### R552cb

| Step | Status |
|---|---|
| (1) for general p | verified; independently computed |
| (3): Tr T^*T <= int sup_u p_u(v) dv, with extra observations only increasing the right side | verified |
| Gauge reduction to R = M_s - V_s + 1 links: the row depends on u only through gauge-invariant data at u alone | verified |
| Chart estimate: gradient at most 1, Hessian of f_w at least -6, G convex, \|Y_j\| <= 8; first-order condition at a chart boundary; three-line inequality ending in 3R/(4 beta) | verified. The true second-derivative norm is at most 2/sqrt(3), so 6 is generous |
| Representative count 8^R n^{3R} and J_beta; case n_beta = 1 for beta <= 1/256 | verified |
| (8)–(9): reference factors cancel in T; \|\|w\|\|_2^2 <= s^3 | verified |
| (6), (10), choice of q, g, g_1, g_2 (g tends to 3h_0 - tau as 1/q decreases to 1 - 2h_0/tau) | verified |
| (11): total power of s equal to 3/2 | verified; independently computed (largest ratio 0.15) |
| Row deletion: loss s I_j/l_j under the *actual* pin law, sum at most delta; total 3 delta | verified; independently computed (0.24 of the bound) |
| (12): weighted Schur bound with weight (A D)^{1/2}; Hilbert–Schmidt part by row sums of B_j(u,v)^2 | verified; independently computed |
| (13), (7): Minkowski in L^{2p} of reference pins, then Jensen and Cauchy–Schwarz with w | verified; independently computed for p = 1 and 2 |
| (14) and the uncapped statement log S_N(tau_N) = o(r_N) | verified |
| Section 7: extension below four strides under the R552bz hypothesis, 2 C_0 >= C on retained points, limits N, r, delta in that order, no rate | verified |

**Strongest failure case.** The step at risk is replacing a normalized conditional kernel by heat data.
R552cb bounds the inverse marginals only on the sets D_y >= delta, F_x >= delta, whose complement is paid
in the actual law, and moves from reference to actual pins only through the density w with
||w||_2^2 <= s^3. The untrimmed trace is never claimed to be tight. As tau_* increases to 3 h_0 the
required p diverges and the constants with it, consistent with the reset control.

**Exact conditions.** (2): any finite regulator, connected slice, beta > 0, r >= 2. (7): the limit of
tau_N strictly below 3 h_0; s explicit, no cap needed. (14): an eventual cap at each late period. Section 7:
the limit strictly below 4 h_0, the cap, and the R552bz clipped-wing hypothesis.

## 6. R552cc (244d85b18)

| Item | Status |
|---|---|
| BM 1: gate 4hL > 10q with h = 2B+1 >= 1; sufficient condition e^{P^{1/3}} > (5/2)((b_0/P)^{1/4}+1); eventual since P^{1/3}/log b_0 -> infinity | verified; closes the request |
| BM 2: z_R = P^{3/4}/sqrt(b_0), q_R <= q, t/z_R = P^{1/4}; only A_0 in R552aw (1) depends on z, and it is nondecreasing | verified against R552aw (1) and R552ayr2 Section 1; closes the request |
| BM 3: `side_four` (`Lattice/Scale.lean` 69), `laws` with 0 <= beta (`Cells/Certificate.lean` 21), `delayed` (`RG/History.lean` 98), `band` (209), `represents` and `starts` (227–228); beta_N >= hatBeta/2 > 1/2 | checked against the source; closes the request |
| BW W1: Poisson tail tends to one at fixed degree; Chebyshev form 1 - 1/(eps^2 lambda); 192 links and lambda = 960 at beta = 2.5 | verified; closes the request |
| BX X1: reset semigroup, S_n(P) -> 1, purity ratio -> 1, S_n(tau) -> infinity | verified; closes the request |
| BX X2: equality open in both directions | verified; closes the request |
| Likelihood (1); E_J[uv]; conditional means; E[xy]; one-coordinate correlation z^2(1-z^2)/(1-z^6) | verified; independently computed exactly at four parameter sets |
| Exactly four strides: E_R[1/r] bounded, hence the lower-tail condition | verified; independently computed (limit e^{1.0000} = 2.718) |
| From above: n z^4 -> infinity, Chebyshev on the empirical product, R{r >= eps} -> 0 | verified; n z^4 grows only like exp((log n)^{1/2}/4), so the failure is very slow (Var/mean^2 of log r is still 1.14 at n = 10^12) |
| Persistence of the binary test while the likelihood degenerates | verified |

In the failing sequence the trace at *exactly* four strides is (1 + z^4)^n, which diverges; only the
trace at the slightly longer duration is bounded. A cap at tau_N -> 4h from above is therefore strictly
weaker than a cap at 4h.

**C1 (requested).** The new R552bx Result asks for "a positive duration strictly below four sample
strides". The proof needs the **limiting** duration strictly below four limiting strides, as Section 2
of R552bx states with tau = lim tau_N. A sequence with tau_N < 4h at every regulator and limit 4h
satisfies the sentence of the Result and not the proof. Insert "limiting" there. I know no failure for
approach from below: in the product family a cap at tau_N < 4h gives n z^4 = O(1), as at equality.

## 7. Priority checks: time quantifiers and conditional kernels

**No step of BY–CC uses a trace at the full period, or at any longer time, as a bound at a shorter
time.** Every occurrence was listed.

| Quantity | Where | Direction used |
|---|---|---|
| S(P) | normalizer in BY (1), (5), BZ (1), CA Section 1, CB (8) | only S(P) >= 1 in a denominator |
| H = k_d <= s | BY Section 1, BZ (1), CB (9) | d >= tau, longer time bounded by the cap; needs m >= 8, giving d -> at least 5 h_P |
| S(4a), S(2(a+b+c)) | BY (4), CB (9), (11) | at times at least tau; 4a >= tau needs the limit below four strides |
| L^m norms of k_{2b}, k_{2c} | BY (6), BZ (4), CB (10) | times that may be *shorter* than tau, controlled by bands with the explicit factor e^{(tau - t)j}; the sums converge only under the stated strict limiting inequalities |
| Cell projection error | BY Section 4 | 4b > tau |
| Persistence | BY Section 6, BZ Section 2, CA Section 6, CB Section 6 | R552bx with the limit strictly below four strides |

All strict inequalities are imposed on the limits tau_*, a, b, c, and then hold with a margin
eventually, so the four-stride phenomenon of R552cc does not affect BY, BZ, CA or CB. R552cc uses the
endpoint only for the likelihood test and claims nothing about persistence there.

**Conditional kernels.** BY and BZ never normalize: they use the unnormalized bridge measure weighted by
the return kernel. CA uses the true conditional marginals throughout, including in both controls; its
replica cycle keeps each factor A C/(D F) at the same pins. CB replaces normalized kernels by heat
kernels only after the paid cuts described in Section 5. No product of normalized conditional kernels is
replaced by unconditional heat data.

## 8. Induction over physical cells

R552ca contains no induction over cells. Its sign (7) is for whole spatial slices, and it says so. The
following controls show that an induction carrying per-cell versions of the weak angle or of (7) cannot
be completed without an estimate on the coupling between cells. All are strictly positive, reversible,
positive semidefinite semigroups with finite traces at every positive time.

**8.1. Two cells, conditional angles.** Let sigma be a fair sign with one-stride eigenvalue z, and let
tau be an independent sign with P(tau = -1) = eps and no memory. Take cells s_1 = sigma, s_2 = sigma tau.
Given both pins and both inner readings of the other cell, the conditional covariance of s_2 is zero, and
the mean absolute conditional covariance of s_1 is at most E Var(tau) = 4 eps (1 - eps). As eps -> 0 through
the cutoff, every cell satisfies the weak angle for every positive rho with vanishing mean defect. The
pair has maximal correlation z/(1+z^2) at every pin pair, realized by the bounded tests s_1(u), s_1(v).
With z close to one this exceeds any prescribed rho < 1/2. The number of cells is two at every period, and
the trace is at most two.

**8.2. Two cells, marginal angles.** Let s be memoryless and tau an independent fair sign with eigenvalue
z. Take cells s and s tau. At every pin pair each cell's own two inner readings are exactly independent.
The joint test s_1 s_2 = tau has correlation z/(1+z^2). A slow mode carried by a product over two cells is
invisible to every one-cell test.

**8.3. Many cells, every order of conditioning.** Let n cells carry one Gaussian coordinate each, with the
uniform mode having one-stride coefficient zeta and the other n - 1 modes eta. Write S_zeta, S_eta for the
2 x 2 pinned covariances and D = S_zeta - S_eta. Given the inner readings of any k other cells, the
conditional covariance of one cell is

    S_eta + (1/n) D (I + (k/n) S_eta^{-1} D)^{-1},

which is S_eta + O(1/n) uniformly in 0 <= k < n at fixed zeta < 1. So every per-cell angle, marginal,
sequential or conditional on all other cells, tends to eta/(1+eta^2), which can be as small as desired,
while the slice has angle zeta/(1+zeta^2). Letting zeta -> 1 slowly along the periods leaves no common
rho < 1/2. This is the soft collective mode that a mass gap must exclude, and at fixed physical cell size
the number of cells diverges with the period.

**8.4. Independent cells with a small fixed defect.** If each of n independent cells has a pin event of
probability w > 0 with defect at least e_0, the slice has mean defect at least e_0 (1 - (1-w)^n), since a
test may read one cell and the conditional law factors at fixed pins. A per-cell defect that is small but
not zero in the cutoff limit gives a slice defect of order one at late periods. Section 9 gives such a
cell with an arbitrarily large gap.

**8.5. Independent cells at a fixed power.** For n independent cells with second singular value gamma,
X_r^{2r} >= n gamma^{2r}. The power test with full sets exceeds 1/2 unless r > log n / (2 log(1/(2 gamma))).
A power fixed before the period fails at late periods although every cell passes. This agrees with the
period-dependent constants in R552cb.

**What survives.** For independent cells at common pins, sigma_2 of the slice is the maximum over cells
and deletion costs add, so vanishing per-cell expected cost through the cutoff at *fixed* period does
tensorize. An induction would need, besides that, a bound on the cross-cell part of the conditional
prediction at the actual pins, summable over the n(P) cells. That coupling bound is the infrared content
and is not supplied by CA or CB.

## 9. The retained sign is stronger than the gap

**9.1. One cell.** Take one two-state semigroup with stationary probability p of state 1 and
P_t(i,j) = z^{t/h} 1_{i=j} + (1 - z^{t/h}) pi(j). Its gap is log(1/z)/h, its trace is 1 + z^{t/h} <= 2, and
its kernels are strictly positive at every positive time. At p = z^3 the three-step bridge between two
pins in state 1 has correlation

    c = (1 + z^2 - z^3) / ((1 + z)(1 + z - z^3)),

which is 6/11 at z = 1/2, 268/395 at z = 1/4, and tends to one as z -> 0. The two paths "stay" and "leave
and return" have comparable weights, z^3 and p. For general p the correlation is
z (z + (1-z) p) / ((1+z)(z^2 + (1-z^2) p)), which decreases in p and tends to 1/(1+z) > 1/2 as p -> 0, so every z < 1
is covered by a small enough p. Take z <= 1/2 with p = z^3, or such a p. With kappa = P(u = 1 | pins 1,1) the weak
defect there is 4 kappa (1 - kappa)(c - rho) > 0 for every rho < 1/2. On a ring of any length m >= 6 the pin pair
has probability at least p^2. The kernels do not depend on the mesh, so the mean defect in R552bs (2) is bounded below by
a positive constant at every period through the cutoff. **Hence a gap of any size, a trace bounded by two at all
times and strict positivity do not imply R552bs input 2.** Since e <= 6 Psi_infinity <= 6 Psi_r, the tests in
BY Section 6, CA (6)–(7) and CB (14) fail as well. Deletion of inner sets does not help, because the exceptional
set consists of pins.

**9.2. Every stride.** Take J independent such bits with common z = 1/2 and p_j = z^{3j}. The product has the same
gap and trace (1 + z^{t/h})^J, finite at each period. At stride k h the k-th bit is the example above with Z = z^k in
place of z. Its correlation is at least 6/11, because c decreases in Z on (0, 1/2]. With J at least k at late
periods, the weak angle fails at stride k h for every rho < 1/2, for each k. The same holds at every real stride by
using a bit with small enough p_j. Enlarging the stride does not repair the premise in general.

**9.3. Consequence.** R552bs input 2 requires the defect to vanish through the cutoff at each fixed period. It is
therefore a bound for almost every pin pair of the limiting finite-period theory. R552bs already states that
a positive error at fixed period does not suffice in its proof. By 8.4, independent cells with a uniform gap
violate even the weaker requirement that the defect vanish as the period grows. This is not an error in any reviewed note,
since all claim sufficiency. It means that a failure of (7) for the Wilson law would not be evidence against a
gap, and that a proof of the gap by other means would not give (7). I have no evidence for or against such
pins in the Wilson law.

**9.4. An averaged target that does follow from a gap.** R552bp (1), D_2(f) <= (1+q) D_1(f) + error, averages over
the earlier slice. R552bp Section 4 shows, without the return, that it is equivalent to absence of spectrum in
(q^{1/2}, 1). The return arc can be included.

*Claim.* Let the ground state psi_0 be simple, pi = psi_0^2 dx, and let the one-stride transfer, as a self-adjoint
operator K on L^2(pi), satisfy 0 <= K <= q^{1/2} on centered functions. Let the arcs from the cut B to X_{t-2} and from X_t
back to B have durations t_1, t_2, and put eta_i = S(2 t_i) - 1. Then for |f(B, X_t)| <= 1

    D_2(f) <= (1+q) D_1(f) + 16 (2+q) (eta_1^{1/2} + eta_2^{1/2} + (eta_1 eta_2)^{1/2}).

*Proof.* Relative to pi x pi the arc kernels are 1 + r_i with r_i of squared L^2 norm eta_i. The ring law of
(B, X_{t-2}, X_{t-1}, X_t) has density (1 + r_1)(1 + r_2)/S(P) relative to pi(db) times the stationary chain. By
Cauchy–Schwarz the L^1 size of (1 + r_1)(1 + r_2) - 1 is at most the bracket, call it beta_0, and so is S(P) - 1. The
two laws therefore differ by at most 2 beta_0 in L^1. Each D_j is an infimum of expected squared losses at most
four (real f; use components otherwise), so it changes by at most 8 beta_0. For the product law D_2 - (1+q) D_1 is the average over b of
<f_b, (1 - K^2)(K^2 - q) f_b> <= 0. Adding (1 + (1+q)) 8 beta_0 gives the claim with room.

So a gap together with S -> 1 on the two long arcs implies R552bp (1) with q = e^{-2 E_1 h} and vanishing error, and
R552bp (4) returns the interval (0, E_1). The averaged premise is thus necessary as well as sufficient in this
sense, and it needs no separate persistence input. CC-X2 below shows both quantities on the law of 9.1. I recommend
that the approximation methods of BY–CB be redirected to this averaged form. That transfer is not done here:
**GAP:** the finite-table and power reductions have not been proved for D_1 and D_2.

## 10. What CA and CB leave unproved

1. **The sign.** One common rho < 1/2 such that, at each sufficiently late fixed period and each position,
   the pin expectation of Psi_infinity (equivalently (7) with paid deletions, or (14)) tends to zero through the
   cutoff, for the running Wilson law on full spatial slices. This is the first unproved premise. No
   partial Wilson bound toward it appears in the chain.
2. **The heat cap.** For each late period, an eventual bound on S_N(tau_N) with the limit of tau_N below
   three strides (BY, CB rate), or below four strides together with the clipped-wing test (BZ, CB Section 7).
3. **Persistence.** Below four strides it follows from the cap by R552bx. Without a cap (the CA schedule (6), or the
   uncapped statement in CB Section 6) it is a separate premise.
4. **Native inputs of R552bs**: R552ak–am, bd, bf, the returned family and the determining list.

**Relation to the known open premise.** The sign is a cutoff-uniform infrared Wilson estimate in the broad
sense, but it is not the program's root premise (the coarse physical weak Poincaré inequality on the native
output law). No implication between the two is known, and by Section 9 the sign does not follow from the
conclusion either premise is meant to give. The heat cap is not infrared. It is
equivalent to a bound on Z(tau)^2/Z(2 tau) for tori of extent tau and 2 tau in time and the period in space, at one
coupling, where the bulk free energy cancels (S(tau) <= S(tau)^2/S(2 tau) <= S(tau)^2). The issued laws are on
hypercubic tori (`Lattice/Site.lean` 18–19, `Wilson/Law.lean` 24, `Lattice/Scale.lean` 60), so the cap is not an
observable of the issued family; it needs an ultraviolet stability bound on a short-time torus. So CA and CB leave
**two** separate open estimates, of which only the first is infrared.

**Does the chain move the problem forward?** In formulation, yes: at fixed period and tolerance the premise is
now a statement about bounded-size tables, or about one power chosen before the cutoff, with all errors paid
under the actual pin law and with sharp controls on the methods that fail. On the estimate itself, no: these are
equivalences, so the difficulty of the sign is unchanged, and Section 9 shows that the target asks for more than a gap.

## 11. Independent computation (CC-X1, registered at 136786195 before running)

File `Rust/exact-transfer/examples/ym_r552ccr_angle_check.rs`, standard library only, unchanged since registration. Command:
`nice -n 19 taskset -c 0 ./target/release/examples/ym_r552ccr_angle_check` under `ulimit -v 500000`, 1.4 s.

Registered content: Part 1 (exact) one biased bit with p = z^3, strides 1–9, two-cell controls and the R552cc
one-coordinate identities; Part 2, R552by (4), the projected square and R552bz (2) on 3000 random positive semigroups;
Part 3, R552ca (2) and R552cb (1), (7), (11)–(13) on 240 random semigroups, with a local-search lower bound for the
defect; Part 4, the collective Gaussian mode; Part 5, the R552cc likelihood at and above four strides. Prediction:
every identity and inequality holds, with the hand values 0.5454 and 0.6785 in Part 1. All predictions held.

    part1a biased bit p=z^3: z, corr at pins (1,1), e(1,1;rho=1/2), ring weight m=8 and m=16
      z=1/2 corr=6/11=0.545455 e=0.026250 w8=3.557e-2 w16=2.932e-2
      z=1/4 corr=268/395=0.678481 e=0.162158 w8=5.143e-4 w16=4.845e-4
      z=1/8 corr=1384/1725=0.802319 e=0.296434 w8=7.741e-6 w16=7.622e-6
    part1b stride family: corr > 1/2 and increasing for strides 1..9, last=0.996109
    part1c locked cells: joint corr=0.480000 mean |cov| cell1|cell2=2.906e-3 (bound 6.152e-2) cell2|cell1=0.0e0
    part1c parity cells: both marginal cell correlations exactly zero: true
    part2 trials=3000 max ratios (must be <= 1): BY(4)=0.9988 projected-square=0.1907 BZ(2)=0.5712
    part3 R552ca (2): max(e_lower - 6 Psi)=2.331e-15 max(Psi - upper(e_lower))=0.000e0
    part3 R552cb (1): max violation lower=1.1e-16 upper=0.0e0
    part3 R552cb max ratios (<= 1): (11)=1.476e-1 (12op)=8.700e-3 (12hs)=5.578e-2 loss/3delta=2.430e-1 (13)=2.729e-3
    part4 joint=0.49724 cell target=0.09901 worst per-cell: n=2:0.45872 n=64:0.15041 n=4096:0.09992
    part5 n=1e12: exact 4h: E_R log r=-0.5000 Var=1.0000 E_R 1/r <= 2.7183 | above: Var/mean^2=1.1409
    verdict: part1=true part2=true part3=true part4=true part5=true

The output above is abridged to selected rows. The random trials test validity on small spaces and not sharpness;
the constants in R552cb (12)–(13) are far from attained there. The R552cb (2) covering bound was checked on
paper only.

### CC-X2 (registered at 65a14c948 and 1a584e691 before running)

File `Rust/exact-transfer/examples/ym_r552ccr_averaged_check.rs`, standard library, f64, one core. For the two-state
semigroup of 9.1 at (z, p) = (1/2, 1/8) and (1/4, 1/64):

- the largest value over the early cut b of D_2/D_1 - (1 + z^2) in R552bp (1), for the only nontrivial test
  1{X_t = 1}, on rings with t = back = 3, 5, 8, 12, 18 strides, beside the mean weak defect of R552bs at rho = 0.49;
- the smallest nonzero eigenvalue of the single-slice resampling generator sum_i (1 - P_i) on rings of 6, 8, 10, 12
  slices, by power iteration.

**Predictions.** The excess decreases to below 1e-4 while the mean weak defect stays constant to leading order. The
resampling eigenvalue is positive and changes by less than 5 percent between 8 and 12 slices. The first part supports 9.4;
the second would show that a uniform single-slice Poincaré inequality on this law coexists with failure of the weak
angle (numerical evidence at these lengths, not a proof for all lengths).

**Outcome (0.6 s).** The first prediction held. The second was missed: the eigenvalue is positive at every length but
rises by 9.5 and 16 percent between 8 and 12 slices, so the program printed `verdict=false`.

    z=0.5 p=0.125 gap*h=0.693147
      t=back=3: max_b D2/D1-(1+z^2)=1.768e-1   mean weak defect(rho=0.49) at m=2t: 1.732e-3
      t=back=8: max_b D2/D1-(1+z^2)=7.257e-3   mean weak defect(rho=0.49) at m=2t: 9.390e-4
      t=back=18: max_b D2/D1-(1+z^2)=7.152e-6   mean weak defect(rho=0.49) at m=2t: 9.382e-4
      resampling gap for m=6,8,10,12: [0.150455, 0.166681, 0.177101, 0.182496]
    z=0.25 p=0.015625 gap*h=1.386294
      t=back=3: max_b D2/D1-(1+z^2)=1.811e-1   mean weak defect(rho=0.49) at m=2t: 1.646e-4
      t=back=8: max_b D2/D1-(1+z^2)=1.885e-4   mean weak defect(rho=0.49) at m=2t: 8.296e-5
      t=back=18: max_b D2/D1-(1+z^2)=1.797e-10   mean weak defect(rho=0.49) at m=2t: 8.296e-5
      resampling gap for m=6,8,10,12: [0.325978, 0.421244, 0.479627, 0.488435]

The averaged comparison recovers the exact gap of the law whose mean weak defect stays fixed and positive. The
resampling eigenvalue shows no sign of closing at these lengths (its last increments are 3 and 2 percent), but the
registered stability criterion failed, so uniformity in the length is **inconclusive** here and no conclusion of this
review uses it. No rerun with a changed criterion was made.

## 12. Comparison with the same-family reviews

Read after the verdicts of Section 1 were committed at 65a14c948: 9ef298187 (R552by and R552bx), 328f77517 (R552bz)
and e8ba77ac3 (R552ca). They accept the three notes, and their derivations agree with mine step by step, including
the constants 16, 6 ell, 4(1 + rho) Delta_M and the exponent n^2 z^7. Two items here are not in them: the missing word
"limiting" in the R552bx Result (C1), whose earlier wording was accepted in 9ef298187, and the observation that the
weak angle is not necessary for a gap (A1, Section 9). I found no same-family review of R552cb or R552cc.

## 13. Not checked

The native inputs of R552bs (R552ak–am, bd, bf); measurability arguments beyond their outline; the
R552cb (2) bound numerically; any Wilson estimate; the source facts on the transfer beyond those cited.
No Lean run, no hosted model, no GPU, no lattice measurement.

## 14. Resume here

Authors: A1 (R552ca scope sentence) and C1 (R552bx "limiting"). Another family should check Section 9, in
particular 9.1 against R552bs input 2 and 9.4 against R552bp Section 4. If it stands, decide whether the
physical-angle route should target the averaged comparison R552bp (1), and state its finite-table reduction with
the same accounting of the pins and the return arc.
