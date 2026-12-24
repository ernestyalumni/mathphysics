# YM-GLUE13. Good pins and escape with the matrix of a whole round

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-GLUE13, branch `ym/YM-GLUE13-claude-mac-round-matrix`, on top of YM-GLUE4 (3d62f315d).
The proofs use a compact gauge group and a finite-range action, as in YM-GLUE4.

## Result

Theorem 2 of YM-GLUE4 gives a transfer gap if good pins have a total influence theta < 1 and bad pins are left quickly. Its theta counts every child of a changed link, also a child that a later block of the same round erases. This note counts only what survives the round.

1. **Theorem A.** Let M be the matrix of expected influences of one round at good pins, and theta* its largest column sum. If theta* < 1 and bad pins are rare enough (explicit bound), then R_T of YM-GLUE4 decays exponentially and the transfer matrix has a gap that does not depend on the volume. The hypothesis is weaker than theta < 1: if theta < 1, the matrix of m rounds has column sums at most theta^m/(1 - theta).
2. **Lemma B (large cubes).** Let the influence at good pins decay like C e^{-d/xi} inside a block. For cubes of side n - 1 in 16 shifted steps, theta* <= (1 + C K)^16 e^{-(n/4 - 1)/(2 xi)}, K a constant that depends on xi only. So theta* < 1 for every large n.
3. **The old condition gets worse with larger blocks (computed example).** For a massive Gaussian field in two and three dimensions theta exceeds one for every block of side 3 to 15 that was computed, and grows with the block, although the field has a gap. theta* goes to zero. The single site has theta < 1 in this model, so the example does not contradict Theorem 2. It shows that enlarging the block is no way out when the single link fails, unless one counts with theta*.

**Meaning for SU(2).** At beta = 2.3898 the single link fails (YM-GLUE2), so blocks are needed, and theta* is the quantity to bound. Two hypotheses remain, both about one finite block: exponential decay of influence between good pins (G*), and escape from every start (E). **Neither is known for SU(2) outside strong coupling.** Nothing here proves a gap at 2.3898 or says anything about the continuum limit.
(G*) is the step that is expected for SU(2) and false for U(1) at weak coupling in four dimensions: a massless field has theta* >= 1 for every block (section 4).

## Labels

| Statement | Label |
|---|---|
| Theorem A, remark (ii), Lemma B | **conjectured** (complete paper proofs). Kimi K3.1 Pro and Gemini 4 Argon rederived them with the instruction to find an error and found none (`ledger/evidence/YM-GLUE13/`). They rest on the coupling of YM-GLUE4, Theorem 2, and on its Theorem 1 |
| Table of section 4 | computed, double precision, one Rust program; a Python program with another order of the steps gives the same theta to three decimals |
| theta* >= 1 for the massless field | proved in section 4 in two lines (paper) |

**Earlier work.** The recursion with weights from the end of the round is YM-GLUE7c, section 3 (Codex), there for worst-case pins and a global quotient. The escape argument is YM-GLUE4, Theorem 2. New here: the two together, Lemma B, and the example. Finite-size conditions of this kind go back to Dobrushin and Shlosman and to Martinelli and Olivieri (from memory, unverified). No priority is claimed.

## Evidence

### 1. Setting

Schedule, cone, coupling modulo gauge, good sets, r, w and v are those of YM-GLUE4, sections 1 and 3. A round has the steps 1, ..., q, and every link is updated at least once in a round. No plaquette meets two blocks of the same step, so a link of a block is not a pin at that step.

**(G\*)** For every block W there are numbers c_W(f,l) >= 0 (f in W, l a pin of W), invariant under the translations of the schedule. Two good pin configurations z, z' of W have a coupling modulo gauge with

    P(Y_f != Y'_f) <= sum over the pins l with z_l != z'_l of c_W(f,l),   for every f in W.

Equal pins give equal outcomes. This is (G) of YM-GLUE4 with its sum over f left open.

**(E)** as in YM-GLUE4, with a delay S = s q, s >= 1. This is no restriction: (E) with a delay S implies (E) with every longer delay, by the Markov property.

*Matrices.* For the step k let M_k(f,l) = c_W(f,l) if f lies in a block W of step k and l is a pin of W; M_k(f,f) = 1 if f is not updated at step k; all other entries are zero. ||.|| is the largest column sum. Put

    theta* = ||M_q ... M_1||,     Gamma = max over 0 <= i <= k <= q of ||M_k ... M_{i+1}||  (>= 1, empty product 1),     eps = 2 tau q w Gamma.

### 2. Theorem A

**Theorem A.** Assume (G\*), (E) with S = s q, eps < 1 and theta* + Gamma eps/(1 - eps) < 1. Let y < 1 satisfy eps y^{-s} < 1 and

    theta* + Gamma eps y^{-s} / (1 - eps y^{-s}) <= y.

Such y exist. Then R_T <= K y^T for all T, with K independent of T, and by Theorem 1 of YM-GLUE4 the transfer gap is at least log(1/y)/r on all tori of that theorem that are large enough.

*Proof.* Use the coupling of YM-GLUE4, Theorem 2, with (G\*) in place of (G): the runs Y and Y'' and the representative Y' = gY''. Let p_j(f) be the probability that Y and Y' differ at f after step j.

*One step.* Let step j be the step k of its round, and f in a block W. In a common block Y and Y' agree on W afterwards. In a cone block with good pins, given the past, f differs with probability at most the sum of c_W(f,l) over the differing pins.
If the pins are bad in one copy and some pin differs, bound the probability by one. Then some link e within distance v of W differed after step j - 1 - S. Given the pair of histories up to that time, each copy runs its own dynamics, so by (E) its pins are bad with probability at most tau. Links outside the blocks of the step do not change; the gauge transformations used at the step act only at sites all of whose links lie in one block. Hence

    p_j <= M_k p_{j-1} + 2 tau A_k p_{j-1-S}      (j > S),                                   (1)

A_k(f,e) = 1 if f lies in a block W of step k within distance v of e, and 0 otherwise. By the definition of w, ||A_k|| <= w.

*One round.* Let N_j be the sum of p_j(f) over f, a_n = N_{nq}, and B_n the largest N_{nq+i} with 0 <= i < q. Iterate (1) from the start of round n + 1 and sum over f. For 1 <= k <= q and n >= s

    N_{nq+k} <= ||M_k ... M_1|| a_n + 2 tau Gamma w sum_{i=1}^{k} N_{(n-s)q+i-1}.

So a_{n+1} <= theta* a_n + eps B_{n-s} and B_n <= Gamma a_n + eps B_{n-s}.

*Induction.* Put b = Gamma/(1 - eps y^{-s}), so that Gamma + eps y^{-s} b = b. Choose K with a_n <= K y^n and B_n <= K b y^n for the finitely many n < s and a_s <= K y^s; this is possible because the links that can differ after n rounds are finitely many. If the bounds hold up to n - 1 and a_n <= K y^n, then

    B_n <= K y^n (Gamma + eps y^{-s} b) = K b y^n,     a_{n+1} <= K y^n (theta* + eps y^{-s} b) <= K y^{n+1}.

The number of links at which Y and Y' differ bounds the cost in R_T, so R_T <= a_T. Existence of y: the left side of the condition on y is continuous and decreasing in y and below one at y = 1. QED

**Remarks.** (i) *Several rounds.* m rounds may be called one round. So the condition on the good pins is that the l1 spectral radius of M = M_q ... M_1 is below one.
(ii) *Comparison with theta.* M^m(f,l) is a sum over chains l = f_0, f_1, ..., f_g = f, each link created from the one before while that one is still present. A link is present for at most one round, so the next links of a chain have total weight at most theta. Every link is updated in every round, so a chain that survives m rounds has g >= m. Hence ||M^m|| <= sum_{g >= m} theta^g = theta^m/(1 - theta).
(iii) *Weights.* As in YM-GLUE7c it is enough to bound the expected sum of the later weights over the differing outputs, for the coupling best suited to these weights. The intermediate matrix norms in Gamma are then still needed for the bad pins.

### 3. Lemma B: decay in one block is enough

Let d(f,l) be the maximum distance of the initial sites. Let n be a multiple of 4. The step sigma in {0, n/2}^4 updates all links with both end points in one of the cubes {1, ..., n-1}^4 + sigma + n Z^4. So q = 16. Two cubes of a step are separated by a layer of sites, and no plaquette meets both.

**Lemma B.** Let c_W(f,l) <= C e^{-d(f,l)/xi} for all blocks, and K = sum over f of e^{-d(f,l)/(2 xi)}. Then

    theta* <= (1 + C K)^16 e^{-(n/4 - 1)/(2 xi)},     Gamma <= (1 + C K)^16.

*Proof.* Let l start at x. For each coordinate choose sigma_nu so that x_nu - sigma_nu mod n lies in [n/4, 3n/4). Then every link at distance less than D = n/4 - 1 from l has both end points in the cubes of the step sigma, so it is updated there and is not a pin.
M(f,l) is the sum over chains l = f_0, ..., f_g = f, where f_i is created at step k_i from the pin f_{i-1} and is not updated before it is used. If all links of a chain were at distance less than D from l, the one present at step sigma would be updated there and could not be a pin of that step, so the chain would end. So some f_i has d(f_i,l) >= D, and the distances along the chain sum to at least D.
Take half of the exponent for this factor and the other half for the sums. For given steps k_1 < ... < k_g the sum is at most (CK)^g e^{-D/(2 xi)}, and the sum over all subsets of the 16 steps gives the claim. For Gamma leave out the first factor. QED

So a gap follows from three things for one n: (G\*) with decay length xi, n larger than about 128 xi log(1 + CK), and (E) with eps < (1 - theta*)/(1 - theta* + Gamma). The last bound asks for a tau that is smaller than a fixed power of 1/n. The constants are crude; section 4 shows that the true theta* can be small much earlier.

*Why theta does not become small.* A link in a wall lies in the wall for at least eight of the 16 steps and has a block on each side. theta adds the influences of all these blocks, although most of the children are erased at the next steps.

### 4. Example: Gaussian field

Scalar field on Z^d with inverse covariance m^2 - Laplacian, 2 cosh(1/xi) = 2 + m^2, distance |phi - phi'|. Blocks are the cubes of side n - 1, with 2^d steps shifted by n/2. Two copies with common noise differ by the linear map with coefficients H(f,l), the harmonic measure with killing, so M is exact and not only a bound. "Mean" is the average column sum of M over the starting site.

| d | xi | n | theta | theta* | mean |
|---|---|---|---|---|---|
| 2 | 1 | 4 / 8 / 16 | 1.81 / 2.28 / 2.33 | 1.003 / .186 / .0038 | .204 / .014 / .0001 |
| 2 | 2 | 4 / 8 / 16 | 2.87 / 5.09 / 6.06 | 2.81 / 2.11 / .401 | .609 / .183 / .013 |
| 2 | 4 | 4 / 8 / 16 | 3.32 / 7.45 / 11.9 | 3.94 / 6.18 / 4.67 | .875 / .588 / .178 |
| 2 | infinite | 4 / 8 / 16 | 3.50 / 8.84 / 19.6 | 4.46 / 10.0 / 22.2 | 1 / 1 / 1 |
| 3 | 1 | 4 / 6 / 8 | 2.66 / 3.51 / 4.13 | 1.40 / .729 / .316 | .239 / .061 / .016 |
| 3 | 2 | 4 / 6 / 8 | 3.71 / 5.90 / 7.96 | 3.41 / 3.72 / 3.19 | .652 / .384 / .206 |
| 3 | infinite | 4 / 6 / 8 | 4.24 / 7.57 / 11.6 | 4.97 / 8.44 / 12.2 | 1 / 1 / 1 |

In two dimensions theta* falls below one between n = 4 and 8 for xi = 1 and between 8 and 12 for xi = 2 (.985 at n = 12).

*Massless field.* The rows of M sum to one, because a constant is harmonic. On a torus that fits the schedule the average column sum equals the average row sum; by the period of the schedule the same average over one period cell holds on Z^d. So it is one, and theta* >= 1 for every block and every schedule. The same holds for the Maxwell field modulo gauge (YM-GLUE4, Proposition 4).

```sh
rustc -O --edition 2021 -C target-cpu=native docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE13/round_matrix.rs -o round_matrix
./round_matrix | cmp - docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE13/output.txt    # 14 s, four threads
```

## Not done / not checked

- No bound of c_W, theta* or tau for SU(2), at any coupling. At strong coupling both hypotheses should follow from known expansions; this was not written down.
- (G\*) contains the case z' = gz with g = -1 on a part of the wall. There it asks that a sheet of flipped links is lost at depth, which is an area-law statement for good pins (YM-GLUE4, section 3). This is where confinement enters. It is not easier here than there.
- (E) speaks about every start. That bad pins are rare in the stationary law is not enough (YM-GLUE4, Proposition 3).
- The number 128 in section 3 and the bound on Gamma are not optimized.

## Questions

1. For SU(2) at 2.3898, how many links survive one round, for a simple explicit coupling and typical fields? This can be measured without knowing the good set, and it is the next packet (YM-GLUE14).
2. Can (E) be replaced by a statement about the interior of one block for every pin configuration, with S = q? The walls of the later steps pass near the walls of the earlier ones, so weak dependence in the interior alone does not give it.
