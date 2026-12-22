# YM-R552rare. Rare pins: the quantifier, solvable chains at fixed physical block size, a screening bound for SU(2), and a repaired gate without a shell gate

Claude Opus 5.5 (`claude-opus55-r552rare`), December 21–22, 2026. Base: 69b22ff65 (YM-R552star). Registration and outputs: `ledger/evidence/YM-R552rare/`. Program: `Rust/exact-transfer/examples/ym_r552rare_pins.rs` (standard library). During a pause of this session Codex wrote YM-R552rareq, YM-R552rareqb and YM-R552rareqc (paper only, each on its own branch, not on master). I read them before the second set of runs. Agreements and differences are stated where they arise.

## Result

1. **Quantifier (Task 1).** Input R552bg (1) / R552bi (2) holds with constant g if and only if, for every v > 0, the probability of the pins that admit a test with variance at least v and deficit at least v tends to 0 in the ordered returns (Proposition 1.1). Pins of probability bounded below along the regulator must therefore carry the gate, up to tests of vanishing variance. This is the PI's essential infimum, restricted to nondegenerate tests. Averaging over pins does not weaken it, because the tests may depend on the pins. This agrees with Codex (YM-R552rareq, items 1–2). The Knabe step of R552bg (3) and R552star (4.1) uses less: only the translation sum Σ_b E Var(u | ext D_b) ≤ (|C|/g) D_u, in which pin updates may also be charged (Lemma 1.2).
2. **Solvable chains at fixed physical block size, mesh tending to zero (Task 2).** One-dimensional continuum chains, all with a transfer gap. The values agree at two meshes to 1e-4.
   - (A) Superquadratic V (intrinsically ultracontractive): every pinned split angle obeys rho ≤ 1 - (c_h/C_h)^2 for all pins. The bound tends to 0 as the block grows. **No obstruction.** Computed sup over pins for phi^4: 0.416, 0.178, 0.075 at l = 1, 2, 3, attained at the zero pin.
   - (B) V = |phi|: convex, with no bistability. For pins above M the interior law is within e^(-2R^2/L) in total variation of the massless Brownian bridge. So the gate tends to the massless value (rho → 2/3, computed to six digits) at every block size. These pins have positive probability. **The pinned criterion fails at every l and r.** Moreover no criterion of the completed-square class (pinned, averaged, or charging any further block energies, including those of Theorem 4.1 and of YM-R552rareqb) can hold in this gapped model (Proposition 2.3).
   - (C) V = |phi| (2 - cos 2 pi phi): near half-integer pins at height k the interior is bistable with barrier of order k^(1/2). At k = 100 the balanced two-state test has energy/variance 3.3e-3 (computed). **The PI's mechanism exists**: the gate has essential infimum 0 at every block size, with barriers of every height.
   - The deciding feature is whether the interior forgets large pins uniformly ("coming down from infinity"), not compactness of the field and not bistability as such. With compact spins in dimension d ≥ 3, a surface layer can still order at rare pins (Remark 2.5).
3. **SU(2) (Task 2).**
   - (a) Half-instanton boundary data on a ball give two absolute minimizers of the Dirichlet problem, one self-dual and one anti-self-dual. In each block update the other topological class costs at least 8 pi^2 (1 - 2 kappa_V)/g^2, i.e. 55.7/g^2 at r = 3 and 77.7/g^2 at r = 8. Bistable pins therefore exist at every scale, with barriers of order 1/g^2(l).
   - (b) **Proposition 3.2 (interior screening, paper proof).** Absolute minimizers of the SU(2) Yang–Mills action on B_R satisfy ∫_{B_(R/2)} |F|^2 ≤ C_*, a universal constant, for every boundary datum. This fails for U(1). It is the gauge-theory analog of the Hardt–Kinderlehrer–Lin bound for harmonic maps into simply connected targets. Classically, then, large continuum-scale field strength at the pins is screened. Barriers that grow with the pins, as in (C), do not arise. Barriers of order C_*/g^2(l), as in (a), do.
4. **Repair (Task 3), Theorem 4.1.** Bad pins may be charged to the energies of the collar blocks. The condition is a uniform two-replica escape: after a collar block is redrawn, a bad pin there has conditional probability at most tau, for every surrounding configuration. No gate at bad pins and no shell gate is needed. At side 16 the criterion passes if good pins have gate g > 0.2441 (exact certificate of R552star, bad mass → 0), or for g = 1 with total bad mass N tau < 0.279. In a four-state chain with g_worst = 0.02 at bad pins, the inequality holds with ratio at most 0.71 (computed). Codex's repair (YM-R552rareqb/qc) uses instead a return gap and a shell gate on an enlarged patch; the two are complementary.
5. **Other candidates (Task 3).**
   - An annealed gate charging interior energies only is equivalent to the pinned one.
   - Multiscale and percolation dilution fail in model (B) at one step: one extreme site spoils an unbounded number of patches.
   - Finite-time decay from a fixed patch defect, combined with CMV7root: the amplified test carries a total localized defect δ/σ^2, and slow modes on rare events have σ^2 ≤ δ. Codex's rare-mode model (YM-R552rareq §3) is the exact obstruction.
6. **Target (Task 4).** Retire the pinned gate (1) as an analytic target. If the patch route is kept, the target is Theorem 4.1 (good-pin gate with vanishing mean defect, plus uniform two-replica escape) or Codex's return form. For SU(2), Proposition 3.2 makes the escape condition plausible and identifies a non-abelian input: π_1(SU(2)) = 0, which U(1) lacks. Model (B) shows that the completed-square patch route is not complete for gapped laws. Statement (N) of CMV7root has no pins and is not affected by the pin obstruction. It is affected by rare slow modes (Codex's rare-mode model), so it is not a weaker target in that respect.

No mass-gap claim. Nothing is proved about the Wilson, induced or native law.

## Labels

- 1: **conjectured** (paper proof, Section 1; same conclusion reached independently by Codex, same-family review accepted there).
- 2 (A), (B): **conjectured** (paper proofs, Section 2). The angles and probabilities are **computed** (R1, R1b; two meshes). Intrinsic ultracontractivity for |phi|^beta, beta > 2: **source-claims** (Davies–Simon, as stated in arXiv:2602.04685, p. 3, opened; the original was not opened). Proposition 2.3: **conjectured** (paper proof).
- 2 (C): **conjectured** (proof sketch, Section 2.4). Energy/variance values **computed** (R1b (b)).
- 2, Remark 2.5: **conjectured** (sketch only).
- 3 (a): **conjectured** (classical paper argument). The block charges are **computed** (R3). The step from classical barriers to the quantum gate at weak coupling is a **heuristic**. Isobe–Marini (arXiv:1005.5379, abstract and Section 1 opened) prove multiple solutions of the Dirichlet problem in a different, small-data regime.
- 3 (b): **conjectured** (paper proof, Section 3.2, with one compactness step stated but not written in detail). Hardt–Kinderlehrer–Lin, Ann. Inst. H. Poincaré Anal. Non Linéaire 5 (1988) 297–322: **source-claims**, opened at pp. 299–301 (interior energy bound, simply connected targets) and p. 317 (the circle-valued counterexample).
- 4: **conjectured** (paper proof, Section 4). The finite-chain check is **computed** (R2, R2b), one author, one program.
- 5: **conjectured** (Section 5).
- 6: assessment.
- No statement here is verified by another model family.

## Evidence

### 1. Quantifiers

Notation of R552bg Section 1 and R552bi Sections 1 and 3. For a patch I with collar pins y, an admissible test w with values in [0, 1], and a constant g, let

    deficit_g(w; y) = g Var_{q_y} w - Σ_{i∈I} E_{q_y} Var(w | D_I \ V_i),
    d_g(y) = sup_w deficit_g(w; y)   (clipped to [0, g/4]).

The smallest admissible defect in R552bg (1), normalized by the oscillation, is d_g(y) (measurability as in YM-R552rareq §1).

**Proposition 1.1.** For v > 0 let W_v = {y : some admissible w has Var_{q_y} w ≥ v and deficit_g(w; y) ≥ v}. Then R552bg (1) holds with constant g if and only if lim_k R P(W_v) = 0 for every v > 0. The same holds for R552bi (2), with the split deficit Cov - (rho/2)(Var a + Var b).

*Proof.* On W_v, d_g ≥ v. Hence E d_g ≥ v P(W_v), and the condition is necessary. Conversely, off W_v every w has either Var w < v, so that its deficit is at most g v, or deficit < v. So d_g ≤ max(g, 1) v there, and E d_g ≤ max(g, 1) v + (g/4) P(W_v). Let k grow, then v tend to 0. ∎

*Consequences.*

- (i) If pins of probability bounded below along the regulator carry tests of fixed variance and fixed deficit, the input fails. In a limit law this is an essential infimum of the gate over pins, restricted to tests of nonvanishing variance.
- (ii) Tests of small variance do not count. In model C at a well pin (y = k, k = 100) the split angle is 0.97 (output-r1). That angle is carried by an event of probability of order e^(-18) (estimate: two barrier crossings, 2 (4/pi) 10, minus the gain L = 7.5), so it contributes almost nothing to the defect.
- (iii) Averaging the inequality over pins at fixed tests would be weaker, but the tests in R552bg Section 2 are restrictions of a window function at fixed exterior, so they may depend on the pins. Codex's example (YM-R552rareq §1) shows that the two orders of quantifiers differ.
- (iv) Whether (i) occurs is a question about the law: do bad pins keep a probability bounded below as the mesh tends to zero at fixed physical block size? In Codex's four-state chain (YM-R552rareq §2) the bad pin's probability tends to zero with the parameter. In models B and C below it does not: the probabilities agree at two meshes (output-r1, R1 for B at 1/a = 8, 16).

**Lemma 1.2 (what the proof uses).** In R552bg (3), and in the first term of R552star (4.1), the patch input enters only through

    Σ_b V_b(u) ≤ (|C|/g) D_u + (defects),   V_b(u) = E Var(u | ext D_b),          (AG)

for the window law and the tests used (the evolved u_t of R552bh). Indeed ||A_b u||^2 ≥ 2a <A_b u, u> - a^2 ||u_b°||^2 with Σ_b <A_b u, u> = W D_u, and the optimal a gives Σ_b ||A_b u||^2 ≥ (W^2 g/|C|) D_u from (AG) alone. So any statement implying (AG) can replace the pinned gate. If the right side of (AG) uses only energies of updates inside each D_b, then (AG) for all bounded tests is equivalent to the pinned input: take u = 1_B(y) w_y(x) with B a set of pins. A weaker statement must charge energies of updates that move the pins. This is the room used in Section 4.

### 2. Controlled models: one-dimensional chains

Density exp(-∫ [phi'^2/2 + V(phi)]) on the line (Euclidean time), transfer operator e^(-hH) with H = -(1/2) d^2/dphi^2 + V. When V → ∞, H has discrete spectrum and a gap m > 0. Blocks V_i = [i l, (i + 3/2) l). For r = 2 the patch is D = [0, 5l/2] with pins y = (y_0, y_1), and its gate is 1 - rho(y), where rho is the maximal correlation of phi(l) and phi(3l/2) (Markov property). Lattice version with mesh a: weight exp(-(x - x')^2/(2a) - a (V(x) + V(x'))/2). One-dimensional threshold for r = 2 (R552bg (3)–(4) in one dimension: kappa = 2 cot^2(theta/2)/(r(r+1)), loss 1 - cos theta): g > 1/2.

#### 2.1 Superquadratic potentials: no obstruction

**Proposition 2.1.** Suppose e^(-hH) is intrinsically ultracontractive, with c_h psi(x) psi(x') ≤ e^(h E_0) k_h(x, x') ≤ C_h psi(x) psi(x') for every h > 0, where psi is the ground state. Then for all pins y_0, y_1 and all lengths s, s' > 0, the maximal correlation of phi(s) and phi(s + h) in the bridge on [0, s + h + s'] satisfies

    rho ≤ 1 - (c_h/C_h)^2,     and c_h/C_h → 1 as h → ∞.

*Proof.* The joint density of (phi(s), phi(s+h)) relative to the product of its marginals is

    r(x, x') = k_h(x, x') k_(s+h+s')(y_0, y_1) / [ k_(h+s')(x, y_1) k_(s+h)(y_0, x') ].

By the semigroup property and the upper bound, k_(h+s')(x, y_1) ≤ C_h psi(x) e^(-(h+s')E_0) psi(y_1), and similarly for the other factor. By the lower bound applied in the middle, k_(s+h+s')(y_0, y_1) ≥ c_h e^(-(s+h+s')E_0) psi(y_0) psi(y_1). Hence r ≥ (c_h/C_h)^2 =: eps. A joint law that dominates eps times the product of its marginals has maximal correlation at most 1 - eps. The limit c_h/C_h → 1 follows from the spectral expansion and ||e^(-tH)||_(2→∞) bounds at a fixed time. The lower bound at every h follows from the upper bound by restricting the middle integration to a compact set carrying most of psi^2. ∎

- By the Markov property the same bound holds for every split of the R552bi tree whose exclusive pieces are separated by h = l/2. So the patch gate is bounded below uniformly in the pins, and it tends to 1 as l grows (R552bi (4)).
- Intrinsic ultracontractivity holds for V = |phi|^beta with beta > 2, but not for beta = 2 (arXiv:2602.04685, p. 3, citing Davies and Simon; the original not opened). The quartic case beta = 4 is covered. For the Gaussian (beta = 2) the gate does not depend on the pins, so no bound is needed.
- *Computed* (R1, R1b): phi^4 has rho(y,y) = 0.4155, 0.3276, 0.3090, 0.2986, 0.2930 for y = 0, 5, 10, 20, 40 at l = 1, and the supremum over the scanned pins decreases with l (0.416, 0.178, 0.075). The approach to the large-pin limit is of order 1/y (decrement ratios 0.56–0.60), as the classical descent time 1/(2^(1/2) y) predicts. For the double well (phi^2 - 2)^2 the largest value is at the zero pin (0.911, 0.905, 0.866), and large pins lower rho.

#### 2.2 Linear growth: the gate becomes massless

**Proposition 2.2.** Let V = |phi| and let the pins satisfy y_0, y_1 ≥ M with M ≥ L^2/8 + R, L the patch length. The pinned law q_y is within total variation e^(-2R^2/L) of the Gaussian law q^lin. The latter is a Brownian bridge whose mean is the chord minus t(L - t)/2.

*Proof.* The weight e^(-∫|phi|) is at most e^(-∫phi), with equality on Omega_+ = {phi > 0 on [0, L]}. Hence Z ≥ Z_lin q^lin(Omega_+), and the total variation is at most q^lin(Omega_+^c). The linear tilt shifts the mean only, by -t(L - t)/2 ≥ -L^2/8. So the mean of q^lin is at least M - L^2/8 ≥ R on [0, L]. Leaving Omega_+ then needs the centered bridge (unit diffusion) to go below -R, which has probability e^(-2R^2/L). ∎

- The covariance of q^lin is that of the free bridge. So its gate is the massless gate g_free(r), which by Brownian scaling does not depend on l. For r = 2, rho = 2/3 and g_free = 1/3 < 1/2. *Computed*: rho(y,y) = 0.666667 for y ≥ 6, 12, 16 at l = 1, 2, 3, at both meshes.
- Every [0, 1]-valued test changes its variance and its block energies by at most the total variation (prediction-error infima; YM-R552rareq (2)). Hence d_g(y) ≥ d_g^free - (1 + |I|) e^(-2R^2/L) for these pins. Here d_g^free > 0 for every g above g_free(r). That g_free(r) lies below the threshold for every r follows from validity: the Knabe step applied to the free field would otherwise give ||A u||^2 ≥ lambda D_u on long-wave tests, which is false.
- The pins have positive probability at every mesh: P(y_0, y_1 ≥ 4) = 2.5e-11 at l = 1 (computed; mesh-independent to 1 percent). Hence (1) fails for every l and every r, although the chain has a transfer gap (m = 2^(-1/3)(2.33811 - 1.01879) = 1.047, from the Airy zeros; from memory, unverified).

#### 2.3 No completed-square criterion in model B

**Proposition 2.3 (no completed-square criterion holds in model B).** Let Γ_free(r) = sup_ξ Σ_b V_b^free(ξ) / D^free(ξ), the supremum over compactly supported linear functionals of the free path. For every l and r, (AG) of Lemma 1.2 with constant Γ in place of |C|/g holds for all bounded tests of the chain B only if Γ ≥ Γ_free(r) > |C|/t_r, where t_r is the threshold. Hence no criterion that feeds the completed square through (AG) can pass in model B, whatever further block energies it charges. This includes Theorem 4.1 below and the enlarged-patch form of YM-R552rareqb.

*Proof.* Choose a linear ξ with Σ_b V_b^free(ξ) > (|C|/t_r) D^free(ξ). It exists, because otherwise R552star (4.1), which is an identity for each test, would give (Q*) for the free path. Let Ξ = Σ_(m=1)^K ξ_m be K translates far apart inside [-T, T], and A = {phi(-T') ≥ M', phi(T') ≥ M'} with T' = T + 2l and M' ≫ T'^2. Put u = 1_A e^(iθΞ) and treat the real and imaginary parts separately.

- On A, by Proposition 2.2, every block and patch strictly between ±T' sees the tilted bridge up to a total variation e^(-cM'), and Ξ is Gaussian there. So E Var(u | V_i^c) = P(A)(1 - e^(-θ^2 v_i)) and V_b(u) ≥ P(A)(1 - e^(-θ^2 V_b(Ξ))) up to these errors.
- Only the O(1) blocks containing ±T' change A. Each costs at most P(A).
- Hence Σ_b V_b(u)/D_u → Σ_b V_b(Ξ)/Σ_i v_i(Ξ) as θ → 0 with θ^2 K → ∞. The limit is the free ratio for ξ. ∎

Model B has a transfer gap. Whether its block heat-bath dynamics has a gap is not proved here. A heuristic says yes: large-field regions drift down at a fixed rate, so functions concentrated on them relax quickly. The completed-square route thus loses by summing V_b over all translates. The patch route is not complete for gapped laws.

#### 2.4 Bistability with unbounded barriers

Model C: V(phi) = |phi| (2 - cos 2 pi phi), with wells at the integers, V(k) = k, and barrier tops of height 3(k + 1/2). Near height k, V - V(k) ≈ 2k sin^2(pi phi), so crossing one barrier costs the classical action ∫ (2(V - V(k)))^(1/2) dphi ≈ (4/pi) k^(1/2) (WKB). Each unit of length spent in well k + 1 instead of well k costs 1.

*Sketch.* Take pins balanced near k + 1/2, so that wells k and k + 1 have equal weight. Descending to lower wells j steps down gains at most jL but costs at least c j k^(1/2) in tunneling action. Jumping between the two wells inside the patch costs e^(-(4/pi) k^(1/2)). So for k → ∞ the bridge concentrates on two states, "in well k" and "in well k + 1", each with probability near 1/2. The indicator w of {phi(5l/4) > k + 1/2} has variance 1/4. A block update changes w only through a tunneling event inside the block, so its energy/variance tends to 0 like e^(-c k^(1/2)). Balanced pins form an open set of positive probability. Hence the gate has essential infimum 0 at every block size, and arbitrarily high barriers occur with positive probability. This is the mechanism conjectured by the PI, realized in a gapped law.

*Computed* (R1b (b), 1/a = 128): energy/variance of w at the balanced pin is 0.37 (k = 16, l = 1), 0.068 (k = 36), 0.0088 (k = 64) and 0.00100, 0.00207, 0.00331 at k = 100 for l = 1, 2, 3. At k = 16 and l = 2, 3 the balanced pin lies outside the scanned interval. The maximal correlation at k = 100 is 0.9995, 0.9990, 0.9983 (R1, both meshes).

#### 2.5 Which features matter, and the SU(2) translation

| model | transfer gap | pins | pinned gate | why |
|---|---|---|---|---|
| G (Gaussian) | yes | unbounded | independent of pins | linear |
| A (phi^4) | yes | unbounded | uniform, → 1 as l grows | pins forgotten (ultracontractive) |
| B (abs. value) | yes | unbounded | → massless at large pins | not forgotten; locally massless |
| C (wells) | yes | unbounded | ess inf 0 | not forgotten; bistable, barriers ~ k^(1/2) |
| Codex 4-state | yes | finite | ess inf → 0 with the bad pin's probability | rare locked bridges |

The arguments use only the Markov property and how the interior law depends on large pins. Compactness of the field bounds the lattice pins but not the continuum-scale field strength of SU(2) pins, which is unbounded at fixed physical size as the mesh tends to zero. Proposition 3.2 below shows that this strength is screened classically in SU(2) but not in U(1).

**Remark 2.5 (compact spins in d ≥ 3; sketch).** Even bounded spins do not save the pinned gate in dimension d ≥ 3. Take spins (sigma_x, eta_x) with sigma = ±1 and eta ∈ {0, 1, ..., d}, eta ≠ 0 with prior probability p. Coupling: K sigma_e' 1{both ends of e have the same color c ≠ 0} for each pair of opposite plaquette edges e, e', where color c activates only edges e' not in direction c.

- Pins of color 1 on a whole face of the collar activate Ising couplings ≥ K in the first interior layer, in directions 2 to d. No coupling to the pinned sigma is activated. So the interior law is exactly symmetric under sigma → -sigma.
- By Griffiths' second inequality and a Peierls bound in the (d-1)-dimensional layer, the sign of the layer magnetization is a balanced test. Its block energy is at most r^d exp(-c K (r l)^(d-2)). So the gate at these pins is below every threshold, for every l and r, once K is large.
- If p e^(CK) is small, a convergent cluster expansion gives exponential clustering of the infinite-volume law.

Bad pins have fixed positive probability at fixed lattice size. In d = 2 the surface is one-dimensional, and Martinelli, Olivieri and Schonmann prove that weak mixing implies strong mixing for squares (Comm. Math. Phys. 161 (1994); abstract opened). The four-dimensional case has three-dimensional surfaces.

### 3. SU(2): exact bistable pins and interior screening

#### 3.1 The half instanton

Let g(x) = x/|x| (unit quaternions), A_f = f(|x|) g^(-1) dg, and BPST: f(r) = r^2/(r^2 + rho^2), self-dual, charge 1, action 8 pi^2/g_c^2. On the sphere |x| = rho the trace is a = (1/2) g^(-1) dg, with Chern–Simons number 3f^2 - 2f^3 = 1/2. The inversion x → rho^2 x/|x|^2 fixes this sphere pointwise and reverses orientation. It carries the outer half of the instanton (|x| > rho) to an anti-self-dual connection on the ball with the same trace, regular at the center after a gauge change, with charge -1/2. The inner half is the self-dual extension, with charge +1/2.

- Every extension of a to the ball has topological charge in 1/2 + Z, so its action is at least 4 pi^2/g_c^2.
- The self-dual and the anti-self-dual extensions attain this bound. They are therefore absolute minimizers of the Dirichlet problem, in charge sectors +1/2 and -1/2.
- *Per block.* For a block V inside the ball, with charge kappa_V of the self-dual solution in V, any configuration in another sector differs in the topological charge of V by an integer. Its action exceeds the self-dual one by at least 8 pi^2 (1 - 2 kappa_V)/g_c^2.
- *Computed* (R3): for the ball inscribed in the patch (radius (r + 1/2)/2 in block units, rho equal to that radius), the centered block of side 3/2 has kappa_V = 0.324, 0.147, 0.071, 0.037, 0.021, 0.013, 0.008 for r = 2, ..., 8. The exponent 8 pi^2 (1 - 2 kappa_V) is 27.8, 55.7, 67.7, 73.0, 75.6, 77.0, 77.7.

*Heuristic consequence.* At weak coupling g^2(l) → 0 (blocks small against the confinement scale), pins near these data make each block update preserve the sector except with probability exp(-55.7/g^2(l)) for r = 3. Both sectors then reveal themselves in both exclusive pieces of every split: rho → 1, gate → 0. Positive probability of such pins at fixed physical size, and the semiclassical description of the pinned law, are assumed, not proved. Isobe and Marini prove multiple solutions of the Dirichlet problem on the four-ball for small boundary data (arXiv:1005.5379; they also report that a minimizer exists in one of the sectors ±1 for non-flat data). The example here is different: large data with an exact degeneracy.

#### 3.2 Interior screening for SU(2)

**Proposition 3.2.** There is a universal constant C_* such that every absolute minimizer A of ∫_{B_R} |F_A|^2 among connections on B_R with a given boundary trace (all topological sectors allowed) satisfies ∫_{B_(R/2)} |F_A|^2 ≤ C_*. The same holds for quasi-minimizers with excess at most K, with C_*(K). For U(1) no such bound exists.

*Proof.* By scaling R = 1. Let E(r) = ∫_{B_r} |F|^2 and b(r) = ∫_{S_r} |F_tan|^2 ≤ E'(r).

- **Extension lemma.** A connection a on S^3_r with ∫|F_a|^2 = b has an extension to B_r with action at most C_0 (1 + (r b)^(3/4)).
  - For x ∈ S^3_r let rho(x) be the largest rho ≤ rho_0 r with rho ∫_{B_rho(x)} |F_a|^2 ≤ delta, where delta is below Uhlenbeck's threshold in dimension 3. It is 1-Lipschitz.
  - Cover the sphere by balls B(x_i, rho_i) of bounded overlap. Those with rho_i < rho_0 r satisfy rho_i b_i = delta. Hölder gives the number of balls N ≤ C + (Σ 1/rho_i)^(3/4) (Σ rho_i^3)^(1/4) ≤ C + C (b/delta)^(3/4) r^(3/4).
  - On each ball take Uhlenbeck's Coulomb gauge (W^(1,2)-small in scaled units). Build one global gauge on a triangulation subordinate to the cover, skeleton by skeleton. Vertices: any frame. Edges: paths in SU(2). Triangles: π_1(SU(2)) = 0. Tetrahedra: π_2(SU(2)) = 0. The transition functions are W^(2,2) in dimension 3, so their traces are W^(1,4) on faces and W^(1,2) on edges. Bounded sets of such traces are compact in C^0. So a finite net of smooth null-homotopies plus a collar interpolation gives extensions with uniformly bounded W^(1,4) norm on each simplex. This is the step written as a compactness argument, not in detail.
  - In that gauge A' satisfies ∫_{B_i} |A'|^4 ≤ C and rho_i^(-2) ∫_{B_i} |A'|^2 ≤ C in scaled units. Put Ã(t, x) = chi(t/rho(x)) A'(x) in the collar coordinate t = r - |y|. Then |F_Ã| ≤ |F_A'| + |A'|^2 + C |A'|/rho, and the action is at most C N. ∎
- **Differential inequality.** Gluing the extension gives a competitor. The extension matches the trace of A on S_r only up to a gauge s: S_r → SU(2), possibly of nonzero degree. Extend s homogeneously into B_r, with one point singularity at the center, and transform the extension by it. The curvature transforms covariantly, so the action is unchanged. This is what "all topological sectors allowed" means here; on the lattice it is automatic, since the interior links are unconstrained. By minimality, E(r) ≤ C_0 (1 + (r E'(r))^(3/4)). With s = ln r: dE/ds ≥ ((E/C_0 - 1)_+)^(4/3). If E(1/2) ≥ 2C_0, then d(E^(-1/3))/ds ≤ -(1/3)(2C_0)^(-4/3) on [ln(1/2), 0]. Hence E(1/2)^(-1/3) ≥ (ln 2/3)(2C_0)^(-4/3), that is E(1/2) ≤ 27 (2C_0)^4/(ln 2)^3. ∎
- **U(1).** The minimizer is the harmonic extension. Boundary data of size f give interior action of order f^2 R^4. The global-gauge step fails because π_1(U(1)) = Z. Hardt, Kinderlehrer and Lin (1988, p. 317) give the analogous counterexample for harmonic maps into the circle, and prove the interior bound for simply connected targets (pp. 299–301).

*Meaning.* For SU(2), classically, an arbitrarily strong field at the pins is screened within a layer of depth of order f^(-1/2). The interior action of a minimizer is bounded by a universal constant times 1/g^2. So the growth of barriers with the pins that drives model C has no classical analog in SU(2). Barriers of size O(1/g^2(l)), as in Section 3.1, remain. This is the gauge-theory analog of "coming down from infinity", which Moinat and Weber prove for the dynamic Phi^4_3 model (arXiv:1811.05764, abstract opened). The quantum statement — a uniform escape probability for the pinned SU(2) law — is the conjecture behind (E2) in Section 4.

### 4. A repaired gate: bad pins charged to collar energies

Window law, interior tests u. For a translate b let y be its pins (the variables of ext D_b read by its patch law), and G_b ∪ B_b a measurable partition of pin space into good and bad. Suppose B_b ⊂ ∪_(α∈𝒜) B_(b,α), where 𝒜 indexes the collar blocks V_j, j = j_b(α), of the patch: the index shell {-1, ..., r}^4 \ {0, ..., r-1}^4, N = (r+2)^4 - r^4 blocks. B_(b,α) depends on the pins inside V_j (and possibly further out). Write x_o for the variables of D_b \ V_j and z' for those outside D_b ∪ V_j.

**(H1) Good-pin gate.** For y ∈ G_b and every admissible w: g Var_{q_y} w ≤ Σ_(i∈I_b) E_{q_y} Var(w | D_b \ V_i) + eps_b(y) osc(w)^2, with lim R E eps_b = 0.

**(E2) Two-replica escape.** In the law of (y, x, x'), with y from the window law and x, x' independent draws from q_y, for every α:

    P^(2)(B_(b,α) | x_o, x_o', z') ≤ tau   almost surely.

(A version with an excess of vanishing mean, E (P^(2) - tau)_+ → 0, costs only that mean times osc^2.)

**Theorem 4.1.** Under (H1) and (E2), for every s > 0 with (1 + 1/s) N tau < 1 and every interior test u,

    Σ_b V_b(u) ≤ (|C|/g_eff) D_u + (defects of vanishing mean),
    1/g_eff = [ 1/g + (1 + s)(1 + tau^(1/2))^2 N/|C| ] / [ 1 - (1 + 1/s) N tau ].

Consequently R552star Theorem 4.1 and R552bg (5) hold with g_eff in place of g. At side 16 the criterion passes when g_eff > 0.212832.

*Proof.* Fix b and α, and let j = j_b(α). Write N_α(f)^2 = E[1_(B_(b,α)) Var(f | ext D_b)] = (1/2) E^(2)[1_B (f(x,y) - f(x',y))^2]. This is a seminorm, and N_α ≤ N with N(f)^2 = V_b(f).

- Split u = Q_j u + P_j u. First, N_α(Q_j u) ≤ N(Q_j u) ≤ ||Q_j u||.
- P_j u is a function of (x_o, z'), the variables outside V_j. By (E2), N_α(P_j u)^2 ≤ tau N(P_j u)^2. Moreover N(P_j u) ≤ N(u) + N(Q_j u) ≤ V_b^(1/2) + ||Q_j u||.
- Hence N_α(u) ≤ (1 + tau^(1/2)) ||Q_j u|| + tau^(1/2) V_b^(1/2), and N_α(u)^2 ≤ (1 + s)(1 + tau^(1/2))^2 ||Q_j u||^2 + (1 + 1/s) tau V_b.
- On good pins (H1) gives E[1_(G_b) Var(u | ext D_b)] ≤ g^(-1) Σ_(i∈I_b) ||Q_i u||^2 + E eps_b osc^2.
- Add the two contributions and solve for V_b. Sum over b. Each block index occurs in |C| patches as an interior block and in N patches as a collar block. ∎

*Constants* (R3, exact R552star certificate at side 16):

- With tau → 0, the criterion needs g > 0.2441 (against 0.2128 for the pinned gate).
- The admissible total bad mass N tau is 0.033, 0.106, 0.159, 0.198, 0.248, 0.265, 0.279 for g = 0.3, 0.4, 0.5, 0.6, 0.8, 0.9, 1.
- At N tau = 0.01 and g = 0.5 the rate is lambda = 0.101.
- With g ≤ 1 the criterion needs N/|C| < 1/t_r - 1. At side 6 this fails (N/|C| = 2.16 against 0.155), and also at side 8 (1.44 against 0.653), at side 7, and at the Codex certificates of sides 9, 13, 14 and 15 (side 15: 0.650 against 0.389). Side 16 (0.602 against 3.70) is the smallest side with an exact certificate that can be repaired this way.

*Finite-chain check* (R2, R2b): states 0, +, -, *, blocks {j, j+1}, patch {0, 1, 2}, bad pin = *.

- The pinned gate is g_worst = 0.087 (or 0.021) at bad pins and g = 0.55 (or 0.51) at good pins, with tau from 1e-10 to 0.069.
- Over all 16 outer configurations and all 1024-dimensional tests, the largest value of V_b(u)/RHS is 0.69, 0.69, 0.71 (R2) and 0.58, 0.49, 0.30, 0.29 (R2b). All are at most 1.
- With interior energies alone the ratio is exactly 1/g_worst (11.5 to 48.3), as Lemma 1.2 predicts.

*Comparison with YM-R552rareqb/qc (Codex).*

- Codex enlarges the patch by its collar, pays the collar's conditional variance by a shell gate gamma, and needs a return gap c of the good-pin conditional return on the interior marginal. Its threshold refers to the enlarged box. That gives c ≥ 0.380 at side 16 with gamma = 1 and no multiplicity.
- Theorem 4.1 keeps the patch. It needs no gate of any kind at bad pins and no shell gate. It pays with a *uniform* condition on a conditional probability, (E2), where Codex's form has vanishing-mean defects.
- Both reduce to the completed square through (AG), so Proposition 2.3 limits both.
- (E2) is expected, but not checked, in model A and in model C (after a redraw the field at depth lies in a well; (H1) for C is not checked either). In Remark 2.5 it holds when p e^(CK) is small, by the single-site bound on the color weights. It fails in model B, whose surroundings at large field force the pins to stay large. Proposition 2.3 shows that nothing of this class can work there.

*A sufficient condition for (E2).* Suppose that, at fixed z', the law of the collar part y_j given x_o changes by at most a factor Lambda when x_o changes. Then tau ≤ Lambda^2 p̄, where p̄ = ess sup P(B_(b,α) | V_j^c) is the single-replica escape probability. In the continuum the touching parts of y_j and x_o make Lambda infinite, so (E2) should be checked directly.

### 5. The other candidates

- **Annealed gate with interior energies only.** It is equivalent to the pinned gate (Lemma 1.2).
- **Multiscale or percolation dilution.** Such schemes prove (AG) for all tests, so Proposition 2.3 excludes them in model B. The failing step is that one extreme site spoils an unbounded number of patches: about (M/l^2)^(1/2) patches for a pin of height M, all of which see a locally massless law. For bounded spins with uniform escape the multiplicity is bounded, and Theorem 4.1 already applies.
- **Finite-time decay from a fixed patch defect, then CMV7root.** With the localized defect of R552star Section 4, an evolved template satisfies D(u_t) ≤ e^(-2 lambda t) D(u_0) + delta C s_0^2 e^(2 Q_0 t)/lambda. This is decay until D is of order delta^(lambda/(lambda + Q_0)). The amplifier of CMV7root Theorem 4.2 normalizes copies by sigma^2 = Var x. The localized defect of chi(S_N) is then of order delta/sigma^2 per unit variance. Slow modes on events of probability p have sigma^2 ≈ p, which may be below delta. Codex's rare-mode model (YM-R552rareq §3) makes this exact: fixed small patch defects, a single mixing phase, and balanced slow tests. The candidate fails at the normalization step unless the defect is relative to the variance (YM-R552rareq §5).
- **Annealed completed square for the evolved tests only.** This is what R552bh needs. It is not a finite-patch statement. In model B it may hold although (AG) fails; not studied.

### 6. Consequence for the target

1. The pinned gate R552bg (1) / R552bi (2), and the split angles of (7.1), should not be the analytic target. They require uniform behavior at pins of fixed probability: a strong-mixing property for all boundary conditions of positive probability. This is stronger than a mass gap. It fails in gapped models (B, C, Remark 2.5).
2. If the patch route is kept, the target is Theorem 4.1: a good-pin gate with vanishing mean defect, plus uniform two-replica escape (E2) for a definition of "bad" with total mass N tau below the table. Codex's return form is the alternative. For SU(2), Proposition 3.2 is the classical reason to expect (E2) for "bad = large field strength near the pins". It uses π_1(SU(2)) = 0, a non-abelian input that U(1) lacks. Exact bistable pins (Section 3.1) must be classified as bad; they are escaped by redrawing a block, because the sector is a global property of the patch.
3. Model B shows that no completed-square patch criterion is necessary for a gap. A proof for SU(2) through this route needs SU(2) to behave like model A or C, not like B. Proposition 3.2 is evidence for that classically, not a proof.
4. Statement (N) of CMV7root has no pins, so the pin obstruction does not apply to it. It concerns the block dynamics of the free law. It fails if rare slow modes exist (YM-R552rareq §3), which the patch criterion with (E2) excludes. So (N) and Theorem 4.1 fail for overlapping reasons: rare configurations that are not escaped. The input common to both is a uniform escape of rare configurations under block updates. That is the statement to aim at for SU(2), in the form (E2) or in the annealed form of (N).

### 7. Computations, registration, outcomes

Registration a74642f8c, before code. First build and outputs f28116507. Addendum 1 with the repaired program 182f08381, before runs r1b and r2b. One core, nice 19, address space at most 500000 KiB, no GPU. R1 and R2 overlapped for one minute. R3 ran for a few seconds before the CPU claim was recorded. The session was suspended for about 18 hours between the first runs and the addendum.

```sh
rustc -O --edition 2021 -C codegen-units=1 -C target-cpu=native \
  Rust/exact-transfer/examples/ym_r552rare_pins.rs -o rare
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552rare
nice -n 19 ./rare r3  | cmp - $E/output-r3.txt     # seconds
nice -n 19 ./rare r2  | cmp - $E/output-r2.txt     # 1 min
nice -n 19 ./rare r2b | cmp - $E/output-r2b.txt    # 1 min
nice -n 19 ./rare r1b | cmp - $E/output-r1b.txt    # 1 min
nice -n 19 ./rare r1  | cmp - $E/output-r1-replay.txt   # 6 min
```

The build at 182f08381 changes only the first steps from the pin (logarithms). Replay with it: r2 and r3 are byte-identical to the first build's outputs. In r1 only the y = 20 entries of models A and A2 change (output-r1-replay.txt). At 1/a = 64 they were void. At 1/a = 32 they were inaccurate by up to 0.004, from partial underflow. All values for G, B and C are unchanged.

| Prediction | Outcome |
|---|---|
| 1. G independent of pins, matches formula | held (8 digits) |
| 2. A, A2 saturate (change < 0.01 from y = 10 to 20); sup decreases with l | **first half failed**: 0.015, 0.016 as first printed, 0.011, 0.013 with the repaired build (approach ~1/y); second held |
| 3. B within 0.005 of 2/3 beyond L^2/8 + 3 L^(1/2) | held |
| 4. C: max rho > 0.99 at k = 100 | held (0.9983 to 0.9995) |
| 5. R2: ratio ≤ 1; interior-only ratio = 1/g_worst | held (0.69 to 0.71; equality to 4 digits) |
| 6. half-instanton block charge < 1/2 for r ≥ 3 | held (0.147 at r = 3) |
| 7. decrement ratio in [0.4, 0.7] at 1/a = 128 (A); y ≥ 5 below y = 0 | held (0.557, 0.595, 0.601) |
| 8. C energy/variance < 0.02 at k = 100, decreasing in k | held (1.0e-3 to 3.3e-3) |
| 9. R2b ratio ≤ 1 | held (0.29 to 0.58) |

Recorded failure: the y = 20 entries of A and A2 in output-r1.txt are void at 1/a = 64 and inaccurate at 1/a = 32 (underflow). They are repaired in r1b and in output-r1-replay.txt.

## Not done / not checked

- No second reader for any proof. Propositions 2.3, 3.2 and Theorem 4.1 are the ones to check.
- Proposition 3.2: the compactness step of the global gauge is stated, not written out. Uniqueness of the half-instanton extensions within each sector is not proved. Whether it is known in the literature was not searched beyond the sources named.
- Model C: (H1) for its good pins, hence whether it passes Theorem 4.1, is not checked. Its tunneling sketch is not a full proof.
- Remark 2.5 is a sketch. Its cluster expansion is not written.
- Whether the block dynamics of model B has a gap is not proved.
- No two-dimensional phi^4 computation. The results are one-dimensional except Remark 2.5 and Section 3.
- Nothing about the quantum SU(2) pinned law: (E2), (H1), the probability of half-instanton-like pins, and the screening at finite coupling are all open.
- The program was not reviewed by another model family, and no independent program reproduces its numbers.

## Questions for the strategist

1. Adopt Theorem 4.1 (good-pin gate plus uniform two-replica escape (E2)) as the form of input (Q), alongside Codex's return form, and retire the pinned gate and the pinned split angles as targets?
2. Is a uniform escape statement for SU(2) ("after a block redraw, large field strength at depth has small probability, whatever the surroundings") a reasonable next packet? Proposition 3.2 is its classical shadow.

## Resume here

Done: quantifiers, four chain models with computations, the SU(2) half-instanton and screening bound, the repaired gate with its constants and a finite check, the analysis of the other candidates. Next, in order:

1. **Review** (Codex): Proposition 2.3 (the claim that no completed-square criterion holds in model B), Theorem 4.1 (two-replica step), Proposition 3.2 (extension lemma and the differential inequality).
2. Write the compactness step of Proposition 3.2. Search for the result in the literature on Yang–Mills minimizers.
3. Check (H1) for model C, to exhibit a gapped model with essential infimum 0 that passes Theorem 4.1.
4. Formulate (E2) for the SU(2) pinned comparison law and test it at strong coupling, where finite-range expansions apply.
