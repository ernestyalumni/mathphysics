# YM-R552ir. The root variance inequality: minimal form, seam and size obstructions, and Gaussian calibration

## Result

1. **Minimal open inequality (Section 1).** The R552bg–bi / CMV7c route needs two inputs on the actual ordinary output marginal of the native step (not the Wilson law): (Q) a weighted full-patch block gate g kappa_r > B_r on one fixed r^4 patch of overlapping physical blocks, with defects vanishing in the ordered returns, and (P) a one-sided, difference-class residual variance bound on growing free boxes with log C_{J,b} = o(J). Input (P) is the closer one. It is soft: it holds for every four-dimensional Gaussian control, massless included, with C_J = O(J^2). Input (Q) carries the entire mass.
2. **Finding: the disjoint-cell forms are false for gapped controls (Section 2).** For every lattice Gaussian field at each fixed mass m >= 0, disjoint physical cells admit bounded seam tests with block energy O(a) and variance bounded below as the mesh a tends to zero. The constant in O(a) depends on m; the statement is not uniform over all masses (corrected December 21, Section 2). Hence the disjoint gate (R552bg (1) as used in R552bh), the free-box input of R552bh in disjoint form, CMV7c (5) as written ("disjoint-physical-cell form"), and the CMV7d–e disjoint-cell certificates fail or certify a vanishing constant in the continuum limit, even with a mass gap. The overlapping form of R552bi and the shift-averaged form of CMV7f are not affected. Exact controls in one and four dimensions confirm the O(a) scaling and the mesh-independence of the overlapping form.
3. **Law-independent floor for the gate (Section 3).** For every law whose block cores are nondegenerate, g <= 1, so the gate requires B_r < kappa_r. This fails for every r <= 22. At r = 23 it requires g > 0.980; at r = 30, g > 0.613. Composing the CMV7f angle bound with this gate certifies at most g = 1/16 even when every angle vanishes, so that route needs r >= 101.
4. **Zero mode (Sections 4–5).** For the massless Gaussian, the overlapping gate fails for every r and every mesh (for r >= 23 the threshold exceeds the massless bound by a factor of at least 4). The last-skeleton angle of CMV7g, the one-step angle of R552bp and the two-ended angle of R552bs all reach their critical values exactly through the transverse zero mode. The gapless compact U(1) Coulomb phase shows that no argument using only the structural hypotheses can supply any of them.
5. **The tau = 2h endpoint (Section 5).** In the product family that blocks the TV compaction argument of R552bt at tau = 2h, the bridge log likelihood of R552bx is asymptotically N(-sigma^2/2, sigma^2) with sigma^2 = n^(1-2b/tau). R552bx applies its lemma only with middle duration b >= 2h, so tau = 2h passes, and every R552bx/R552bs hypothesis holds there. The lemma's condition b > tau/2 is sharp for the lemma in this family: it fails for b < tau/2. No counterexample to R552bx was found.
6. **Proposed decisive test (Section 6), design only:** exact four-dimensional Gaussian separation window for a small-r gate. It decides whether to optimize the finite-size criterion or to move input (Q) to a multiscale argument.

## Labels

- 1 (statement of the inequality, ordering of limits): **conjectured** as a reduction. It inherits R552bg–bi and CMV7c, none of which is independently reviewed. The claim that (P) holds for Gaussian controls: **conjectured** (paper proof in Section 4.2; the discrete Sobolev constant is cited from memory, unverified).
- 2 (seam finding): **conjectured** (paper proof, Section 2). The scaling is **reproduced** numerically in one dimension (T3) and in four dimensions (T4, with the T4b diagnostic), Section 7. Whether the actual induced law shows the same seam behavior is **conjectured**, by asymptotic freedom; it is not proved here.
- 3 (floor r >= 23; required g values; 1/16 cap and r >= 101): **conjectured** for the lemma (a short paper proof). The numbers are **reproduced** by control T1, two independent evaluations of kappa_r and c.
- 4 (massless gate failure; zero-mode unification): **conjectured** (paper proof; the angle formulas are those of CMV7g, R552bp and R552bs). U(1) statement: **source-claims**, from memory, unverified (Guth 1980; Fröhlich–Spencer 1982). The program's own U(1) filter is YM-G02-filters.
- 5 (endpoint family): **reproduced** by control T2 (exact one-coordinate enumeration, two formulas). The asymptotic normal law is a central limit statement for bounded independent summands (paper).
- 6: design only. No result.
- No statement here is verified by another model family. Nothing here is a statement about the Wilson or induced law beyond the indicated reductions. No mass-gap claim.

## Evidence

### 1. The measure, the order of limits and the minimal inequality

**1.1 Measure.** Fix the native construction of R552be–bh at opening k (lattice spacing a_k -> 0), with the issued period, the outer return and the cutoff. Write

    R = limsup_k limsup_h limsup_N

for the cutoff at fixed issued period, then the same outer return, then increasing opening (R552bh Section 1). All finite geometric data (r, J, test supports, time T) are fixed before R. The measure is the **actual ordinary output marginal** nu_D of the native step on a box D. It is the law of the selected output field restricted to D, with every exterior output variable, hidden input and tag integrated. For pinned statements use the positive finite-range comparison law q_y^I of R552bb, with interaction diameter d_k = e^{o(s)} smaller than half a block side eventually. Its pins y are drawn from the **actual** collar distribution. The comparison costs the mean TV defect of R552bg (2). The Wilson law enters only through the native construction. Astra's slice criteria (R552bo–bx) are statements about the original fine Wilson law on full spatial slices, a different measure. Section 4.5 compares them only through the zero mode.

**1.2 Geometry.** Physical cell side one, n = 1/a_k sites. The overlapping blocks of R552bi are V_i = n i + [0, n + h)^4 with h = floor(n/2), indexed by i in Z^4, with outgoing positive links assigned to base sites. For an index set I, D_I is the union of V_i over i in I. P_i is conditional expectation given everything except V_i, and Q_i = 1 - P_i.

**1.3 Input (Q): the quantitative full-patch gate.** There exist one integer r >= 3 and one constant g > 0 such that the following holds. For a full r^4 index patch I, at every regulator, for all bounded real functions u of D_I that are invariant under gauges trivial at vertices incident to exterior bonds,

    g Var_{q_y^I}(u) <= sum_{i in I} || Q_i u ||^2_{q_y^I} + epsilon_I(y) osc(u)^2,      (1.1)

with measurable epsilon_I(y) in [0, g], lim_k R E_y epsilon_I(y) = 0 under the actual collar law, and

    g kappa_r > B_r,  kappa_r = [2 cot^2(theta/2)/(r(r+1))]^4,  theta = pi/(r+1),
    B_r = 1 - c^3 + 8(c - c^3) + 24(c^2 - c^3) + 16(c^3 - c^4),  c = cos theta.        (1.2)

This is R552bi (1), the overlapping form of R552bg (1)–(5). Only the full shape is needed by the interior argument of R552bh. Equivalently, (1.1) may be stated for the actual conditional law of D_I given its collar, with the TV cost of R552bg Section 1.

**1.4 Input (P): one-sided residual variance on growing free boxes.** For every b > 0 there are unboundedly many odd J and finite C_{J,b} with log^+ C_{J,b} = o(J) such that

    R sup_w [ E Var(w | Y_{S_J}) - C_{J,b} E_D^ov(w) ] <= b,
    E_D^ov(w) = sum_{i in I_J} E_{nu_D} Var(w | D \ V_i),                             (1.3)

where w = (1 - tau_{-2})U, U is real and invariant with 0 <= U <= 1, both supports lie in D[J/3], and S_J is a future slab beyond D on its positive temporal side (CMV7c Section 2). This is CMV7c (5) with the **overlapping** free form of R552bi Section 2 in place of the disjoint form. Section 2 shows that the disjoint form cannot be used.

**1.5 The narrowest closing form.** Given (Q), it suffices (CMV7c, last paragraph of Section 2, transferred by R552bi Section 2) that for every fixed earlier determining primitive f and every b > 0, arbitrarily large odd J satisfy

    R E Var(w_{T_J} | Y_{S_J}) <= b,   w_t = (1 - tau_{-2}) U_t,   T_J = J/(10 Q_0),       (1.4)

where U_t is the overlapping-block heat evolution of f restricted to D[J/4] and Q_0 = 81e is the propagation constant. Then R552bh (5)–(7) give the positive-energy exclusion (0, m_*) with m_* = lambda/(2 max(1, Q_0, lambda)) and lambda = (g kappa_r - B_r)/c^3, under all native hypotheses. The vacuum multiplicity remains open. Inequalities (1.1)–(1.2) together with (1.4), with these quantifiers and this order of limits, are the minimal open statement of the route.

**1.6 Which input is closer.** (P) is closer. It is a qualitative statement, "no exponentially persistent residual difference modes", with subexponential constants. It holds for the massless and the massive four-dimensional Gaussian with C_J = O(J^2) and b = 0 (Section 4.2), and R552bi Section 4 gives a polynomial-angle sufficient condition for it. (Q) is where the mass lives: it fails for the massless Gaussian at every r (Section 4.3), and it cannot hold below r = 23 for any law with nondegenerate block cores (Section 3). Input (P) is still unproved for the induced law. It needs control of the box marginal uniformly in the cutoff on boxes much larger than the correlation length, which is also nonperturbative, but not quantitative.

**1.7 A trade-off, not an improvement.** The growth condition in (P) comes from running the Knabe estimate only in the interior for time O(J). If (1.1) is also assumed for patches truncated at the boundary of the active box D[J/4], with pins given by the actual configuration of D \ D[J/4], the energy estimate D_t <= e^{-2 lambda t} D_0 + delta/lambda holds for all t. Integrating the variance derivative then gives W_t <= lim sup_T R W_T + (D_0/lambda) e^{-2 lambda t}, uniformly in J. The active dynamics preserves conditional expectations given the shell D \ D[J/4]. Therefore lim sup_T R W_T is bounded by b plus R Var(E[w | D \ D[J/4]]), provided a qualitative per-J persistence bound holds for the active pinned dynamics. The growth condition is thus traded for (i) the truncated-shape gate, (ii) qualitative per-J persistence, and (iii) **shell triviality**, R ||E[w | D \ D[J/4]]||^2 -> 0 as J grows, for central differences. Item (iii) is not controlled by the one-sided reflection bound CMV7c (6), which covers only a future slab. This is the tail input of R552bg Section 5. Neither variant avoids a uniform-in-J infrared input. Both variants are satisfied by the massless Gaussian: for (iii), the prediction of a fixed smeared field by a shell at distance J has variance G - G_D = O(J^-2) in four dimensions.

**1.8 What remains qualitative (conjectured remark).** Fix J. Suppose there is a limit object on which:

- (1.1) holds with zero defect for every full patch and for the truncated shapes of 1.7 (i);
- the block projections are the limits of the P_i.

This is a compactness input of the kind R552br constructs for slices. If Q_i u = 0 for every active i, then (1.1) gives Var(u | D \ D_I) = 0 for every such patch I, so u is measurable with respect to sigma(D \ D_I) for each I. If the limiting law also has the sigma-field intersection property, sigma(A^c) ∩ sigma(B^c) = sigma((A ∪ B)^c), the intersection of these sigma-fields is the sigma-field of the shell. The intersection property holds automatically for positive densities at a finite regulator, but not automatically in the limit. The kernel of the limiting active dynamics is then shell-measurable, and (P) reduces to shell triviality (1.7 (iii)). Beyond tail triviality, the qualitative content of (P) given (Q) is therefore:

(a) compactness, and
(b) the intersection property of the limiting box marginal.

Neither is proved here. A failure of (b) is a continuum Markov-field pathology, not a slow physical mode.

### 2. Seam obstruction for disjoint physical cells

**Proposition 2.1.** Let x be a real scalar field on a four-dimensional lattice of spacing a with continuum-normalized precision Q = a^2 L + a^4 m^2 (L the nearest-neighbor graph Laplacian), at a **fixed** mass m >= 0. Take its infinite-volume law restricted to a free box D, or its law on a pinned patch. Partition into **disjoint** cells of physical side one. Then there are bounded tests U, and differences w = (1 - tau_{-2})U, with the following properties, where E^disj is the disjoint-cell block energy sum_i E Var(. | outside cell i):

    E^disj(U) <= C a,   E^disj(w) <= 4 C a,   Var(U), Var(w) >= v_0 > 0,              (2.1)

as a -> 0. Here C and v_0 depend on a fixed smearing function phi, the geometry and m, but not on a.

*Mass dependence (corrected December 21, 2026; Codex comment on draft 5b116d918).* An earlier version claimed constants independent of m. That is false, because the smeared variance V_0(m) below tends to zero as m -> infinity.
- With the clipping level K = 3 sqrt(V_0(m)) used in the proof, the lower bound on Var(U) can be taken universal: Var(U) >= 1/72 - o(1). The bound on Var(w) depends on m only through the correlation rho < 1 of part (c). Then C = c_1 ||phi||_inf ||phi||_{L1} / (36 V_0(m)), which grows like m as m -> infinity.
- With a clipping level independent of m, C can be taken independent of m, but v_0 tends to zero with V_0(m).
- Either way the ratio C/v_0 is finite at each fixed m, which is all the conclusions below use. The bound on the unclipped conditional variance in part (b) is uniform in m.

*Proof.* Let F be the open three-dimensional face of a cell i perpendicular to a spatial axis. Let s be the last site layer of cell i at F, and phi a smooth function with compact support in F. Put u_0 = sum_y a^3 phi(y) x_(s,y).

(a) *Variance.* Cov = Q^{-1} = a^{-2} (L + a^2 m^2)^{-1}. Its kernel converges to the continuum covariance G_m of (-Delta + m^2)^{-1}, or to the Dirichlet covariance of the patch when F is at positive distance from the pins. At short distances G_m(x) ~ 1/(4 pi^2 |x|^2), the massless singularity, which is integrable in three dimensions. Hence, at fixed m, Var(u_0) tends to

    V_0(m) = int int phi(y) phi(y') G_m(y - y') d^3y d^3y' = int |phi^(k)|^2 / (2 sqrt(k^2 + m^2)) d^3k/(2 pi)^3 > 0,

in the infinite-volume case, with |phi^| the Fourier transform of phi. V_0(m) is decreasing in m and tends to ||phi||_{L2}^2 / (2m) as m -> infinity.

(b) *Conditional variance.* Given everything outside cell i, the cell has precision Q_cell, the restriction of Q. Since Q_cell >= a^2 L_cell and lattice Dirichlet Green functions are monotone in the domain (random-walk representation), Q_cell^{-1} <= a^{-2} G_half, entrywise and as forms on nonnegative vectors. Here G_half is the lattice Dirichlet Green function of the half-space whose boundary plane is the first exterior layer. Layer s is at lattice height one, so by the reflection principle

    G_half((1,y),(1,y')) = G(0, y - y') - G(2, y - y') = O(|y - y'|^-4),

which is summable over Z^3 to a constant c_1. Thus

    E Var(u_0 | outside cell i) <= a^4 sum_{y,y'} |phi(y)||phi(y')| G_half <= c_1 a ||phi||_inf ||phi||_{L1(F)}.

The first inequality uses only Q_cell >= a^2 L_cell, so this bound is uniform in m >= 0. For every other cell j, u_0 is measurable with respect to the outside of j, so its term vanishes. Clip u_0 at level K = 3 sqrt(V_0(m)) and rescale to [0,1]. This gives U. Clipping is 1-Lipschitz, so conditional variances do not increase, and the rescaling divides them by 4 K^2 = 36 V_0(m). The variance of the clipped, rescaled variable is scale-free: Var(U) >= V_0(m)/(8 K^2) (1 - o(1)) = 1/72 (1 - o(1)) for this K.

(c) *Differences: two separated seams.* The cell grid is aligned under tau_{-2} (R552bh Section 1), so tau_{-2}U is a seam test of the same kind at the face two units earlier. The two faces are distinct cell faces, and each contributes its own O(a) term. By (x - y)^2 <= 2 x^2 + 2 y^2 conditionally, E^disj(w) <= 2 E^disj(U) + 2 E^disj(tau_{-2} U) <= 4 C a. The face F is perpendicular to a spatial axis, so it contains the time direction, and tau_{-2} shifts the test along the face. With k the momentum along F, k_t its time component and omega = sqrt(k^2 + m^2), the pair (u_0, tau_{-2}u_0) is a centered bivariate Gaussian with correlation

    rho = int |phi^(k)|^2 cos(2 k_t) / (2 omega) d^3k / int |phi^(k)|^2 / (2 omega) d^3k

in the infinite-volume case, up to o(1) as a -> 0. Since phi has compact support, phi^ is real-analytic and not zero almost everywhere off the set cos(2 k_t) = 1, so rho < 1 at every fixed m. Hence Var(w) is bounded below after the scale-free clipping, by a constant that depends on m through rho. QED.

**Consequences.**

- *R552bg (1), disjoint form, used by R552bh.* For pinned Gaussian patches at a fixed mass, g <= (C a + epsilon)/v_0, which tends to 0 as a -> 0. No r passes the gate, even for a massive field. The weak defect does not help, because it vanishes in R while v_0 stays fixed.
- *R552bh (1) and CMV7c (5) as written.* At every fixed J, R sup_w [E Var(w | Y_{S_J}) - C E^disj(w)] >= v_0 - (C'/J)^2 for every finite C. Here (C'/J)^2 bounds the one-sided slab prediction by CMV7c (6); the Gaussian field is reflection positive and translation invariant. So (5) fails for every b < v_0/2 at large J, for a field with a mass gap. CMV7c (5) must be read with E^ov of (1.3). R552bi Section 2 states that the R552bh argument transfers to E^ov, and that is the form adopted in Section 1.
- *CMV7d–e.* Their certificate concerns the disjoint "full-cell heatbath", whose gap is min(g_partial, 1) by CMV7e Section 2. By Proposition 2.1 that gap tends to zero at fine mesh for Gaussian-like short-distance behavior. A certificate of it therefore certifies a vanishing constant in the continuum limit. The exact boundary factorization of CMV7e uses disjointness. It does not apply directly to the overlapping blocks, whose interiors are not conditionally independent given a boundary layer.
- *Not affected.* (i) R552bi overlapping blocks: every site lies at depth at least n/4 inside some block. (ii) The shift-averaged form E_overlap of CMV7f (2): a fixed fraction of all translates contains any given face point at depth at least n/4. (iii) Astra's slices: their neighbors are at physical distance h, not a.
- *Actual law.* Asymptotic freedom makes the short-distance fluctuations of the induced field nearly Gaussian, so the same seam scaling is expected. This is **conjectured**, not proved here.

T3 (Section 7) confirms the scaling in one dimension. For disjoint cells g halves when n doubles, for m = 0 and for m = 5 (ratios 0.509–0.582). For R552bi blocks g converges (g(32)/g(16) = 0.957, 0.990, 0.951).

T4 and T4b (Section 7) check the four-dimensional statement with exact Dirichlet sine transforms. The seam ratio for disjoint cells falls from 0.70 (n = 4) to 0.070 (n = 128) for m = 0, and n R_disj converges to about 9. The same face observable relative to the R552bi block is flat at 0.872 (m = 0) and 0.984 (m = 5). The registered small-n ratio band failed (pre-asymptotic corrections); the asymptotic rate a is confirmed.

### 3. A law-independent floor for the weighted gate

**Lemma 3.1.** In the R552bi geometry, let K_i = n i + [h, n)^4. It is nonempty for n >= 2, and the variables based in K_i belong to V_i only. Let u be an admissible test measurable with respect to the variables based in K_i. Then P_j u = u for j != i, so the right side of (1.1) is ||Q_i u||^2 + epsilon osc(u)^2 <= Var(u) + epsilon osc(u)^2. Averaging over pins,

    (g - 1) E_y Var_{q_y^I}(u) <= E_y epsilon_I(y) osc(u)^2.                               (3.1)

The same holds for R552bg disjoint cells with K_i the whole cell.

**Core nondegeneracy (N).** Along the regulator sequence there are such tests with osc(u) <= 1 and E_y Var_{q_y^I}(u) >= v_0 > 0. A natural candidate is the median event of a physical-size Wilson loop inside K_i, with the threshold chosen at each regulator. Its averaged pinned variance is not bounded below here. Under (N), (3.1) and lim R E epsilon = 0 give g <= 1. Assumption (N) holds for every Gaussian control: a smeared core field has pinned variance bounded below by the patch Dirichlet covariance. It fails only if every core is asymptotically determined by distant pins.

**Corollary 3.2 (patch-size floor).** Under (N), the gate (1.2) requires B_r < kappa_r. By T1, this is false for every r <= 22 (B_22/kappa_22 = 1.058) and true from r_0 = 23 on. The required g is then B_r/kappa_r:

| r | 23 | 24 | 25 | 26 | 30 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|---|---|---|---|
| B_r/kappa_r | 0.980 | 0.910 | 0.847 | 0.791 | 0.613 | 0.239 | 0.0635 | 0.0164 | 0.00415 |

As r grows, (r+1)^2 B_r/kappa_r tends to 59 (pi^2/2)(pi^2/8)^4 = 674.47 (667.7 at r = 400). This value is also an upper bound for every r. The bracket in the decomposition of Corollary 3.3 is at most 59, 1 - c <= theta^2/2, and kappa_r >= (8/pi^2)^4. The last follows from cot x >= 1/x - 0.4x on (0, pi/4], since (1 + 1/r)(1 - 0.1 theta^2)^2 >= 1 for r >= 3. Hence B_r < kappa_r for every r >= 25, and for r = 23, 24 by T1. A patch that passes has at least 23^4 = 279,841 index blocks, and at r = 23 its law must be within about 2 percent of block-product behavior in the sense of (1.1). In the one-dimensional massive control with overlapping blocks and m l = 5 (cell side five correlation lengths), g = 0.925 (T3), which is already below 0.980. This is a calibration only: the four-dimensional value was not computed.

**Corollary 3.3 (the angle route caps the certified constant at 1/16).** CMV7f (7) gives Var <= [16 / prod(1 - theta)] E_overlap. Here E_overlap is the shift-averaged form for cubes of some side n', normalized as an average of disjoint-partition energies, so its best constant is at most 1 (CMV7f (2)). To feed (1.1) one needs E_overlap <= c E^ov for some c. For product measure and a single-site function in a core K_i the two forms are equal, so c >= 1. Hence, even if every skeleton angle vanishes, the CMV7f route certifies at most g = 1/(16 c) <= 1/16 for (1.1). That route therefore requires r >= 101 even in the best case, because B_r/kappa_r > 1/16 for every r <= 100. To prove the latter, write

    B_r = (1 - c)[(1 + c + c^2) + 8c(1 + c) + 24c^2 + 16c^3],
    kappa_r <= (8/pi^2)^4 (1 + 1/r)^4,

where the second line follows from cot x <= 1/x. The bracket increases with c. Its value is 57.95 at c = cos(pi/24) (valid for r >= 23) and 58.91 at c = cos(pi/81) (valid for r >= 80). Moreover 1 - c = 2 sin^2(pi/(2(r+1))), and 2 sin^2(pi/(2(r+1))) (r/(r+1))^4 decreases in r. These bounds give B_r/kappa_r >= 0.096 on 23 <= r < 80 and >= 0.0634 on 80 <= r <= 100; T1 gives B_r/kappa_r >= 1 for r <= 22. A comparison is available: for n' = n/2 every side-n' translate lies in some V_i, and assigning x to i = floor(x/n) gives c <= 16 for interior blocks. Blocks at the patch boundary receive up to (2n)^4/(n/2)^4 = 256 translates per block under this assignment. With these constants the route needs far larger r. A Knabe-type argument written directly for the shift-averaged dynamics might avoid the comparison loss. It is not available.

### 4. Gaussian calibration: the gate carries the mass, persistence does not

**4.1 Gaussian block constants are attained on linear tests.** For a centered Gaussian law, conditional expectation onto the sigma-field of a coordinate subspace acts on the k-th Wiener chaos as Pi_i^{tensor k}, the second quantization of the L^2 projection Pi_i of the first chaos. The block generator A = sum_i (I - P_i) therefore preserves each chaos. Since I - Pi^{tensor k} >= (I - Pi) acting in any one tensor slot, averaging over slots gives A_k >= (1/k) sum_slots A_1 >= lambda_min(A_1) on chaos k. Hence the L^2 gap of A is lambda_min(A_1) = lambda_min(BQ), where Q is the precision of the law considered, B = sum_i R_i^T Q_ii^{-1} R_i, and Q_ii = R_i Q R_i^T. For linear u = <v, x>, sum_i E Var(u | outside V_i) = v^T B v and Var(u) = v^T Q^{-1} v. Bounded tests are handled by Lipschitz clipping, as in Section 2. T3 computes exactly this quantity.

**4.2 (P) holds for the massless field with C_J = O(J^2).** By the additive Schwarz lemma (if every w splits as w = sum R_i^T w_i with sum w_i^T Q_ii w_i <= C_0^2 w^T Q w, then lambda_min(BQ) >= C_0^-2; one-line proof by Cauchy–Schwarz on w^T Q w = sum (R_i Q w)^T w_i), it suffices to split.

For the free box marginal, Q is the Schur complement, so w^T Q w = E(W) for the energy-minimizing extension W of w to Z^4. Take a partition of unity theta_i, with sum theta_i = 1 on D, supported in V_i and in a collar of width delta = 1/2 outside D near V_i, with gradient at most C/delta. Then w_i = (theta_i W)|_D has the admissible extension theta_i W, and

    sum_i w_i^T Q_ii w_i <= sum_i E(theta_i W)
       <= 2 nu E(W) + 2 nu (C/delta)^2 ||W||^2_{L2(D_delta)},   nu = 16.

The discrete Sobolev inequality ||W||_{L4(Z^4)} <= C_S E(W)^{1/2} (from memory, unverified) and Hölder on D_delta give

    ||W||^2_{L2(D_delta)} <= (J + 1)^2 C_S^2 E(W).

Hence C_0^2 <= 2 nu (1 + C^2 C_S^2 (J+1)^2/delta^2), and Var(w) <= C J^2 E^ov(w) for all L^2 tests. A mass only improves this. Since E Var(w | Y_S) <= Var(w), (1.3) holds with C_{J,b} = C J^2 and b = 0. The disjoint form fails (Section 2). That failure is the seam, not the infrared.

**4.3 (Q) fails for the massless field at every r and every mesh.** On a pinned patch (Dirichlet pins on the collar, side rn + h sites), take v = Q phi_1, where phi_1 is the lowest Dirichlet eigenvector with eigenvalue lambda_1. Then

    g <= v^T B v / v^T Q^{-1} v = lambda_1 phi_1^T B phi_1 / |phi_1|^2 <= lambda_1 nu max_i ||Q_ii^{-1}||
      <= 16 sin^2(pi/(2(rn+h+1))) / sin^2(pi/(2(n+h+1))).

For n >= 2, sin y >= 0.954 y on (0, pi/6]. Also (n+h+1)/(rn+h+1) <= 2/(r+1), which is equivalent to (r-1)(n-h-1) >= 0. This gives g <= 70.3/(r+1)^2. As n grows, the bound tends to 36/(r+1/2)^2. The massless field therefore fails the gate at every r:

- for r <= 22, because the gate fails for every law (T1, g <= 1);
- for r >= 23, because the decomposition of B_r in Corollary 3.3 with c >= cos(pi/24) and 1 - c >= 4.928/(r+1)^2 gives B_r >= 285.6/(r+1)^2. With kappa_r <= 1, the threshold exceeds the massless bound by a factor of at least 4, rising to about 674.47/36 = 18.7 for large r and fine mesh.

This is the required consistency check: R552bg–bi would otherwise prove a gap for a gapless field. T3 shows the r^-2 scaling in one dimension: r^2 g = 1.93 (r = 4) and 2.26 (r = 8).

**4.4 Massive field.** For m > 0 the overlapping block constant is bounded below uniformly in the patch size, so some finite r passes. Section 3 forces r >= 23 and, at r = 23, g > 0.98. Since g_massless(r) <= 36/r^2 roughly, any gate must use patches spanning many correlation lengths. The exact four-dimensional g(m l, r) was not computed (Section 6).

**4.5 The transverse zero mode across all angle criteria.** In the scalar Gaussian control:

- CMV7g (2)–(3): after three axis removals on a pinned patch, the last two interlaced slab families have angle at most sech(d alpha), with d of order n/2 and alpha the smallest transverse rate. Here alpha >= max(m a, alpha_patch), and alpha_patch is about pi sqrt(3)/(rn) in lattice units, from the patch pins. For m = 0 this bound is about sech(pi sqrt(3)/(2r)), so 1 - theta_4 can only be guaranteed to be of order 3 pi^2/(8 r^2). This matches the r^-2 of Section 4.3. CMV7g's ring control shows that the bound is attained when the zero mode is unconfined.
- R552bp Section 4: one-step angle squared lambda^2/(1+lambda^2) < 1/2, with lambda = e^{-m h}, critical at m h -> 0.
- R552bs Section 5: two-ended angle 1/(2 cosh(m h)), critical value 1/2 at m h -> 0.

Each inequality is, in this calibration, a monotone function of m times the slab or slice spacing that degenerates exactly when the mass of the zero-transverse-momentum sector vanishes. None of them is weaker than a positive mass at that spacing. The four-dimensional U(1) lattice gauge theory at weak coupling is reflection positive, gauge invariant, compact, local and positive at each regulator, and is massless (Coulomb phase; Guth 1980, Fröhlich–Spencer 1982, from memory, unverified). It must therefore violate each angle input and (Q), or else the corresponding reductions would give it a gap. Any proof of these inputs must use non-abelian structure. This agrees with the program's U(1) filter in YM-G02-filters and makes it specific to the present inputs.

### 5. The tau = 2h endpoint and the bridge likelihood

R552btr Section 5 gives a positive product family in which S(2h) <= e but TV compaction of the sampled cycle fails at tau = 2h. R552bx replaces compaction by a lower-tail bound (2) on the likelihood r = dJ/dR of the two inner slices, joint against product of conditional marginals. I tested R552bx in that family directly.

Per coordinate, with K_t(s,s') = 1 + rho_t s s' and rho_t = n^(-t/tau),

    l = log r = UV atanh(rho_b) + xy atanh(rho_d) - Uy atanh(rho_{b+c}) - xV atanh(rho_{a+b}) + const.

Under R, U and V are independent given (x, y) with biases O(rho_a, rho_c). So Var_R(l) = n rho_b^2 (1 + o(1)) = n^(1 - 2b/tau)(1 + o(1)). The summands are independent and bounded, and E_R e^l = 1, so l tends in law to N(-sigma^2/2, sigma^2) when sigma^2 converges. T2 confirms this exactly:

- case (ii), (a,b,c) = (1,2,1) at tau = 2: n Var_R(l) = 1.0e-2, 1.0e-4, 1.0e-6, 1.0e-8 for n = 1e2, 1e4, 1e6, 1e8;
- cases (i) and (iii), b = tau/2: n Var_R(l) tends to 1 (1.0000 and 0.9998 at n = 1e8);
- case (iv), tau = 3.9: n Var_R(l) = 0.623, matching n^(-0.0256);
- case (v), tau = 6, b = 2: n Var_R(l) = 462 and R{r < 0.01} tends to 1.

In every case the two formulas for l agree to 6e-16 and E_R e^l - 1 is below 7e-16.

**Conclusion.** R552bx applies (2) only at nodes with middle duration b >= k h = 2h (Section 2 of R552bx, k = 2). At tau = 2h these have sigma^2 <= n^-1, and (2) holds. The three-step nodes use R552bs's angle, which in this family is n^(-1/tau)(1 + o(1)), tending to 0 (T2angle). The trace is S(2h) = (1 + 1/n)^n <= e, and all nonconstant modes escape to infinite energy. So every hypothesis of R552bx/R552bs holds at tau = 2h in this family and the conclusion holds vacuously. The family does not refute R552bx. It shows that the lemma's condition "middle duration > tau/2" is sharp for the lemma itself: at b = tau/2 the lemma survives (lognormal with sigma^2 = 1), and at b < tau/2 it fails, since R{r < gamma} -> 1. The TV obstruction of R552btr does not reach the lemma.

This test does not address the real infrared input of that chain, the uniform angle rho < 1/2. Section 4.5 shows it is critical at the zero mode.

### 6. Proposed decisive finite test (design only; not run)

**Question.** Is there any finite-size gate at a feasible patch size (r <= 4) that the most favorable gapped control passes and the massless control fails, with a usable margin? If yes, the next step for (Q) is a paper task: an optimized four-dimensional finite-size criterion targeted at that r, before any induced-law certificate (CMV7d–h). If no, finite-patch gates cannot be the route to (Q), and the next step is a multiscale argument for (Q). Section 3 already excludes the R552bg/bi constants at r <= 22. The test asks whether better constants could exist at all at small r.

**D1. Exact separation window, four-dimensional lattice Gaussian, R552bi blocks.**

- *Fixture.* Pinned cubic patch of r^4 index blocks (r = 2, 3, 4), n = 2 sites per cell side (h = 1; side rn + 1). Continuum-normalized precision with m l in {0, 1, 2, 4, 8}.
- *Quantity.* g(r, m l) = lambda_min(BQ). It equals the best weak constant in (1.1) by Section 4.1.
- *Method.* Massless: upper bounds by Lanczos Ritz values (any Ritz value bounds lambda_min from above) on C^T B C with Q = C C^T, using sparse matvecs and 81 x 81 block solves. Massive: certified lower bounds by the inertia test that lambda_min(BQ) > t iff QBQ - tQ is positive definite, using banded Cholesky in floating point with a rigorous rounding-error shift, at bisection points t. In lexicographic order the bandwidth of QBQ is about 4(rn+1)^3; memory is about N times the bandwidth times 8 bytes, about 0.15 GB at r = 4, n = 2.
- *Cross-checks.* The same code in d = 1, where T3 gives values, and in d = 2 with n = 2, 4, 8 for mesh dependence. An independent second reader (another model family) recomputes the d = 4, r = 3 values.
- *Decision rule.* Let W(r, m l) = g(r, m l)_lower / g(r, 0)_upper. If W >= 1.5 for some r <= 4 and some m l <= 4, an optimized criterion at that r is not excluded by calibration; proceed to the paper task. If W < 1.5 for all r <= 4 and m l <= 4, record that small-patch gates cannot separate the controls robustly, and redirect (Q) to a multiscale argument.
- *Expectations, not registered as predictions.* g(r, 0) r^2 lies between 0.5 and 5; W(4, 4) lies between 2 and 10.

A fresh registration with firm predictions should precede any run. This test does not touch SU(2). It decides only where effort on input (Q) should go.

### 7. Registered controls: design, predictions and outcomes

The T1–T3 design and predictions were committed in 524672f6a before any run. They are reproduced verbatim below, followed by their outcomes. T4 was registered in 087ce84a9 before its run, and the T4b diagnostic in d57d2c09d before its run.

Source: `Rust/exact-transfer/examples/ym_r552ir_controls.rs`, standard library only, compiled with `rustc -O --edition 2021` outside the crate build and run on one core at `nice -n 19` under a 262144 KiB virtual-memory cap. No GPU. All three controls are paper checks of closed formulas or of finite Gaussian and two-state laws. None is a measurement of the Wilson or induced law.

**T1. Patch-size floor of the weighted gate.** For r = 3, ..., 400 compute B_r and kappa_r of R552bg (3)–(4) (reused unchanged in R552bi (1)) from the closed forms, and independently kappa_r and the offset-one overlap c from direct sine sums. Predictions: the two methods agree to relative 1e-10; the smallest r with B_r < kappa_r is r_0 = 23; B_22/kappa_22 lies in [1.05, 1.07] and B_23/kappa_23 in [0.97, 0.99]; (r+1)^2 B_r/kappa_r approaches 59 (pi^2/2)(pi^2/8)^4 = 674.47 to within 1 percent at r = 400. Decision rule: if r_0 = 23 is confirmed, Section 3 states that the gate is unattainable on every patch with r <= 22 for every law whose block cores are nondegenerate; if r_0 differs, Section 3 uses the computed value.

**T2. The tau = 2h endpoint in the product family.** For the family of R552btr Section 5 (n independent signs, K_t(s,s') = 1 + rho_t s s', rho_t = n^(-t/tau), unit stride, period 24 spacings), enumerate one coordinate exactly and compute the mean and variance under the product reading R of the log likelihood l = log dJ/dR of R552bx Section 1, by the R552bx kernel formula and by the direct conditional ratio; multiply by n. Cases: (i) three-step node, tau = 2, b = 1; (ii) four-step node (a,b,c) = (1,2,1), tau = 2; (iii) the same node at tau = 4; (iv) tau = 3.9; (v) tau = 6. Predictions: the two formulas agree to 1e-12 and E_R e^l = 1 to 1e-12; n Var_R(l) / (n rho_b^2) tends to 1, so n Var_R(l) behaves as n^(1-2b/tau): limit 1 in (i) and (iii), about n^(-1) in (ii), about n^(-0.026) in (iv), about n^(1/3) in (v); n E_R(l) is close to -n Var_R(l)/2; the normal approximation of R{r < 0.01} tends to about 2e-5 in (i) and (iii), to 0 in (ii) and (iv), and to 1 in (v). The exact one-coordinate maximal correlation of the inner slices of the three-step bridge, maximized over pins, is asymptotic to n^(-1/tau). Decision rule: if confirmed, Section 5 reports that every hypothesis used by R552bx at tau = 2h holds in this family (trace S(2h) <= e, angle tending to zero, lower-tail lemma on all nodes where R552bx applies it), and that the lemma's condition b > tau/2 is sharp for the lemma in this family; if (v) does not fail, Section 5 says so and withdraws the sharpness statement.

**T3. Seam obstruction, one-dimensional Gaussian.** Dirichlet chain in continuum normalization (precision (1/a) tridiag(-1,2,-1) + a m^2), r cells of physical side 1 with n sites each; block constant g = lambda_min(BQ) with B = sum_i R_i^T Q_ii^(-1) R_i, computed by Cholesky congruence and Jacobi rotations; disjoint cells versus R552bi blocks of n + n/2 sites. Cases (m, r) = (0, 4), (5, 4), (0, 8); n = 4, 8, 16, 32. Predictions: disjoint cells give n g in [0.1, 2] and g(2n)/g(n) in [0.4, 0.6] for n >= 8, for both masses (the seam obstruction does not care about the mass); overlapping blocks give g(32)/g(16) in [0.95, 1.05]; for m = 0 with overlap, r^2 g at r = 8 and r = 4 agree within a factor 1.5 and lie in [1, 20]; for m = 5 with overlap at r = 4, g lies in [0.3, 1]. Decision rule: if the disjoint ratio falls in the predicted band for m = 5, Section 2 reports the seam finding as verified in the one-dimensional control in addition to the four-dimensional paper proof; otherwise Section 2 restricts the finding to the paper argument and records the discrepancy.

**Outcomes** (`ledger/evidence/YM-R552ir/controls-output.txt`; binary SHA-256 9591e722...6ee0; exit 0 in about 2 s).

- **T1: all predictions confirmed.** r_0 = 23. B_22/kappa_22 = 1.0582 and B_23/kappa_23 = 0.9799. The two methods agree to relative 1.7e-14 (kappa) and absolute 2.0e-15 (c). (r+1)^2 B_r/kappa_r = 667.75 at r = 400, 0.997 percent below 674.47, so the 1-percent prediction holds narrowly.
- **T2: predictions confirmed with one numerical artifact.**
  - Formula agreement is at most 5.6e-16 and |E_R e^l - 1| <= 6.7e-16.
  - Variances follow n^(1-2b/tau) in all five cases. R{r < 0.01} prints as 0.0000 in (i)–(iv), consistent with about 2e-5 in (i) and (iii) at four printed decimals, and is 1.0000 in (v) for n >= 1e6.
  - The angle matches n^(-1/tau): 1.000e-4 at tau = 2 and 9.999e-3 at tau = 4, both at n = 1e8.
  - The artifact: the prediction "n E_R(l) close to -n Var_R(l)/2" **failed in case (ii) at n = 1e8** (-2.72e-8 against -5.0e-9). The cause is rounding in ln(1 + x) for x of order 1e-8. A post-registration diagnostic T2b, added after the run, labeled in the source and not part of any decision rule, recomputes with ln_1p and gives -5.000e-9 against -5.000e-9 (`controls-output-with-T2b.txt`; its first 95 lines are byte-identical to the registered output). No decision depends on this mean.
- **T3: decision-relevant predictions confirmed; one registered band failed.**
  - Disjoint: g(2n)/g(n) for n >= 8 is 0.517 and 0.509 (m = 0, r = 4), 0.582 and 0.540 (m = 5, r = 4), and 0.508 and 0.504 (m = 0, r = 8), all in [0.4, 0.6]. The decision rule is satisfied: the seam finding is verified in the one-dimensional control.
  - **The registered absolute band n g in [0.1, 2] failed in two of three cases**: 0.071–0.075 for (m = 0, r = 8) and 2.75–4.58 for m = 5. The seam variance scale depends more on r and m than estimated. The ratio, which is the decision quantity, is unaffected.
  - Overlapping blocks: g(32)/g(16) = 0.957, 0.990, 0.951, all in the band. r^2 g (m = 0, n = 32) = 1.93 (r = 4) and 2.26 (r = 8). g (m = 5, r = 4, n = 32) = 0.925.

**T4 (registered after T1–T3 and before its own run). Seam test in four dimensions.** The test is a massless (and m = 5) four-dimensional lattice Laplacian in continuum normalization, with cells of physical side 1 and n sites per side, for n = 4, 8, 16, 32, 64. The seam observable u_0 is the face-layer field of Proposition 2.1 with product smearing phi(y) = prod_{d=2..4} sin^2(pi y_d/(n+1)) on the cell face. All variances are exact Dirichlet sine-transform sums (separable numerators, full 4D sum over modes). The quantities are:

- R_disj(n) = Var(u_0 | outside the disjoint cell) / Var_B(u_0);
- R_ov(n) = Var(u_0 | outside the R552bi block V_i that contains the face layer at depth n/2 from its far end) / Var_B(u_0).

Here Var_B is the variance in a Dirichlet box B of side 3n containing the cell in its middle. By domain monotonicity Var_B is a lower bound for the free and pinned-patch variances, so R_disj(n) is a rigorous upper bound on the disjoint g of every patch containing B. Predictions: R_disj(2n)/R_disj(n) lies in [0.4, 0.6] for n >= 8, for both masses; R_ov(n) stays in [0.2, 1] and R_ov(64)/R_ov(32) lies in [0.9, 1.1]. Decision rule: if both hold, Section 2 reports the seam finding as checked numerically in four dimensions; otherwise Section 2 records the discrepancy, and the paper proof is re-examined before submission.

**T4b (post-registration diagnostic, written after the T4 run and before its own run).** T4's ratio band failed at small n (outcomes below). To separate R_disj ~ c/n from (log n)/n, compute the single additional point m = 0, n = 128 (flag `--t4b`). A two-term fit c - d/n through n = 32, 64 predicts n R_disj(128) = 8.97; log growth at the last increment predicts 9.38. Prediction: n R_disj(128) lies in [8.80, 9.15]. This diagnostic does not change any decision rule.

**T4 and T4b outcomes** (`controls-output-with-T4.txt`, binary SHA-256 prefix 399871c25ab9b0ea, exit 0 in 14 s; `controls-output-with-T4b.txt`, exit 0 in 101 s; in both files the earlier lines are byte-identical to the previous outputs).

- **R_ov: confirmed.** R_ov is flat in n: 0.862, 0.870, 0.872, 0.872, 0.872 for m = 0, and 0.984–0.985 for m = 5. R_ov(64)/R_ov(32) is 0.9996 and 0.9995.
- **R_disj: the registered band failed at small n.** R_disj decreases monotonically: 0.704, 0.578, 0.400, 0.241, 0.134 for m = 0, and 0.924, 0.798, 0.582, 0.364, 0.205 for m = 5. The ratios R_disj(n)/R_disj(n/2) are 0.82, 0.69, 0.60, 0.55 (m = 0) and 0.86, 0.73, 0.63, 0.56 (m = 5). Only the last ratio for each mass lies in [0.4, 0.6]; the n = 8 and n = 16 ratios, and the n = 32 ratio for m = 0 (0.6038), lie outside.
- **Decision rule applied.** The discrepancy is recorded and the paper proof was re-examined. The proof gives an upper bound O(a), approached from below with pre-asymptotic corrections. n R_disj = 2.8, 4.6, 6.4, 7.7, 8.6 (m = 0) has shrinking increments.
- **T4b settles the rate.** n R_disj(128) = 9.02 lies in the predicted [8.80, 9.15], matching the c/n fit (8.97) and not log growth (9.38).
- **Conclusion.** In four dimensions the disjoint seam ratio tends to zero at rate a (constant about 9.5 for m = 0), while the overlapping ratio is mesh-independent. This is the content of Proposition 2.1 and its contrast with R552bi.

### 8. Commands

Run from the repository root of this branch, on a machine with rustc:

```sh
rustc -O --edition 2021 -C codegen-units=1 \
  Rust/exact-transfer/examples/ym_r552ir_controls.rs -o ym_r552ir_controls
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552ir
nice -n 19 ./ym_r552ir_controls | cmp - $E/controls-output-with-T4.txt   # T1-T3, T2b, T4 (about 15 s)
nice -n 19 ./ym_r552ir_controls --t4b | tail -n 2                      # T4b (about 100 s more)
head -n 95 $E/controls-output-with-T4.txt | cmp - $E/controls-output.txt
```

The CMV7 inputs are read at the base of this branch: CMV7c 8b47277d1, CMV7d e2124dca3, CMV7e 181cff3f4, CMV7f 34b26776e, CMV7g 4a0af0cf6, CMV7h 11f149b9a and final CMV7a 6376a4be0. The R552bg, bh, bi, bo–bx notes and the same-family audits R552bgr and R552btr were read at the pins given in the tracker submission for this packet. They are not ancestors of this branch and are therefore cited here by note name only.

## Not done / not checked

- No proof of (Q) or of (P) for the induced law. **GAP:** both remain open. Section 1.7 only trades one uniform-in-J input for another.
- Proposition 2.1 is proved for Gaussian fields. Its transfer to the induced law by asymptotic freedom is not proved.
- Lemma 3.1 needs core nondegeneracy (N) for the actual law; (N) is not proved.
- The comparison constants in Corollary 3.3 (16 for interior blocks, up to 256 at patch corners) may not be optimal. The best-case cap 1/16 does not depend on them. A Knabe argument written directly for the shift-averaged dynamics was not attempted.
- Section 4.2 uses the discrete Sobolev inequality from memory, and the U(1) masslessness theorem from memory. Neither citation was opened.
- I did not check whether R552bx's induction is correct beyond the product family, and I did not check its n = 4 throat or formula (3). That is the reviewer's task.
- No four-dimensional numerical value of g for any field was computed. D1 is a design only.
- Kept independent of the concurrent review of CMV7 and of Astra's chain by claude-opus55-r552rev. Its branches and conclusions were not read.

## Questions for the strategist

1. Should CMV7c (5) and the R552bh free-box input be formally amended to the overlapping form E^ov on their own branches, or is this note's restatement sufficient for the gather?
2. Given Corollaries 3.2–3.3, should the CMV7d–h certificate tasks (and their weekend tensor follow-ups) be paused for input (Q) until a better finite-size criterion exists?

## Resume here

Done: the minimal inequality in the overlapping form, the seam finding, the r >= 23 floor and the 1/16 cap, the Gaussian calibration and zero-mode unification, and the tau = 2h test of R552bx. Next concrete step: register D1 with firm predictions and run it at d = 1, 2, then at d = 4 with r <= 3, n = 2. In parallel, attempt a Knabe-type criterion written directly for the shift-averaged dynamics of CMV7f, aiming at a threshold within a small factor of the massless bound 36/r^2. That is the only way I see to make (Q) a feasible target at small r. For (P), the most promising sufficient condition remains R552bi Section 4 (polynomial two-block angles on dyadic trees), now in the overlapping form. Its Gaussian calibration is Section 4.2.
