# YM-R552opt. Optimal squared-generator patch criteria: a floor for full cubes and a criterion with corner-pair gates

## Result

1. **The optimal class (Section 2).** The R552bg gate is one certificate of a convex program K. For a single test u, the averaged cross terms G_delta = sum_i <Q_i u, Q_{i+delta} u> satisfy three facts: (F1) G-hat(k) >= 0; (F2) G_delta >= 0 at index distance at least two; (F3) the full-cube gates in Knabe form. Every criterion that uses only these facts is a dual certificate of K, and the best rate such a criterion can give is lambda* = min G-hat(0). This covers R552bg and its uniform-weight and deformed-weight variants. If lambda* > 0, the estimate R552bg (5) holds with rate lambda*. That estimate is all that R552bh and R552ir need from (Q).
2. **Floor for full cubes (Theorem A, Section 3).** An explicit gapless "axis adversary" G^ax has the following properties:
   - its values are 1/4 on the axis neighbors, -1/16 on the three- and four-coordinate diagonal neighbors, and 0 elsewhere;
   - it satisfies (F1) and (F2), and G-hat^ax(0) = 0;
   - it satisfies (F3) at every gate value up to gamma_r: 27/16, 567/376, 625/501, 1.0176 and 0.8357 at r = 2, ..., 6.

   Every law with nondegenerate cores has g_r <= 1 (R552ir Lemma 3.1). Hence no criterion of this class that uses only full-cube gates of size r <= 5 certifies the estimate for any law: not D1's massive Gaussians, and not product measure. The obstruction belongs to the method, not to R552bg's constants. Among adversaries supported on adjacent offsets, G^ax is the best at every r <= 40 (computed). (r+1)^2 gamma_r rises to 68 at r = 40; the corresponding value for R552bg is 674.
3. **Criterion with corner-pair gates (Theorem B, Section 4).** Add the two-block gates g^(3) and g^(4) of the three- and four-coordinate diagonal pairs of R552bi blocks, and write delta_s = 1 - g^(s). Then
   - Lambda := (32/21) g_4 - 2/3 - 16 delta_3 - 6 delta_4 > 0 implies ||A u||^2 >= Lambda D_u - defect on interior tests;
   - equivalently, g_4 > 7/16 + (21/2) delta_3 + (63/16) delta_4.

   The proof is an exact coefficient identity. It combines the uniform Knabe sum at r = 4, the staggered square at k = (pi, pi, pi, pi), far positivity, and the diagonal pairs.
4. **Test on D1 (Section 5).** Inputs: D1's certified g_4 and two-block gates computed here at n = 2.
   - Pass (lb values): Lambda = 0.1028 at m l = 4 and 0.6987 at m l = 8.
   - Fail (ub values): Lambda = -0.854, -1.566 and -1.954 at m l = 2, 1 and 0.
   - The best certificate with cubes {2, 3, 4} and all four pair classes gives 0.183 at m l = 4.
   - Cube gates alone fail at every m l (Theorem A).
   - Pair gates alone (Dobrushin form 1 - sum_s N_s delta_s) fail at m l = 4 (-1.15) and pass at m l = 8 (0.567).
   - **The m l = 4 pass is an n = 2 artifact.** Registered check A7 refines the corner-pair gates. delta_3 and delta_4 grow by factors of 2.35-2.43 (m l = 4) and 3.75-3.89 (m l = 8) from n = 2 to n = 4, at the same overlap ratio h/n = 1/2. At n = 4, m l = 4, Theorem B fails for every g_4 <= 1. At n = 4, m l = 8, it needs g_4 > 0.786 (g_4 at n = 4 is not computed). Whether the corner gates converge or degenerate as n grows is undecided.
5. **Failure cases (Section 6).**
   - The massless field fails (Lambda = -1.95). Validity forces every gapless law to fail.
   - The 4D U(1) Coulomb phase cannot be certified at any block size. The non-abelian input needed is a quantitative decorrelation of the native law across one fixed physical block size.
   - Only R552bi overlapping blocks are used, never a disjoint-cell form.
6. **What remains.**
   - The open estimate (Section 7): the three gates g_4, g^(3), g^(4) for the actual induced law, with Lambda > 0 and vanishing mean defects in the ordered limit. (P) is unchanged.
   - The next test (Section 8): the continuum limit (n up to 8 or more, n >> m l) of these three gates for the massive Gaussian, with new matrix-free code by another model family. The test also compares the corner pairs with a wider-overlap diagonal shape.

## Labels

- **Item 1.**
  - The reduction "a certificate with value lambda > 0 implies R552bg (5)": **conjectured** (paper proof, Section 2; it reuses R552bg (3), which is unreviewed).
  - That R552bg's gate is a certificate of K: **conjectured** (paper, Section 2.4).
  - That the published Knabe-type finite-size criteria (Knabe 1988; Gosset and Mozgunov 2016; Lemm and Mozgunov 2019) belong to this class: from memory, unverified. No result here depends on it.
- **Item 2.**
  - Theorem A: **conjectured** (complete paper proof, Section 3).
  - The values gamma_r: **reproduced** by two methods, dense Cholesky and the sine-basis formula, which agree to 2.4e-15 (A1).
  - Optimality among adjacent-offset adversaries for r <= 40: **computed** (A2), not proved.
- **Item 3.**
  - Theorem B: **conjectured** (paper proof, Section 4).
  - Its coefficient identity and the sign of every coefficient: **reproduced** in exact rational arithmetic (A6).
- **Item 4.**
  - g_4: D1's certified brackets (not verified).
  - Two-block gates: **computed** (A3) by new dense code in double precision, by this author. They are point values, not certified intervals, and not verified.
  - D1's r = 2 values were **reproduced** by this independent code: all five lie inside D1's brackets. This is an independent-code check of D1 at r = 2 only. It is by the same model family, so it is not verification.
  - The Lambda values are arithmetic on these inputs. The LP value 0.183 is a certificate verified a posteriori in double precision.
  - A7 refinement values: **computed**, one author, not verified. At n <= 3, dense Jacobi and Lanczos agree to 2.1e-13. At n = 4 only Lanczos (full reorthogonalization) was run. In nine of twelve cases it ended on an invariant Krylov subspace, since the spectrum has few distinct eigenvalues. In the other three (the axis pairs) the 400-step and final values agree to the ten printed digits.
- **Item 5.**
  - Massless: arithmetic on computed values.
  - "Every gapless law fails": a consequence of the theorems together with the unreviewed R552bh chain and (P), so **conjectured**.
  - U(1): **conjectured**. The masslessness of the compact U(1) Coulomb phase is source-claims, from memory, unverified (Guth 1980; Frohlich and Spencer 1982).
- **Item 6.** A statement of what is open, and a design. No result.
- **Scope.** No statement here is verified by another model family. No mass-gap claim. Nothing is proved about the Wilson, induced or native law.

## Evidence

### 1. Setting and what (Q) must deliver

**Geometry and law.**
- Geometry of R552bi: physical cell side one, n sites, h = floor(n/2).
- Blocks V_i = n i + [0, n+h)^4; P_i is the conditional expectation given everything outside V_i.
- Q_i = 1 - P_i, A = sum_i Q_i.
- The law is the pinned comparison law q_x^D of R552bb, with pins drawn from the actual collar law (R552ir Section 1.1).

**Tests.** The interior tests of R552bh Section 2: supports in D[J/3], and every block and patch used below that meets the support lies in the active region. Truncated translates miss the support, as in R552bh. For such u put

    D_u = sum_i ||Q_i u||^2,   G_delta = sum_i <Q_i u, Q_{i+delta} u>   (delta in Z^4).

Then G_0 = D_u and G_{-delta} = G_delta, only finitely many G_delta are nonzero, and ||A u||^2 = sum_delta G_delta.

**What (Q) must deliver.** R552bh Section 2 (4), hence R552ir (1.4), uses (Q) only through

    (Q*)  ||A u||^2 >= lambda D_u - delta_D(x) O_u^2,  lambda > 0 independent of J and n,  R mean delta_D = 0 at fixed J,

which is R552bg (5). The rate then enters m_* = lambda / (2 max(1, Q_0, lambda)) with Q_0 = 81e. This note replaces the gate R552ir (1.1)-(1.2) by other local hypotheses that imply (Q*). Input (P) is untouched.

### 2. The optimal squared-generator program

The three facts, for one interior test:

- **(F1)** For every k, G-hat(k) := sum_delta G_delta cos(k . delta) = ||sum_i e^{i k . i} Q_i u||^2 >= 0.
- **(F2)** If ||delta||_inf >= 2, then V_i and V_{i+delta} are conditionally independent given the rest. Their site distance is at least n - h + 1 > d_k (R552bi Section 1). So Q_i and Q_{i+delta} commute and <Q_i u, Q_{i+delta} u> = ||Q_i Q_{i+delta} u||^2 >= 0. Hence G_delta >= 0.
- **(F3)** Write g_r for the gate R552ir (1.1) on the cube shape [r]^4. For every real w on [r]^4,

      sum_{z,z'} w_z w_{z'} G_{z'-z} >= (g_r / r^4) (sum_z w_z)^2 D_u - defect,

  that is, T_r(G) - (g_r/r^4) 1 1^T is positive semidefinite up to the defect, where T_r(G)_{z z'} = G_{z'-z}.

  *Proof.* Put A_b = sum_z w_z Q_{b+z}. Then A_b u has zero conditional mean given the exterior of the translate, so <A_b u, u> = <A_b u, u_b°>. Hence ||A_b u||^2 >= 2a <A_b u, u> - a^2 ||u_b°||^2 for every real a (R552bg (3); signed weights are allowed). Sum over b, use sum_b <A_b u, u> = (sum w) D_u and g_r sum_b ||u_b°||^2 <= r^4 D_u + defects, and take a = g_r (sum w)/r^4.

**2.1 Program.** Define

    K(R, g):  lambda*(R, g) = inf { sum_delta G_delta : G even, finitely supported, G_0 = 1, (F1), (F2), (F3) for r in R }.

Note that |G_delta| <= G_0 follows from (F1): integrate G-hat against 1 +- cos(k . delta).

**2.2 Validity (conjectured).** A certificate is an identity in G of the form

    sum_delta G_delta - lambda G_0 = sum_j mu_j [w_j^T T_{r_j}(G) w_j - (g_{r_j}/r_j^4)(1^T w_j)^2 G_0] + integral G-hat d sigma + sum_{||delta|| >= 2} pi_delta G_delta,

with mu_j >= 0, sigma a finite positive measure and pi_delta >= 0. Applied to the G of a test, it gives (Q*) with rate lambda, and a defect equal to sum_j mu_j g_{r_j} r_j^{-4} times the gate defects of R552bg (5). These have vanishing mean under R at fixed J. By weak duality lambda <= lambda*.

**2.3 Optimality.** If lambda*(R, g) = 0 there is a G satisfying every fact used, with zero rate. Then no conclusion lambda > 0 follows from (F1)-(F3) and the gates. The class is the class of Gram-level squared-generator arguments: those that use, for one test, only the Gram matrix of {Q_i u}, far commutation and the patch gates.

**2.4 R552bg is a certificate.** R552bg (3)-(4) is one sine-product weight vector, plus |G_d| <= D_u (a consequence of (F1)), plus (F2) at lag at least two with C_d <= c^3. Its rate (g kappa_r - B_r)/c^3 is therefore at most lambda*. Knabe's uniform weights give another certificate.

**2.5 One-dimensional calibration (CK2-CK3).**
- In d = 1 (only nearest neighbors fail to commute), the program's threshold equals 6/((r+1)(r+2)) for r = 2, ..., 6, to within the bisection tolerance.
- The adversary is G-hat = 1 - cos k. Its gate value is r / (1^T T_r^{-1} 1) = 6/((r+1)(r+2)), by the torsion sum sum_z z(r+1-z)/2 = r(r+1)(r+2)/12.
- The one-dimensional sine certificate of R552bg gives (1 - cos theta)/kappa_1, which is 0.8 percent higher at r = 4.

So in one dimension the deformed-weight argument is nearly optimal. The four-dimensional loss comes from the 80 adjacent offsets.

### 3. Theorem A: full-cube gates of size r <= 5 certify nothing

**The adversary.** G^ax takes the following values:
- G_0 = 1;
- G_delta = 1/4 for delta = +-e_mu (8 offsets);
- G_delta = -1/16 for delta in {-1, 0, 1}^4 with three or four nonzero entries (32 + 16 offsets);
- G_delta = 0 otherwise.

**(a) Its symbol.**

    G-hat^ax(k) = (1/4) sum_mu (1 - cos k_mu) prod_{nu != mu} (1 + cos k_nu).

*Proof.* Write c_mu = cos k_mu and e_s for the elementary symmetric polynomials of c. The offsets with s entries +-1 contribute sum cos(k . delta) = 2^s e_s(c), so G-hat^ax = 1 + e_1/2 - e_3/2 - e_4. On the right side,

    sum_mu prod_{nu != mu} (1 + c_nu) = 4 + 3e_1 + 2e_2 + e_3,
    sum_mu c_mu prod_{nu != mu} (1 + c_nu) = e_1 + 2e_2 + 3e_3 + 4e_4.

A quarter of the difference is 1 + e_1/2 - e_3/2 - e_4.

Consequences:
- G-hat^ax >= 0, so (F1) holds.
- G-hat^ax(0) = 0, so the adversary has zero rate.
- (F2) holds vacuously, since no far offset is used.
- G-hat^ax(k) = |k|^2 + O(|k|^4), a massless symbol.

**(b) Diagonalization.** T_r(G^ax) = P(J_1, ..., J_4), where:
- J_mu is half the path adjacency on [r], acting in coordinate mu;
- P(c) is G-hat^ax written as a multilinear polynomial in c.

This holds because finite sections of tensor products of shifts on the product set [r]^4 are tensor products of one-dimensional sections. J_mu is diagonal in the sine basis phi_j(z) = (2/(r+1))^{1/2} sin(pi j z/(r+1)), with eigenvalue cos(pi j/(r+1)). Hence T_r has the positive eigenvalues G-hat^ax(pi j/(r+1)), and

    gamma_r := r^4 / (1^T T_r^{-1} 1) = r^4 / sum_{j in [r]^4} prod_mu a_{j_mu}^2 / G-hat^ax(pi j/(r+1)),   a_j = sum_z phi_j(z).

For T positive definite, T - alpha 1 1^T >= 0 if and only if alpha 1^T T^{-1} 1 <= 1. So (F3) holds at value g exactly when g <= gamma_r.

**(c) Values** (A1-A2; two methods at r <= 4).
- gamma_2 = 27/16 by hand: only j = (1, 1, 1, 1) contributes, a_1^2 = 2, and G-hat at cos = 1/2 is (1/2)(3/2)^3.
- gamma_3 = 1.507978723404 = 567/376, and gamma_4 = 1.247504990020 = 625/501. The rational forms are identified from 13 digits.

| r | gamma_r (axis) | diagonal adversary 1 - prod cos | (r+1)^2 gamma_r | R552bg B_r/kappa_r |
|---|---|---|---|---|
| 2 | 1.687500 | 0.937500 | 15.2 | 7.875 |
| 3 | 1.507979 | 0.782861 | 24.1 | 9.710 |
| 4 | 1.247505 | 0.633300 | 31.2 | 9.099 |
| 5 | 1.017634 | 0.512711 | 36.6 | 7.918 |
| 6 | 0.835711 | 0.419591 | 40.9 | 6.752 |
| 8 | 0.583744 | 0.292327 | 47.3 | 4.910 |
| 10 | 0.427149 | 0.213726 | 51.7 | 3.665 |
| 23 | 0.110649 | 0.055326 | 63.7 | 0.980 |
| 40 | 0.040712 | 0.020356 | 68.4 | 0.3625 |

**Theorem A (conjectured).** Let R be a subset of {1, ..., 5} and let the gate values satisfy g_r <= min(1, gamma_r). This covers every law with nondegenerate cores, by R552ir Lemma 3.1. Then lambda*(R, g) = 0. No Gram-level squared-generator argument from full-cube gates of sizes at most five certifies (Q*) for any law. Product measure, with g_r = 1, is included.

*Proof.* G^ax satisfies (F1)-(F3) for every r <= 5 at once (since gamma_r > 1 there), and its sum_delta G_delta is zero. ∎

**Remarks.**
- *Registered predictions.* This refutes P3 and P4 of the registration: no optimized full-cube criterion exists at r <= 4.
- *The r >= 23 floor.* It locates R552ir Corollary 3.2's floor: the method itself needs r >= 6, and R552bg's particular certificate raises this to 23. Whether some certificate of K beats g = 1 for some r between 6 and 22 is open; A5, which was meant to bracket r = 5 and 6, did not complete (Section 9).
- *Simple certificates do not suffice.* A paper computation (Krawtchouk inversion) shows that no certificate built from uniform cube weights and positivity at the 16 corners k in {0, pi}^4 alone certifies anything at any r. A cube-only certificate needs non-uniform weights or non-corner positivity points.
- *Why the gates cannot tell.* Product measure has G_delta >= 0 for every delta and gap one, yet the gate data cannot distinguish it from G^ax.
- *Mechanism.* G^ax has positive axis cross terms (the sign that overlapping blocks produce) and puts its frustration on corner-touching diagonal neighbors. A cube gate tested with uniform or sine weights sees the positive axis terms with a larger weight than the diagonal ones (3/4 against (3/4)^4 at r = 4 for uniform weights). Theorem A shows that no signed weight does better at r <= 5. In one dimension there are no diagonal neighbors, which is why the one-dimensional program is close to R552bg there.
- *Optimality (A2).* Every adversary supported on adjacent offsets alone is a mixture of the four corner-orbit functions E_j / C(4, j), where E_j = sum over |S| = j of prod_S (1 - cos k) prod_{S^c} (1 + cos k). The best gate value over all mixtures equals gamma_r for r = 2, ..., 40, attained at the pure axis function. Adversaries with far offsets could do better. The true threshold of K at r = 6 is therefore at least 0.8357, and no upper bound below one is known for 6 <= r <= 22.

### 4. Theorem B: the diagonal two-block criterion

**Two-block gate.** Take e in {-1, 0, 1}^4 with s >= 1 nonzero entries, I_e = {0, e} and D_{I_e} = V_0 ∪ V_e. Let g^(e) be the best constant in

    g^(e) Var_{q_y^{I_e}}(u) <= ||Q_0 u||^2 + ||Q_e u||^2 + epsilon_{I_e}(y) osc(u)^2

over bounded invariant u of D_{I_e}, with the defect conventions of R552ir (1.1). Put delta_e = 1 - g^(e). Translation invariance gives delta_{-e} = delta_e.

**(F4)** sum_i <Q_i u, Q_{i+e} u> = G_e >= -delta_e D_u - defect.

*Proof.* Put h = Q_i + Q_{i+e} on the fiber over the exterior of V_i ∪ V_{i+e}. It vanishes on the range of P_{V_i ∪ V_{i+e}}, commutes with that projection, and satisfies h >= g (1 - P_{V_i ∪ V_{i+e}}) - defect. Hence ||h u||^2 >= g <h u, u> - g eps O_u^2, using x^2/(x + e) >= x - e. Expand ||h u||^2 and sum over i; each block appears twice.

**Theorem B (conjectured).** Assume the r = 4 cube gate g_4 and the two-block gates of all offsets with three or four entries +-1. Let C_s be the set of the 2^s C(4, s) directed offsets with s entries +-1 (32 and 16 of them). Put

    Lambda := (32/21) g_4 - 2/3 - (1/2) sum_{e in C_3} delta_e - (3/8) sum_{e in C_4} delta_e.

When delta is constant on each class, Lambda = (32/21) g_4 - 2/3 - 16 delta_3 - 6 delta_4. Then every interior test satisfies ||A u||^2 >= Lambda D_u - delta_D O_u^2, with R mean delta_D = 0. If Lambda > 0 this is (Q*) with lambda = Lambda.

*Proof.* Let C_delta = prod_mu (4 - |delta_mu|)_+ / 4 and sigma(delta) = (-1)^{delta_1 + ... + delta_4}. Then

    S_unif := (1/256) sum_b ||h_b u||^2 = sum_delta C_delta G_delta,    h_b = sum_{i in b + [4]^4} Q_i,
    S_stag := ||sum_i sigma(i) Q_i u||^2 = sum_delta sigma(delta) G_delta.

For delta != 0 put rho_delta = 1 - (32/21) C_delta - (1/7) sigma(delta). Then, coefficient by coefficient,

    ||A u||^2 = sum_delta G_delta = (32/21) S_unif + (1/7) S_stag - (2/3) G_0 + sum_{delta != 0} rho_delta G_delta.

At delta = 0 the check is 32/21 + 1/7 - 2/3 = 1. The coefficients rho_delta are:
- 0 on the 8 axis offsets and the 24 two-coordinate offsets;
- 1/2 on the 32 three-coordinate offsets;
- 3/8 on the 16 four-coordinate offsets;
- at least 2/21 on every offset with ||delta||_inf >= 2. The minimum is at delta = (2, 0, 0, 0), where C = 1/2 and sigma = +1; outside the cube range rho = 1 -+ 1/7.

Now use the four bounds:
- S_unif >= g_4 D_u, by the gate: h_b^2 >= g_4 h_b (Knabe's form) and sum_b <h_b u, u> = 256 D_u.
- S_stag >= 0.
- Far terms are nonnegative by (F2).
- Three- and four-coordinate terms are at least -delta_e D_u by (F4); axis and two-coordinate terms have coefficient zero.

Collecting terms gives ||A u||^2 >= Lambda D_u - defect. The defects come from one cube shape and two pair classes, with bounded coefficients, as in R552bg (5). ∎

**Remarks.**
- *Why it works.* The axis and planar-diagonal pairs are not needed, because their coefficients vanish. The positive axis overlaps that defeat Theorem A are absorbed exactly, and only the corner-touching pairs need a quantitative input. Their blocks overlap in an h^4 corner, so for a law close to block independence they are the weakest-coupled adjacent pairs, which makes them the natural ones to measure.
- *Threshold.* As a condition on g_4 the threshold is 7/16 + (21/2) delta_3 + (63/16) delta_4. With ideal diagonal pairs it is 7/16 = 0.4375.
- *Comparison with the optimum.* Over all certificates with cubes {2, 3, 4}, all four pair classes and T_4 >= 0, the LP gives 0.183 at m l = 4 (A4, verified certificate; it also uses only the r = 4 gate and the staggered point). Theorem B's closed form is within a factor 1.8 of that.
- *Rate.* The rate is Lambda itself, with no division by c^3.
- *Pair gates alone.* (F4) for all 80 offsets with far positivity gives the Dobrushin-type form lambda >= 1 - (8 delta_1 + 24 delta_2 + 32 delta_3 + 16 delta_4).

### 5. The D1 table

The g_4 brackets are D1's `grid-output.txt`. The delta_s are A3 point values at n = 2 (relative accuracy about 1e-12, negligible against the margins). A pass uses lb g_4 and a fail uses ub g_4.

| m l | g_4 lb / ub | delta_1 | delta_2 | delta_3 | delta_4 | Lambda (lb / ub) | Theorem B | LP, cubes + pairs (A4) | pairs only, closed form | cubes only |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.37709 / 0.37747 | 0.08252 | 0.09376 | 0.08724 | 0.07763 | -1.9536 / -1.9530 | fail | 0 (fail) | -5.94 | fail |
| 1 | 0.52474 / 0.52526 | 0.07113 | 0.08325 | 0.07927 | 0.07179 | -1.5661 / -1.5653 | fail | 0 (fail) | -5.25 | fail |
| 2 | 0.74936 / 0.75011 | 0.04847 | 0.06095 | 0.06138 | 0.05801 | -0.8549 / -0.8538 | fail | 0 (fail) | -3.74 | fail |
| 4 | 0.92743 / 0.92836 | 0.01719 | 0.02532 | 0.02891 | 0.03019 | **0.1028** / 0.1042 | **pass** | **0.1828 (pass)** | -1.15 | fail |
| 8 | 0.98666 / 0.98765 | 0.00257 | 0.00451 | 0.00598 | 0.00708 | **0.6987** / 0.7002 | **pass** | **0.8106 (pass)** | 0.567 | fail |

- *Cubes only.* Theorem A decides the single cubes r = 2, 3, 4 and the joint set exactly, for every m l. The registered LP (M1) agrees: values at most 6e-10 at g = 1 after convergence.
- *Margin at m l = 4.* Lambda = 0.103, against a threshold on g_4 of 0.860 (lb g_4 = 0.927), a margin of 7.8 percent.
- *n = 2 only.* All values in this table are for the n = 2 lattice.

**Refinement of the pair gates (A7, registered in addendum 2).** Values of delta_s; n = 2 and n = 4 share the overlap ratio h/n = 1/2, while n = 3 has h/n = 1/3.

| m l | n | delta_1 | delta_2 | delta_3 | delta_4 |
|---|---|---|---|---|---|
| 0 | 2 / 3 / 4 | 0.0825 / 0.1285 / 0.1042 | 0.0938 / 0.1174 / 0.1409 | 0.0872 / 0.0952 / 0.1343 | 0.0776 / 0.0778 / 0.1207 |
| 4 | 2 / 3 / 4 | 0.0172 / 0.0450 / 0.0281 | 0.0253 / 0.0533 / 0.0618 | 0.0289 / 0.0517 / 0.0702 | 0.0302 / 0.0478 / 0.0710 |
| 8 | 2 / 3 / 4 | 0.0026 / 0.0097 / 0.0037 | 0.0045 / 0.0147 / 0.0177 | 0.0060 / 0.0173 / 0.0232 | 0.0071 / 0.0184 / 0.0266 |

- *Effect on Theorem B at n = 4.* The required g_4 > (21/32)(2/3 + 16 delta_3 + 6 delta_4) is 1.455 at m l = 4, so the criterion fails for every g_4 <= 1. It is 0.786 at m l = 8. The n = 4 value of g_4 is not computed (N = 104976).
- *The axis pairs grow less.* At m l = 4, delta_1 goes from 0.017 to 0.028 between n = 2 and n = 4. The two- to four-coordinate diagonals grow by factors of 2.35 to 2.44. The degradation is concentrated where blocks meet along edges and corners.
- *Lattice spacing against correlation length.* For m l = 4 and 8 the lattice spacing 1/n at n <= 4 is not small compared with the correlation length 1/(m l). Part of the change is the approach to the continuum, not necessarily a divergence. Two points with the same h/n cannot separate the two.

### 6. Failure cases

**Massless field.** Lambda = -1.954. Failure is forced. The gapless block dynamics admits, on an interior sub-box of side L, a lowest-Dirichlet-mode test with ||A u||^2 / D_u = O(L^-2) (the argument of R552ir Section 4.3, applied to the sub-box). So no valid criterion can pass the massless field.

**4D U(1) Coulomb phase.** It has the same structural hypotheses (R552ir Section 4.5). There are two arguments.
- (i) In the Gaussian Maxwell limit, the same zero-mode test with a smeared gauge-invariant field strength gives a ratio O(L^-2), so Lambda <= 0 for its gates.
- (ii) For compact U(1) at weak coupling, Lambda > 0 would give, with (P) and R552bh, the exclusion of (0, m_*). That contradicts the massless photon (source-claims, from memory).

So its corner-touching pairs and its cube gate violate Lambda > 0 at every block size.

What the criterion demands of a law is quantitative, at one fixed physical block size:
- (a) g_4 >= 7/16 + 10.5 delta_3 + 3.94 delta_4;
- (b) corner-touching blocks are close to conditionally independent given their surroundings: delta_3 and delta_4 about 0.03 or less when g_4 is about 0.93.

In the Gaussian calibration at n = 2 this needs m l of about 4 or more; at n = 4 more than 4 (A7); the continuum value is open. A Coulomb law has no such scale: its correlations at every block size are the massless ones, so (b) fails at every block size.

*The non-abelian input* is therefore a dynamically generated length. One needs an estimate showing that the native SU(2) law, at some fixed physical cell size, has diagonal two-block gates within about 0.03 of one and an r = 4 cube gate above about 0.86. Nothing in the present chain provides it. It is the mass gap at one finite scale, in variance form.

**Seam.**
- All shapes are R552bi overlapping blocks; no disjoint-cell form is used.
- For disjoint cells, the face-neighbor two-block gate would tend to delta = 1 as a -> 0 (the seam test of R552ir Proposition 2.1). The criterion therefore fails there; it does not certify falsely.
- *A measured mesh problem for the diagonal pairs.* In the diagonal pairs of R552bi blocks, the two exclusive parts come within lattice distance two along two-dimensional edges, for example near {x_1 = n, x_2 = 3n/2}. Near those edges both parts also border the pinned exterior. Locally the four quadrants around such an edge are V_0 only, overlap, V_e only and exterior.
- *What A7 found.* The diagonal gates degrade under refinement (Section 5). By the registered rule of addendum 2, R3 failed by growth, at every m l including the massless control (ratios 1.54-1.55 there). The note therefore records a **seam signature for the corner pairs up to n = 4**: Theorem B needs either the continuum values of delta_3 and delta_4 or a different diagonal shape before any continuum use.
- *Heuristic against a true divergence.* A continuum splitting argument suggests the gates stay bounded below as n -> infinity. It uses an angular partition of unity around each edge and a Hardy inequality for fields that vanish on the exterior quadrant. If so, the growth is an approach to a finite continuum value, possibly well above the n = 2 values. This is **conjectured**. Two lattices with the same h/n cannot decide it.

### 7. Transfer to the actual measure: the remaining open estimate

The following estimate, together with (P) of R552ir (1.3)/(1.4) (unchanged), closes R552ir's conditional chain through R552bh. It gives the positive-energy exclusion (0, m_*) with m_* = Lambda / (2 max(1, Q_0, Lambda)); vacuum multiplicity remains open.

**(Q_B)** Fix cells of physical side one with n = 1/a_k sites, and R552bi blocks. Use the comparison law q_y^I of R552bb, with interaction diameter d_k < n - h eventually, and pins y drawn from the actual collar law of the native output marginal. Equivalently, use the actual conditional law of D_I given its collar, at the TV cost of R552bg Section 1. Along the regulator sequence, with all finite geometry fixed before the ordered limit R = limsup_k limsup_h limsup_N:

1. *(cube)* For I = [4]^4: g_4 Var_{q_y^I}(u) <= sum_{i in I} ||Q_i u||^2 + epsilon_I(y) osc(u)^2, for every bounded u of D_I invariant under gauges trivial at vertices incident to exterior bonds.
2. *(corner pairs)* For each of the 48 directed offsets e with three or four entries +-1 (24 unordered shapes), the same inequality with I = {0, e} and constant g^(e).
3. *(defects)* lim_k R E_y epsilon_I(y) = 0 for each of these 25 shapes, under the actual collar law.
4. *(margin)* (32/21) g_4 - 2/3 - (1/2) sum_{C_3} (1 - g^(e)) - (3/8) sum_{C_4} (1 - g^(e)) > 0.

Notes on (Q_B):
- *Not a Gaussian statement.* The tests are all bounded invariant functions, not linear ones. For Gaussian laws linear tests suffice (R552ir Section 4.1); for the native law they do not.
- *Isotropy.* The native step treats time specially, so the gates of different diagonal offsets may differ. The sum form above allows that.
- *Gaussian calibration.* At n = 2, (Q_B) holds at m l = 4 (Lambda = 0.10) and comfortably at m l = 8 (0.70). At n = 4 it already fails at m l = 4, and at m l = 8 it needs g_4 > 0.786 (A7). The continuum calibration is unknown and is the D2 question. It may require a cell side of well over eight correlation lengths, or a better diagonal shape.
- *Core nondegeneracy.* (N) of R552ir is not needed: Theorem B uses no upper bound on g.

(Q_B) replaces R552ir (1.1)-(1.2). It is a finite list of 25 patch inequalities at one fixed physical scale. Unlike R552ir (1.2), it is attainable in principle at r = 4 (Theorem A shows that no full-cube version is attainable at r <= 5). Its continuum Gaussian calibration is open after A7. It is still a nonperturbative statement about the induced law, and it is the remaining open estimate of route R552 / CMV7, together with (P).

Theorem B uses no property of h beyond far commutation. Its identity is combinatorial on the index lattice, so it holds for every overlap h with n - h > d_k. A wider overlap, for example h = 3n/4, enlarges the corner overlaps and is the obvious remedy if the corner gates degrade.

### 8. Next decisive finite test (design only, not run)

**D2: mesh refinement of Lambda for the four-dimensional lattice Gaussian.**

- **Question.** A7 showed that the corner-pair gates degrade from n = 2 to n = 4. D2 asks whether, in the continuum limit n >> m l:
  - delta_3 and delta_4 converge, and to what;
  - g_4 converges, and to what;
  - Lambda is positive at some m l, for the overlap h = n/2 and for a wider overlap h = 3n/4.

  The answer decides whether Theorem B is a usable continuum target, and it fixes the calibration m l.
- **Fixture.** As D1: continuum-normalized precision Q = L + (m l / n)^2 in lattice units, Dirichlet pins, R552bi-type blocks of side n + h.
  - n in {4, 6, 8} for the pairs (N up to about 2 (n+h)^4, that is 2 x 12^4 = 41472 at n = 8);
  - n in {2, 4} for the cube g_4 (N = 104976 at n = 4);
  - h/n in {1/2, 3/4};
  - m l in {4, 8, 16}, plus the massless control.
- **Quantities.** The gates g^(3) and g^(4), the cube gate g_4, and Lambda_lb = (32/21) g_4^lb - 2/3 - 16 delta_3^ub - 6 delta_4^ub.
- **Method.** Matrix-free throughout: B and Q enter only through block solves and sparse products.
  - Upper bounds on g from Lanczos Ritz vectors.
  - Lower bounds from Temple's inequality with a certified lower bound on the second eigenvalue, or from a preconditioned inertia test.
  - A7's dense values at n = 2, 3 and Lanczos values at n = 4 serve as reference points. They may be read only after D2's own n = 4 values are committed.
  - A memory budget above 0.5 GB needs PI approval.
- **Independence.**
  - Written by another model family (Codex) from the definitions in Sections 4 and 7 only.
  - It must not reuse `ym_r552ir_d1.rs` (D1) or this note's program, and must not read their outputs before its own are committed.
  - Registered before running; one core, nice 19, no GPU.
- **Decision rule.**
  - *Convergence.* If delta_3(n = 8) / delta_3(n = 6) and delta_3(n = 6) / delta_3(n = 4) both lie in [0.9, 1.15] for some h/n: record the extrapolated continuum gates. Then record the smallest m l with Lambda_lb > 0 as the calibration target.
  - *Degeneration.* If delta_3 or delta_4 keeps growing by at least 1.3 per step at both h/n and every m l: record that corner pairs of overlapping cubes degenerate. Theorem B then needs a different input (for example a three-block gate around each corner, or a higher-order relation), and full-cube criteria remain closed at r <= 5 by Theorem A.
- **Soft predictions, to be firmed at registration.** At m l = 8 and h/n = 1/2, delta_3 converges to a value in [0.03, 0.15]. The wider overlap h/n = 3/4 lowers delta_3 and delta_4 at fixed n and m l. g_4 at m l = 8 stays above 0.9 at n = 4.

### 9. Computations, registration and outcomes

**Program and registration.**
- Program: `Rust/exact-transfer/examples/ym_r552opt_knabe_sdp.rs`, standard library only, compiled with `rustc -O --edition 2021 -C codegen-units=1` outside the crate build.
- Every run used one core at nice 19 under a 524288 KiB address-space cap, with no GPU. The machine claim was recorded in the coordination file before the runs and released after.
- Registration: `ledger/evidence/YM-R552opt/registration.md`, committed in 07b9569bc before any code.
- Addendum 1 (`addendum-1.md`), committed in b1f5266f2 together with the registered program and the first outputs, after the first main run and before A1-A5. Author date 18:34:45 UTC; the A1 run started at 18:37 UTC.
- b1f5266f2 replaces an earlier unpushed local commit. The only difference is the redaction of a local filesystem path that a Rust panic message had printed into `main-run1-registered.txt`; the same redaction was applied to `a5-output.txt`.

**Method.** A cutting-plane LP over hyperoctahedrally symmetrized G, which is exact by convexity and invariance:
- gate cuts from eigenvectors of T_r(G) - (g/r^4) 1 1^T, computed sector by sector in the reflection-parity basis;
- positivity cuts at refined grid minima of G-hat;
- far offsets outside the cube range lumped into Y;
- a revised simplex on the dual, whose multipliers are the certificate;
- every pass re-verified a posteriori, with residuals charged against the box bounds.

**Outputs** (all in `ledger/evidence/YM-R552opt/`).
- `checks-output.txt`: CK1-CK4, all pass. CK2 matches 6/((r+1)(r+2)) to within the bisection tolerance for r = 2..6. In CK3 the LP value is at least the sine certificate at every g. CK4 gives gate value 15/16 to 1e-15 at r = 2.
- `checks-output-rerun.txt`: the checks rerun with the addendum build; byte-identical.
- `main-run1-registered.txt`: M1 with the registered build. No pass at g = 1 for r = 2, 3, 4; at r = 3 the LP adversary is exactly G^ax. A reporting sort then panicked on a NaN after an LP refactorization, so the registered M2 table did not run. It is superseded by Theorem A for the cube-only rows; M3 (d = 2) was not run.
- `a12-output.txt` (A1-A2), `a34-output.txt` (A3-A4) and `a6-output.txt` (A6, a post-registration diagnostic of the closed form, written after A4; labeled in the source).
- `a7-output.txt` (A7): registered in `addendum-2.md` (1b42bdfce) before its code; build bfd0a3dba1e0b5d7; about 4 min, under 200 MB.
- `a5-output.txt` (A5): **not completed.** The first attempt stopped at its first LP with a spurious "primal infeasible". The second, after the fixes listed under Builds, stopped at the LP iteration limit (200000 pivots): degenerate cycling of this simple revised simplex at 126 rows. No A5 number exists. The r = 5, 6 thresholds of K are open beyond the floors 1.0176 and 0.8357.

**Builds.**
- Registered: SHA-256 prefix 08038606502ed96b.
- Addendum, with the NaN guard and positive-semidefinite cuts; produced A1-A4: ceaf6c5a72151e1c.
- With A6 added: 9f28a8204ba9363b.
- With two LP robustness fixes, made after the first A5 attempt stopped at its first solve on a spurious "unbounded" ratio test: d940e36092d6f87a. The fixes: a column with reduced cost below 1e-7 and no positive pivot is skipped, and gate right sides are weakened by 1e-12, which is valid and conservative. The checks rerun with this build differ from the registered output only in the sign of a printed zero.

**Scorecard.**

| Prediction | Outcome |
|---|---|
| P1 CK1-CK4 pass | held |
| P2 diagonal adversary r = 4 in [0.62, 0.65] | held (0.633300) |
| P3 t*_2 = 15/16 | **failed**: t*_2 >= 27/16 (no pass at any g <= 1) |
| P4 t*_4 in [0.63, 1.0] (prior [0.65, 0.85]) | **failed**: t*_4 >= 625/501 |
| P5 massless rows fail | held (all cube rows fail) |
| P6 m l = 8 passes at r = 2 | **failed** (Theorem A) |
| Q1 axis values 27/16, [1.50, 1.52], [1.24, 1.26]; first r below 1 in {5, 6, 7} | held (1.508, 1.2475; first r = 6) |
| Q2 f_r >= axis, > 1 at r <= 4, first r below 1 in 5..9 | held (f_r = gamma_r; r = 6) |
| Q3 (i) D1 r = 2 values inside brackets | held (5 of 5) |
| Q3 (ii) delta_s decreasing in m l; delta_1(m l = 4) in [0.005, 0.05] | held (0.0172) |
| Q4 prior: closed pair form fails at m l = 4, full program closer | held (closed -1.15; full program 0.183) |
| Q5 t*_5, t*_6 >= f_5, f_6 | untested: A5 did not complete (LP iteration limit) |
| R1 dense and Lanczos agree to 1e-8 | held (at most 2.1e-13) |
| R2 n = 2 reproduces A3 to 1e-9 | held (identical printed digits) |
| R3 no seam signature: delta_s(n = 4) / delta_s(n = 2) in [0.5, 1.5] for s = 3, 4, m l = 4, 8 | **failed by growth**: 2.43, 2.35 (m l = 4); 3.89, 3.75 (m l = 8) |
| R4 massless delta_s < 0.2 at n = 4 | held (at most 0.141) |

**Commands** (from the repository root of this branch).

```sh
rustc -O --edition 2021 -C codegen-units=1 Rust/exact-transfer/examples/ym_r552opt_knabe_sdp.rs -o knabe
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552opt
(ulimit -v 524288; nice -n 19 ./knabe --checks) | diff - $E/checks-output.txt   # seconds; only a signed zero may differ
(ulimit -v 524288; nice -n 19 ./knabe --a12) | cmp - $E/a12-output.txt          # seconds
(ulimit -v 524288; nice -n 19 ./knabe --a34) | cmp - $E/a34-output-finalbuild.txt   # about 1 min
(ulimit -v 524288; nice -n 19 ./knabe --a6)  | cmp - $E/a6-output.txt
(ulimit -v 524288; nice -n 19 ./knabe --a7)  | diff - $E/a7-output.txt   # about 4 min; the file ends with an exit line
```

`a34-output.txt` was produced by build ceaf6c5a, before A6 and the LP fixes. The final build gives `a34-output-finalbuild.txt`. In it the A3 gate values, every verdict and both pass values (0.1828181 and 0.8106105) are identical. The failing rows differ only at roundoff level (|lambda| below 4e-12) and in which of several optimal adversaries is printed. `a12-output.txt` and `a6-output.txt` are reproduced byte for byte by the final build.

## Not done / not checked

- **GAP:** no gate of (Q_B), and not (P), is proved for the induced law. This note moves the patch input; it does not supply it.
- Theorem A covers Gram-level arguments only. A criterion that uses higher-order relations of the projections is not excluded: for example products Q_i Q_j Q_k, or the Markov property beyond pairwise commutation. Neither is a non-variance method (couplings, Dobrushin-Shlosman).
- For 6 <= r <= 22 it is open whether any full-cube certificate of K certifies anything at g <= 1. The floor is gamma_r; the only known upper bound below one is R552bg's, from r = 23 on. A5 (r = 5, 6) did not complete because of an LP cycling failure. A robust SDP solver, or a better LP pivot rule, would settle it.
- Two-block gates: point values at n = 2, 3, 4, by one author, without certified brackets. They degrade from n = 2 to n = 4 (A7). Their continuum limit is unknown, and with it the continuum validity of the m l = 4 pass, which fails already at n = 4.
- g_4 is known only at n = 2 (D1); its n = 4 value, needed to decide m l = 8 at n = 4, is not computed. D1's r = 4 value is not independently reproduced. This note reproduced only D1's r = 2 values, and with code by the same model family.
- The non-isotropic form of Theorem B (time direction special) is stated; its defect bookkeeping is not written separately from R552bg's.
- The claim that every gapless law fails uses R552bh, (P) and R552ir Section 4.3, all unreviewed. The U(1) masslessness theorem was not opened.
- The registered M2 LP table did not run (superseded by Theorem A for cube-only rows); M3 (d = 2) did not run.
- Kept independent of any concurrent D1 reproduction by Codex. Nothing from such a reproduction was read.

## Questions for the strategist

1. Record (Q_B) of Section 7 (one r = 4 cube gate and the 24 corner-pair gates, margin Lambda > 0) as the candidate patch input (Q) of route R552 / CMV7, in place of R552ir (1.1)-(1.2), pending D2's continuum calibration? Should work aimed at full-cube gates at r <= 5 (and the CMV7d-h finite-patch certificates in that form) stop, given Theorem A?
2. Assign D2 (Section 8) to Codex with fresh code? It also serves as the independent check of D1's g_4 at n = 2 that the D1 note requested.

## Resume here

**Done.**
- The optimal program K and its validity argument.
- Theorem A, with exact adversary values and the floor curve to r = 40.
- Theorem B, with an exact coefficient check.
- The D1 table with independent n = 2 two-block gates, and the A7 refinement to n = 4, which removes the m l = 4 pass.
- Failure cases, the open estimate (Q_B) and the D2 design.

**Next concrete step.** Register and run D2 with a second model family: the continuum limit of the corner gates and of g_4, at h/n = 1/2 and 3/4. On paper:
- Rerun Theorem B's identity for other certificates that weight the corner pairs less. The LP of A4 is the tool; add the T_4 >= 0 cuts and a weight on delta_3 and delta_4.
- Try a three-block corner gate, which may be better behaved than the pairs.

Theorem A says some input beyond full-cube gates is unavoidable at r <= 5. The question is which input is both mesh-stable and closest to an estimate for the native law.

**Lower priority.** Fix the LP (lexicographic or perturbed pivoting) and run A5 to find the smallest cube size at which full cubes alone can certify anything (it is at least 6). This matters only if corner-pair gates turn out to be hard to estimate.
