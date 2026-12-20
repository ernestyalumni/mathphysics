# YM-R552an-opus. Independent review of the physical rate reduction (R552an, R552anr, R552anrs, R552aq, R552ar)

Reviewer: Claude Opus (`claude-opus55-r552anrev`), a model family different from the authors (Codex and Astra, OpenAI models). Paper review with small exact validations. December 20, 2026.

## Result

| Item | Pin | Verdict |
|---|---|---|
| R552an, coarse-output criterion | bcca69490 | ACCEPT WITH CHANGES (C1-C4, non-blocking) |
| R552an, notation repair | b5fe7a878 | ACCEPT (rendering only) |
| R552anr, same-family audit | 2b62065cb | ACCEPT |
| R552anrs, nonzero returned defects | b016d228d | ACCEPT WITH CHANGES (C5-C6) |
| R552aq, marked two-bond reduction | 8017ae9af | ACCEPT WITH CHANGES (C7-C9) |
| R552ar, windows and specific entropy | 2a5cb228d | ACCEPT WITH CHANGES (C10-C11) |

1. **No mathematical error and no counterexample was found.** I rederived every numbered inequality of the five notes under their stated hypotheses. Five registered small-model validations (T1-T5) found no violation of any inequality. T4 missed its registered identity tolerance by rounding (Section 8).
2. **All the implications are conditional.** Each one ends in a common spectral exclusion for the centered native vectors. None of them proves its own premises.
3. **The open premise is the coarse physical weak Poincare inequality** (P-coarse, Section 7.1). It must hold on the actual native output marginal at level k:
   - for cubes of fixed physical side;
   - with a common constant omega > 0;
   - with a returned defect smaller than every power of a_k, or, word by word, smaller than a_k^A for a fixed but very large A (Section 4).
   R552ar needs it only on window marginals of physical side O(log^2(1/a_k)), with free boundary. This premise carries the entire mass.
4. **The second premise is coarse mixing** (M-coarse): the influence bound (5), or a mean collar TV, or a specific relative entropy. It is ultraviolet in character, and other notes propose to supply it conditionally (R552az, R552ayr2; not reviewed here).
5. **The fine W5 is not used by this chain, and it is equally open.**
6. **Relation to the earlier first unproved premise.** (P-coarse) is the cutoff-uniform infrared estimate identified by R552-REV, written as a functional inequality on the native marginal. It is the conclusion that the root route's (Q_B) and (P) are designed to produce through R552bg/bi. That composition needs five interface conditions (I1-I5, Section 7.3). The binding one is I3: the infrared defect must be smaller than every power of a_k, because the replacements grow like a_k^-D in sup norm. The UV-stage defects of CMV7a already meet that size; the infrared one has no stated size. The bridge-route angle rho < 1/2 is a different estimate; neither is known to imply the other.

## Labels

- The five reviewed implications: **conjectured** (paper proofs; README truth standard), now reviewed by a second model family with no error found.
- Source facts re-read at the November pin: **source-claims**, opened by me at the cited lines.
- T1-T5: **independently computed** validations in double precision. They test the algebra of the steps on explicit small models. They are not certificates, and they test no hypothesis about the native law.
- Section 7 (statement of the open premise and the interface conditions): **conjectured** (reviewer's analysis).

In the claim tables below, "verified" means that I rederived the step on paper and it holds under the stated hypotheses. It is not the README label of that name.

## 1. Pins, base and scope

- **Pins reviewed:** bcca69490, b5fe7a878 (both on the R552an line), 2b62065cb and b016d228d (R552anr line), 8017ae9af and 2a5cb228d (R552aq/ar line, after R552ap 2f297663d).
- **Ancestry:** none of these six has b2b521f82 as an ancestor (`git merge-base --is-ancestor b2b521f82 <pin>` fails for each).
- **Base:** this review branch starts at b016d228d. The other pins are on sibling lines and are cited by hash, as are R552ak 2333c7ce7, R552am 1229b1c1c, corrected R552ap 29e78644f, R552bg 2e48ace1c, R552bi fcfc36dee, R552ayr2 8202ce3e8 and CMV7a 6376a4be0.

**Source locations opened** (November repository at c1bb5a5566b2bad9d593980d470439f815895317):

| Location | What it shows |
|---|---|
| `lean/YM/RG/Block.lean:27-29` | site tags and bond tags are the per-site and per-edge choices |
| `lean/YM/RG/Block.lean:31-37` | frames read the fine patch at the embedded site; a coarse bond's connector reads the frames at both endpoints |
| `lean/YM/RG/Block.lean:44-46` | the tag likelihood is a product over sites and edges |
| `lean/YM/RG/Block.lean:48, 63-67` | given the fine field and the tags, the coarse bonds are independent with density `exp(-beta penalty price(V_b Q_b^{-1}))/Z` |
| `lean/YM/Gauge/MatrixGroup.lean:116` | `price u = 1 - Re tr(u)/repDim` |
| `lean/YM/RG/History.lean:70` | `hatBeta m = bar + slopeConstant * scale m` |
| `lean/YM/RG/History.lean:72` | the monitor `P = exp((log log hatBeta)^2)` |
| `lean/YM/RG/History.lean:113-119` | signed and gauge symmetry of each step density |
| `lean/YM/RG/History.lean:214-218` | `Transfer` pushes with `beta N p (m+1)` |
| `lean/YM/MergeProof/Stove.lean:37` | `fly p d m = fog G d (hatBeta m)` |
| `lean/YM/MergeProof/Tender.lean:11-12` | `fog G d x = (x^winter G d)^{-1}` with `winter` a fixed integer per degree |

## 2. R552an (bcca69490; rendering repair b5fe7a878)

| Step | Claim | Status |
|---|---|---|
| (1) | coarse centered pairing equals the fine reflected pairing of the pullback | verified; independence structure checked against the source |
| (3) | polynomial bound from the all-sector positive moment representation | verified |
| (4) | Gram inequality; spectral support in [0, q] | verified |
| (5)-(8) | weighted propagation of cube oscillations | verified; T1 (C6-C8) |
| (9), (12) | projection covariance integral | verified; T1 (C9, C12) |
| (10)-(11) | entry of the weak Poincare inequality | verified |
| choice of s, rate m | m = eta omega/(2 Q_* ell_+) | verified |
| (13) and Section 4 | interaction-norm sufficient condition for (5) | verified; T1 (C13) |
| b5fe7a878 | changes only escapes and inline code; no formula changes | verified by diff |

**Seed-disjoint pairings, (1).** Given the fine field F, the level-k output Y_k is a function of F and of the independent tags and noises of the intermediate steps.
- The noise of a coarse bond is independent given the prediction (Block.lean:63-67).
- The bond prediction reads the site-frame tags at both endpoints (Block.lean:34-37).
- So the dependence cone of a coarse cell must include the endpoint frame tags as well as the fine patch.

If the cones of the reflected word and of its translate are disjoint, the two factors are conditionally independent given F. Equivariance of each step (History.lean:113-119) identifies E[(Theta h)(Y)|F] with Theta b. Centering subtracts the same |E b|^2 on both sides. **Strongest failure case:** any shared randomness across distant cells, such as a global tag. The source has none: tags are per site and per edge (Block.lean:27-29, 44-46).

**All-sector fine Gram and the polynomial tail, (3).**
- At a fitting period the reflection Gram of the ordinary untwisted Wilson ring is a finite positive combination of x^r, with x = exp(-t(E_i - E_j)) > 0. Atoms with x > 1 are thermal.
- For z > q, the bound |P(x)|^2 <= C(P,z) x^{2d} <= C(P,z) z^{2d-r} x^r on x > z bounds the tail at the finite regulator by C(P,z) z^{2d-r} C(r).
- The ordered return is then taken at fixed r, and r -> infinity afterwards, with the polynomial factor (1+r)^s killed by (q/z)^r.
- The order matters. The tail bound must be applied before the return, because (2) is known only after it; R552an does this.

**Strongest failure case of (3):** a law whose reflection moments are not positive, such as a twisted ring with the reflection crossing the twist. Then the tail bound fails. Hence change C4 below.

**(4) and the exclusion.** Split the pairing at the finite regulator and use reflection Cauchy-Schwarz on both terms. Approximating a continuous h, vanishing on [0, q], by polynomials at fixed k and then letting k -> infinity gives <v, h(X) v> = 0. q must be common to all k and all words; R552an requires it.

**Weighted sensitivities, (5)-(8).**
- Coupling the V_y resamples gives o(K f) <= (I + C^T/M) o(f) componentwise, with C_{yx} = c_(y,x).
- With weights exp(eta D(x, Z_f)) the weighted column sum over x for fixed y is at most n^4 Q w_y. This is the orientation of (5) (sup over y of the sum over x).
- Poisson uniformization at rate M/n^4 turns 1 + n^4 Q/M into exp(Qs) exactly.
- (8) uses o_x <= O_f and weights >= 1.

**Projection covariance integral, (9) and (12).** P_y is the nu-orthogonal projection, |(I - P_y) u| <= osc_y(u) pointwise, and only y in Z_g contribute. Integrating d/dv Cov(T_v f, g) = -<T_v f, A g> from 0 to s gives (12), with s e^{Qs} as a bound for (e^{Qs} - 1)/Q.

**Where the weak Poincare inequality enters.** Only in (11): d/ds Var(T_s f) = -2 E(T_s f) <= -2 omega Var + 2 eps J_n(T_s f), followed by (8) and an integrating factor.
- The propagation (7)-(9) uses only (5).
- The covariance decay is relaxation, from (10), within the time that the influence needs to cross the distance, from (5).
- With s = eta max(0, r/ell_+ - 3)/(2 Q_*), both exponents are at least m r minus a constant.
- The base-distance bound d_* >= r/ell_+ - 2 is conservative; -1 suffices in max-distance, up to the link-endpoint margin.

**Interaction norm, (13).** The energy difference has oscillation at most 4 sum ||Phi_X|| over the terms meeting V_y and V_x \ V_y. Interpolation gives TV <= osc/4. The shell count and the geometric tail are correct for alpha n >= 2 eta + 1.

T1 computes c_(y,x) exactly on a ring with all pairs coupled and a three-body term. The minimal slack of (13) is about 0.019 on both parameter sets, so the constant 1 is close to sharp, as R552anr's two-spin example also shows.

**Changes (non-blocking).**
- **C1.** Section 2 should say that the native pairings converge along the issued refinement (the joint Gram of R552am Sections 3-4), so that v and X exist. Only the approximant pairings need upper limits.
- **C2.** Section 3, last paragraph: zero returned defect at every fixed k is strictly stronger than what any defective (bad-event) estimate delivers at fixed k. Point to R552anrs and R552aq for the defective case.
- **C3.** Section 1: state that the dependence cone of a coarse bond includes the frame tags at both endpoints (Block.lean:34-37); the cells of R552aj must contain them.
- **C4.** Section 2: the positive moment representation requires the ordinary untwisted all-sector ring and reflections through block-center planes that are symmetry planes at every level. State this as a hypothesis of (3).

## 3. R552anr (2b62065cb)

I agree with every point of the same-family audit:
- the shared-field factorization;
- the moment tail and its order;
- the continuity of conditional densities from the positive last-step noise;
- the coupling (6), including overlaps;
- the transpose in (7);
- the identity d/ds Var = -2E;
- the choice of time;
- the interaction-norm count, including the tanh check.

Its scope statement is accurate: no weak-block inequality at the issued parameters follows from conditional resampling or locality alone. **ACCEPT.**

## 4. R552anrs (b016d228d)

| Step | Claim | Status |
|---|---|---|
| (1) | e_k <= C e^{-c s_k} for c < 1/8; B_k <= C e^{D s_k} for D above the total degree | verified from R552ak (1), (12), (13) and R552am (3); schedule formula checked against the source |
| (2)-(3) | defective covariance at delay 2j and the reflected-norm bound | verified |
| (4) | moment bound for the native vector | verified |
| (5) | balancing time sigma_*, mu_*, gamma_* | verified; T4 |
| Section 3 | superexponential defects give b <= e^{-mu} | verified |
| Section 4, (8)-(9) | finite exponent A gives a per-word rate | verified; T4 |

**On (1).** fly is fog at hatBeta (Stove.lean:37), fog is hatBeta^(-winter) (Tender.lean:11-12), and hatBeta is affine in the scale (History.lean:70). So log(1/zeta_{k,d}) = O(log s_k), provided `scale k` and s_k differ by a bounded amount (not opened; source-claims). W_k = e^{o(s_k)} rests on `Fits.logCost` (source-claims, as in R552ak Section 6).

**On Section 3.** Each step was checked:
- (b) the first-term exponent per unit s_k is D - lambda(mu + log x_0) < 0;
- (c) the defect-term exponent tends to minus infinity by (6);
- (d) the replacement-error exponent is -c + lambda log(b/x_0) < 0.

The contradiction with mu_v([x_0, b]) > 0 is valid at each k with j_k fixed before the returns.

**Changes.**
- **C5.** Quantify (9). If overlapping cubes are maximally sensitive (c = 1, as expected at weak coupling, where a cube's conditional law depends strongly on its face values), the overlapping bases alone give n^-4 sum c e^{eta D} >= ((2n-1)^4 - 1)/n^4, which tends to 16. So Q >= 16 - o(1), and the per-word threshold 4D(1 + Q/(2 omega)) is at least 36 D when omega <= 1 (omega <= 1 + O(1/n) always holds, by testing a single-plaquette function). For one degree-four mark the finite-exponent route needs eps_k <= a_k^A with A > 144. In practice this is the same requirement as (6). The note should say so.
- **C6.** State the interface requirement on the upstream defect explicitly (Section 7.3, I3).

## 5. R552aq (8017ae9af)

| Step | Claim | Status |
|---|---|---|
| (2) | nu\|(K_x - P_x) u\| <= delta o_x(u); a trial collar kernel costs at most twice its own TV | verified |
| (3) | stopped Hellinger chain rule with constant 10 | verified; T2 |
| (4) | J_ef = h^2 of the joint against the product of the partially observed posterior (e, f) law | verified; conditional independence of observed bonds given the last-step hidden data checked against the source |
| (5) | delta^2 <= 200 J with the two reveal orders | verified; T3 |
| (6) | shell count for an exponential pair premise | verified |
| (8) | indicator propagation with Q = (2H+5)^4 e^{H+2} | verified |
| (9)-(10) | variance and covariance under a non-stationary trial generator: energy charge eps, TV charge delta | verified |
| (11)-(14) | one long delay per opening; ordered returns; Gram spectral bound | verified |

**Stopped Hellinger, (3).**
- The telescoped identity h^2_stop = sum_i E_P[1_{tau >= i} sqrt(L_{i-1}) h^2(P_i, Q_i)] uses {tau >= i} in F_{i-1}. On that event L_{i-1} <= 4.
- The loss after stopping is at most E[sqrt(L_tau) 1_{L_tau > 4}] <= 2 E(sqrt(L_tau) - 1)^2 = 4 h^2_stop, using optional stopping, E L_tau = 1, and u <= 2(u-1)^2 for u >= 2.
- So h^2 <= 5 h^2_stop <= 10 sum.

The constant is independent of the number of coordinates. T2 searched 40000 random and rare-jump sequential laws of length 2-8, with hill climbing. The largest ratio found was h^2/sum E_P h^2 = 1.69: the constant must exceed 1, and 10 is not approached.

**Marked pairs, (5).** Both reveal orders were checked:
- revealing D first makes the D kernels identical;
- E_D h^2(nu(e|Z', D), nu(e|Z')) equals the joint-against-product h^2 of (e, D) given Z' exactly;
- the second application gives J_ef(Z) with Z = (C, V_<e, D_<f).

T3 includes the extreme case of a single global hidden sign shared by all sites. The largest delta^2/J was 1.30, against the proved 200.

**Ordered returns and errors.**
- L = limsup_h limsup_N is taken at fixed (k, j). delta and eps enter (9)-(10) at the finite regulator, and L is applied after the inequality.
- The energy charge is eps s_f O_f^2 e^{Qv}. The TV charge is delta s_f O_f^2 e^{Qv} in (9) and v s_f O_f O_g e^{Qv} delta in (10).
- In (12) every term is accounted for: e^{-omega v} gives e^{-mj}; the A-term gives e^{Qv - d} <= e^{-j/ell_+ + c} <= e^{-mj}; the defect terms give at most e^{j/ell_+}.
- The choice s_k = o(j_k) and j_k = o(log(1/eta_k)) is fixed before the returns.
- (14) divides only the approximant moment by z^{j_k}, never the replacement error.

**Changes.**
- **C7.** Section 4 cites R552ap 2f297663d Section 4. That note was withdrawn; the corrected 29e78644f Section 4 keeps exactly the schedule fact used (log(1/zeta_{d,k}) = o(s_k)). Cite 29e78644f, or R552anrs Section 1 with the source lines above.
- **C8 (addition, verified).** (9)-(10) also hold with a global-oscillation defect eps' O_u^2 in place of eps n^-4 sum o_x^2: W(v) <= e^{-2 omega v} Var f + (eps'/omega) O_f^2 + 2 delta s_f O_f^2 (e^{Qv} - e^{-2 omega v})/(Q + 2 omega), with no growth factor on the eps' term. This is the defect form that R552bg (5) delivers (Section 7.3). It is admissible only if eps' itself is smaller than every power of a_k after the window localization of R552ar, because a global defect generated by bad events grows with the volume.
- **C9 (editorial).** The constant 200 in (5) is far from sharp on every model tested. This is not an error.

## 6. R552ar (2a5cb228d)

| Step | Claim | Status |
|---|---|---|
| (1) | the window Poincare inequality follows from R552aq (7) | verified (conditioning on less information increases the mean residual variance) |
| (2) | the window TV bounds the in-window collar error | verified (conditional Jensen) |
| (4) | boundary charge e^{-R/2} from inactive cubes; active cubes pay delta_W | verified |
| Section 2 | j_k = o(R), the partner stays inside the window, the rate is unchanged | verified |
| (5) | 2 delta_W^2 <= I(V; D \| C) <= (2w)^4 d | verified; T5 |
| (6) | tiling with all of U observed; finite-range reference factorizes over retained cubes | verified; T5 (C5c) |
| (7) | marked-pair expansion of the information | verified |
| Section 4 | free-energy identity; Jensen bound; parity control | verified; T5 |

**Changes.**
- **C10.** Record that (M-coarse) in the form (3)/(5) is proposed conditionally by R552ayr2 (1) and R552az. Check there that the reference has interaction max-diameter at most H n in level-k base cells (d_ref = e^{o(s)} suffices eventually) and the same per-site normalization M and the same law nu = law(Y_k). I did not check either.
- **C11.** The translation invariance of nu under level-k lattice translations, used for "every information term is equal", follows from the alignment of every intermediate grid. State it with its source location; I did not open it.

## 7. The open premise

### 7.1 Statement

(P-coarse) There exist omega > 0, bounds 0 < ell_- <= n a_k <= ell_+, and an unbounded sequence of openings k such that the native output marginal nu = law(Y_k) satisfies

    omega Var_nu(u) <= n^-4 sum_x ||(I - P_x) u||^2 + eps n^-4 sum_x osc_x(u)^2

for all bounded continuous gauge-invariant real u, with the returned defect L eps equal to zero (R552an) or smaller than every power of a_k (R552anrs (6), R552aq (11)).
- A global-oscillation defect is also admissible (C8).
- R552ar needs this only on the window marginal nu_Lambda of side (2R+1) n sites, R = ceil(s_k^2) + H + 10, with free boundary.
- The per-word alternative R552anrs (7)-(9) needs a power A > 4D(1 + Q/(2 omega)), which is at least 36D by C5.

(M-coarse) One of three forms, one per note:
- R552an: (5) with common eta and Q;
- R552aq: L delta = o(a_k^b) for every b;
- R552ar: L d = o(a_k^b) for every b, against some positive reference of interaction range at most H n.

**Status.** (P-coarse) is open and carries the entire mass.
- **Gaussian calibration (my computation, from the standard Gaussian conditional formulas).** For a Gaussian field with precision Q, the best constant on linear functions is lambda_min(BQ), with B = n^-4 sum_x R_x^T (Q_{V_x V_x})^{-1} R_x. This is the same form that D1 computes for the R552bi blocks on pinned patches. A test of wavelength L gives ratio about (n/L)^2 for the massless field, so the constant tends to zero on growing tori. For a fixed physical mass m it is bounded below, by about min(1, (m ell)^2) heuristically.
- **The local-oscillation defect does not rescue a gapless compact field with spin-wave behavior** (heuristic; for example the U(1) Coulomb phase). Take a test of order-one variance built from a mode of wavelength L sites. Its cube oscillations are of order n^4 L^-3. Then E and J_n both tend to zero like L^-2 at fixed k.
- **(M-coarse) is ultraviolet in character.** It is a screening property of the observed coarse field given its collar, and it carries no mass.

### 7.2 Fine or coarse

The chain needs the **coarse** premise. R552an replaces the fine W5 (R552ac (4)), whose finite-range ancestry is replaced by the influence bound (5). The fine W5 would also suffice, through R552ak (14), but is equally open. No implication between the fine and the coarse inequality is known. The coarse law is a marginal of the fine law and the kernels, and a Poincare inequality for one does not transfer to the block dynamics of the other.

### 7.3 Relation to the first unproved premise of R552-REV

R552-REV (PI log, December 20, 16:46) named a cutoff-uniform infrared Wilson estimate: on the bridge route the slice angle rho < 1/2, on the root route the patch gate (Q). R552opt refined (Q) into Q_B: one r = 4 cube gate and 24 corner-pair gates, with Lambda > 0.

(P-coarse) is that same estimate, written as a functional inequality on the native marginal.
- **Root route.** (P-coarse) is what (Q_B) and (P) are meant to produce through the Knabe-type argument of R552bg/bi. It is therefore weaker as a hypothesis, and the first unproved premise of the root route is still (Q_B) with (P). The composition requires five interface conditions.
- **Bridge route.** rho < 1/2 is a different estimate, a maximal correlation on full spatial slices. Covariance decay with support-dependent prefactors, which is what (P-coarse) yields, does not bound it uniformly in volume. Conversely, no step derives (P-coarse) from rho < 1/2. All three premises equal a positive mass at physical scale in the Gaussian calibration.

The five interface conditions:
- **I1 (law).** R552bg/bi work with a pinned symmetrized lower density of finite range d_k and pay a mean TV to the actual law (R552bg (2)). The rate chain uses the actual nu. The TV cost must be smaller than every power of a_k after multiplication by the window volume; R552bg (2) and R552az's b_k claim that.
- **I2 (defect form).** R552bg (5) gives a global-oscillation defect delta_D O_u^2 proportional to (J + r - 1)^4. By C8, the rate argument accepts this form on R552ar windows, where J is of order s_k^2. It cannot be used torus-wide.
- **I3 (defect size; binding).** R552bg (1) asks only lim_k L eps_I = 0. The rate chain needs a defect smaller than every power of a_k, or a_k^A with A > 4D(1 + Q/(2 omega)) (at least 36D under C5). The reason is the sup-norm growth B_k ~ a_k^-D of the bounded native replacements (R552ak (12), R552am (3)): it multiplies every oscillation defect through O_f^2 <= 4 B_k^2. No note I read states a variance defect of this size.
  - **Where the size is already met.** The UV-stage comparison defects of the CMV7 line are crossing-type: CMV7a 6376a4be0 (3) gives delta_i <= exp[-c P_i^{2/3} (1+s_i)^2], with polynomial window factors. They meet I3. The mixing input of R552ayr2 (1) is likewise claimed smaller than every power of the mesh.
  - **Where it is not stated.** The defect of the infrared input itself (eps_I in R552bg (1), equivalently the coarse initial variance inequality CMV7 (5)) has no stated size. CMV7a Section 5 records that a fixed positive defect from an earlier stage is a separate matter.
  - **A caution, not a finding.** A defect charged per bad site at the site-tail scale of the native repair would fail I3. That scale is a threshold z_R = P^{3/4}/sqrt(hatBeta), so that hatBeta z_R^2 = P^{3/2} with P = exp((log log hatBeta)^2) (R552ayr2 Section 1; History.lean:72). Then P^{3/2} = o(log(1/a_k)), because (log log hatBeta)^2 = o(log hatBeta) and hatBeta is affine in s_k. So exp(-c P^{3/2}) eventually exceeds every fixed power of a_k. The infrared defect must therefore come from crossings (or a mechanism of comparable strength), not from isolated bad sites.
- **I4 (gap against Poincare).** R552bg (5) is a generator-gap inequality ||Au||^2 >= lambda D_u - delta O^2. (P-coarse) needs a variance bound, so the persistent-variance input (P) is required as well.
- **I5 (blocks).** R552bi uses blocks of side n + h at stride n; R552an/aq/ar use all translates of one cube size. A Poincare inequality for a periodic overlapping family implies one for all translates of the same block, with omega multiplied by (stride/side)^4, by averaging over offsets with the level-k translation invariance. Disjoint cells fail by the seam obstruction of R552ir (a FINDING still awaiting Codex review).

## 8. Evidence

- **Registration:** `ledger/evidence/YM-R552an-opus/registration.md`, committed at e0ec81783 before any code; addendum 1 at 0ef6631c3 before run 2.
- **Program:** `Rust/exact-transfer/examples/ym_r552an_opus_checks.rs`, standard library only, built with `rustc -O`. Run with `nice -n 19` under `ulimit -v 524288`.
- **Run 1:** `output-run1.txt`, 18 s wall, 11 MB resident, exit 0.
- **Run 2:** `output-run2-t4diag.txt`, argument `t4diag`; T1-T3 replay identical to run 1.

| Check | What it tests | Outcome |
|---|---|---|
| T1 | R552an (6)-(9), (12), (13) on a 10-cell ring, n = 2, with every pair coupled (P2 adds a three-body term), eta in {0.25, 0.5} | No violation. Q = 0.78-7.98. Minimal slack of (13): 0.019. The no-growth control N7 failed 13/20 and 19/20 times on P2, never on the weak set P1 (max c = 0.23), where oscillations contract. The summary line says FAIL only because the program demanded the control on every set, more than the registration required. |
| T2 | R552aq (3) | No violation in 40000 instances plus hill climbing; maximal ratio 1.69. |
| T3 | R552aq (5) on 30 hidden-variable cases (Ising chain, global sign, both), collar 0-2 | No violation; maximal delta^2/J = 1.30. |
| T4 | R552anrs (5), (8), (9) identities | Run 1 maximal relative error 3.19e-12, above the registered 1e-12. Run 2 traces it to cancellation in the two-rate identity (compared quantity 2.5e-5 of its largest term; error 8e-17 of that term). Rounding by the registered rule; the run 1 outcome stays recorded as FAIL at the registered tolerance. |
| T5 | R552ar (5), (6) on an 18-cell ring, plus the parity control | All three inequalities hold. Parity identities exact to 3e-14; window delta_W = 0; full-exterior TV = b/2. |

Predictions against outcomes: every registered inequality prediction held. The T2 maximum was below 5, and above 1, as predicted. The T3 maximum was below 20, as predicted. T4 missed its tolerance prediction by rounding, as above.

## 9. Not done / not checked

- R552ak, R552al and R552am themselves: the producer hypotheses, the determining family and the joint Gram. Their Opus review a5c2e7293 exists; I relied on it and on the source-claims.
- The cell geometry of R552aj (that its cells contain the endpoint frame tags and the full cones).
- The source location for translation covariance at level k, and whether `scale k` and s_k differ by a bounded amount.
- R552ayr2/R552az as suppliers of (M-coarse) (C10).
- R552bg/bi and CMV7a beyond reading their statements and defect rates for Section 7.3.
- The Hexagon v7 source: not opened, since no reviewed step cites it directly.
- No Lean statement, no GPU, no measurement of the native law.
- T1-T5 are double-precision validations by one author, not reproduced by another family.

## 10. Questions for the PI and for Codex

1. The UV-stage defects of CMV7a already meet interface I3. Can the infrared variance input (R552bg (1), CMV7 (5)) be stated with a defect smaller than every power of a_k, charged to crossings rather than to isolated bad sites? If not, the rate chain cannot close through it. Then either the sup-norm growth B_k ~ a_k^-D must be avoided (bounded native marks, or an L^2-type defect), or the defect must be improved.
2. Should R552aq Section 4 move its citation to 29e78644f (C7)?
3. Does R552ayr2 (1) hold for law(Y_k) with level-k range at most H n (C10)?

## Resume here

The review is complete. Next steps:
- the authors address C1-C11;
- a separate task states and proves the I1-I5 composition from R552bg/bi into R552ar (1), or records the first failing interface;
- interface I3 needs either a superpolynomial defect estimate or a reformulation of the rate criteria with an L^2-type defect that does not multiply B_k^2.
