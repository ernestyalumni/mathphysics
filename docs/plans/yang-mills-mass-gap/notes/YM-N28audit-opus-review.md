# YM-N28audit — Audit of the decision logic of N28, N28b and N28c

Independent mathematical audit (Claude family; the producer is Codex). Reviewed: the N28 paper and registration (79d51aec1, registration 647c7b906), the N28b paper and registration (7b293d4bf), the N28c paper and registration (59ada786d), the operator source `Rust/lattice-gauge/examples/dispersion_scan.rs` and `Rust/lattice-gauge/src/glueball.rs` at master 55a86a85a (byte-identical to the N25 pin 57903b51 named in the registrations), the YM-N25r audit at master 4174e346e, and the note and result files of the YM-N28r blind reader (8a956bff2). The result files were read only to see which steps carry the decisions; no verdict below depends on a measured value. The producer and blind-reader commits are on their own branches and are not yet on master; their hashes will change when those branches are gathered and must then be replaced here.

## Result

1. The deterministic layers of N28, N28b and N28c are correct. On the event E that every true finite-period Gibbs expectation of the registered statistics lies in its rational interval, and under the lattice premises P1–P4 of section 1, the seed hypothesis κ_n ≤ d places every certified weight below a distinct actual excitation weight. The N28b bounds x_i < q = g_* − S + m and R_t ≤ M²q³g_* hold, and the N28c enclosure, inertia test and rank factors are correct. I found no error. A registered adversarial search over 2×10⁶ legal finite transfers found no counterexample and reached nuisance-to-allowance ratios of 0.987, so the allowance is nearly sharp.
2. N28 avoids the YM-N25r failure because it never treats a measured effective energy as an energy. The seed hypothesis bounds every excited-to-excited (transition) and vacuum-to-vacuum term of the periodic trace by an absolute Δ. A test is admitted only when its lower correlator bound exceeds Δ, and image terms enter through the exact cosh ratio. The N25r example (correlator ≈ 10⁻²¹, Δ ≈ 1.6×10⁻⁸) receives weight zero; with Δ = 0 it produces a false exclusion.
3. The tie rules S > g_* (N28) and S ≥ g_* (N28b) are both valid. The distinct-state counts and the N28c rank factors are valid; the P factor 2 is conservative.
4. The statistical event E cannot be verified from the data, and the registrations assert no coverage for it. I simulated the bin means as an AR(1) process (registered check B). The registered SE is conservative for weakly correlated bins: the k=3 noncoverage is 3×10⁻⁵ at the G6 layout with independent bins. At k=6 the G6 layout had no failure in 10⁶ replications for lag-one coefficients up to 0.9, but 3.3×10⁻⁴ per statistic at 0.98. The layouts c, d and e are markedly weaker; d reaches 7.8×10⁻⁴ at 0.9 (section 8).
5. G6, conditional on E at each of k = 3, 6, 10 and on P1–P4: κ_6 > 1/80 on the (6; 12, 12, 12) Wilson box at β = 2.3235, by N28 with 56% margin at k=10 (the 1/80 threshold is registered as descriptive). Also κ_6 > 1/45, but only through the registered secondary N28b, with margins 29%, 10% and 1.7%; the primary N28 comparison at k=6 does not exclude. Neither is a confidence statement, an upper bound on κ, a statement for other boxes or couplings, or a continuum or mass-gap result.

## Verdicts by step

| Step | Content | Verdict |
|---|---|---|
| N28 §1 | κ_n ≤ d ⇒ g(n) < g_* strictly; g(r) ≤ g_*^(r/n) for r ≥ n | VALID |
| N28 §2, nuisance | \|O₀₀\|² + R_t ∈ [0, Δ] for 0 ≤ t ≤ T−n; Δ = M²g_*⁴, or 4M²(g_*⁴+g_*⁸) after exact thermal subtraction | VALID CONDITIONAL ON P1, P3 |
| N28 §2, ratio | B_{t+1}/B_t ≥ (L_{t+1}−Δ)/U_t; r_t increasing; x ≤ e^(−E_min) of the class signal | VALID CONDITIONAL ON P1, E |
| N28 §3, states | one state per momentum, per (flux, transverse momentum), per E doublet (two), A1 singlet; all distinct | VALID CONDITIONAL ON P2 |
| N28 §3, contradiction | S ≤ g(n) < g_*; κ_y ≤ κ_n by coordinatewise monotonicity | VALID |
| N28b §1 | fixed assignment to sector maxima; x_i < q for every excitation | VALID CONDITIONAL ON P2, E |
| N28b §2 | g(T) ≤ q³g_* = H; R_t ≤ M²H; rest scalar 4M²(H+H²) | VALID |
| N28b §3 | q nonincreasing; certification by induction; stop and cap | VALID CONDITIONAL ON E |
| N28c §1 | ZC_t = B_t + N_t with 0 ⪯ N_t ⪯ 4ΔI; p(D) ≤ rank D₊ | VALID CONDITIONAL ON P1, P3 |
| N28c §2 | f = ab (G), f = a (P), f = 1 (G0, E0 copies) | VALID CONDITIONAL ON P2, P4; P factor conservative |
| N28c §3 | L_t ⪯ C_t ⪯ U_t; D ⪰ ZH(x,t); exact inertia; monotone bisection; incompatibility at x = 1 | VALID CONDITIONAL ON E |
| N28c §4 | nonincreasing rank list; no duplicate state | VALID |
| Tie rule | S > g_* (N28, N28c) and S ≥ g_* (N28b) | VALID (both) |
| Statistics | simultaneous interval event E | NOT VERIFIABLE FROM THE DATA; NO ASSERTED COVERAGE (section 8) |

No step is INVALID, so no counterexample to the stated logic is given. Section 5 gives the counterexample that would apply if the allowance Δ were dropped, and the search that tests the stated logic at its strongest failure points.

## 1. Premises

- **P1 (transfer representation).** For the Wilson action on the L³ × T torus with T = 4n there is a positive, trace-class transfer operator T̂ on the gauge-invariant Hilbert space of the spatial torus, with a simple top eigenvalue and Tr T̂^t equal to the periodic partition function (claim C23, verified, `ledger/claims.md:29`). Every stored statistic has expectation Re Tr(T̂^(T−t) O_i T̂^t O_j†)/Tr T̂^T, symmetrized in i, j, with each O_i a bounded multiplication operator by a function of the spatial links of one time slice. The last point requires the APE smearing to use spatial links and spatial staples only. It does: `ape_step` skips the time direction both for the smeared link and inside the staple sum (`mathphysics@55a86a85a:Rust/lattice-gauge/src/glueball.rs:14-44`), and `dispersion_scan` calls it with time direction 3 (`mathphysics@55a86a85a:Rust/lattice-gauge/examples/dispersion_scan.rs:275`). The seed cost is κ = 2 log Z(t; 2t, 2t, 2t) − log Z(2t; 2t, 2t, 2t) (`notes/YM-R56-original-wilson-seed-to-band.md:4`), a trace over all flux sectors of the (2n)³ spatial torus. This is exactly κ_n of N28 on the measured 12³ slice with n = 6, so no infinite-period limit enters anywhere.
- **P2 (symmetries).** T̂ commutes with spatial translations, with the 48 signed permutations of the axes (reflections act unitarily, sending a link to the conjugate of its reflected partner), with the Z₂³ center (electric-flux) transformations, and with complex conjugation K of configuration-space wave functions (T̂ has a real positive kernel). The vacuum is the positive Perron–Frobenius vector and is invariant under all of these.
- **P3 (norm bounds).** At the pin the glueball operator is L⁻³Σ_x e^(−ip·x) a(x), with a(x) the mean of three plaquette half traces. The torelon is L⁻²Σ_y e^(−iq·y) P(y), with P a Polyakov-loop half trace. Both have sup norm at most 1, and the class weights 1/m and 1/(3m) make the stored statistics averages (`dispersion_scan.rs:10-14, 162-184, 219-220, 239`). The E statistic is the mean over the two components e₁ = (s₀₁ − s₀₂)/√2 and e₂ = (s₀₁ + s₀₂ − 2s₁₂)/√6 (`dispersion_scan.rs:26-29, 72-80, 313`). Since e₁² + e₂² = [(s₀₁−s₀₂)² + (s₀₂−s₁₂)² + (s₁₂−s₀₁)²]/3 ≤ 8/3, its nuisance coefficient is at most 4/3, below the registered M² = 4.
- **P4 (N28c only).** Positive-axis permutations map the based-plaquette field covariantly (exchanging the two face axes reverses the loop, and SU(2) half traces are real). All signed permutations map the Polyakov field covariantly, with no base shift. The real standard representation of S₃ is absolutely irreducible. The staple sum in `ape_step` is symmetric under ν → −ν, and the SU(2) projection commutes with conjugation, so the smearing preserves both covariances.
- **H (seed).** κ_n ≤ d, the hypothesis being contradicted.
- **E (interval event).** Simultaneous validity of all registered intervals for the A_ij(t) entries (t = 0..4) and the GB means at one point, d and k. At L = 12 this is 113 classes × 10 entries × 5 delays + 4 = 5654 statistics.

P1–P4 are properties of the lattice model and of the code, not of the data; I checked their code-level parts at the pin. E is the only premise that concerns the data.

## 2. N28

**§1.** Since 0 ≤ x_i ≤ 1, Σx_i² ≤ Σx_i gives κ_n ≥ log(1+g), so κ_n ≤ d forces g < 1. Then Σx_i² ≤ g² gives κ_n ≥ φ(g) = 2 log(1+g) − log(1+g²). On [0, 1), φ′(g) = 2(1−g)/[(1+g)(1+g²)] > 0. The registered rationals satisfy φ(g_*) > log U_d > d (φ(113/10⁴) = 0.0223456 > 1/45; φ(63/10⁴) = 0.0125208 > 1/80), so g < g_* strictly. For r ≥ n, Σx_i^(r/n) ≤ (max x)^(r/n−1) Σx_i ≤ g^(r/n).

**§2, nuisance.** With Z = 1 + g(T), ZC_T(t) = Σ_{i,j} x_i^((T−t)/n) x_j^(t/n) |O_ij|². The i = 0 or j = 0 terms with the other index excited form B_t. After the ±k average (the stored statistic is the real part of the symmetrized product averaged over a class closed under k → −k), the forward and backward coefficients agree, a_i = (|O₀ᵢ|² + |Oᵢ₀|²)/2. No time-reversal symmetry is needed for this. The remainder R_t sums over both indices excited and is bounded by max_j x_j^(t/n) · Σ_i x_i^((T−t)/n) · max_i Σ_j|O_ij|² ≤ g_*^(t/n) g_*^((T−t)/n) M² = M²g_*⁴. This uses T − t ≥ n and the row bound Σ_j|O_ij|² = ‖O†e_i‖² ≤ M². O₀₀ vanishes in every nontrivial momentum, flux or E sector. For the rest scalar, O′ = O − m_T has ‖O′‖ ≤ 2M and |O′₀₀| = |m₀ − m_T| ≤ 2Mg(T)/Z. The bound covers degenerate excited pairs, whose transition terms are constant in t; these are the most dangerous terms for a ratio test.

**§2, ratio.** B_{t+1} ≥ ZL_{t+1} − Δ ≥ L_{t+1} − Δ > 0 and B_t ≤ ZU_t, so B_{t+1}/B_t ≥ (L_{t+1} − Δ)/U_t. B_t = Σa_i f_i(t) with f_i(t) = e^(−tE_i) + e^(−(T−t)E_i), so B_{t+1}/B_t is a weighted average of f_i(t+1)/f_i(t) = cosh((T/2−t−1)E_i)/cosh((T/2−t)E_i). For t+1 ≤ T/2 this is strictly decreasing in E_i, because a·tanh(aE) increases in a. The average is therefore at most r_t(x_max), with x_max = e^(−E_min) over states with a_i > 0. Every registered test has t+1 ≤ 4 < T/2. The certified x is a lower bound on the single-step transfer eigenvalue of the lowest vacuum-coupled state of the class. It is neither an energy estimate nor an energy interval.

**§3.** The class-averaged signal involves only states in the sectors of the class. Its lowest such state has energy at least the common sector minimum, which P2 makes equal across the orbit. Each sector of the orbit therefore contains a state of weight at least y = x^n, and these states are distinct. Base-corner phases under reflections are irrelevant here: only the spectrum is transported, never the operator. The folded sorted key min(k_a, L−k_a) used by `classes` (`dispersion_scan.rs:139-159`) is a complete invariant of signed-permutation orbits in (ℤ/L)³, and its multiplicity counts distinct momenta modulo L, including Nyquist components. For P, the three directions carry distinct Z₂ charges, the transverse class is the dihedral orbit, and SU(2) reality gives no ± doubling. The E signal lies in the S₃-E isotypic component, whose lowest eigenspace contains a full doublet. G0 is A1 and disjoint from E0. Distinct momenta, fluxes or irreps are orthogonal. With y repeated by multiplicity, S ≤ g(n) < g_*. The purity comparison follows from ∂κ/∂z_i = 2(B_z − z_iA_z)/(A_zB_z), using B_z − z_iA_z = 1 − z_i + Σ_{k≠i} z_k(z_k − z_i) ≥ (1−z_i)² + z_i(1 − Σz) ≥ 0 on Σz < 1. This gives κ_y ≤ κ_n ≤ d < log U_d.

## 3. N28b (task item 1)

**The bound x_i < q.** Assign each counted y to the largest excited weight of its sector: the lowest state at each momentum of a G orbit, at each (direction, transverse momentum) of a P class, both states of the lowest E doublet, and the lowest excited A1 state. The assignment depends only on the sector, so a later stage, another candidate or another delay that raises y keeps it below the same actual state. For any excitation i, assigned or not, Σ_{j≠i} x_j ≥ Σ_{j≠i, assigned} y_j = S − y_i. Hence x_i = g − Σ_{j≠i}x_j < g_* − S + y_i ≤ g_* − S + m = q. The step needs exactly two things: an injective assignment of counted weights to distinct states, with y_j ≤ x_j (section 2, §3), and g < g_* (N28 §1).

**H = q³g_*.** g(T) = Σx_i⁴ ≤ (max x)³ Σx_i < q³g_*. With r = t/n ∈ [0, 2/3] at the registered delays, R_t ≤ Σ_i x_i^(4−r) Σ_j x_j^r |O_ij|² ≤ M²q^r Σ_i x_i^(4−r) ≤ M²q^r q^(3−r) g_* = M²H. The last step uses x_i^(4−r) = x_i · x_i^(3−r) ≤ x_i q^(3−r), which needs only 4 − r ≥ 1. For the rest scalar the norm is 2M and |m_T − m₀| ≤ 2Mg(T)/Z ≤ 2MH, giving 4M²(H+H²). At q = g_* this reduces to the N28 allowance.

**Iteration.** S − m is the minimum over k of the sum with coordinate k removed, so it does not decrease when coordinates increase. Hence q does not increase. By induction every stage's weights are certified on H ∧ E. The stopping rule is exact: equal q gives identical tests. The ten-stage cap only truncates.

**Assumptions and verifiability.** The step is valid conditional on H, E, P1–P3 and the symmetry part of P2 used in the assignment. P1–P3 are model and code facts, checked here or verified elsewhere (C23). E cannot be verified from finite Monte Carlo data. N28b adds no assumption beyond those of N28, but it uses E more intensively, as section 8 explains.

## 4. N28c

**Decomposition.** For real v, vᵀN_tv is the N28 nuisance of O_v, with ‖O_v‖ ≤ ‖v‖₁M ≤ 2‖v‖₂M in four dimensions. Since Δ is quadratic in the norm, 0 ⪯ N_t ⪯ 4ΔI. In D = B_{t+1} − r_t(x)B_t = Σ_a W_a f_a(t)(ρ_a − r_t(x)), only states with λ_a > x carry positive coefficients, by strict monotonicity. A p-dimensional positive subspace of D meets ker D₊ only in 0, so rank D₊ ≥ p.

**Rank factors.** For one momentum k, use K: it commutes with T̂, fixes the vacuum, maps H_k onto H_−k, and satisfies KO_i(k)K = O_i(−k) = O_i(k)†. For c ∈ H_k put w_i(c) = ⟨c|O_i(k)|0⟩. Then ⟨0|O_i(k)|Kc⟩ = w_i(c), so the pair (c, Kc) contributes Re(w w*)·(λ_c^t + λ_c^(T−t)) to the ±k-averaged real matrix, and Re(w w*) has rank at most 2. For self-conjugate k, choose a K-real basis; w is then real and the rank is 1. Positive-axis permutations (covariant, P4) and k → −k (identical real products) identify correlation matrices exactly, so a class average is a positive combination of b representative matrices, each of vacuum rank at most a·d(x). This gives f = ab. Signed reflections are deliberately not used, because the base-corner shifts make the reflected operator a different combination of plane components. The printed values at L = 12 (for example (1,2,3): 48 momenta, b = 4, f = 8; (0,1,6): 12 momenta, b = 1, f = 2) agree with this rule. For P every member of the class is a covariant image of one representative, so f = a. In fact f = 1 would suffice: the antiunitary J = K ∘ (transverse inversion) maps H_q to itself, fixes O(q) and the vacuum, and satisfies J² = 1, so a J-real eigenbasis gives real overlaps. The registered f = 2 is therefore conservative. For E0, each copy of the standard S₃ representation in an eigenspace receives a scalar multiple of an isometric intertwiner, by absolute irreducibility. The component average of the overlap matrices is then rank one per copy, and each copy is two states. G0 is rank one per A1 state.

**Enclosure and inertia.** Σ R_ij|v_iv_j| ≤ Σ_i(Σ_j R_ij)v_i² for symmetric R, so L_t ⪯ C_t ⪯ U_t. Then D = Z(C_{t+1} − rC_t) − N_{t+1} + rN_t ⪰ ZH(x,t) + (Z−1)4ΔI ⪰ ZH(x,t), so p(H) ≤ p(D). The checked condition U_t ⪰ 0 makes H Loewner-nonincreasing in x, so the inertia predicate is monotone and the grid bisection is valid. At x = 1 no state has λ_a > 1, so D ⪯ 0 and any positive inertia is an interval incompatibility. Congruence with a zero-diagonal 2×2 pivot is Sylvester-valid.

## 5. Finite period, transition energies and degeneracy (task item 2)

The witnesses do not use measured energies as bounds on true energies, and they do not use energy intervals. They use interval bounds on correlators, an absolute hypothesis-derived bound on all non-vacuum-coupled parts of the finite-period trace, and the exact periodic ratio. The finite-period effects are handled as follows:

- Images: the cosh form of r_t, exactly.
- Transition terms e^(−(T−t)E_i − tE_j), including zero transition energy between degenerate excited states of different sectors: inside R_t ≤ M²g_*⁴ (or M²H).
- The thermal mean: subtracted exactly in the inference, with the vacuum-to-vacuum remainder inside Δ.
- The normalization Z ≥ 1: covered by the factor Z in both ratio bounds.

Degeneracy enters the scalar witness only through positive weights, and the counting uses one state per sector (N28, N28b) or rank per state with multiplicity (N28c).

The YM-N25r counterexample fails for N28 at the admission gate. It has energies 0, 2, 2.5 and an odd observable coupling only the excited pair. Its exact periodic correlator is about 8.6×10⁻²² at t = 1, far below Δ = g_*⁴ ≈ 1.63×10⁻⁸, so every test is ineligible and the weight is zero. This is not an accident of that example. Under H no positive transfer can carry more than Δ in non-vacuum-coupled terms, so a signal above Δ certifies a genuine vacuum-to-excited component.

Check A (registered at e2514c605 before running) tested the stated logic at its strongest failure points. It used 10⁶ legal transfers at each of d = 1/45 and 1/80 (n = 6, T = 24), with excited weights summing to near g_*, dominant and degenerate states, and degenerate pairs in different sectors coupled by the observable. Vacuum couplings ranged over seven decades, so the vacuum signal ran from far below to far above Δ. The nontrivial observables were normalized only by their largest row norm, a hypothesis weaker than operator norm 1. Intervals were exact or randomly widened. The search applied the full registered N28 reduction and N28b iteration.

| quantity | d = 1/45 | d = 1/80 |
|---|---|---|
| largest certified weight / true sector maximum | 0.999999989 | 0.999999999 |
| largest S/g_* | 0.9944 | 0.9968 |
| smallest (q − max x)/g_* | 0.0056 | 0.0017 |
| largest nuisance / allowance | 0.977 | 0.987 |
| incompatibilities, false exclusions, candidate counterexamples | 0, 0, 0 | 0, 0, 0 |

On the N25r example the zero allowance certifies x = 0.6065 = e^(−1/2) and y = e^(−3) ≈ 0.0498 > g_*, a false exclusion, while the registered allowance certifies zero. With a vacuum coupling ε = 10⁻⁶ the zero-allowance witness already overshoots the true odd weight (3.05909×10⁻⁷ against 3.05902×10⁻⁷). The allowance is therefore necessary, and by the 0.987 ratio it is close to sharp. A further reduction of the allowance needs new input, which is what N28b supplies through the certified weights.

## 6. Tie rule (task item 3)

N28 §1 gives g < g_* strictly, so S ≥ g_* contradicts S ≤ g. The N28 and N28c comparison S > g_* is valid and slightly weaker; the N28b comparison S ≥ g_* is valid. The purity comparison could also be weak, since κ_y ≤ d < log U_d. In every archived reduction S is a rational with a large denominator and differs from g_*, so the choice changes nothing. Harmonizing the rules now would be a post hoc change with no effect; I recommend ≥ in future registrations.

## 7. Distinct-state symmetry and rank factors (task item 4)

These are covered in sections 2 (§3) and 4. In summary, the G counts use only the invariance of T̂ under signed permutations (P2), never covariance of the operator, and the P counts use the three Z₂ charges and the dihedral transverse orbit. Time-reversal symmetry is not needed: the forward and backward coefficients agree by the ±k average of a real field. The N28c factors are: f = ab for G, from positive-axis permutations and reality only; f = a for P, conservative, since 1 suffices; f = 1 per S₃-E copy for E0, counted as two states; and f = 1 for G0. Rank factors cannot overcount, because the bound sums ranks over representatives and states, with degenerate states counted with multiplicity.

## 8. The statistical layer (task item 5)

**What E is.** E is the simultaneous validity of 5654 two-sided intervals at G6, each the pooled mean ± k·SE with the registered max-over-block, max-over-stream and between-stream SE. Every deduction above is deterministic on E. All candidate directions, delays and stages, N28b and N28c use the same intervals, so the adaptive choices add no unaccounted selection. In particular, when H holds, P(any of N28, N28b, N28c excludes) ≤ P(not E). The GEVP direction computed from the same data is covered for the same reason.

**Thermal subtraction.** The G0 interval [A] − [m]² uses interval arithmetic, and it encloses the exact A − m_T² whenever both intervals cover. No independence between A and the GB means is assumed. At G6 the G0 class receives zero weight at k = 3, 6 and 10, so the subtraction carries no archived decision.

**Small groups (points d and e).** Point d has one stream of 24 bins with B_j = 8 (three groups) and one of 80 bins with B_j = 16 (five groups). Point e has three streams of 12 bins with B_j = 4 (three groups) and two of 32 with B_j = 16 (two groups). The largest-block variance estimates there have one or two degrees of freedom, and there are only K = 2 (d) and K = 5 (e) between-stream terms. Check B (registered at e2514c605) measured the two-sided noncoverage of the registered interval for one statistic whose bin means are a stationary AR(1) process with lag-one coefficient ρ (10⁶ replications per entry):

| layout | ρ = 0 | 0.5 | 0.8 | 0.9 | 0.95 | 0.98 | t₃ innovations, ρ = 0.9 |
|---|---|---|---|---|---|---|---|
| G6, k = 6 | 0 | 0 | 0 | 0 | 5×10⁻⁶ | 3.3×10⁻⁴ | 0 |
| c, k = 6 | 0 | 1×10⁻⁶ | 1×10⁻⁶ | 3.0×10⁻⁵ | 4.0×10⁻⁴ | 4.1×10⁻³ | 3.3×10⁻⁵ |
| d, k = 6 | 0 | 0 | 5.4×10⁻⁵ | 7.8×10⁻⁴ | 5.1×10⁻³ | 2.6×10⁻² | 5.8×10⁻⁴ |
| e, k = 6 | 0 | 0 | 9×10⁻⁶ | 1.5×10⁻⁴ | 6.8×10⁻⁴ | 2.5×10⁻³ | 6.0×10⁻⁵ |
| G6, k = 10 | 0 | 0 | 0 | 0 | 0 | 1×10⁻⁶ | 0 |
| c, k = 10 | 0 | 0 | 0 | 0 | 1×10⁻⁶ | 1.4×10⁻⁴ | 0 |
| d, k = 10 | 0 | 0 | 0 | 1.7×10⁻⁵ | 2.3×10⁻⁴ | 3.2×10⁻³ | 5×10⁻⁶ |
| e, k = 10 | 0 | 0 | 0 | 1×10⁻⁶ | 2.1×10⁻⁵ | 9.8×10⁻⁵ | 0 |

A zero means no event in 10⁶ replications, that is below about 3×10⁻⁶ at 95% confidence. For orientation, the integrated autocorrelation times of these AR(1) processes are 9.5, 19.5 and 49.5 bins at ρ = 0.9, 0.95 and 0.98 (a bin is 100 measurements). At k = 3 the rates with independent bins are 3.2×10⁻⁵ (G6), 1.7×10⁻⁴ (c), 1.1×10⁻⁵ (d) and 6×10⁻⁶ (e), well below the Gaussian 2.7×10⁻³. The max-over-blocks and max-over-streams construction is conservative when bins are nearly independent. It loses its margin as autocorrelation approaches the largest block, and fastest where there are few streams and few groups. All three registered predictions held. At d and e the registered k=6 envelope is not a high-coverage event once the bins are autocorrelated; both points are non-exclusions at k = 3, 6, 10, so no archived decision depends on this.

**Calibration of the exclusions.** No coverage is asserted, and none can be derived from the data. In check B the G6 layout had no k=6 failure in 10⁶ replications up to ρ = 0.9 (below about 3×10⁻⁶ per statistic), 5×10⁻⁶ at 0.95 and 3.3×10⁻⁴ at 0.98. A union bound over the 5654 statistics of the G6 event therefore gives under 0.02 up to ρ = 0.9, about 0.03 at 0.95, and no control at 0.98. The bound treats every failure as decision-relevant and the statistics as unrelated, so it overstates. At point c (211 classes, 10554 statistics), where the 1/80 exclusion comes from N28b alone, the same bound gives about 0.01 at ρ ≤ 0.8 but about 0.3 at ρ = 0.9. The blind reader's recorded counts show which block size attains the maximum variance: about 21–24% of the statistics of each G6 stream at B = 1 and 29–32% at B = 16. A strongly autocorrelated statistic would rarely attain its maximum at B = 1, so these counts do not suggest strong bin-level autocorrelation; this is an indication, not a calibration. Three features matter for how a failure of E would act:

- The decisions take, in each class, the most favorable of 20 tests, so a partial failure of E is most likely to surface in a selected test.
- N28b feeds certified weights back into the allowance, so a failure that raises one weight lowers q and H for every class.
- The G6 1/45 decision rests on the smallest correlators in the data. At stage one its G-class weights total 2.50×10⁻³; at stage two, 7.16×10⁻³. The gain comes from nonzero-momentum plaquette tests whose lower bounds at t+1 are comparable to g_*⁴ ≈ 1.6×10⁻⁸, where the sup-norm allowance (|O(k)| ≤ 1, although typical values are of order L^(−3/2)) had removed much of the signal.

The sensitivity in k is the only registered robustness evidence: G6 d = 1/80 is excluded at k = 3, 6, 10 by N28 (S/g_* = 2.05, 1.83, 1.57), and G6 d = 1/45 at k = 3, 6, 10 by N28b only (S/g_* = 1.29, 1.10, 1.017). Under Gaussian errors with the SEs underestimated by a factor c, the k = 10 intervals keep a simultaneous failure probability below about 10⁻² as long as 10/c ≳ 5, that is c ≲ 2.

**Print precision.** The TSV stores bin sums to 11 significant digits, and this rounding (relative ≤ 5×10⁻¹¹) is not inside the rational intervals. It is many orders of magnitude below every SE, so it is immaterial, but strictly E concerns the printed sums.

## 9. What the G6 exclusions do and do not establish

They establish the following, conditional on P1–P4 (model and code facts, checked) and on E at the stated k (not verifiable, no coverage asserted):

- On the (6; 12, 12, 12) periodic Wilson box at β = 2.3235, κ_6 > 1/80, by the primary N28 procedure at its descriptive 1/80 threshold, with N28b and N28c agreeing, at k = 3, 6 and 10.
- On the same box, κ_6 > 1/45, by the registered secondary N28b procedure at k = 3, 6 and 10. The registered primary comparison (N28, k = 6) is NO_EXCLUSION, and the k = 10 margin is 1.7%.

The second statement implies the first. It is the stronger claim and the more fragile one.

They do not establish:

- a confidence level, or any frequentist error rate below that of the unquantified event E;
- an upper bound on κ, or that any seed holds at G6 or elsewhere (a non-exclusion at a, b, d, e carries no information);
- anything at other n, β or physical lengths, at the point c beyond its own conditional 1/80 exclusion through N28b, or in the continuum;
- any energy, gap or spectral estimate (a certified x is a one-sided transfer-eigenvalue bound for one sector);
- any statement about the mass gap.

The N28 mechanism correctly answers the YM-N25r objection; the remaining risk is statistical, not logical.

## Labels

- Each deterministic implication of N28, N28b and N28c (sections 2–4 and 6–7): **conjectured** under the truth standard (natural-language proofs, not kernel-checked). This cross-family audit found no error, and the steps are short countable-sum and finite-matrix inequalities suitable for a Lean statement.
- Code-level premises P1 (spatial-only APE), P3 (norms and averaging) and the class-key invariant: **reproduced**. I re-derived the registered norm bounds and multiplicity rule from the source at master 55a86a85a, and they match (the E bound with a factor-3 margin).
- Transfer positivity, trace class and simple top eigenvalue (P1): **verified** elsewhere (claim C23).
- Check A, no counterexample among 2×10⁶ legal trials and the N25r control: **reproduced** as a numerical search (floating point), not a proof.
- Check B noncoverage rates: **reproduced** under the stated AR(1) models; their relevance to the actual chains is **inconclusive**.
- The G6 exclusions: conditional exclusions; their numerical reduction is **inconclusive** until the producer and blind-reader outputs are compared, and their statistical premise E is unverified.

## Evidence

- Registration of both checks before running: commit e2514c605, `ledger/evidence/YM-N28audit/registration.md`.
- Check A source: `Rust/exact-transfer/examples/ym_n28audit_witness_search.rs`. Run: `rustc -O --edition 2021 ym_n28audit_witness_search.rs` then `nice -n 19 ./ym_n28audit_witness_search 1000000 20261220` (1 min 50 s, one core). Output: `ledger/evidence/YM-N28audit/checkA-output.txt`.
- Check B source: `Rust/exact-transfer/examples/ym_n28audit_se_coverage.rs`. Run: `rustc -O --edition 2021 ym_n28audit_se_coverage.rs` then `nice -n 19 ./ym_n28audit_se_coverage 1000000 20261220` (9 min 21 s, one core). Output: `ledger/evidence/YM-N28audit/checkB-output.txt`.
- Sources opened at the cited places: N28 paper at 79d51aec1 (§1 lines 7–20, Δ at line 39, ratio at lines 46–54, states at line 58, monotonicity at lines 60–65); N28 registration at 647c7b906 (lines 11, 17, 19); N28b paper at 7b293d4bf (lines 14–45, 47–79, 81–107) and its registration; N28c paper at 59ada786d (lines 16–63, 65–175, 177–222, 224–247) and its registration; `dispersion_scan.rs` and `glueball.rs` at master 55a86a85a at the lines given above; the YM-N25r example at master 4174e346e (`notes/YM-N25r-spectral-and-witness-review.md:39`); the seed definition at `notes/YM-R56-original-wilson-seed-to-band.md:4`; claim C23 at `ledger/claims.md:29`.
- Decision-carrying values (k, S, stages, classes) quoted from the blind reader's G6 and c result files at 8a956bff2, read after the logic was audited.

## Not done / not checked

- No Lean formalization. The scalar parts (N28 §1–§3 and N28b §1–§2) are short countable-sum inequalities, and the N28c enclosure and inertia steps are finite-matrix statements. Both are natural candidates for kernel checking.
- The numerical reductions were not rerun, and the producer and blind-reader outputs were not compared (that comparison is coordinated separately).
- Check A is floating point. It found no candidate, so no exact recheck was triggered.
- Check B models one statistic with Gaussian or t₃ AR(1) bins and independent streams. It does not model cross-statistic correlation, nonstationarity or incomplete thermalization, and it gives no coverage for the actual chains.
- The optional off-diagonal refinement of N28b §4 is unregistered and unused. I checked only that its maximization formula is correct for distinct indices.
- I did not audit the parser and seal gates, or the trimming code, beyond the registrations.

## Questions for the strategist

1. Should the program record the G6 1/45 result as "excluded conditional on E (secondary N28b)" rather than as an exclusion? The primary N28 comparison at k = 6 does not exclude, and the k = 10 margin is 1.7%.
2. The sup norm of a nonzero-momentum glueball operator is below 1. Since a(x) is real with |a(x)| ≤ 1, |L⁻³Σ_x e^(−ip·x)a(x)| ≤ max_θ L⁻³Σ_x |cos(p·x − θ)|, which is about 0.64 for the lowest momentum at L = 12 and equals 1 only for self-conjugate momenta. This would rigorously lower the G allowance by a factor of about 2.4, no more; typical values are irrelevant to a rigorous bound. Is a registered refinement worth it, given that the remaining risk is statistical?
3. Would an explicit calibration study of E on fresh chains (for example, a registered coverage test of the block SE for the decisive G statistics) be worth more than further deterministic refinement?
