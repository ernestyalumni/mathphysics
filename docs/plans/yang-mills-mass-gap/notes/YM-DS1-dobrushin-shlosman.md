# YM-DS1. A finite-box Dobrushin–Shlosman condition for the block variables, and DS1b: upper bounds on κ at G6

Claude Opus 5.5 (tracker name `claude-opus55-ds1`), December 18, 2026. Packets DS1 (primary) and DS1b (secondary), assigned by the acting PI. Branch based on master `176d2e09`. Source: Hexagon 2610.00341v7, cited as `main.tex:line` with the printed theorem numbers. The notes YM-W2, YM-W3, YM-W4, YM-SYN1 and YM-L1 are on local branches that are not yet on master; they are cited by name, and their tips are on the tracker thread. Registrations on this branch: `4d50db0cd` (prototype, before its program), `0522fac66` (addendum A, before its code), `3e0a3524b` (addendum B, before its code).

## Result

*Corrected on December 19, 2026, after a cross-family review: items 2, 5, 6 and 8, the labels, E3, E4, E6 and the DS1b section were changed in place. The changes are listed in the section "Review corrections" before "Not done".*

1. **The condition.** For the SU(2) block variables of the factor-two straight-path map, in the gauge of the source's Lemma 116 (or a period-two forest that contains it), the condition DS_h(𝔅, α, w) asks that, for every free link k and every frozen pattern used by the proofs of YM-W2, the weighted Kantorovich influence of k on the blocks of a periodic family 𝔅 that do not contain k sum to at most α times the number of blocks that do. The metric is chordal on S³ and the blocks are, for example, all translates of a cube of side n (E2).
2. **The implication.** The source's Lemma 668 (`main.tex:49683–49743`), rerun with blocks truncated by the frozen links, turns the condition into the decay lemma (i) of its Lemma 117 with rate λ < log(1/α)/r (Proposition 1; accepted by the review). The proof of Lemma 117(ii) (`main.tex:9227–9245`) uses only (i), applied with the frozen sets P ∪ A and P ∪ B for the two conditional expectations. The listed patterns 𝒫_W2 are not shown to be closed under these additions, so the corrected Corollary 2 assumes the condition for every frozen set (the hereditary form), or for an explicit list that contains both additions. With the last link of each path marked once and for all, the distances of YM-W2 shift by constants (Corollary 3). Under these hypotheses the L² covariance bound follows, and YM-W2's Propositions 1 and 3 and Theorem 2 then give (L) and screening across a collar at that β (E3; **conjectured**, my adaptation, corrected after the review).
3. **Why there is no partner-count ceiling.** For cubes of side n the first-order part of the averaged coefficient is at most (β/4)(18/n − 3/n²) (the source's Lemma 71(i), `main.tex:6323`): 8.25·β/4 at n = 2, against 18·β/4 for single links. What remains is the amplification of the block's response, which no one has computed for SU(2) (E4).
4. **Cost.** For blocks of one to four SU(2) links a certified bound is a paper computation of the size of the source's Theorem 3, with interval constants on one core and no GPU. For cubes (about 60 links in the Lemma 116 gauge, 180 real dimensions, boundary parameters in the hundreds) no known rigorous method encloses the supremum. A GPU proof of the kind in the source's `anc/` folder (rational certificates over a two-torus of phases) is not realistic for cubes (E5).
5. **Z2 prototype** (4D Z2 gauge theory, same β normalization, exact enumeration in floating point, registered first). The plaquette family beats the single-link threshold by ×1.105 (line field), ×1.156 (Lemma 116 gauge) and ×1.128 (YM-W4 forest). With weights from the single-link Perron vector, the forest reaches **β = 0.0830, above the Z2 analog 0.0797 of the class ceiling**. The Lemma 116 gauge stays below (0.0672). In the hereditary form (blocks truncated by frozen links in every way, which the decay lemma needs) the forest still reaches **β = 0.0816 > 0.0797**. So a box condition with blocks as small as one plaquette passes the single-link class ceiling in this model (E6). These thresholds are floating-point values; a rigorous claim needs an interval margin.
6. **Expected SU(2) reach.** This is a heuristic ratio transfer from Z2, calibrated on the line field. The Z2 comparison with the class ceiling is a comparison of coefficient matrices; it is no evidence of a corresponding SU(2) threshold. The weighted plaquette family in the YM-W4 forest lands at about 0.31–0.33, straddling 0.316; in the hereditary form it lands at 0.31–0.32. In the Lemma 116 gauge it lands at about 0.25–0.27. Side-two cubes have first-order limit 0.485 and an unknown amplification; my guess is 0.33–0.45. Only a computation can say (E7).
7. **Registration of the real computation, design only:** `ledger/evidence/YM-DS1/design.md`. Stage A is a certified plaquette family for SU(2) on CPU. Stage B is a GPU estimate for side-two cubes. Not run.
8. **DS1b.** None of the methods examined gives an upper bound on κ at G6 that is a certificate, in the implementations and with the resources considered (feasibility estimates, not impossibility theorems):
   - reflection positivity and chessboard bounds point the wrong way;
   - the variational route needs Z(6×12³) to absolute precision 10⁻² in log Z;
   - the purity-tail route of YM-R411 needs a certified omitted Hilbert–Schmidt mass of about one percent at β = 2.32;
   - direct statistical estimators of κ need 10⁸ to 10¹⁰ configurations.

   A spectral-model estimate (measured glueball and torelon energies with momenta) is feasible in a day on one GPU. It is an estimate, not a bound. A heuristic count (`ds1b-spectral-count-output.txt`) gives κ between 0.008 and 0.12 depending on assumptions, which straddles 1/45. With the torelons counted correctly (the lowest winding state carries transverse momentum only) and the exact log formula, the single-particle model with continuum dispersion gives κ_model = 0.0293 for m₀₊₊/√σ = 3.7 and 0.0239 for 4.0 (the review's independent count, which I reproduced); the range 0.03–0.05 first given here included longitudinal torelon momenta. Against the 0.013 the N22 note quotes from YM-R701, this is a comparison of models, not a physical discrepancy (DS1b section).

No status changes. Nothing here is a proof of (L), of collar screening or of a seed beyond the ranges already recorded.

## Labels

| Statement | Label |
|---|---|
| Lemmas 70, 71, 116, 117, 667, 668, Definition 42, Theorems 2, 3, 43, 45, Remark 18, Remark 695 of the source, at the cited lines | **source-claims** |
| Dobrushin–Shlosman 1985/1987, Weitz 2005, Stroock–Zegarlinski as described in E4 | (from memory, unverified); the source's own description at `main.tex:1713` and `main.tex:30614–30617` is **source-claims** |
| Proposition 1, Corollaries 2 and 3 (E3) | **conjectured** (adaptation of Lemma 668 and Lemma 117(ii)). Read by a Codex reviewer: Proposition 1 accepted; Corollaries 2 and 3 corrected as the review asks (frozen-set closure, marking distances) |
| First-order count 18/n − 3/n² for cube families (E4) | **conjectured** (arithmetic on Lemma 71(i); the bound by the ungauged count is immediate); the count was rederived by the reviewer |
| Prototype thresholds and gains (E6) | **reproduced** in the narrow sense: one program of mine, all registered checks pass (the known value artanh(1/6)/2 of the line field and the partner histograms of YM-W4 are reproduced); floating point, so a rigorous threshold needs an interval margin; the new numbers have no full second implementation |
| SU(2) reach estimates (E7), DS1b spectral count | **heuristic** (not a truth label of the standard; nothing rests on them); the corrected torelon count of the DS1b section was reproduced by me from the review's statement |
| DS1b verdicts | **conjectured** (feasibility estimates for the listed implementations and resources, not impossibility theorems; DS1b section) |

## Evidence

### E1. Setting

- **Block variables.** Coarse link e, straight path π(e) of two fine links; marking l by the second link, as in YM-W4. In the gauge of Lemma 116 (`main.tex:9110–9144`) the conditional law of the marked links of a coarse set S and the off-path links, given the block variables outside S, is the Wilson specification on those links at a configuration whose unmarked path links are the identity (YM-W2, E1; a Codex review posted on the tracker on December 18 accepts it with clarifications).
- **Gauges.** F is a period-two set of links fixed to the identity that contains the first link of every coarse path. G116 is that set alone: 60 free classes of 64 and at most 18 free partners. W4F is the forest of YM-W4, E4: 49 free classes and at most 15 free partners. W4F is usable for the block variables only after Lemma 116 is written for a forest (YM-W4, E6 item 1). G116 needs nothing beyond YM-W2.
- **Metric and normalization.** The chordal metric δ on S³, diameter 2 (`main.tex:2402–2404`). Throughout, β is the conventional coupling β_W; the source's own β is β_W/4. With β = β_W, a plaquette contributes β⟨y, s̄⟩ to the exponent of one of its links (the source's 4β⟨y, s̄⟩, `main.tex:2631–2633`), so a partner that moves by chordal distance η moves the field by at most βη. The largest single-link coefficient is β/4, attained at zero field (Theorem 2, `main.tex:1755–1762`). I checked the first-order value: for the law ∝ exp(⟨y, b⟩) on S³ near b = 0, W1 for the chordal metric per unit change of b is ∫ y₁² dy = 1/4 (the coupling y ↦ reflection in the hyperplane orthogonal to the change, with the test function y₁, is optimal).

### E2. The condition DS_h(𝔅, α, w)

- **Free links and frozen patterns.** 𝒜 = links not in F. A frozen set P ⊂ 𝒜 is held fixed as a boundary condition. The class 𝒫_W2 is the set of frozen sets that occur in the proofs of YM-W2 (Propositions 1 and 3 and, inside them, the proof of Lemma 117(ii), which conditions on the second set):
  - P = (M ∖ l(S)) ∪ X, where M is the set of marked links and S is a coarse box;
  - X is ∅, or the marked links of one coarse layer of S, or all free links outside a fine box.

  Inside one cube such a pattern is fixed by the positions of at most two faces per coordinate, so there are finitely many per cube, polynomially many in n.
- **Specification.** γ_V(dσ_V | Q) ∝ exp((β/2) Σ_{p∩V≠∅} Re tr Q^F_p) ∏ Haar(dσ_i), with the links of F at the identity (the source's form for its line field, `main.tex:4378–4382`).
- **Block family.** 𝔅 is a family of finite sets of positions, invariant under 2Z⁴, of bounded diameter, with weights p_B > 0. The main case C_n is every translate x + [0,n)⁴, x ∈ Z⁴, with block V_x the free links whose base point lies in the cube; every link lies in n⁴ blocks. The plaquette family P consists of the free links of every plaquette, and every link lies in six of them. Single links give back Dobrushin's condition.
- **Coefficient.** For a block B, a frozen set P and a free link k outside B ∖ P:

  C^{w,P}(B,k) = sup W1^{d_w}(γ_{B∖P}(·|Q), γ_{B∖P}(·|Q')) / (w_k δ(Q_k, Q'_k)),

  the supremum over boundary pairs that differ only at k. Here d_w = Σ_{i∈B∖P} w_i δ(σ_i, σ'_i), with a positive weight w per link class.
- **Condition DS_h(𝔅, α, w).** For every P ∈ 𝒫_W2 and every free link k ∉ P:

  Σ_{B∌k} p_B C^{w,P}(B,k) ≤ α Σ_{B∋k} p_B, with α < 1.

  In addition κ_* := sup_{P, j∈P} Σ_B p_B C^{w,P}(B,j) / min_k Σ_{B∋k} p_B must be finite. It always is, since β is finite, and it enters only the constants.
- This generalizes the source's Definition 42 (`main.tex:4403–4406`, translates by 2Z⁴ of one cube, the line field, no frozen patterns, no weights) in three directions: frozen patterns, weights, and a general periodic family. The family of all Z⁴-translates matters: with translates by 2Z⁴ and n = 2 the cubes partition the lattice and the worst class keeps up to twelve outside partners, whereas with all Z⁴-translates every link sees the average 8.25 (E4).

### E3. The implication

**Proposition 1 (conjectured).** Assume DS_h(𝔅, α, w) at β. Let r be the largest distance between the midpoint of a link of a block and the midpoint of a link sharing a plaquette with that block: r ≤ 2n for cubes (`main.tex:4426–4428`), r = 2 for plaquettes (`main.tex:2570–2572`). Fix λ > 0 with θ = α e^{λr} < 1. Let:
- P ∈ 𝒫_W2 (or any frozen set for which the condition is assumed) and V₀ = 𝒜 ∖ P, on a finite torus large enough that the blocks do not wrap, with all radii and distances in the same torus metric;
- U and U' be boundary configurations that differ only at a link j ∉ V₀ (a frozen free link of P, not a gauge-fixed one);
- T ⊂ V₀.

Then the laws of σ_T under γ_{V₀}(·|U) and γ_{V₀}(·|U') are within Kantorovich distance (for d_T)

  (w_max/w_min) · κ_* · e^{λr} · e^{−λ dist(j,T)} · δ(U_j, U'_j) / (1 − θ).

*Proof sketch.* Follow `main.tex:49718–49743`.
1. Put u_i = w_i e^{−λ dist(i,T)}. Take a coupling π* of the two laws that minimizes Σ_{i∈V₀} u_i E δ(σ_i, σ'_i). It exists by weak compactness, as in the source.
2. Both laws are invariant under every block kernel γ_{B∖P}(·|·, U) (respectively U'), by consistency of the specification restricted to V₀. So replacing the pair on B ∖ P by an optimal coupling of the two block laws keeps a coupling.
3. Change the boundary of B ∖ P one link at a time. The new expected d_w-distance on B ∖ P is at most Σ_{k∈V₀∖B} C^{w,P}(B,k) w_k ρ(k) + C^{w,P}(B,j) w_j δ_j, where ρ(k) = E_{π*} δ(σ_k, σ'_k).
4. Minimality, together with max_{i∈B} e^{−λ dist(i,T)} ≤ e^{λr} e^{−λ dist(k,T)} whenever C(B,k) ≠ 0, gives

   Σ_{i∈B∖P} u_i ρ(i) ≤ e^{λr} [Σ_k C^{w,P}(B,k) u_k ρ(k) + C^{w,P}(B,j) u_j δ_j].
5. Multiply by p_B and sum over 𝔅. With R_i = Σ_{B∋i} p_B, the condition turns this into

   Σ_i R_i u_i ρ(i) ≤ θ Σ_k R_k u_k ρ(k) + e^{λr} u_j δ_j Σ_B p_B C(B,j).

   Hence Σ_{i∈T} ρ(i) is at most the stated bound.

The truncation by P is the only change from the source's proof. It enters through the hypothesis, which is required for every P ∈ 𝒫_W2 because the coefficients of truncated blocks are not bounded by those of whole blocks. (Conditioning a link to an atypical value can increase the response of the rest; I know no monotonicity.) ∎

**Corollary 2 (conjectured; corrected).** Assume the condition of Proposition 1 at β both for P ∪ A and for P ∪ B, where A and B carry the two functions. A sufficient hypothesis is DS_h for every frozen subset of the free links (the hereditary form, written DS_h^∀ below; the hereditary maximum of the prototype in E6 is of this form); a weaker one is an explicit list that contains the patterns of YM-W2 and both additional conditioning sets for each correlation test. Then Lemma 117(ii) of the source holds for γ_{V₀}(·|U) with ξ^d/(1−ξ) replaced by

  ε(d) = (w_max/w_min) κ_* e^{λr} e^{−λd} / (1−θ),

with d the midpoint distance, and the trivial bound 1 when ε(d) ≥ 1. *Proof.* The proof at `main.tex:9227–9245` uses (i) only to show that Π_B maps functions of σ_A that are Λ-Lipschitz for d_A to functions of σ_B that are Λ·ε-Lipschitz for d_B, and that Π_A does the same from B to A. It does so by changing one link of B (respectively A) at a time and applying (i) with V = V₀ ∖ B (respectively V₀ ∖ A). Proposition 1 with P ∪ B, and with P ∪ A, in place of P supplies this; the alternating projection needs both. The rest of the proof (self-adjointness of Π_AΠ_BΠ_A, spectral measure, density of Lipschitz functions) uses no property of the specification. ∎

*What was corrected.* The hypothesis first read "with 𝒫_W2 closed under adding the set on which the second function lives (true for the patterns listed)", and the proof named only P ∪ B. Both additions are needed, and closure of the listed rectangular patterns is not established: adding a fine end-layer set or the coarse marks of an inner touched set to a pattern (M ∖ l(S)) ∪ X need not give a pattern of the list, the boxes of YM-W2 are all fine translates with touched sets that can contain path-dependent extra links, and the set B of Lemma 117(ii) is arbitrary. The finite polynomial enumeration of E2 does not by itself establish closure.

**Corollary 3 (conjectured; corrected).** Under the hypothesis of Corollary 2 (for instance DS_h^∀(𝔅, α, w)) at β, in the gauge G116 with blocks of side b = 2 and the last link of every path marked once and for all, YM-W2's Proposition 1, Theorem 2 and Proposition 3 hold at β with:
- ϱ_s ≤ min(1, ε(s − 7/2)) for the end layers of a fine box of s layers;
- ε_c(j) ≤ min(1, ε(j − 1/2)) for a collar of j ≥ 1 fine layers;

and the bound 1 at nonpositive distance. *Why the shift.* YM-W2 chooses the marked link of each path separately for each box and collar, which gives base points s − 1 apart and midpoints at least s − 3/2 apart, and ε(j + 1/2) for the collar; these were the distances first written here. With one fixed marking, a marked link of a path that meets a given fine layer has its base point within distance one of that layer, so the midpoint separation of the two end sets is at least s − 7/2 in the max metric, and that between the inner marks and the exterior off-path links is at least j − 1/2. For j ≥ 1 the last link of every path that touches the inner cube lies in the outer cube, so the reconstruction of the fine exterior in YM-W2 still holds. The shifts are constants; exponential decay and the layer recursion are unchanged. (Repair from the review, checked by me for b = 2.) For the forest W4F the gauge dictionary and its locality (YM-W4, E6) remain open.

Hence (L) and screening across a collar hold at β under this hypothesis, and YM-W2's Lemma-7 consequences for averaged (X) hold at large cubes. No averaged split inequality beyond YM-W2 follows, because (F) and the summed (D) at the new β are not addressed (below). *GAP:* the constants of YM-W2 were not recomputed with ε in place of ξ^d/(1−ξ); since ε decays exponentially, the qualitative conclusions carry over, but the cube sides at which the averaged condition of Theorem 114 holds are not computed.

**What is not implied.** The fibre inequality (F) of Theorem 114 uses the count K' with all marked links frozen and its own proof (Theorem 118). Hypothesis (D) uses Theorem 120. Neither is addressed here. *GAP:* (F) and (D) at the same β.

### E4. Why the single-link ceiling does not apply, and what replaces it

- **The ceiling is a statement about single-link coefficients.** The source's Theorem 2 (`main.tex:1755–1762`) and YM-W4's Proposition 5 (49/155 = 0.3161) give every free pair the coefficient β/4. The source itself says that blocks pass its ceiling: "Blocks of several links, where the influence of a boundary link on a whole block is bounded at once, in the spirit of the Dobrushin–Shlosman criterion, pass it … Larger blocks are the next step" (`main.tex:4168–4173`); its plaquette blocks reach 0.348 (Theorem 3, `main.tex:1772–1783`).
- **The first-order count for cubes.** Take all Z⁴-translates of the cube of side n.
  - The source's Lemma 71(i) (`main.tex:6320–6324`): over the translates that do not contain a link j, the number of partners of j they contain sums to 18n³ − 3n². That is the ungauged count; free partners can only be fewer, for the unweighted metric. With nonconstant weights the count must be weighted by w_e/w_k. (The review rederived the count: per transverse axis six partner displacements, four one-axis shifts with n³ placements each, the zero shift with none, and the diagonal shift with 2n³ − n²; three axes give 18n³ − 3n².) Higher-order response of the block law is not bounded by this combinatorics.
  - The number of translates containing j is n⁴.
  - So the first-order part of the averaged coefficient (linear response at the worst single-link sensitivity β/4, no propagation inside the block) is at most (β/4)(18/n − 3/n²): 8.25·β/4 at n = 2, 4.31·β/4 at n = 4.
  - If the block's response were first order, the condition would hold for β < 0.485 (n = 2) or β < 0.928 (n = 4).
- **The amplification.** Define A(β, n) as the ratio of the true averaged coefficient to that first-order part.
  - The worst-case Dobrushin bound inside the block makes A of order 1/(1 − (β/4)·K_in), which blows up once the internal partner count K_in makes (β/4)·K_in reach one.
  - The true block law has decay inside the block wherever the specification has strong spatial mixing uniformly in the boundary. Fields from the block's own links are not at their worst-case zero value, and the single-link sensitivity there is below 1/4: the vMF Hessian eigenvalues lie in [0.154, 0.25] on |c| ≤ 2.088, `main.tex:2800–2802`.
  - So A may be near or even below one. Nobody has computed it for SU(2).
- **Relation to the theory** (from memory, unverified). Dobrushin and Shlosman (1985) proved uniqueness under such a condition on one finite box. In 1987 they showed that, for finite-range specifications with finite spin space, a finite box satisfying it exists if and only if the specification is completely analytic (strong mixing uniformly in boundaries and subsets). For compact spins and finite range the source states that its cube condition is equivalent to a logarithmic Sobolev inequality uniform in the volume (`main.tex:30614–30617`, citing Stroock–Zegarlinski). The reach of DS_h for cubes is therefore set by strong spatial mixing of the gauge-fixed block-variable specification, uniformly over boundaries and over 𝒫_W2, not by a count.

### E5. What must be computed to certify the condition

- **Reduction (exact).** The block law depends on the boundary only through three kinds of parameter:
  - fields b_i = β·Σ s̄ over the staples s of plaquettes that meet the block in the one link i (β = β_W);
  - two- and three-link couplings for plaquettes that meet the block in two or three links, through the product of their outside links;
  - fixed contributions of plaquettes whose other links are all in F.

  The exponent is linear in each parameter, so the parameters may be extended to their convex hulls (balls). The change of k moves each parameter it touches by at most β·δ(Q_k, Q'_k): the staple moves by an isometric image of the displacement (`main.tex:2907–2910`, there written 4|β| in the source's normalization). Hence

  C(B,k) ≤ β Σ_{parameters touched by k} sup_θ ‖∂_θ μ_θ‖_{W1},

  where ‖∂_θ μ_θ‖_{W1} = sup over 1-Lipschitz f of Cov_θ(f, ∂_θH) is the sensitivity of the block law to one parameter, and the supremum runs over a product of balls.
- **Sizes.**

| family | links per block | real dimension of the integral | boundary parameters | certified method |
|---|---|---|---|---|
| single links | 1 | 3 | 1 field (R⁴) | closed form (the sharp quarter) |
| plaquette blocks | 1–4 | 3–12 | ≤ 4 fields, ≤ 16 real (every other plaquette meets the block in one link) | analytic, as the source's Theorem 3, plus interval constants |
| side-2 cubes, G116 | ≈ 60 | ≈ 180 | several hundred real | none known |
| side-2 cubes, W4F | ≈ 49 | ≈ 147 | several hundred real | none known |

- **Methods and cost.**
  - *Analytic, for blocks of at most four links.* This is the source's route for triples (`main.tex:2628–2928`). Integrate one link in closed form with Z₀(c) = 2I₁(|c|)/|c|; for a four-link block only one link can be integrated this way, since two opposite links are coupled through the plaquette term. Bound the covariances of the remaining one-, two- or three-site law by its tilt and Poincaré lemmas, and close by a two- or three-site Dobrushin argument. The constants are Bessel-ratio enclosures. Cost: a derivation of a few pages per block shape plus seconds of interval arithmetic. No GPU.
  - *Interval quadrature.* Integrals over (S³)^m with rigorous error cost about h^{−3m} cells. At m = 3 and h = 0.05 that is about 5·10¹¹, at the edge of a GPU. The supremum over parameters by branch and bound is feasible to about ten dimensions. Beyond m = 3 this route is out of reach.
  - *Cubes.* A coupling bounds W1 at one boundary configuration from above in expectation (Monte Carlo), which is not a certificate. The supremum over hundreds of dimensions cannot be enclosed. I know no method.
- **Is a GPU computer-assisted proof realistic?**
  - The source's certificates (`anc/cert4d_h14.42.json`, `anc/certificate_c537_5000.json`, described in Remark 695, `main.tex:51327–51347`) are integer and rational matrices. Each certifies positive definiteness of a 6×6 matrix family over a two-torus of phases: finite statements checked in exact arithmetic and by interval arithmetic on a two-dimensional grid.
  - A certificate of DS_h for cubes would need a supremum over hundreds of continuous parameters of a quantity that is itself a 150- to 180-dimensional integral. I see no reduction that brings it to that form.
  - Verdict: not realistic for cubes. For plaquette blocks it is realistic, and it does not need a GPU.

### E6. The Z2 prototype

- **Model.** 4D Z2 gauge theory with weight exp(β Σ_p σ_p), the SU(2) weight restricted to the center, same β. Gauges LF (a line field of the source, found by exhaustive search and checked to have one fixed link per plaquette and straight lines), G116 and W4F. Discrete metric, Hamming on blocks. W1 by min-cost flow on the hypercube, with a dual certificate checked on every call (largest gap 2.3·10⁻¹⁵). The supremum over boundaries is taken over a superset (every plaquette sign with a free outside link is free), which is conservative.
- **Families.** Single links (Dobrushin, column form, and the Perron root of the class matrix); plaquette blocks, with all 6 blocks of each link counted, unweighted (registered run), weighted by the left Perron vector of the single-link matrix (addendum A), and weighted and hereditary (addendum B): for each block, the maximum over every nonempty subset of its free links, the others frozen, with the sign of the internal plaquette free when a link of it is frozen. Taking the maximum block by block is sufficient for every frozen pattern at once.
- **Results** (`prototype-output.txt`, 16 s; `prototype-addendum-weighted-output.txt`, 319 s; `prototype-addendum-hereditary-output.txt`, 131 s):

| gauge | K | β₁ (max column sum) | β_ρ (Perron) | β_P plaquette | β_Pw weighted plaquette | β_Pw/β_ρ | against 0.0797 |
|---|---|---|---|---|---|---|---|
| LF | 12 | 0.084118 | 0.084118 | 0.092978 | 0.092978 | 1.105 | (not in the class) |
| G116 | 18 | 0.055786 | 0.058642 | 0.064485 | 0.067246 | 1.147 | below |
| W4F | 15 | 0.067066 | 0.074517 | 0.075626 | **0.082995** | 1.114 | **passes** |

- **Hereditary form (addendum B).**
  - W4F, weighted: ratio 0.974921 at the ceiling 0.0797005 (whole blocks only: 0.957622, as in addendum A, check B1) and 1.018366 at 0.0829946. Threshold **β_Ph = 0.081607, passes**.
  - Over the 2604 (block, k) pairs the maximizing truncation keeps the whole block in 423 cases, freezes one link in 1368 and two in 813.
  - LF, unweighted: ratio 1.012845 at its whole-block threshold 0.0929782, with maximizers whole triples (2112) or pairs (384), never single links.
  - Truncation costs about 1.7 percent in the threshold of the forest. It does not remove the passage of the ceiling.

- **What the numbers show.**
  - At β → 0 the plaquette ratio tends to the first-order count (10.000 in LF, 12.500 in W4F, against 12 and 15 for single links). The registered check C5 passed.
  - The gain over that count comes with an amplification: at β_P in W4F the effective count is 13.3 against the first-order 12.5.
  - The unweighted plaquette family gains only 1.5 percent over the weighted single link in W4F. Weights and blocks together gain 11.4 percent and pass the ceiling.
  - Z2 class ceiling: (620/49)·tanh(2β)/2 = 1, β = 0.0797005, the analog of the source's Theorem 2 with YM-W4's mean count.
- **Checks.** C1 (the partner histograms of YM-W4 E4, exactly), C2, C3 (product measures to 9·10⁻¹⁶, 20000 random pairs with dual gap below 3·10⁻¹⁵), C4, C5 and A1 (LF weights constant, β_Pw = β_P to 10⁻⁷) all pass. The registered mode reruns identically apart from the timing line.
- **Predictions.** Registered: P1 held in its formula, artanh(1/6)/2; the decimal I wrote, 0.084083, was a slip for 0.084118. P2 to P8 held. Addendum A: A-P1 **failed** (I predicted the forest stays below the ceiling, β_Pw ∈ [0.076, 0.080]; it is 0.0830). A-P2 to A-P4 held. Addendum B: B-P1 held (0.9749 against my best guess 0.975), B-P3 held (1.0128), B-P4 held (0.08161 ∈ [0.0790, 0.0830]), B-P5 held. B-P2 ("the maximizers are pairs, not single links") is **not decided** by the output as written: it records the number of frozen links, not the size of the subset. In LF it held; in W4F the sizes were not separated.
- **Departure.** The first registered run stopped in the W1 solver on a rounding residue (G116, a source excess just above the tolerance 10⁻¹⁵ with no sink left). Its output is kept as `prototype-output-run1-solver-stop.txt`. The tolerance was raised to 10⁻¹³ with a test that the residue is below 10⁻¹¹; the dual check guards every value. LF values are identical in both runs.
- **Limits.** Z2 only. Floating point, not intervals: a rigorous threshold needs an interval margin. The superset of boundary data treats the outside signs of each plaquette independently, a conservative enlargement (the review checks that it reproduces the coefficient tanh(2β)/2 of the class ceiling). No cube blocks: a side-two cube has 49 to 60 free links, 2^49 states and more. A later exact rational check of one point is on the review branch (tip `ec8c7217`): at e^{2β} = 47/40, β ≈ 0.08063, where the single-link class-ceiling ratio exceeds one, it bounds the hereditary weighted plaquette ratio in W4F above by 59232565708/60000000000 < 1. It awaits its own independent review and is not used here.

### E7. Expected reach in SU(2) (heuristic)

- **Ratio transfer for the weighted plaquette family.**
  - YM-W4's weighted single-link value in W4F is 4/13.5189 = 0.2959.
  - Times the Z2 gain 1.1138 this gives 0.330.
  - Calibration on the line field: the Z2 gain 1.105 against SU(2) gains of 1.044 (the source's certified bound, 0.348), 1.071 (its floating-point bound, 0.357, Remark 18) and 1.100 (the limit of that bound form, 0.3667, Remark 18, `main.tex:2930–2945`). The discount factors are 0.945, 0.969 and 0.995.
  - Estimate for W4F: 0.31 to 0.33, straddling 0.3161. With the hereditary Z2 gain 0.081607/0.074517 = 1.0951 in place of 1.1138, which is the form the decay lemma needs: 0.324 before the discount, and 0.306, 0.314 or 0.322 after it.
  - For G116, the Z2 Perron root at β_ρ gives an effective count of 17.13, so the weighted single-link value is about 4/17.13 = 0.234, and the weighted plaquette family is 0.25 to 0.27.
- **Side-two cubes.** The first-order limit is 0.485 (E4). With an amplification between 1 and 1.5 the range is 0.33 to 0.45. This is a guess, which Stage B of the design would test.
- **What it would take to pass 0.3161 with a certificate.** Most plausibly the weighted plaquette family in W4F (Stage A) together with Lemma 116 for a forest. Next, blocks of two adjacent plaquettes, at the edge of the analytic method.

### E8. Reproduction

From `Rust/exact-transfer`:
- `nice -n 19 cargo run -q --offline --release --example ym_ds1_z2_prototype` writes `ledger/evidence/YM-DS1/prototype-output.txt`.
- Add `-- weighted` for addendum A and `-- hereditary` for addendum B.
- `--example ym_ds1b_spectral_count` gives the DS1b heuristic.

All are standard library only and run on one core.

## DS1b. Feasibility of an upper-bound certificate on κ at G6

**Setting.** On the periodic boxes B = 6×12³ and D = 12⁴ at β = 2.3235:

  κ = 2 log Z(B) − log Z(D) = −log Tr ρ₆², ρ₆ = T⁶/Tr T⁶.

So κ is the Rényi-2 entropy of the thermal state ρ₆ of the transfer matrix on the 12³ slice; the partition function includes every electric flux sector. With the ground state normalized to one and g(t) = Σ_{i≥1} e^{−tE_i}, κ ≈ 2g(6) to first order.
- *An exact remark.* Rényi-2 ≤ von Neumann gives κ ≤ S(ρ₆) = ∫₆^∞ s Var_s(H) ds, because the ground state is unique on the finite box. This shows that κ is a thermal entropy; it does not give a practical bound.
- The registered N22 measurement bounds κ only from below. The figure 0.0019 = −log 0.99809 first quoted here as "κ ≥ 0.0019 under its statistical model" is the transformed central value of the witness, not a lower endpoint; a lower bound from a registered upper confidence limit for E W is smaller (see the Codex review of N22c, N25 and N26).

| method | what it would yield | cost | verdict |
|---|---|---|---|
| Reflection positivity, chessboard estimates | Tr T¹² ≤ (Tr T⁶)², that is κ ≥ 0. Chessboard estimates bound products of local expectations, and partition functions by reflected ones, from above: the wrong direction for an upper bound on κ | none | **infeasible** (wrong direction) |
| Variational: Tr T¹² ≥ Σ_i ⟨ψ_i, T¹² ψ_i⟩ together with an upper bound on Tr T⁶ | Needs certified matrix elements of T on the 5184-link slice, and an upper bound on log Z(B) (of order 10⁴) to absolute precision about 10⁻². Gibbs–Bogoliubov gives lower bounds on log Z only | — | **infeasible** |
| Purity tail (YM-R411, eq. (3)) | κ ≤ d if the relative omitted Hilbert–Schmidt mass of a retained block of T³ is at most √(p_B e^d) − 1 (at most 0.0112 at d = 1/45; about 0.006 if κ ≈ 0.013). Needs a certified bound on all excited states of the 12³ slice at β = 2.32, a quantitative finite-box gap; the rigorous Wilson bounds of the program stop at β ≤ 0.642 (YM-R428c D2) | — | **infeasible** at β = 2.32 |
| Thermodynamic integration in β | κ = ∫₀^β N_p(D)(⟨p⟩_B − ⟨p⟩_D) dβ'. Estimate only. The per-configuration noise of the box actions is about 175, against a target error of 0.004: about 10¹⁰ configurations | about 10⁸ s per GPU at 1.8·10⁷ link updates per second | **infeasible**; estimate only in principle |
| Interpolating the gluing (D cut against B⊗B cut) | Estimate only. The integrand runs from about −1.5·10⁴ to +1.5·10⁴ and integrates to −κ ≈ −10⁻² | relative precision 10⁻⁷ | **infeasible** |
| Increments of the gluing, snake algorithm, Jarzynski switching | Estimate only. The intermediate gluings carry interfaces of area of order 12³ and cost O(10²) in log Z; with 1728 increments each must be known to about 10⁻⁴ | more than 10⁸ samples per increment | **infeasible in a day**; a research project |
| Spectral-model estimate | κ̂ = 2 log(1 + ĝ(6)) − log(1 + ĝ(12)) from measured energies E(p) of the 0++, 2++, 0−+ glueballs and the three torelons with momenta, plus a model for unmeasured states. An estimate with a model error, **not an upper bound**: a small κ cannot be certified from truncated or modeled states without an upper tail estimate | a few GPU-hours on one RTX device | **feasible in a day; estimate only** |

The verdicts in this table are estimates for the listed implementations and resources, not impossibility theorems for every upper-bound method. For the purity-tail row, a known lower bound on individual excitation energies would also need multiplicities or a summable envelope to bound the omitted mass; the largest permitted relative mass at d = 1/45 is e^{1/90} − 1 ≈ 0.0112.

**Heuristic count** (`ds1b-spectral-count-output.txt`; inputs are assumptions):
- Inputs: a√σ = 2.05/6; m₀₊₊/√σ = 3.7 or 4.0, m₂₊₊/√σ = 5.5 (five states), m₀₋₊/√σ = 6.0 (glueball ratios from memory, unverified); torelon energy σL − π/(3L) = 1.314.
- Results:
  - 0++ alone with continuum dispersion: κ = 0.0136 (3.7) or 0.0081 (4.0), the size of the YM-R701 value quoted in the N22 note. I did not read YM-R701.
  - With the free-lattice dispersion the momentum towers are cheaper and κ doubles.
  - With the three torelons (part of the periodic partition function) κ = 0.043–0.049 (continuum) or 0.105–0.116 (lattice).
- My count gives torelons momentum along their own winding direction, which in the string picture needs excitation. Removing that factor (about 2.2) leaves about 0.03 with continuum dispersion.
- **Corrected count (review).** A straight winding torelon is invariant under translation along its loop, and for SU(2) the two orientations carry the same center charge, so the lowest winding band has three single-flux sectors and one state per transverse momentum, 3 × 12² states; the longitudinal tower is an excitation and is not part of that band. With E_T = 12(a√σ)² − π/36 = 1.31356687, continuum dispersion, the glueball masses above, 1728 momenta per scalar level and five states per momentum for the 2++, the exact log formula gives κ_model = 0.02928131 (m₀₊₊/√σ = 3.7; g(6) = 0.01474949) and 0.02388713 (4.0; g(6) = 0.01201594). Counting the lowest winding state with all three momentum axes gives 0.04795 and 0.04261, the source of the range 0.043–0.049 above. The numbers printed by `ds1b-spectral-count-output.txt` are the leading approximation 2g(6). I reproduced both corrected values from the review's statement of the model (an awk sum over the same states; arithmetic only).
- So the heuristic range contains 1/45 = 0.0222; the corrected torelon count, 0.024–0.029, lies just above it, conditional on the assumed masses, dispersion and state content. No transfer-spectrum bound follows, and the comparison with the 0.013 of YM-R701 is a comparison of models, not a physical discrepancy. A measured spectrum would decide on which side G6 lies. This is why the spectral-model estimate is worth registering, even though it certifies nothing.

**Sketch of its registration (design only, not run):**
- **Box.** 12³ × 24 at β = 2.3235, with 12³ × 32 as a check of the time extent.
- **Operators.**
  - Smeared spatial Wilson loops in the cubic irreps A1++, E++, T2++, A1−+ at momenta |n|² ≤ 3.
  - Smeared spatial Polyakov loops in each direction at transverse momenta |n_⊥|² ≤ 2 and zero longitudinal momentum.
- **Fits.** Generalized eigenvalue problem; energies from plateaus with registered window rules.
- **Estimate.** κ̂ from the measured states with E ≤ 2.5, plus two models for the rest (continuum and lattice dispersion above the measured momenta); the interval is the union of fit errors and both models.
- **Classification.** ABOVE_1/45 if the interval lies above 1/45; BELOW_1/45 if it lies below; INCONCLUSIVE otherwise. BELOW_1/45 would not certify a seed.
- **Consistency gate.** κ̂ ≥ 0.0019 (N22). (As corrected above, 0.0019 is the transformed central value of the N22 witness, not a lower endpoint.)
- **Prediction.** κ̂ in [0.02, 0.06], ABOVE_1/45.
- **Second reducer.** Another model family refits the stored correlators blind.

## Review corrections (December 19, 2026; Codex review `notes/YM-DS1r-hereditary-and-spectral-review.md`, branch `ym/YM-DS1r-codex-truncated-review`, review commit `edbb5727`, branch tip `ec8c7217` with a later supplement)

Applied under packet R-COR (tracker name `claude-opus55-rcor`) after checking each point; none was rejected. The review accepts Proposition 1 (the weighted truncated minimizer argument, with a measurable kernel of optimal couplings or approximate minimizers), verifies the first-order count 18/n − 3/n², and checks the Z2 normalization of the class ceiling and of the line-field value artanh(1/6)/2.

1. **Frozen-set closure** (Result 2, Corollary 2). Lemma 117(ii) needs the decay lemma for both P ∪ A and P ∪ B; the proof first named only P ∪ B. "𝒫_W2 closed under adding the set on which the second function lives (true for the patterns listed)" is withdrawn: closure of the rectangular patterns is not established for a general B or for the fine-offset touched sets of YM-W2. Corollary 2 now assumes the condition for every frozen set (DS_h^∀), or for an explicit list containing both additions. I checked that the alternating projection uses both maps.
2. **Marking distances** (Corollary 3). With one fixed last-link marking in G116 (b = 2) the end-layer and collar distances become s − 7/2 and j − 1/2 (j ≥ 1) in place of s − 3/2 and j + 1/2; the review's repair, whose distance arithmetic I checked. The forest W4F still needs its gauge dictionary and locality. No averaged split improvement beyond YM-W2 follows without (F) and the summed (D).
3. **Floating-point thresholds** (Result 5, Labels, E6). The Z2 thresholds need an interval margin for a rigorous claim, and the Z2 ceiling comparison is no evidence of an SU(2) threshold. The later exact one-point check on the review branch is mentioned in E6 and not used.
4. **DS1b feasibility** (Result 8, Labels, DS1b table). The verdicts are feasibility estimates for the listed implementations and resources, not impossibility theorems; the spectral model is an estimate only.
5. **Torelon count** (Result 8, DS1b heuristic count). The lowest winding torelon band has transverse momenta only (3 × 12² states). The review's exact-log single-particle model gives κ_model = 0.02928131 (m₀₊₊/√σ = 3.7) and 0.02388713 (4.0); I reproduced both. "Including the torelons gives 0.03–0.05 even after correcting their momentum count" is replaced, and the printed values are identified as the leading approximation 2g(6) with all three axes.
6. **The N22 figure** (DS1b setting, registration sketch). κ ≥ 0.0019 was the transformed central value of the witness, not a lower endpoint.

## Not done / not checked

- Proposition 1 and Corollaries 2 and 3 were read by a Codex reviewer (above); they are sketches adapted from the source, and measurability and existence are as in the source (the review supplies the measurable selection). The full prototype transport solves have no independent reimplementation; the review's exact check covers one point.
- The class 𝒫_W2 was not enumerated per cube, and the constants of YM-W2 were not recomputed with ε (E3 GAP).
- Lemma 116 for a forest and the locality of the dictionary (YM-W4, E6 items 1 and 2) are needed before any W4F result is used for the block variables. Not addressed.
- (F) and (D) of Theorem 114 at the same β: not addressed.
- The prototype is Z2, in floating point, over a superset of boundary conditions. Cube blocks were not computed in any model.
- No SU(2) coefficient of a block was computed, certified or estimated. The SU(2) reach figures are heuristics.
- Dobrushin–Shlosman 1985/1987, Weitz 2005 and Stroock–Zegarlinski were not opened.
- DS1b: YM-R701 was not read. The glueball ratios in the heuristic are from memory. The variance figures for the statistical estimators are order-of-magnitude estimates, not measurements.

## Questions for the PI

1. Stage A (the certified weighted plaquette family for SU(2)) can pass 0.3161 only in the forest, so it is worth doing only together with Lemma 116 for a forest (YM-W4 E6). Should those two be one packet?
2. Stage B needs a batched GPU kernel for many small blocks, which does not exist. Is a non-rigorous estimate of the cube amplification worth that kernel?
3. DS1b: the heuristic range for κ at G6 contains 1/45, and the torelons, which are part of the periodic partition function, push it above. Should the spectral-model estimate be registered before any further seed probe at G6 or G8?

## Resume here

- **Done.** The condition, the implication with its gaps, the cost analysis, the Z2 prototype with addendum, the design registration (not run) and the DS1b feasibility table with a heuristic count.
- **Next concrete steps, in order.**
  1. Done by the Codex review (December 19): Proposition 1 accepted; the closure of 𝒫_W2 was not established, and Corollaries 2 and 3 now assume the hereditary condition DS_h^∀ and the shifted distances (see "Review corrections"). Remaining: an independent review of the exact one-point Z2 check on the review branch.
  2. The certified bound for SU(2) plaquette blocks of one, two and four free links in the W4F field domains (Stage A), starting from the source's Lemmas "tilt", "onesite" and "blockK" (`main.tex:2660–2788`).
  3. In parallel, the Z2 cube amplification by Monte Carlo, as a pilot of Stage B. It is cheap, and exact plaquette values exist to calibrate it.
- **Why that order.** Step 2 is the only route to a certificate past 0.3161 that I can see. Step 3 says whether cubes are worth the much harder certification problem.
