# YM-R68b review: field-independent factors in the cover block (cross-family, Claude Opus 5.5)

Request R-12. Reviewer session `claude-opus55-r68b-review`. Author: Codex. This note reviews the main revision (part A) and the two follow-up commits (part B) separately.

## Result

1. **Part A verdict: `changes` (minor; no mathematical error found).** The numbered changes are A-3, A-4, A-6 and A-7 below. Every numerical claim of part A was recomputed and agrees exactly. The stack and formula (4) were recomputed by a program whose method differs from the author's. The 2×2 purity 257/289 and the tag moments 1/8, 0 and 1/64 were checked by hand.
2. On a pulled-back fine input, the pinned November kernel at any two lifts of a coarse site sees the *same* expanded configuration. It therefore has the same tag law and the same tag-to-frame map at both lifts, and the tags at the two lifts are independent. The equalities of expansion, frames, connectors, predictions and site-tag masses at a lift and at its projection are proved in Lean against the compiled November objects (**kernel-checked**: `R68bReview.expand_lift`, `frames_lift`, `connector_lift`, `prediction_lift`, `frameMass_lift`). On the minimizing branch the frame ignores the tag, and both lifts receive the identical selected frame. On the fallback branch they receive independent frames. (**source-claims** for this branch description; A-1.)
3. The selected minimizing frame is a function of the score function alone, and the selected bond element of the bond cost alone, with no uniqueness hypothesis (**kernel-checked**: `R68bReview.selected_congr`, `best_congr`). The score reads only links of the patch box of radius (J+3)L. Agreement on that box therefore fixes the selected frame without `frame_unique` (**source-claims**: route-in-box argument by hand; A-2). The footprint hypothesis of the collar estimate (3) needs the base coarse side to exceed 2J+6 ≥ 14 plus the extent of H (A-3).
4. The decoupled four-dimensional Z₂ stack was integrated independently, by GF(2) kernels of the raw four-dimensional incidence. This gives 144 planes on each box, of which 128 are discarded and 16 retained. The plane masses are 257/256 and 65537/65536, and the purity is (65537/66049)^144. The bound κ ≥ 73728/66049 holds, with κ = 1.120611190848, and the scalar carries exactly 128/144 = 8/9 of κ in the stated representation. (**verified**: author's numbers, second family, `stack_check.rs`.)
5. The closed-torus formula Z_A = Σ_ρ a_ρ^A (dimension exponent F−E+V = 0) holds exactly on every torus shape of area ≤ 8 for Q₈ and ≤ 9 for S₃. This includes 1×A tori, so the note's restriction to grids with distinct adjacent faces is unnecessary. Exponents ±1 and ±2 are excluded. The SU(2) statement itself has a paper derivation only. (**reproduced** on finite groups; SU(2) case **conjectured** under the program standard.)
6. For SU(2) on the pair B=(6,12,12,12), D=(12,12,12,12), the decoupled-stack cost crosses 1/45 at β ≈ 11.891. The note's sufficient condition (a_{1/2}/a_0)^72 > 1/2 needs β > 156.31. At β ∈ [2,3] the stack cost is below 10⁻¹⁵. "Sufficiently large coupling" in the note means large β. (**reproduced**, floating point by two methods, not interval-certified.)
7. **Part B verdict: `accept`.** My own enumeration uses a different search, different counting and a different plane solver. It finds the author's support census on all four of the author's boxes, and only tubes on the additional box (5,6,2,3). It reproduces the quartic coefficient 45.9072309530. The positive sign is a pure wrapping effect: it comes from the complement filling. The active-side hypothesis is not needed for the value at degree four, but the transverse hypotheses are (B-3). (**verified** for the multiplicities and the coefficient; the analytic classification stays **conjectured**.)
8. Replay: the author's `block_cover_check.py` and `transverse.rs` reproduce their committed outputs byte for byte. (**reproduced**.)

## Labels

| Statement | Label |
| --- | --- |
| Result 1, 7 (verdicts) | review verdicts, not truth claims; their supporting statements carry the labels in the rows below |
| Result 2, 3: lift equalities and choice congruence | kernel-checked (seven named declarations in `LiftKernel.lean`, axioms propext, Classical.choice, Quot.sound only) |
| Result 2, 3: branch description, footprint of the score, quantitative footprint condition | source-claims (definitions read at the pinned lines below) |
| Result 4 (stack numbers, 8/9 split) | verified (independent exact recomputation by a second model family) |
| Result 5 (torus formula, finite groups) | reproduced; the SU(2) formula itself remains conjectured |
| Result 6 (SU(2) thresholds) | reproduced (floating point, two methods agreeing to 3×10⁻¹³ in the coefficient ratios) |
| Result 7 (part B census and coefficient) | verified; the paper classification remains conjectured |
| Result 8 (replay) | reproduced |

## Evidence

### Pins

- Pinned November source: `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`, checked at HEAD with a clean tree.
- Part A: commit `a416047d27334700f61fe33bd8820a4571cd861c`, which is the base of this review branch. Blobs: `notes/YM-R68b-one-block-cover.md` `ec66dc6580be`, `ledger/evidence/YM-R68b/block_cover_check.py` `c02bf7a0b706`, `control.txt` `22f3fb0eabc0`.
- Part B consists of the author-branch commits `27aa9623525087732d8d5eea56b46baa37ea79a0` (enumeration) and `480c11d5cecc15423e80d4859d23a322fdf4e6c8` (attribution). They are not ancestors of this branch: whoever gathers the branches must replace these hashes. Blob identifiers survive a rebase: `transverse.rs` `72b10f72681e` (identical at both commits), `transverse-control.txt` `7fa4106929ac`, `notes/YM-R68b-transverse-coefficient.md` `ad06572ab8ed` at 480c11d (`7cee27c6c3e1` at 27aa962), `notes/YM-R68b-one-block-cover.md` `b232467bb76b` at 480c11d. The author-branch tip was 480c11d when this review began.

### Replay of the author's evidence

From the plan directory at a416047: `python3 -I ledger/evidence/YM-R68b/block_cover_check.py` (0.3 s) reproduces `control.txt` exactly (`diff` empty). The 480c11d copy of `transverse.rs` was compiled with `rustc --edition=2021 -C opt-level=2` (rustc 1.97.1), and its output equals `transverse-control.txt` exactly.

### Commands for this review's checks

The checks use the Rust standard library only and were run on desktop CPU. From the plan directory:

```sh
build=$(mktemp -d)
for p in stack_check torus_characters su2_plane transverse_check; do
  rustc --edition=2021 -C opt-level=3 ledger/evidence/YM-R68b-claude-review/$p.rs -o "$build/$p"
  "$build/$p" > "$build/$p.txt"
  diff "$build/$p.txt" ledger/evidence/YM-R68b-claude-review/$p.txt
done
```

Running times were 0.8 s, 60 s, 0.5 s and 0.14 s. Each program asserts its own checks and stops on the first failure.

The Lean check runs offline in `ym-lean:4.32.0`. It takes two arguments: the compiled Mathlib package directory, and a verified November replay whose `lib/` holds `YM/RG/Block.olean`:

```sh
bash ledger/evidence/YM-R68b-claude-review/check.sh <packages> <november-replay>
```

It compiles `LiftKernel.lean` with `-DwarningAsError=true` and requires every printed axiom list to lie within propext, Classical.choice and Quot.sound. The output is in `LiftKernel-check.txt`; the run took 6 s. The file defines the following:
- coordinate reduction `reduce : Site m →+ Site n` for n ∣ m;
- `pullback`, which composes a configuration with `reduce`;
- `coverStep`, the same patch and kernel on the larger torus.

It proves:
- `expand_lift`: expandAt at the embedded lift of x equals expandAt at the embedded projection, for the pulled-back field;
- `frames_lift`, `connector_lift`, `prediction_lift` and `frameMass_lift`: the same equality for these quantities whenever the tags at a lift agree with those at its projection;
- `selected_congr` and `best_congr`: equal score functions give equal `Patch.selected`, and equal bond costs give equal `Patch.best`, with no use of `Branches`.

### A-1. What the November kernel does on two lifts of a fixed input

Source locations opened in this session, all at the pin above:
- `lean/YM/Lattice/Site.lean:17–21,35–38,51` (cubic `Site n = Four (ZMod n)`, `wrap`, `lift`);
- `lean/YM/Lattice/Subdivision.lean:18–25,51–60` (`Ratio`, `embed x = wrap f (L • lift x)`, `embed_wrap`);
- `lean/YM/Lattice/Path.lean:103–105,222–223` (`travel`, `expandAt b U e = U (wrap n e.1 + b, e.2)`);
- `lean/YM/Lattice/Box.lean:13,36–44` (`box`, axis routes);
- `lean/YM/RG/Patch.lean:23–28,44–47,96–179`;
- `lean/YM/RG/Measurable.lean:127–144`;
- `lean/YM/RG/Block.lean:17–74,118–131,141–150,192–203`;
- `lean/YM/RG/Push.lean:37–43`;
- `lean/YM/Wilson/Law.lean:24–25,55,74,87`;
- `lean/YM/Lattice/Scale.lean:60,71–72`;
- `lean/YM/RG/History.lean:79–82,88–109,111–120,156–170,214–240`.

Let ρ reduce coordinates from period 2n to n; it is additive and ρ∘wrap₂ₙ = wrapₙ. For U_D = U_B∘ρ, the definition of `expandAt` gives expandAt_{2f}(b)(U_D) = expandAt_f(ρb)(U_B) as functions on ℤ⁴-links. By `embed_wrap`, ρ_f(embed_D x) = embed_B(ρ_c x). Every per-site quantity in `StepData` reads the fine field only through `expandAt (ratio.embed x) U`: `frames` and `likelihood` at Block.lean:31–32 and 44–46, and `connector` at 34–37. At two lifts x′, x″ of x these quantities are therefore the same functions of the tag. The joint tag law (Block.lean:44–46) is a product over sites of `frameMass`, times a product over edges of `predictorMass` given the endpoint tags. Hence:

- **Minimizing branch** (`usesMin`, Patch.lean:103–104,144,149). `frameMass` is uniform and `frame = selected U` regardless of the tag. Both lifts receive the identical frame, deterministically.
- **Fallback branch.** The frame is the axial frame of the tag (Patch.lean:149). The tags at x′ and x″ are independent with the same law. The frames are independent copies, not equal.
- **Bond tags** (Patch.lean:165–173). On `usesBest` the mass is uniform and `predict = best Y` ignores the tag. Otherwise the prediction is `Y r` with r drawn from the convolution weight.
- **Output.** `noise` is a product over coarse edges (Block.lean:63–64). Given the tags, outputs at distinct edges are independent.

The note's derivation of (1) and (2) is correct. The omitted noise integrals are one by right invariance (Block.lean:141–150). The omitted bond tags sum to one by `predictorMass_sum`, with no hypothesis (Measurable.lean:138–144). The remaining site tags sum to one by `frameMass_sum`, which needs `Branches.axial_exists` (Measurable.lean:127–136).

**Sharpening.** Suppose every patch at S(H) lies on the minimizing branch and every connector of H lies on the `usesBest` branch. Then all tags are inert, and the conditional output on H is a product over edges of h-noise around a deterministic prediction. At a pullback, the predictions at all lifts of an edge coincide. In that event (2) holds for *every* H, including winding edge sets, after any consistent indexing of the edge fibers. The zero-displacement hypothesis is needed only because a fallback-branch tag is random and is shared by all edges at its site. The note's three-edge tag control exhibits exactly this effect. Inert tags are also the reason the note gives for (2) holding on winding sets in its Z₂ block.

### A-2. Minimizer footprint and the choice function

`selected U = (min_exists U).choose` (Patch.lean:118–123). Its predicate `minimizing U` (Patch.lean:115–116) depends on U only through `score U` (Patch.lean:108–109). The score is built from `via` along `route x y l` between patch points (Patch.lean:99–100; Box.lean:36–44). An axis route between two points of `box r` stays in `box r`, since each coordinate moves monotonically between its endpoint values. The footprint of `selected`, `usesMin`, `eligible` (via `axialCost` and `facesum`) and the axial frames is therefore contained in the links of the patch box of radius (J+3)L about `embed x` (Patch.lean:44–47,96–149).

If U and U′ agree there, then `minimizing U = minimizing U′` by function and propositional extensionality. Proof irrelevance then makes `Classical.choose` return the same frame. This step is kernel-checked as `R68bReview.selected_congr`; the patch-box footprint of `score` is the by-hand part. `Branches.frame_unique` is therefore sufficient for the note's claim in (3) but not needed. The same applies to `best` (Patch.lean:153–163). The connector of an edge reads the two endpoint patches and one straight path of length L. That path lies in the union of the two boxes, so the footprint C named in (3) is correct.

### A-3. The footprint hypothesis of (3), quantified (change requested)

One patch is the fine box of side (2J+6)L+1 (Patch.lean:44–47). Since J ≥ 4 and L ≥ 3 (Patch.lean:26–27), this is at least 43 fine sites, or more than 2J+6 ≥ 14 coarse spacings. The hypothesis "the d copies of this entire footprint are disjoint and project isomorphically" therefore needs, in each direction, a coarse base side greater than 2J+6 plus the coarse extent of H. On the cubic calendar this is guaranteed with a wide margin by `Fits.fitsPatch`, namely 100·(radius+1) ≤ fine side (History.lean:101), together with `Fits.sizeT` (History.lean:100). The note does not cite these lines; it should. For the rectangular extension the same inequality is needed on the short side. As stated, (3) is unavailable at any step whose short coarse side is at most 2J+6. Whether such steps occur depends on a rectangular schedule, which the pinned source does not define. Requested change: state the inequality and cite `fitsPatch`. Statement (2) needs no such hypothesis, because it compares expansions on ℤ⁴ and wrapping is harmless there.

### A-4. Independent integration of the four-dimensional stack

Method (`ledger/evidence/YM-R68b-claude-review/stack_check.rs`, standard library only). Every Z₂ Haar integral is a character integral, E[∏_{l∈C}U_l] = [C=0]. Expanding ∏_p(1+aU_p)∏_e(1+ηV_eX_e) over pairs (S, T), with S a set of fine (0,1) faces and T a set of coarse edges, leaves exactly the pairs with ∂S + ι(T) = 0 over the fine links. Here ι maps a coarse edge to its straight fine path. The program builds the raw incidence on the whole box and splits it into connected components by union-find. In each component it computes the GF(2) kernel by column elimination and checks every basis vector against the raw incidence. It then enumerates the kernel completely. No plane decomposition is put in by hand.

```
box fine [6, 12, 12, 12] coarse [2, 4, 4, 4]
  fine faces-only components (faces, kernel dim) -> count: {(72, 1): 144}
  components (faces, coarse edges) -> count: {(0, 1): 256, (72, 0): 128, (72, 16): 16}
  retained plane F(V) at pattern 0: kernel sum = formula (4) = 760833/524288
  retained plane F(V) at pattern 1: kernel sum = formula (4) = 601263/524288
  retained plane F(V) at pattern 2: kernel sum = formula (4) = 461457/524288
box fine [12, 12, 12, 12] coarse [4, 4, 4, 4]
  fine faces-only components (faces, kernel dim) -> count: {(144, 1): 144}
  components (faces, coarse edges) -> count: {(0, 1): 512, (144, 0): 128, (144, 32): 16}
  retained plane F(V) at pattern 0: kernel sum = formula (4) = 1021782012993/549755813888
  ...
plane masses: B 257/256, D 65537/65536; planes B 144, D 144
single-plane purity 65537/66049
discarded planes B 128, D 128; retained planes B 16, D 16
scalar share of kappa = 128/144
kappa >= 144(1 - 65537/66049) = 73728/66049
kappa = 144 ln(66049/65537) = 1.120611190848
```

The full output is in `stack_check.txt`. The component census is the decoupling, now derived rather than assumed: 128 fine planes meet no coarse variable, 16 carry the coarse active edges, and the coarse direction-2 and direction-3 edges are isolated. Formula (4) is also checked by a direct sum over subsets of coarse plaquettes at three outputs on the 4×4 coarse plane of D. The author checked only the 2×4 plane. Mass preservation holds: the faces-only kernel gives the same plane masses.

The 8/9 is (b²−1)/b². Straight-path coarse links sample one of the b² fine planes above each coarse transverse site, so it is a property of that coarse variable. The note's body says the split depends on the representation. **Requested change:** the Result sentence "moves eight ninths of its log partition defect into a field-independent factor" should carry the same qualifier. It should also say that the *block* (straight transport plus noise), not the Wilson model, is what passes the conditional compatibility test.

The fine and coarse costs are equal (`push_integral`, Push.lean:37–43). The stack therefore refutes the inference "local conditional compatibility plus normalization implies the seed" only through a property of its input, namely anisotropy and κ proportional to the number of transverse planes. It cannot distinguish one block from another. This agrees with the note's (5) and is not an error.

### A-5. SU(2) torus character dimensions at fixed area

Schur orthogonality, the only input of the note's derivation, holds verbatim for finite groups. `torus_characters.rs` tests the closed-torus formula exactly, with i128 rationals, on Q₈ and on S₃. In Q₈ ⊂ SU(2) the spin-½ character is irreducible. For each group a class function with distinct values on the classes was chosen. Every L₀×L₁ torus with L₀L₁ ≤ 8 (Q₈) or ≤ 9 (S₃) was tested, using the source's plaquette orientation `[pos i, pos j, neg i, neg j]` (Path.lean:84). Z was computed by raw summation when E ≤ 8, and by maximal-tree gauge fixing in all cases. The two methods agree wherever both run. Every shape equals Σ_ρ a_ρ^A. The exponents −2, −1, 1, 2 on d_ρ disagree with the computed values at every area, so the test discriminates the dimension exponent. Examples:

```
Q8 ... irrep dim 2: a = 3/4
  A=4 torus 1x4: Z = 38769/256 (raw = gauge-fixed) = sum a^A
  A=4 torus 2x2: Z = 38769/256 (raw = gauge-fixed) = sum a^A
  A=8 torus 2x4: Z = 1475861409/65536 (gauge-fixed) = sum a^A
S3 ... A=9 torus 3x3: Z = 1767460253/1679616 (gauge-fixed) = sum a^A
```

The 1×A tori, in which a face meets itself across a link, obey the same formula. The note's caveat "with distinct adjacent faces" can be dropped.

For SU(2) itself, ∫k_βχ_j dg = I_{2j}(β) − I_{2j+2}(β) by the Weyl measure. This gives a_j = 2I_{2j+1}(β)/β and a_j/a_0 = I_{2j+1}(β)/I_1(β), in agreement with `YM-R16-sheet-seed.md`. `su2_plane.rs` evaluates these by a Bessel series and by Simpson quadrature of the Weyl integral. The two agree to at most 3.03×10⁻¹³. The sum rule Σd_j²a_j = e^β holds to 3×10⁻¹⁵ at β = 0.5, 2.5, 10 and 40. The bound a_j ≤ a_0 and the monotonicity in j hold on the tested values.

### A-6. Size of β in the SU(2) obstruction (wording change requested)

On the note's pair there are 144 planes, with A = 72 on B and 144 on D. Bisection on the floating-point stack cost gives:

```
stack kappa = 1/45 at beta = 11.891205
(a_(1/2)/a_0)^72 = 1/2 at beta = 156.310249; single-plane cost = log(3/2) at beta = 75.439668
beta    2.5: ... stack kappa = 1.706067e-19
beta   12.0: ... stack kappa = 2.429895e-2
```

The obstruction is therefore a weak-bare-coupling (large-β) statement. The Result's "at sufficiently large coupling" should read "at sufficiently large β". The note's sufficient condition is far from sharp: β > 156.3, against a crossing at 11.9. This agrees with R16's conclusion that the stack cost vanishes along logarithmic running on growing boxes, which 480c11d now credits.

### A-7. Labels and remaining source statements

The note uses the label "Cited", which is not one of the README truth labels. **Requested change:** use "source-claims" for the statements about the pinned definitions. All other cited locations were opened and say what the note uses them for. In particular, `path_shared` equates only the `path` field across periods (History.lean:226). `partition_eq` is an equality along one (N, p) trajectory (History.lean:233–240). `Rep.exponent` carries the volume scalar v·|Site n| (History.lean:167–168). The decomposition (5) follows from log Z_X = v_X|X| + log Ẑ_X with |D| = 2|B|, and I rederived it. In the Z₂ stack, v_X = 8 log Z(A)/A per coarse site, so 2|B|(v_B−v_D) = 128(2 log Z(8) − log Z(16)), consistent with A-4. The tag-winding control (means 1/8, 0, 1/64) and the 2×2 purity 257/289 are correct.

### B. The mixed-orientation expansion (27aa962, 480c11d)

`transverse_check.rs` is my own enumeration. It differs from the author's checker in four ways:
1. It builds a full link-to-face incidence index for the box.
2. It enumerates breadth-first *all* sets of at most four inactive faces that contain a root face and are connected through shared transverse links. There is no "first unpaid link" rule.
3. It counts supports by translation canonical forms and stabilizers, not by rooted counts divided by the support size.
4. It solves each active-plane equation ∂S = C by GF(2) Gaussian elimination, asserting a one-dimensional kernel.

A transverse-even set of at most four faces is a disjoint union of connected transverse-even sets. The program asserts that the smallest such set has at least three faces, so every set it needs is connected. Output (`transverse_check.txt`, orientation order 02,03,12,13,23):

```
[6, 12, 12, 12]   [0,2,0,2,0] fills [1,1]: 10368;  [2,0,2,0,0] fills [1,1]: 10368
[12, 12, 12, 12]  [0,2,0,2,0] fills [1,1]: 20736;  [2,0,2,0,0] fills [1,1]: 20736
[3, 5, 5, 5]      tubes 375 each; [3,0,0,0,0] and [0,3,0,0,0] fills None: 125 each
[5, 5, 2, 2]      tubes 100 each; [0,0,0,0,4] fills []: 25
[5, 6, 2, 3]      tubes 180 each and nothing else
[4, 6, 3, 3]      tubes 216 each; [4,0,0,0,0] and [0,4,0,0,0] fills None: 54 each
[5, 5, 1, 5]      [2,0,2,0,0] fills []: 125; [0,2,0,2,0] fills [1,1]: 125;
                  [0,0,2,0,2] fills []: 125; [2,0,0,0,2] fills []: 125
quartic coefficient of kappa (common t): enumeration 45.9072309530, closed form 45.9072309530,
  m_A - m_2A direct 5.975890968636e-4 factored 5.975890968636e-4
```

- **B-1 (multiplicities, confirmed).** The census on the author's four boxes matches theirs entry by entry. On (5,6,2,3), which sits at the edge of the hypotheses (transverse product 6), only the tubes occur, V of each kind. I checked the paper classification step by step and it is correct:
  - The pure faces project to a closed mod-two surface on the transverse torus, which must be zero when it has more than four faces.
  - A pair of pure faces costs at least four extra mixed faces.
  - Each transverse edge carries a mod-two cycle of the active torus, of girth four when both sides are at least five.
  - One tube has mean m_A², with m_A = (a + a^{A−1})/(1+a^A).
- **B-2 (coefficient, confirmed).** 4V(m_A² − m_{2A}²) at V = 10368, A = 72 and a = 2^{−1/9} equals 45.9072309530 both by the enumeration-weighted sum and by the closed form. The factorization m_A − m_{2A} = (1−a²)a^{A−1}(1−a^A)/((1+a^A)(1+a^{2A})) agrees with direct subtraction to 13 digits and was rederived by hand. The per-face cosh factors cancel because the doubled box has twice as many faces of each orientation.
- **B-3 (wrapping terms; optional wording change).** Without the complement filling a^{A−1}, m_A = m_{2A} = a and the quartic coefficient vanishes. The positive sign is therefore entirely a finite-area wrapping effect of the active planes. Of the volume hypotheses, the active-side bound (≥ 5) is not needed for the *value* at degree four. On (3,5,5,5) and (4,6,3,3) the only extra parity-even supports are belts whose two rims wind, so their native mean is zero. The transverse hypotheses are needed. On (5,5,2,2) the 25 closed transverse planes add 25 t₂₃⁴ with unit mean. On (5,5,1,5) the direction-2 tubes have coincident rims and unit mean, and 250 further unit-mean supports appear. The note's sentence "These controls ... exhibit the need for the volume hypotheses" should say that this applies to the transverse hypotheses.
- **B-4 (attribution, confirmed).** `YM-R16-sheet-seed.md` contains:
  - the SU(2) torus character formula H(A) = Σ a_d^A;
  - the stack identity κ_stack = (2n)²κ_sheet, with a lower bound;
  - the statement that κ_stack → 0 when 3n²/(√2β) − 2 log n → ∞, which covers β of order log n.

  `YM-R17-transverse-response.md` contains:
  - the positive quartic sign for common coupling, (N/32)(w_A² − w_{2A}²) with 0 < w_{2A} < w_A;
  - the connected-shape counts 5, 35, 355, 4400;
  - the bound along logarithmic running.

  The credit lines added in 480c11d are accurate. The Z₂ coefficient is the Z₂ counterpart of R17's tube term, with m_A in the role of w_A.

### Findings (numbered)

- A-1. Lift behavior confirmed. The note can be sharpened: on the minimizing and best-predictor branches, (2) holds for every H, including winding sets.
- A-2. Footprint confirmed. `frame_unique` is not needed in (3), because the choice function is congruent in its predicate.
- A-3. **Change:** quantify the footprint condition of (3), base coarse side > 2J+6 plus the extent of H, and cite History.lean:100–101. State that (3) is unavailable on short coarse sides ≤ 2J+6.
- A-4. Stack and 8/9 confirmed independently. **Change:** qualify the Result sentence ("in this coarse representation"), and say that the block, not the model, passes the compatibility test.
- A-5. Torus dimension exponent confirmed exactly on Q₈ and S₃ at fixed area. The "distinct adjacent faces" caveat is unnecessary.
- A-6. **Change:** "sufficiently large coupling" should read "sufficiently large β". The quantitative crossing on this pair is β ≈ 11.89.
- A-7. **Change:** replace the non-README label "Cited" by "source-claims".
- B-1, B-2, B-4. Confirmed.
- B-3. Optional wording change on which volume hypotheses the controls exhibit.

## Not done / not checked

- The Lean file proves the pointwise lift identities and choice congruence only. It does not prove the following:
  - that `score` reads only patch-box links: the route-in-box argument was done by hand;
  - the marginal formula (1) or the sheet product (2) as statements about measures.
- The measure-theoretic steps of (1)–(3) were checked on paper only. The Markov contraction in (3) and the claim that the native diagonal is null were not formalized.
- The SU(2) numbers are floating point without interval enclosure, so the threshold 11.891 is not certified. The SU(2) formula itself was tested only through finite subgroups and the sum rule.
- Part B: no remainder estimate, no isotropic statement and no SU(2) extension; the author lists the same limits. My enumeration covers degree ≤ 4 only.
- I did not read the PI queue file or the blind G03 worktree. YM-R68 is compared only in the final section below, after the part A verdict was committed.

## Questions for the strategist

1. Does the intended rectangular schedule keep the short coarse side above 2J+6 at every level where a cover comparison is required? If not, the collar estimate (3) needs a replacement on the coarsest short boxes.
2. Should the Z₂ transverse note be folded into R17 as its exactly solvable control, given that the mechanism is the same tube term?

## Comparison with the independent audit YM-R68 (read after the part A verdict was committed)

YM-R68 was read at its final commit `7ac52f4` (author-branch commit, not an ancestor of this branch; blob of `notes/YM-R68-blocked-box-comparison.md` cited by path only). That note and the part A note were produced independently.

- **Agreement: invariance and splitting.** R68 E3 writes κ = κ^str_m − D_m with −D_m = 2|Λ^{B₁}_m|(v^{B₁}_m − v^{B₂}_m). This is the note's (5), κ = 2|B|(v_B−v_D) + 2 log Ẑ_B − log Ẑ_D, in other notation, so the two derivations agree. Both say that blocking moves κ between the scalar and the stripped integral but cannot make it small. R68's Gaussian one-step test shows the defect is of order one when the short side is one or two blocks. That is the same phenomenon as the Z₂ stack, where the B short side is two coarse units and the scalar carries 8/9.
- **Agreement: cubic typing and History.** Both find that `Site n` is cubic, that `path_shared` is the only clause linking boxes, and that `partition_eq` holds along one trajectory.
- **Agreement: footprint on the short side.** R68 E2 and E8(a) require the short side to satisfy the `sizeT` condition. My A-3 asks for the analogous patch condition, short coarse side > 2J+6, for the collar estimate (3).
- **Correction to R68 (FINDING).** R68 E2 (Block.lean row) and E7 state that "away from frame-tag ties the kernel density is a product of local factors, so K̃(lift U, lift V) = K(U,V)² there". Ties are the wrong qualifier, and the identity is false off the minimizing branches.
  1. Non-unique minimizers do not randomize anything. `Patch.selected` and `Patch.best` are functions of the score and the bond cost (kernel-checked, `selected_congr`, `best_congr`). R68's open item "the frame-tag tie set … was not shown to be null" is therefore unnecessary.
  2. Tags are random only on the fallback branches: `usesMin` false gives uniform eligible axial tags, and `usesBest` false gives convolution-weighted bond tags. There the density is a sum over tag fields of products of local factors, which is a partition function of a tag model on the coarse graph. On a cover with winding cycles (every time loop of the time double cover winds) it is not the square of the base one. The note's three-edge control already shows this. With site signs t and edge factors 1+ηV_e t_xt_y, the base density is 1+η³V₁V₂V₃ and the lifted density is 1+η⁶, so at η = 1/2 and V ≡ 1 one has K̃ = 65/64 ≠ (9/8)² = 81/64. These values were summed by brute force over all tags in `stack_check.rs`; the last line of `stack_check.txt` records them.
  3. The correct statement is A-1's sharpening. If every patch is on the minimizing branch and every connector on the `usesBest` branch, the tags are inert and K̃(lift U, lift V) = K(U,V)^d holds for any cover.

  This changes none of R68's conclusions, which rest on the normalization defect δ_k over all of Config(B₂), not on lifted configurations.
- **Complementary.** R68 E8(c) shows that the seed forces an absolute level-0 spectral condition, L ΔE ≥ 3.79. R68b and this review show by explicit models that no property of a normalized block can supply the seed. The two statements point to the same missing input: an infrared estimate for the measure itself.
