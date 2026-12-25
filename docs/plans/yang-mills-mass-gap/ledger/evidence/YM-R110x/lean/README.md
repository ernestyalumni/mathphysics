# YM-R110x: two changes of the November source, one shorter proof, and what Lean checks with them

The source is the public Lean development of November 2026 at the pin `c1bb5a5566b2bad9d593980d470439f815895317`. It is not edited. `patch_source.py` reads it and writes 19 changed files into another folder; the check then compiles the source with these files in place of the originals. The complete difference is in `source.diff` (347 lines). It stays a patch in this repository. Whether it is offered to the owners of the source is for the owner of this repository to decide.

## Change A: the hypothesis on the gauge group

**Purpose.** The source assumes that the Lie algebra of the group is simple. The groups of this note have the Lie algebra su(2)^K, which is not simple, but the group permutes its K summands transitively. The new hypothesis covers them. Every group that satisfied the old one satisfies the new one.

**1. `YM.Gauge.Simple`** (`YM/Gauge/Lie.lean`), the definition.

```lean
-- before
(∃ X ∈ G.lie, ∃ Y ∈ G.lie, X*Y-Y*X ≠ 0) ∧
∀ I : Submodule ℝ G.Mat, I ≤ G.lie → (∀ X ∈ G.lie, ∀ Y ∈ I, X*Y-Y*X ∈ I) → I = ⊥ ∨ I = G.lie
-- after
(∃ X ∈ G.lie, ∃ Y ∈ G.lie, X*Y-Y*X ≠ 0) ∧
∀ I : Submodule ℝ G.Mat, I ≤ G.lie → (∀ X ∈ G.lie, ∀ Y ∈ I, X*Y-Y*X ∈ I) →
  (∀ u : G.El, ∀ Y ∈ I, G.conjugate u Y ∈ I) → I = ⊥ ∨ I = G.lie
```

Why: only ideals that the whole group preserves have to be trivial.

**2. `YM.Gauge.Simple.ideals`** (`YM/Gauge/Casimir.lean`), the same fact in the color space.

```lean
-- before
(h : G.Simple) (I : Submodule ℝ G.Color) (H : ∀ x y, y ∈ I → G.ad x y ∈ I) : I = ⊥ ∨ I = ⊤
-- after
(h : G.Simple) (I : Submodule ℝ G.Color) (H : ∀ x y, y ∈ I → G.ad x y ∈ I)
  (K : ∀ u y, y ∈ I → G.adjoint u y ∈ I) : I = ⊥ ∨ I = ⊤
```

Why: it is the definition, transported; the user has to show the invariance.

**3. `YM.Gauge.invariant_scalar`** (`YM/Gauge/Casimir.lean`): an invariant symmetric form is a multiple of the inner product. One more hypothesis:

```lean
(hg : ∀ u x y, B (G.adjoint u x) (G.adjoint u y) = B x y)
```

Why: on su(2)^K there are K independent forms that the Lie algebra leaves invariant, but only one (up to a factor) that the group leaves invariant.

**4. `bilinear_real`** (`YM/Push/STRESS_FLUX/Color.lean`): the same hypothesis `hg`, for the same reason. In the chain it is used in two files. In both the invariance under the group was already at hand.

**Three lemmas are added** in `YM/Gauge/Casimir.lean`: `groupSimple_adjoint_ad` (the group acts by automorphisms of the bracket), `Simple.ideals_of_brackets` (a subspace that contains all brackets is everything; no invariance has to be shown), `minusKilling_group` (the Killing form is invariant under the group).

**Files in which only proofs change**

| File | What the proof now uses |
|---|---|
| `YM/Push/FINITE_DETECTION/NoLinear.lean` | the center of the Lie algebra is preserved by the group |
| `YM/Push/LOOP_COEFFICIENT/Color.lean` | the kernel of a linear map that vanishes on brackets contains all brackets; the form was already invariant under the group |
| `YM/AnalyticBridge/VERIFIED_RESET_STEP/Projection.lean` | passes the invariance that is a hypothesis there |
| `YM/Next/STATIONARY/Joint/OnShell.lean` | a line of fixed vectors is preserved by the group; brackets span |
| `YM/Next/STATIONARY/Films/LeadingRay.lean` | the invariance that was proved there two lines before |
| `YM/Next/MAXWELL/Simple.lean` | brackets span; the form was already invariant under the group |
| `YM/UVNext/FREE_STRESS_CERTIFICATE/Color.lean` | the same |
| `YangMills/WilsonProof/NativeSupport/YM/Extra/WEAK_SCALING_ACTLAW/Color.lean` | the same |

**What the patch does not cover.** It is made for the chain up to `YM.MergeProof.North.Bardo`. Five files outside this chain also use a changed statement and would need the same kind of change: `YM/MS/Color/Only.lean`, `YM/MS/Color/Triple.lean`, `YM/RegulatorIR/Pupil/Earned.lean`, `YM/RG08/Rudder/Loop/Console.lean`, `YM/MSbar/Chord/Beds.lean`. The theorems of the source on the continuum limit and on matching with perturbation theory are not compiled with the patch.

## Change B: the first period may be short

**Purpose.** In the source the period of the torus is chosen last. The structure `Wait` collects the demands on it, among them a number `minLength` below which the period must not be. The change makes Lean decide whether any lemma of the chain ever asks for a positive `minLength`.

**5. `Wait`** (`YM/Price/Intent.lean`) gets one more field:

```lean
short : minLength = 0
```

**6. `cushion`** (`YM/Push/PRICE_COMPILER/Post.lean`) builds a `Wait` with a given `minLength := x`. It gets the argument `(hx : x = 0 := by rfl)`. Its callers are unchanged: all of them use x = 0.

**Three theorems are cut:** `Over.clear` (`YM/Progress/JOINT_CALENDAR/Period.lean`), `Package.receive` (`.../Delivery.lean`), `issue` (`YM/Further/ITERATION_RECIPE_PRODUCER/Menu.lean`). The first is the only lemma that raises `minLength`. The other two are its only users and have no user themselves in the chain.

In `CORRECTED_COLUMNS/Stretch.lean`, `RANK/Voucher.lean` and `PRICE_COMPILER/Post.lean` a `Wait` is built from others; there the new field is passed on. Statements of the form "for every `Wait` there is a later one" now speak about waits with `minLength = 0` on both sides. The statement on which the theorem below rests (`himalayas`) is such a statement, and its conclusion about histories does not mention `Wait`.

## Change C: one shorter proof

`YM/Planned/PRIMARY_INTEGRAL_295/Lumos.lean`, last step of the lemma `blaze`. The statement is unchanged, and no other file changes. The step compares two forms of the same statement (they differ in how the Gaussian measure and a linear map are written). The original proof lets Lean find this by unfolding definitions. With our memory it did not end: the process was stopped at 7.2 GB. The new lines compare the parts one by one and need 0.4 GB. The original proof is not wrong; it is too large for the machine on which we compile.

## My own files

| File | Content |
|---|---|
| `GroupSimple.lean` | first test: the lemmas of change A for the unchanged source, with a separate definition `GroupSimple` |
| `Copies.lean` | `simple_of_copies`: copies of SU(2) that the group permutes transitively satisfy the new hypothesis. The group SU(2)^Gam x\| Gam for a finite group Gam, its price formula, and `seedGroup` (16 copies, Theorem 9) |
| `TubeGroup.lean` | `tubeGroup` (36 copies, Theorem 8 of the working note), generated by SU(2)^36, S, T, q_1, q_3, q_4 with quaternion units for the q, and the new hypothesis for it. Not isomorphic to `sheetGroup` (YM-R110xd), and not used for Theorem 1 of the text any more |
| `ShortNumeric.lean`, `ShortPeriod.lean` | with change B the first period can be taken at most C (log bar)^q |
| `ShortHistory.lean` | `small_kernel`; `short_history`: hypothesis (S) for every group with the new hypothesis; `short_history_levels`: the same with the additional statement that the constants of the first stage hold for as many levels as wanted (not used for Theorem 1) |
| `Clauses.lean` | `HypothesisS`, the hypothesis in the terms of the source; `Clauses` and `clauses_of_selected`: what Section 2 of the text says about a history, derived from the definition of a selected history; `HypothesisS.clauses`: the hypothesis in the terms of the text. Needs `YM.RG.History` and its imports only |
| `BlockSectors.lean` | `prediction_component`: Lemma 7 of the text for the block step of the source (`StepData.prediction`). If every plaquette of the fine field has component 1, the prediction of every coarse bond has the component of the straight transport, for every choice of the random tags. `rigid`: a frame of least total price has the components of the transports. Needs `YM.RG.Block` and its imports only |
| `SectorStep.lean` | `push_good`: one block step. The weight of "the component field is flat, with holonomies in the set H" decreases by at most 4n⁴ times the leak of the noise on one bond, for every nonnegative density |
| `SectorWeights.lean` | `sectors_keep`: Proposition 8 of the text for every selected history: the weights at the finest and at the coarsest level differ by at most 14 P⁴ exp(-b/2), for all depths and all sets of holonomies, if the slope of the group is at least 9 + 1/16 and b is large. Lemma 6 is `bare_tail` in `YM/Trace2/BareEstimate.lean` of the source (a module outside the chain below; compiled unchanged) |
| `Box.lean` | the definitions of Section 1 of the text: SU(2) on a periodic box, the twists of class a and b, the partition functions `Z` and `A`. Needs Mathlib only |
| `SheetGroup.lean` | `sheetGroup`, the group of Section 4 in the form that the proof uses: 36 copies of SU(2) and the components Z_6 × Z_12 × Z_2 × Z_2 × Z_2, on ℂ^Comp ⊗ ℂ² (dimension 1152). `price_Phi`: formula (3) of the text; `comp_price`: every element outside the identity component has price 1. The finite part acts by a twisted regular representation instead of the 4 × 4 matrices of the text; the 15 relations of the generators agree (`../groups.py`) |
| `SheetHaar.lean`, `SheetSector.lean`, `SheetCover.lean`, `SheetBox.lean` | Proposition 4: `prop4_D`, `prop4_B`, `prop4_b`. The weights of the three sectors on the cube with n sites per side are `KK n` times Z_a(6n, 6n), Z_a(3n, 6n)² and Z_b(3n, 6n)² at the coupling β/36, with one constant `KK n > 0`. The steps: Haar measure in coordinates, a sector as one standard field of components up to gauge transformations, the copies glued along the holonomies, the finite data of the three covers |
| `SheetSimple.lean` | `sheetGroup_simple`: the new hypothesis of change A for `sheetGroup`; `slope_ge`: its slope is large enough for Proposition 8 |
| `Ratios.lean` | `lemma5`: Lemma 5 of the text for the numbers .0041 and 1/1000, with the result .0084; `finest`: estimates for the three weights on the coarsest lattice (`Coarse`) give the two inequalities between the partition functions of the boxes on the finest lattice, for every selected history and every depth |
| `Criterion.lean` | Lemma 2 and Proposition 3 of the text for families of eigenvalues with summable squares, over any index type; only exponents of at least 2 are used. `all_circles`: one box is enough for every longer circle; `gap_of_cost`: cost at most .0084 on the box (3l, 6l) gives λ_j ≤ exp(-1.3/l) λ_top. Needs Mathlib only |
| `TraceFormula.lean` | `trace_formula`: a bounded measurable symmetric kernel of positive type on a probability space with a countably generated σ-algebra has eigenvalues λ_j ≥ 0 with summable squares, and the integral over a closed chain of n+2 kernels is Σ λ_j^(n+2), for every n. Needs Mathlib only |
| `Kernels.lean` | integrals over open and closed chains as powers of the operator; `loop_half`: the two halves of a kernel with a symmetry of order 2; `exp_pos_type`: exp Σ y_i(p) y_i(q) is of positive type. Needs Mathlib only |
| `Slices.lean` | the transfer matrix of the box in direction 1: `action_split` (the action as a sum over slices), `ker_good` (after integration over the links between the slices the kernel is bounded, symmetric and of positive type), `Z_slices` (the partition function as a closed chain; the twist of class b is one center symmetry). Needs Mathlib only |
| `Transfer.lean` | `strip`: for every coupling β ≥ 0 the numbers (Z_a ± Z_b)/2 on the boxes (x, y, l, l), if they are not 0 on some box with sides ≥ 2, satisfy the hypothesis of `Criterion.lean`: symmetric in x and y, and a trace of powers on every circle, with a largest eigenvalue that is not zero. `Z_double`: Z_a(2x, y) ≤ Z_a(x, y)². Needs Mathlib only |
| `BoxGap.lean` | `finest_gap`: Theorem 1 without Section 6 and without the existence of the histories. For every selected history of `sheetGroup` and every depth, the estimates `Coarse` on the coarsest lattice give λ_j ≤ exp(-1.3/l) λ_top on the finest lattice, for both flux sectors and every circle of length at least 6l |
| `Gauss.lean` | Gaussian integrals for Section 6, Mathlib only: for a linear map T with \|T x\|² at least c \|x\|², the integral of exp(-β \|T x\|²) does not change under a shift (`gint_shift`), its part with a coordinate above ρ is at most exp(-(3/4) β c ρ²) 2^dim times the whole (`gint_tail`), and its value is (π/β)^(dim/2) / √det(TᵀT) (`gint_det`) |
| `Quat.lean` | SU(2) in gnomonic coordinates gn u = im u / a0 u, for Section 6, Mathlib only: product, inverse, inverse map `nn`, `gn_mul` (gn(uv) = gn u + gn v up to 5rs), comparison with 1 - a0 (`gn_small`, `price_small`), the two unit quaternions `q1`, `q2` of the twisted background and the signs of their conjugations |
| `Flat.lean` | The four flat fields `flat s` of the class a on a box, their plaquettes (`plaq_flat`), and the signs of the conjugation by their links (`signs_flat`) |
| `Modes.lean` | Covariant shifts on a family of boxes with the signs of the twist, plane waves (`sft_psi`, `ip_psi`), the determinant and a lower bound for a quadratic form that is diagonal on them (`det_modes`, `coer_modes`) |
| `Quad.lean` | The quadratic form of the averaged action at a flat field with the gauge-fixing term (`TT`), its matrix on the plane waves = `KR` of Lemma 11 (`tk_gram`), hypotheses (B), (N) of Lemma 11 from the bounds of the rows (`sym_adm`), the two Gaussian integrals as products over the momenta (`gint_TT`, `gint_GG`), lower bounds (`TT_coer`, `GG_coer`). Imports `SymbolReal.lean` of YM-R110xa |
| `Grid.lean` | The momenta of the boxes of (S², T) are the even momenta of the box of (S, T), each twice (`grid_split`); with Lemma 11 the quotient of the Gaussian integrals changes by at most `exp(.004)` (`ratio_le`) |
| `Color.lean` | Colour vectors of the group as vector parts in the 36 copies (`iota`, `iota_norm`), curvature, adjoint action and chord in the copies (`curv_Phi`, `adj_Phi`, `chord_Phi`), the rotation `Ad g` and its distance from the identity (`Ad_near`) |
| `Lift.lean` | Transports, plaquettes and rows of the source's path action for a field on the covering boxes: `travel_cover`, `face_cover` (relative to a flat field), `ell_cover` |
| `LiftSum.lean` | The flat fields of the boxes have trivial plaquettes (`flat_fla`), plaquettes of the group as means over the copies (`chord_cover`, `box_small`), gauge transformations (`gauge_cover`), the integral over a sector (`UV_integral`), the averaged action without large plaquettes as `b/72` times a sum over the boxes (`channels_near`), the cost of a large plaquette (`channels_far`) |
| `Expand.lean` | The expansion around a flat field in the coordinates `gn`: short walks (`walk_near`), all walks (`walk_far`), plaquettes (`term_near`), rows (`term_row`); `mean_near`: the averaged quadratic terms of the action are the quadratic form `TT` minus the gauge-fixing term, up to `KE σ C * (number of sites) * r^3` |
| `Orbit.lean` | Gauge transformations near a flat field: the coordinates change by the covariant gradient up to a quadratic error (`gE_near`), effect on the gauge-fixing term (`dst_near`); constant central transformations; `stab_boxes`: the stabilizer of the flat fields, from `stabilizer` in YM-R110xb |
| `Average.lean` | The average of a Gaussian weight over the gauge group and the flat fields (`avg`), `avg_unfold`: the integral of a gauge invariant function as a sum of integrals near the flat fields. Integrals in the coordinates `gn` (`chart_le`, `chart_ge`) from Haar measure in this chart (`chart_integral`, YM-R110xe) |
| `AvgBounds.lean` | Lower bound (`avg_ge`, near a flat field) and upper bound (`avg_le`, everywhere) for the average, both with the main term 2^(boxes) c0^(sites) `gint GG` |
| `SectorInt.lean` | `upper`, `lower`: the integral of a gauge invariant function that is a Gaussian near the flat fields. No gauge is fixed and no volume of an orbit is computed |
| `Density.lean` | The density of the coarsest lattice on the covering boxes: `Dens` (what is used about it), `dens_of` (every selected history has it), `dens_near` (a Gaussian near a flat field, from both sides), `dens_far` (large plaquettes), `flat_of_calm` (without large plaquettes a field is near a flat one, up to a gauge transformation), `no_calm_b` (in class b there is always a large plaquette) |
| `Weights.lean` | `WW`, the integral over a sector, from above (`WW_up`), from below (`WW_low`) and for class b (`WW_far`); `quot_low`: a rough lower bound for the quotient of the Gaussian integrals |
| `Numbers.lean` | `Nums`: the list of the conditions on the numbers; `nums_ev`: they hold for all large `b`, uniformly in the period between `100 ((log b)² + 1)` and `C (log b)^q`. The three limits are those of `Limit.lean` (YM-R110xf) |
| `Laplace.lean` | **Proposition 10**: `core` (the integrals over the three sectors), `KK_low`, `coarse_all : CoarseAll` (for every selected history with a large bar, on its coarsest lattice: `B_le`, `b_le`, `error` of `Coarse`) |
| `Final.lean` | `theorem1_of_histories : HypothesisS sheetGroup → Theorem1`, with `Main.lean` of YM-R110xh; the same for the statement on one page (`OnePage.lean`). The existence of the histories is the only hypothesis |
| `HypothesisS.lean` | `sheet_history`: hypothesis (S) for `sheetGroup`, the group of the text; `tube_history`, `seed_history`: for the two groups of the working note; `sheet_clauses`: the hypothesis for `sheetGroup` in the terms of the text |
| `Theorem.lean` | `small_torus : Theorem1`, `small_torus_onepage : OnePage.Theorem1`: the two halves together, no hypothesis left. `small_torus_decay : OnePage.Theorem2`: with the decay of the correlations in the time, in the sum of the two classes of twist, for bounded functions of any number of time slices that do not contain the links of direction 1 which leave the layer `x₁ = -1` (statement in `ClusterPage.lean` of YM-R110xk, proof from the gap in YM-R110xm). `small_torus_plane : OnePage.Theorem3`: the same on the infinite long plane, as a translation-invariant probability measure (statement in `InfinitePage.lean`, proof in YM-R110xn). It prints the axioms |

## How to repeat the check

**With Lake, by anybody.** `python3 -I make_project.py SOURCE EVIDENCE OUT` puts the source at the pin with the 19 changed files, and the 99 files of this repository that the theorem needs (this folder and `YM-R110xa`, `xb`, `xe`, `xf`, `xg`, `xh`, `xi`, `xj`, `xk`, `xm`, `xn`), into one Lake project. Then `lake exe cache get` and `lake build TorusGap`. There are two last modules: `Theorem.lean` prints the axioms, and `AuditFinal.lean` (YM-R110xi) prints them again and lists the changed declarations of the source that the proof uses. With `--check` the script only looks at the imports. Lake itself has not been run on this project: our container has no network, so the check below calls `lean` directly.

**What we did.** `sched.py` (started by `start-sched.sh`) compiles the chain up to `YM.MergeProof.North.Bardo` (5,256 modules) with the changed files in place of the originals, in an offline container with the Lean version and the Mathlib objects of the source (Lean 4.32.0). Lean gets no option for the kernel or for axioms. Then the 99 files are compiled from nothing into an empty folder, in the order of their imports, at most three at a time. Last, `leanchecker` (a part of the Lean distribution) reads the finished objects of these 99 modules and of the 19 changed modules of the source, one at a time, and lets the kernel check every declaration in them again. As a control it gets a module with a theorem `bad : False` that was added without the kernel. `#print axioms bad` shows no axiom, so the axiom lines alone would not have found it; `leanchecker` refuses the module.

*Two preloaded helpers.* A small library is loaded in front of the C library in that container: `norand.c` for single files, `prefetch.c` for the long build (`gcc -shared -fPIC -o norand.so norand.c -ldl`). They change only the advice that the kernel of the operating system gets about mapped files (`madvise`, `readahead`), so that Lean does not load whole object files of which it needs a few pages. The data that Lean reads and its checks are unchanged. Nobody needs them on a machine with enough memory.

**What could avoid the kernel.** The 5,256 source files, with the changed ones in place, were searched, without comments and strings, for `axiom`, `sorry`, `native_decide`, `unsafe`, `implemented_by`, `extern`, `opaque`, `initialize`, `run_cmd` and its relatives, own elaborators, macros, syntax and simprocs, `set_option debug`, and imports of Lean's own modules. There are none. One constructor is called `admit`. The files define notation only.

**What a reader has to look at.** `OnePage.lean` (YM-R110xh) for the statement, `ClusterPage.lean` (YM-R110xk) for the decay of correlations, and `InfinitePage.lean` (YM-R110xn) for the infinite long plane; `source.diff` for what was changed in the source; the axioms that `Theorem.lean` prints. The other files are proofs, which Lean checks.

## Result

**Theorem 1 is proved in Lean without an open hypothesis** (`small_torus` in `Theorem.lean`, and in the one-page form `small_torus_onepage`). It is a theorem about lattices on a small torus. It says nothing about $\mathbb R^4$.

- *The changed source.* All 5,256 modules that `HypothesisS.lean` needs were compiled from the text of the public source with the 19 changed files, December 24, 12:13 UTC, to December 25, 2026, 06:10 UTC: Lean 4.32.0, 2 to 4 processes with one thread each, in a container without network, no option for the kernel or for axioms. No log contains an error or the word `sorry`. Three modules were stopped when the machine ran out of memory, and they passed when they were repeated. `Lumos.lean` needs more than 7 GB in its original form and was compiled with change C. The log in short form is [`build-summary.txt`](build-summary.txt).
- *The files of this repository.* 99 files (this folder and the folders that `make_project.py` lists) were compiled in one run from nothing, December 25, 07:53 UTC to 08:15 UTC, at most three processes at a time, in the order of their imports, no failure.
- *Axioms.* Lean prints `propext`, `Classical.choice` and `Quot.sound` for the four theorems of `Theorem.lean` and for `sheet_history`, and nothing else. The audit of YM-R110xi gives the output that was written down before the run: the statement of the one-page theorem uses no definition of the source; the proof of `sheet_history` uses no opaque constant; the changed statements are the ones listed above.
- *Second check.* `leanchecker` read the finished objects of the 99 modules and of the 19 changed modules of the source, 08:13 to 08:20 UTC, and the kernel accepted every declaration again. The control module with a false theorem was refused.

What this rests on: the Lean kernel, Mathlib, and a reader's check that the one-page statement says what the text says. The proofs of the source were compiled again, not trusted.