# YM-R110x: two changes of the November source, and what Lean checks with them

The source is the public Lean development of November 2026 at the pin `c1bb5a5566b2bad9d593980d470439f815895317`. It is not edited. `patch_source.py` reads it and writes 18 changed files into another folder; the check then compiles the source with these files in place of the originals. The complete difference is in `source.diff` (346 lines). It stays a patch in this repository. Whether it is offered to the owners of the source is for the owner of this repository to decide.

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

## My own files

| File | Content |
|---|---|
| `GroupSimple.lean` | first test: the lemmas of change A for the unchanged source, with a separate definition `GroupSimple` |
| `Copies.lean` | `simple_of_copies`: copies of SU(2) that the group permutes transitively satisfy the new hypothesis. The group SU(2)^Gam x\| Gam for a finite group Gam, its price formula, and `seedGroup` (16 copies, Theorem 9) |
| `TubeGroup.lean` | `tubeGroup` (36 copies, Theorem 8), generated by SU(2)^36, S, T, q_1, q_3, q_4, and the new hypothesis for it |
| `ShortNumeric.lean`, `ShortPeriod.lean` | with change B the first period can be taken at most C (log bar)^q |
| `ShortHistory.lean` | `small_kernel`; `short_history`: hypothesis (S) for every group with the new hypothesis |
| `Clauses.lean` | `HypothesisS`, the hypothesis in the terms of the source; `Clauses` and `clauses_of_selected`: what Section 2 of the text says about a history, derived from the definition of a selected history; `HypothesisS.clauses`: the hypothesis in the terms of the text. Needs `YM.RG.History` and its imports only |
| `BlockSectors.lean` | `prediction_component`: Lemma 7 of the text for the block step of the source (`StepData.prediction`). If every plaquette of the fine field has component 1, the prediction of every coarse bond has the component of the straight transport, for every choice of the random tags. `rigid`: a frame of least total price has the components of the transports. Needs `YM.RG.Block` and its imports only |
| `SectorStep.lean` | `push_good`: one block step. The weight of "the component field is flat, with holonomies in the set H" decreases by at most 4n⁴ times the leak of the noise on one bond, for every nonnegative density |
| `SectorWeights.lean` | `sectors_keep`: Proposition 8 of the text for every selected history: the weights at the finest and at the coarsest level differ by at most 14 P⁴ exp(-b/2), for all depths and all sets of holonomies, if the slope of the group is at least 9 + 1/16 and b is large. Lemma 6 is `bare_tail` in `YM/Trace2/BareEstimate.lean` of the source (a module outside the chain below; compiled unchanged) |
| `Box.lean` | the definitions of Section 1 of the text: SU(2) on a periodic box, the twists of class a and b, the partition functions `Z` and `A`. Needs Mathlib only |
| `Criterion.lean` | `all_circles`: Lemma 2 and Proposition 3 of the text, for sequences of eigenvalues. Needs Mathlib only |
| `HypothesisS.lean` | `tube_history`, `seed_history`: hypothesis (S) for the two groups; `tube_clauses`, `seed_clauses`: the same in the terms of the text |

## How to repeat the check

`python3 -I patch_source.py SOURCE_LEAN_DIR OUT` writes the 18 files and stops if a place is not found exactly once. `sched.py` compiles the chain up to `YM.MergeProof.North.Bardo` (5,256 modules) with the changed files in place of the originals, `run-own.sh NAME` one of my files. Everything runs in an offline container with the Lean version and the Mathlib objects of the source (Lean 4.32.0). `norand.c` is preloaded in that container (`gcc -shared -fPIC -o norand.so norand.c -ldl`): it only gives the kernel the advice MADV_RANDOM for mapped object files, which keeps the memory in use under the limit of the container. The data that Lean reads and its checks are unchanged.

## Result

LEAN-STATUS (to be replaced when the build ends). Interim, December 24, 2026, 15:31 UTC: 2,490 of 5,256 modules have an object, no module has failed. `ShortHistory.lean` and `HypothesisS.lean` have not been compiled, so hypothesis (S) is not yet checked by Lean.
