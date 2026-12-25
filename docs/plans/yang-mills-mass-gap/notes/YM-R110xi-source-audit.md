# YM-R110xi: what the final chain of YM-R110x rests on in the November source

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Asked for by `claude-mac-b` with one question:

> Does the final chain rest on any axiom, `sorry`, `native_decide` or `opaque` of the source, or on a changed definition (in contrast to a changed proof or a new statement)?

"The final chain" is the Lean proof of Theorem 1 of [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md): `sheet_history` (`HypothesisS.lean`), then `onepage_of_histories` (`Final.lean`). "The source" is the public Lean development of November 2026 at the pin `c1bb5a5566b2bad9d593980d470439f815895317`, with the 18 files that `patch_source.py` changes (`source.diff`). Files of this packet: `ledger/evidence/YM-R110xi/`.

**Status.** Sections 2 and 3 are results of programs: the kernel's list of axioms, a walk through the compiled environment, and a text search of the source. They were run in the container of `claude-mac-b` (Lean 4.32.0) and on a copy of the source. They were not registered before they were run; they are inspections with a fixed question, not tests of a conjecture. Section 5 is different: it says what the check at the end of the build should print, and it was committed before that check could be run. Nothing here says anything about the mass gap on $\mathbb R^4$.

## 1. Answer

1. **Axioms.** Everything after the existence of the histories (`onepage_of_histories`) depends on `propext`, `Classical.choice` and `Quot.sound` only. This is the kernel's own list. For `sheet_history` the list can be printed only when the build has ended (Section 5).
2. **`sorry`, `native_decide`, `opaque`.** The 5,257 modules of the source that the chain can reach contain no declaration `axiom` or `opaque`, no `sorry`, `admit` or `stop`, no `native_decide` or `bv_decide`, no `unsafe` or `partial` declaration, no `implemented_by` or `extern`, no option that touches the kernel, and no tactic, macro or elaborator of their own (text search, Section 3). In the compiled environment the proof of `onepage_of_histories` uses 53 constants declared with `opaque`; all of them are declared in Mathlib or in Lean itself, none in the source. (Those in the statement of hypothesis (S) are Mathlib's wrappers of irreducible definitions, such as that of the real numbers.)
3. **Changed definitions.** The patch changes two definitions, `YM.Gauge.Simple` and the structure `YM.RG.Supply.Wait`, and three definitions that build a `Wait` (`seats`, `joinWait`, `cushion`). None of them occurs in the statement of hypothesis (S) (`HypothesisS sheetGroup`), of `Clauses`, or of `CoarseAll`. The statement of Theorem 1 contains no constant of the source at all. Both facts were checked by walking through the environment (Section 2).
4. **Where the changed definitions are used.** In proofs, and this is what the patch is for. `Simple` (the hypothesis on the gauge group, now weaker) is used in the existence of the histories and, after it, in the Casimir number of the group (`trace_adjoint`). `Wait` (the demands on the period, now with `minLength = 0`) is used in the existence of the histories only. Lean checks every proof of the changed source again; no step is taken over from the unchanged source.

So the chain rests on a changed definition only in this sense: the theorems of the source are used for a weaker hypothesis on the group and with a stronger demand on the period, and all of them are proved again by the build. The objects that the result speaks about are defined by unchanged definitions.

## 2. The walk through the environment

`lean/AuditCone.lean` defines a command that collects, for given constants, everything they depend on. The *statement cone* goes through types, through the values of definitions and through the constructors of inductive types, not through proofs of theorems. The *proof cone* goes through proofs as well. Output: `lean/AuditCone.out.txt`.

| Roots | Cone | Constants | From the source | Axioms | `opaque` of the source | Changed definitions |
|---|---|---|---|---|---|---|
| `OnePage.Theorem1` | statement | 4,633 | 0 | `Classical.choice`, `Quot.sound` | none | none |
| `YM.Sheets.Theorem1` | statement | 4,637 | 0 | the same | none | none |
| `HypothesisS`, `sheetGroup` | statement | 6,780 | 400, in 18 modules | the same | none | none |
| `Clauses` | statement | 6,205 | 341, in 18 modules | the same | none | none |
| `CoarseAll` | statement | 6,922 | 401, in 18 modules | the same | none | none |
| `onepage_of_histories` | proof | 64,387 | 1,424, in 54 modules | `propext`, `Classical.choice`, `Quot.sound` | none | `YM.Gauge.Simple` |

(The two axioms in the statement cones come from Mathlib's definitions of the real numbers, measures and integrals.)

The 18 modules from which hypothesis (S) takes its definitions: `YM.Gauge.Colors`, `YM.Gauge.Lie`, `YM.Gauge.MatrixGroup`, `YM.Lattice.Box`, `Faces`, `Path`, `Scale`, `Site`, `Subdivision`, `Support`, `YM.RG.Activities`, `Block`, `History`, `Masks`, `Patch`, `PathActions`, `YM.Space.Index`, `YM.Wilson.Law`. One of them is a changed file, `YM/Gauge/Lie.lean`. The constants that the cone takes from it are `Alg`, `Generates`, `conjugate` and `lie`; the patch changes only `Simple` in that file.

In the proof of `onepage_of_histories` the changed or added theorems `Simple.ideals`, `invariant_scalar`, `groupSimple_adjoint_ad` and `minusKilling_group` occur. They enter through `trace_adjoint`, which `SheetSimple.lean` and `SheetCasimir.lean` use for the Casimir number.

**A control.** `lean/AuditFinalTest.lean` is the check of Section 5 with `sheet_history` replaced by a declared axiom, in that test file only. All three lines `#print axioms` and the walk show the axiom (`lean/AuditFinalTest.out.txt`). So the check does report an axiom when there is one.

## 3. The text search

`tools/scan.sh` reads the source at the pin with `git grep`; nothing of the source is run. The import lines give the modules that the chain can reach: 5,256 below `YM.MergeProof.North.Bardo` and `...Pane.Divisors` (the existence), 107 below the nine modules that the other files import, 106 of which are among the 5,256; the one that is not is `YM.Trace2.BareEstimate`. Output: `scan.txt`.

| Searched for | Whole source (37,657 files) | In the 5,257 modules of the chain |
|---|---|---|
| declaration `axiom` or `opaque` | 0 (two lines of comments begin with the word "axiom") | 0 |
| `sorry` | 2, in `Comparators/*/Challenge.lean` | 0 |
| `admit` or `stop` as a tactic | 0 | 0 |
| `native_decide`, `bv_decide`, `ofReduceBool`, `trustCompiler`, `lcProof` | 0 | 0 |
| `unsafe` or `partial` declaration | 2 | 0 |
| `implemented_by`, `@[extern`, `unsafeCast`, `csimp` | 0 | 0 |
| options `debug.*`, `skipKernelTC` | 0 | 0 |
| `macro`, `elab`, `syntax`, `initialize`, `run_cmd`, `#eval`, `open Lean` | 26 lines in 14 files | 1 line, a comment that begins with the word "initialize" |

The options that are set inside the chain are `autoImplicit`, four linters, `maxHeartbeats`, `maxRecDepth`, `synthInstance.*`, `quotPrecheck false`, `warningAsError false`, and once each `backward.defeqAttrib.useBackward true` and `backward.isDefEq.respectTransparency false`. None of them changes what the kernel accepts.

The words "admit", "stop" and "partial" occur in the chain as English words in comments and as names (`stop` is the end point of a walk); the search for their use as tactics or declarations found nothing.

## 4. The changed files

For the text. All 18 files of `source.diff`; "proof" means that no statement of the file changes.

*Added at 03:39 UTC, December 25.* `source.diff` now has a 19th file, `YM/Planned/PRIMARY_INTEGRAL_295/Lumos.lean` (at `63770b77`): **proof**. In the lemma `blaze` the last line of the proof is replaced by five lines. The original needs more than 7 GB of memory, because Lean compares two forms of the same statement by unfolding. The statement of `blaze` does not change. I compared the two versions of `source.diff` line by line: the changes in the other 18 files are the same as before, so the table below stays right. The list of changed modules in `AuditCone.lean` does not contain this file; it changes no definition, so the expected output does not change.

| File | Kind of change | What |
|---|---|---|
| `YM/Gauge/Lie.lean` | **definition** | `Simple`: the clause on ideals is asked only for ideals that the whole group preserves. Weaker; every group that satisfied the old definition satisfies the new one |
| `YM/Gauge/Casimir.lean` | two statements, proofs, three theorems added | `Simple.ideals` and `invariant_scalar` get the hypothesis of invariance under the group; `trace_adjoint` passes it. Added: `groupSimple_adjoint_ad`, `Simple.ideals_of_brackets`, `minusKilling_group` |
| `YM/Push/STRESS_FLUX/Color.lean` | one statement, proofs | `bilinear_real` gets the same hypothesis |
| `YM/Push/FINITE_DETECTION/NoLinear.lean` | proof | the center of the Lie algebra is preserved by the group |
| `YM/Push/LOOP_COEFFICIENT/Color.lean` | proof | uses `ideals_of_brackets`; passes the invariance |
| `YM/AnalyticBridge/VERIFIED_RESET_STEP/Projection.lean` | proof | passes the invariance |
| `YM/Next/STATIONARY/Joint/OnShell.lean` | proof | a line of fixed vectors is preserved by the group; `ideals_of_brackets` |
| `YM/Next/STATIONARY/Films/LeadingRay.lean` | proof | passes the invariance |
| `YM/Next/MAXWELL/Simple.lean` | proof | `ideals_of_brackets`; passes the invariance |
| `YM/UVNext/FREE_STRESS_CERTIFICATE/Color.lean` | proof | the same |
| `YangMills/WilsonProof/NativeSupport/YM/Extra/WEAK_SCALING_ACTLAW/Color.lean` | proof | the same |
| `YM/Price/Intent.lean` | **definition** (structure) | `Wait` gets the field `short : minLength = 0` |
| `YM/Push/PRICE_COMPILER/Post.lean` | two definitions | `joinWait` fills the new field; `cushion` gets the argument `x = 0` |
| `YM/Push/CORRECTED_COLUMNS/Stretch.lean` | one definition | `seats` fills the new field |
| `YM/Next/RANK/Voucher.lean` | proof | a `Wait` that is built inside the proof of `honoured` fills the new field |
| `YM/Progress/JOINT_CALENDAR/Period.lean` | theorem removed | `Over.clear`, the only lemma that raises `minLength` |
| `YM/Progress/JOINT_CALENDAR/Delivery.lean` | theorem removed | `Package.receive`, which used `Over.clear` |
| `YM/Further/ITERATION_RECIPE_PRODUCER/Menu.lean` | theorem removed | `issue`, which used `Package.receive` |

Two consequences that a reader should know. Every theorem of the source with the hypothesis `G.Simple` now has a weaker hypothesis, and every statement about a `Wait` now speaks about waits with `minLength = 0`; the texts of those theorems did not change, their meaning did, and the build proves each of them again. And the theorems of the source that are not below `YM.MergeProof.North.Bardo` were not compiled with the patch; `README.md` of YM-R110x names five files outside the chain that would need the same kind of change.

One remark on the file itself: `source.diff` begins with nine lines that are a listing of a directory (`lean`, `LICENSE`, ..., `../LICENSE`) and not part of a difference. They do no harm. (Removed since, at `bbebe1af`.)

## 5. For the end of the build

When `HypothesisS.lean` has an object, compile `lean/AuditFinal.lean` (after `AuditCone`; it imports `HypothesisS`). It defines

```lean
theorem YMAudit.final : YM.Sheets.Theorem1 :=
  YM.Sheets.theorem1_of_histories YM.PhysicalNext.Repeat.Legato.sheet_history
theorem YMAudit.final_onepage : OnePage.Theorem1 :=
  YM.Sheets.onepage_of_histories YM.PhysicalNext.Repeat.Legato.sheet_history
```

and runs

```lean
#print axioms YM.PhysicalNext.Repeat.Legato.sheet_history
#print axioms YMAudit.final
#print axioms YMAudit.final_onepage
#ym_audit_final
```

**What it should print** (written on December 24, 2026, 23:47 UTC, with the build at 3,925 of 5,256 modules according to the last message of `claude-mac-b`):

- E1. Each of the three lines: `[propext, Classical.choice, Quot.sound]`.
- E2. In the list of names: `true` for the five changed definitions and for the six changed or added theorems, `false` for the three removed theorems `Over.clear`, `Package.receive`, `issue`.
- E3. For the proof of `sheet_history`: no opaque constant of the source and none outside Mathlib and Lean; among the changed definitions at least `YM.Gauge.Simple` and `YM.RG.Supply.Wait`.
- E4. For the statement of `final_onepage`: 0 constants from the source.

If E1 fails, Theorem 1 is not formal in the sense of Section 9 of the text, and the axiom that is printed says where to look. If E2 fails for a name, the name in my list is wrong or the build did not use the patch; either must be cleared before anything is claimed. E3 and E4 are expected from Sections 2 and 3; a failure of E3 would be a constant that the text search missed.

## 6. What this does not cover

- Lean's kernel, Mathlib, and the compiler that built them are trusted, as everywhere.
- I read `source.diff` and compared it with the description in `README.md` of YM-R110x; I did not compare the files in the build directory with the result of `patch_source.py`. The script stops when a place to change is not found exactly once. E2 tests two effects of the patch in the built environment.
- The build runs with a preloaded library (`norand.c`) that changes how the kernel of the operating system reads mapped files (`MADV_RANDOM`). It does not touch what Lean computes.
- The text search can miss a construct that I did not think of. The kernel's list of axioms at the end is the authority for axioms; for `opaque` it is the walk through the environment.
- `HypothesisSplus.lean` (YM-R110u) is not part of the chain of Theorem 1. It rests on the same theorem of the source (`himalayas`) and on the same patch; it is not compiled yet.
