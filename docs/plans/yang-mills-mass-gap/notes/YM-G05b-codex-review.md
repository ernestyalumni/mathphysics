# YM-G05b independent review

## Result

**REVIEW changes** on the draft documentation. I accept the committed named-family theorems. The proof constructs the realized run with exactly the named family. An independent caller takes the recurrence hypothesis for that family at one length and axis. It returns the selected rows, continuum limit, single phase, diagonal clustering, and a positive spectral cutoff on the same hierarchy. The purity estimate on the selected trajectory remains open.

The uncommitted author note `notes/YM-G05b-named-family.md` was read on 2026-12-06 UTC, with SHA-256 `1e9fffb1b92dc4a57b9e0dee6a38ba1e3af91b7382c15552ad20d310bfb3bb71`. Its two requested prose changes are:

1. Line 103 restricts proofs about the named family to the choice's stated conjuncts and the public realization. The native run also exposes `makes.wilson`, `tuning` and other retained data. Scope that sentence to the facts used by the example caller. The independent `shared_coarsest` theorem gives a concrete additional fact.
2. Lines 64–66 describe the invocation as starting in the evidence directory, but the displayed command starts with `ledger/evidence/`. Give the plan directory as the working directory or invoke `bash check.sh` from the script's own directory. Add the protocol's brief **Resume here** handoff when finalizing the note.

## Labels

**Kernel-checked** for the six author declarations and the two independent review declarations, under the hypotheses in their signatures. **Reproduced** for the proof-body comparison, object/log inventory and axiom audit. **Inconclusive** for establishing the purity premise or comparing limits of different requests.

## Evidence

The implementation under review is `mathphysics@d77fbab:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G05b/NamedFamily.lean`. The comparison target is `mathphysics@36f58e9`. November citations refer to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/`.

1. `YM-O10/ExistencePeriods.lean:30–31` chooses one `Legato.Run`. `YangMills/WilsonProof/WilsonBridge.lean:11` and `YangMills/PerturbativeMatching/NativeLattice.lean:12–22` give the public family from that run, including its own couplings and insertions. A line-by-line comparison of the 71-line dyadic proof at the two mathphysics revisions found one change in line 61 of the proof body. The very same construction pair gains the proof `rfl` of its family equality. The proof uses the same request-dependent selector formula. This identifies the family of the newly exhibited witness and does not assert an equality involving an arbitrary witness taken from the older existential. The two `*_of_named` declarations compile at the exact `type_of%` theorems from G05.
2. The outer existential fixes the reference and run. For each positive integer \(L\) and each single axis \(a\), the premise requires arbitrarily large compatible volume indices \(i\) with arbitrarily large good \(N\) *in that same row*. `YM-G05/PeriodicSeed.lean:18–39` uses rotational invariance to recover the four-axis short costs and obtains nonnegative coupling from the realized trajectory. `YM-G05/PhaseExistence.lean:23–42` and `NamedFamily.lean:146–155` convert recurrence into a strictly increasing \(p\) whose every row is good. Different rows may use different cutoff subsequences. The hypothesis assumes neither eventual success at every cutoff nor purity for every realized family.
3. The returned subsequence of volume indices is \(p\circ(\mathrm{run.refine}\ p\ hp).\mathrm{indices}\). `YangMills/VolumeLimit.lean:9–16` defines its hierarchy, and `YangMills/Existence.lean:20–31,39–46` supplies the same lookup in `Construction.Realizes`. The companion's selected-limit clause and conditional gap have this hierarchy as the literal last argument. Its inner lattice data and point table come from the realization in the proof. The theorem states those witnesses existentially. `YM-O10/GapForm.lean:134–139` quantifies orthogonal-to-vacuum vectors in the hierarchy's theory and in each sector of one phase reconstruction.
4. In `ledger/evidence/YM-G05b/ReviewProbe.lean`, `YangMills.ReviewG05b.joint_caller` packages one returned request, its recurrent rows, the fixed point table, the continuum limit, `SinglePhase`, `DiagonalClustering`, and a positive \(b\) with `GapAbove`. It chooses \(b=\log(45/44)/(2L)\), which satisfies \(44/45<e^{-Lb}\). The caller applies the two-copy equivalence to precisely the reconstructed data and phase-correlation law of this limit. It uses just the named-family hypothesis. The independent theorem `shared_coarsest` also reads the common coarsest coupling directly from the named native run, illustrating which structural data remain available.
5. I inspected all seven nonempty compiled objects and their individual reports, matched the 28 requested declarations against the 28 reports and checked that the archived aggregate matches the committed audit byte-for-byte. The six author declarations were independently re-elaborated from the text with warnings as errors. A further run checked that exact source and the review caller together in one input, removing the caller's import of the author object. All eight reports matched the separate runs. Every author and reviewer declaration reported only `propext`, `Classical.choice` and `Quot.sound`. No `sorry`, custom axiom or unsafe proof occurs in the companion. As a negative control, the same compiler options returned status 1 on a disposable declaration using `sorry` and its axiom report contained `sorryAx`.

The review reused the compiled, pinned November existence closure, the YM-O10 chain and the author's six compiled dependencies. From the repository root use the following with `NOVEMBER_LIB`, `O10_CHAIN` and `G05B_OBJECTS` pointing to those inputs and `YM_LEAN_WORK` pointing to the matching Mathlib build. The three added mounts are read-only. The checker reads the module on standard input.

```sh
plan=docs/plans/yang-mills-mass-gap
export YM_LEAN_TTY="-i --read-only --cpus=0.7 --memory=4g --memory-swap=4g -v ${G05B_OBJECTS}:/named:ro -v ${O10_CHAIN}:/chain:ro -v ${NOVEMBER_LIB}:/nov:ro"
dir="$plan/ledger/evidence/YM-G05b"
{ cat "$dir/NamedFamily.lean"; tail -n +2 "$dir/ReviewProbe.lean"; } |
  "$plan/bin/ym-lean" offline lake env sh -c 'export LEAN_PATH=/named:/chain:/nov:$LEAN_PATH; exec nice -n 15 lean -j1 -DwarningAsError=true --stdin'
```

The reviewer output is `ledger/evidence/YM-G05b/review-audit.txt`.

## Not done / not checked

This review used existing lower-level objects. It did not repeat the complete November build. The theorem supplies a conditional result for a selected volume refinement. A proof of the finite-volume purity hypothesis or uniqueness of every permitted volume limit would require further arguments.

## Resume here

Use the named premise for a trace-ratio estimate at one fixed length and axis, with the outer and inner recurrence as stated. Keep the selected volume request in scope when combining spectral and clustering consequences.
