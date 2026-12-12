# YM-R148r | Independent replay of the long-period comparison

## Result

**Accept the conditional comparison with the qualifications below.** The Opus 5.5 reviewer requested a fresh isolated Lean run, chose eleven files for inspection, requested the registered checks and sampled the new transcript. It reproduced 85 compiled sources and 265 axiom reports. The new transcript is byte-identical to the one in YM-R148. All four corrupted copies failed validation. This resolves the outstanding independent replay of that packet within the scope of this review.

## Labels

**reproduced** for the run, transcript, parent portions and rejection tests. **kernel-checked** for the named declarations as audited in the original note. **conjectured** for use in any purported physical realization. The investigator supplied and maintained the constrained executor, recorded the run and committed the review. The report below is the separate reviewer's own account. No claim of independent implementation of the verifier or of a second Lean kernel.

## Evidence

The design in tasks/YM-R148r.md precedes the review. Both the failed and successful launches used an isolated executor limited to a single fresh replay and read-only source and log queries. The first stopped before compiling any module. The container process could not read an owner-only entry script. The first reviewer correctly declined to certify it. Its response SHA-256 was 97836655555b7c939cf0ffa0d94ec49f563073aea5794a6f776eef813ba36203. In a new staging area the public inputs and entry script were made readable, with the directories searchable. The data were mounted read-only. No theorem, validator or predicted output changed.

The second reviewer initiated the run at 06:27 UTC on December 12. It finished at 06:37 UTC. The image was claw-work/lean-agent:lean4.35.0-mathlib, image ID sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa. The invocation used no network or pull, a read-only container, no capabilities, no new privileges, one CPU and a temporary build directory. See the commands under “Reproduction and independent readings” in notes/YM-R148-long-square-tails.md for the source staging, kernel script and verifier. The Lean script runs only inside this image. In the following additional check the names stand for the original and fresh transcripts.

```sh
cmp ORIGINAL REPLAY
sha256sum ORIGINAL REPLAY
```

The byte comparison passed. Both digests are 1e054548b6f5565b2feb7c4b283ec9b9df2e00c4eaeab63a3d000efa9696ed29. Separately the executor required this exact SHA-256 after running verify.py. It ran the same verifier with each of the following four **different** inputs and required nonzero exits. Replace the first 2a84f6c4 with 2a84f6c5, replace the first propext with extra_axiom, delete the final PASS line, or duplicate that line. Each mutated copy was checked to differ from the original. The controls test the log validator. They do not validate the meaning of the formulas.

### Disposition of the four requests and statement audit

1. The digest comparison in the executor is mandatory. The packet's standalone verify.py prints the digest. Check it against the value above.
2. The precise image ID is given above. The log begins with Lean 4.35.0 and ends at line 437. The 72-source YM-R147 portion includes 212 reports. The next three sources contribute 15 reports shared with YM-R134B. This is a replay of that portion only. The last ten sources account for 38 reports, including the explicit YMR147.closed_eval at line 416.
3. The audit covers only the declarations with axiom reports. Each list is a subset of propext, Classical.choice and Quot.sound. This does not promote a review of one end theorem to a blanket statement audit of all preceding packets.
4. In ledger/evidence/YM-R134S/WilsonRows.lean line 24, transverse m expands to spatial (2*m) (2*m) (2*m). RawWilson.lean lines 19–43 compare the two time periods on that very same spatial box. The numerical comparison uses the exact strict cubic Taylor lower bound there. We do not rely on a decimal estimate of its slack.

The scope of the last paragraph of the report is the **returning** seed at physical couplings. At zero coupling the two normalized integrals are both one. The challenge is the joint frequent test on the tuned family. The mark lives on the longer observation box. The one-sided supplement in MeanTail uses another period for its second moment. It does not drop half of Bracket under the original SmallTails premise.

For the reviewer's last spectral check, take an index with positive band mass. The weighted positive integrals there satisfy a lower exponential bound with base strictly greater than the tested ratio. If no consecutive ratio exceeded that ratio, iteration would contradict the bound. Pick a strict intermediate base and one such consecutive pair. Continuity gives a neighborhood with the same strict comparison and a common positive lower bound for the denominator, after shrinking. Log convexity keeps the ratio above that base at later indices. Integration on this neighborhood contradicts the averaged upper bound. This justifies the neighborhood step without assuming continuity of a limiting ratio.

### Reviewer record

The following is the original report of the successful reviewer, with its own wording and estimates. The SHA-256 of the standalone report is 1c776ea986eeac6e46a1054b179ef153e5a0f165cccbf5c858c43046110a5c7b. The qualifications above govern the disposition.

````text
# YM-R148r: Independent replay and audit of the long-period comparison

**Verdict:** I accept the conditional comparison, with four minor changes. The single replay passed. Validation confirmed the packet's transcript digest, all registered counts and the three allowed axioms. All four negative controls were rejected.

## 1. Actions I initiated

1. One `fresh_replay` launch, made first. The executor reported an isolated offline run on the fixed 4.35.0 image, digest `sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa`.
2. `source` reads of `check.sh`, `verify.py`, `SupportLong`, `Perturb`, `TraceTail`, `Clamp`, `JointMass`, `BoundedStep`, `MeanTail`, `PhysicalUI` and the dependency `RawWilson`.
3. Fourteen `progress` checks: running at 9, 15, 26, 28, 30, 34, 42, 49, 56, 63, 70, 77 and 84 modules, then **SUCCESS with 85 completed modules**.
4. One `validate` call.
5. Two `reports` samples: lines 1–12 and 370–437.

## 2. Boundaries of this executor

- The investigator built the staging (`add.py`, the stage script), the isolation, the parent logs and the four negative controls. I could not inspect the executor's internals, the archived parent transcripts or the mutated log copies. I saw only the tool's PASS and "rejected" lines.
- I did not compile anything myself, change any file or run my own mutation.
- I did not read these definitions: `Fits`, `increment`, `atLag`, `diff`, `exclude_interval`, `every_ratio`, `ratio_of_frequent`, `measured_step`, `wilson_graph_margin_wide`, `transverse`. My statements about them rely on how they are used.

## 3. Results reported by the tools

`validate` output:

- `PASS 72 shared source digests and 212 shared reports`
- `PASS 3 bounded-source digests and 15 reports`
- `PASS 85 sources, 265 reports, 1e054548b6f5565b2feb7c4b283ec9b9df2e00c4eaeab63a3d000efa9696ed29`
- The four negative controls (`alter_source_hash`, `substitute_axiom`, `drop_final_line`, `add_trailing_line`) were all **rejected**.

The digest matches the packet character for character. The transcript has 437 lines, which equals 1 + 2·85 + 265 + 1. Line 1 is the exact Lean 4.35.0 version string (commit `eb6cafb7…`), and line 437 is `PASS 85 files`. Line 416 contains the explicit `YMR147.closed_eval` report.

Every YMR148 report on lines 379–436 lists a subset of {propext, Classical.choice, Quot.sound}. `fit_lag` (line 400) uses only `[propext, Quot.sound]`. Sample source digests: `Perturb.lean` `1809ece1…a993` and `SupportLong.lean` `f6c81939…bbf`. No differences from the predictions appeared, so there was nothing to record before interpretation.

## 4. Verifier audit (my analysis)

- **`verify.py` lines 41–57** check each source digest in order, each report name and its axiom subset, each `CHECKED` line, that the transcript ends exactly with `PASS N files`, and the totals 85/265. This explains why each of the four controls is rejected.
- **Lines 58–77** compare the leading 1+144+212 lines with the R147 log, and the following blocks with the R134B log, after confirming the pinned digests of both parent logs.
- **Gap:** the script only *prints* the transcript SHA-256 (line 78). Whole-transcript byte identity therefore depends on the investigator's harness, or on a reader comparing the printed hash by eye, as I did.
- **`check.sh`:**
  - Line 78 forbids `axiom` only at the start of a line, so `private axiom` would pass this filter.
  - Lines 87–98 do catch any non-allowed axiom, but only for declarations that are `#print`ed.
  - Line 84 rejects warnings only in the R139+ groups.

## 5. Source lines and quantifier audit (my analysis)

- **`Perturb` lines 16–24:**
  - `SmallTails` has the form ∀ε>0 ∃A>0 ∀ᶠr. The height may depend on ε but not on the regulator, as claimed.
  - `Bracket` has the form ∀ε>0 ∀ᶠr (J_j ≤ x+ε ∧ y−ε ≤ J_{j+1}). Both bounds refer to the same j.
- **`Perturb` lines 37–49:** I checked the paper arithmetic:
  - y ≤ J_{j+1}+ε ≤ J^cap_{j+1}+3ε ≤ q²J^cap_j+7ε ≤ q²(x+3ε)+7ε ≤ q²x+10ε, using q²≤1.
  - The four lag-error halves used (`a.1,a.2,c.2,d.1`) are exactly what this needs.
  - In `remove_cut` (lines 51–71), ε = excess/11 > 0 gives 11ε ≤ 10ε, a contradiction.
  - One regulator is taken from the frequent seed set intersected with eight eventual sets (lines 60–64). This matches the order "choose ε, then A, then the regulator".
- **Lag zero:** `TraceTail` lines 53–60 get the case t=0 from the hypothesis 1+t+1 ≤ 2n. `finite_cut` needs only t ≤ N.
  - Paper check of `Clamp` `product_loss`: 2(|x||y|−ab) ≤ |x|²−a²+|y|²−b² is equivalent to (a−b)² ≤ (|x|−|y|)², which is `radii_contract`. Correct.
  - `JointMass` lines 81–95 show that both marginals equal the normalized diagonal of K^N.
- **Periods:**
  - The observations use period `2*n` (`TraceTail` line 48).
  - `RawWilson` lines 20–23 compare `wilson m,2m,2m,2m` squared with `wilson 2m,2m,2m,2m`. The two unmarked integrals therefore have different time extents, m and 2m, as the packet states.
  - The 53/50 < e^{99/1699} step (line 25) has a margin of only about 1.5·10⁻⁶. It is checked by the kernel with exact rationals, so this does not matter.
- **Target interval:** `SupportLong` line 55 uses `Ioc 0 b` with a strict `<`, so there is no claim at zero or at the threshold. `long_band` needs no separate β≥0 hypothesis because `remove_cut` takes it from the seed.
- **The short-period supplement:** `MeanTail` lines 52–64 (`from_integrals_bracket`) require only the one-sided bound X_j ≤ J_j+e, plus a mean-square bound on `meanSquare (β r) (f r)`. Those are separate hypotheses, absent from `long_band` and `long_words`. This matches the packet's separation.

## 6. My counterexample attempt

I tried to show that the upper half of (1) alone suffices. It does not:

- Take f ≡ 0, which is continuous and therefore a valid `Test`.
- Then every J_j is 0 and every tail is 0, so SmallTails holds with any A.
- Take μ to be Lebesgue measure on [0,1] and σ_i = δ_E with 0 < E < log(100/99)/(2L).
- Then D_j(i) = e^{−2LjE}(1−e^{−2LE}) > 0 is constant in i, hence continuous and integrable.
- The upper half, J_j ≤ X_j+ε, holds for all j, yet σ_i((0,E]) = 1.

So the lower half, X_{j+1}−ε ≤ J_{j+1}, is essential. In this example it fails: X_{j+1} > 0 = J_{j+1}. The theorem survives the test, and the attempt confirms that both opposite comparisons are needed.

A second attempt let the height A depend on the regulator. The quantifier order in `SmallTails` blocks this.

## 7. Exclusion step, checked on paper

`every_ratio` is unread, so this is my own reasoning. Suppose some σ_i charges (0,b]. Then the ratio D_{j+1}(i)/D_j(i) increases in j toward a limit of at least e^{−2Lb} > q². By continuity of each D_j, there is a neighborhood U and an index j₀ beyond which the ratio stays above some r > q². Because μ(U) > 0, this gives X_j ≥ c·r^j, which contradicts `sparse_upper`. This is why the packet needs both continuity and full support of μ.

## 8. Requested changes

1. Pin the expected transcript SHA-256 inside `verify.py`, or state clearly that the investigator's harness enforces byte identity.
2. Record the image digest above in the packet.
3. Widen the `check.sh` keyword filter to catch modifiers before `axiom`, or state that only `#print`ed declarations are audited.
4. Add one sentence in the packet linking `seed_iff`'s `transverse m` to spatial side 2m. I did not verify this link.

## 9. Independent limits

This review covers the conditional comparison only. Remaining gaps:

- The returning seed is not proved for any coupling.
- No physical word is shown to satisfy SmallTails or the bracket. The supplied σ may be the zero family.
- A successful build does not identify the target measures with any physical spectral measures.
- My statements about unread definitions are inferences from how they are used.
- The negative controls and the parent comparisons were run by the investigator's validator. I observed only their outcomes.
````

## Not done / not checked

GAP: the replay does not supply the frequent Wilson premise, a nonzero physical target, a physical square-tail estimate or the required identification of energy measures. The investigator's controls and executor were not independently reimplemented. The report lists the definitions the reviewer did not open.
