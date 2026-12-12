# YM-R134B. Three independent reviews without Lean

Allow 20 minutes per card. Use a frozen checkout supplied by the tracker owner. Read only, with a new external scratch directory for card 1. No network, Docker, models, Lean runs, measurements or changes to any checkout are needed. Each reviewer should return a short report with the revision, exact line numbers and any counterexample or unresolved step. Keep private paths out of the report.

## 1. Check the manifest and the transcript

Use the supplied absolute values of `SOURCE` for the October input, `EVIDENCE` for the ledger evidence directory, and `STAGED` for a fresh scratch directory. Reserve a separate new directory `TRIALS` beside it for edited copies of the transcript. Read the expected manifest digest from the R134B note. Stop at the first mismatch. Never refresh a hash on a review run. Compare the manifest before executing scripts from it.

```sh
git rev-parse HEAD
git -C "$SOURCE" rev-parse HEAD
cd "$EVIDENCE/YM-R134B"
sha256sum SHA256SUMS
sha256sum -c SHA256SUMS
python3 stage.py "$SOURCE" "$STAGED"
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
python3 test-log.py "$EVIDENCE" "$STAGED" lean-audit.txt "$TRIALS"
```

The October pin is `3456e5e75cf8d4cd558955a5c7638fba2d68f464`. Expect 70 source hashes and 230 axiom reports, including 87 in the 20 new modules. Compare the log digest with the note and require eight `REJECT` lines from the edited copies. Give the exact discrepancy if any. Passing means internal consistency of the provided evidence. A static check cannot reproduce a kernel run or detect a forged coherent transcript.

## 2. Check the filter and the two shifts

Read `BoundedCluster.lean` lines 21–79, `UnitHeat.lean` lines 21–49 and `../YM-R134S/RawWilson.lean` lines 19–23. List the quantifiers in `bounded_cluster` and compare them with `cluster_on`. Say which filter sees an eventual strip and which sees only a frequent one. State whether the choice depends on the coefficient vector. Describe one situation in which identifying the cluster with a physical limit would require a separate argument.

Using `UnitSlice.lean` and `DiagonalWords.lean`, write both word lengths at shifts zero and twice the strip length. Identify the single-step separation in the reflected fourth moment. Check the order of the adjoints against `../YM-R134S/SliceOrders.lean` lines 18–29. In particular, show what the zero-shift pair measures. Return the arithmetic and any error.

## 3. Try to invalidate the elementary plaquette conclusion

Read `FullAction.lean` lines 20–26 and 51–122, `TranslateAction.lean` lines 80–127, `CutMean.lean` lines 68–117 and `ColdLimit.lean` lines 24–80. Track the powers of the event mass through the logarithm, the factor for the total number of sites, the sign of the exponential and the orientation of each price. Explain whether the argument needs equal side lengths or a quantitative estimate of the small-ball mass.

Inspect `UnitCollapse.lean` lines 26–42. Identify which hypothesis keeps the sampled denominator away from zero eventually at fixed regulator. State precisely the conclusion about centered forms and whether it extends to a coefficient or loop size growing with the regulator. Distinguish the assumptions of `Cold.forced_trivial` from those of `Cold.no_plaquette_signal`. Do not infer a mass gap from a zero limiting covariance.
