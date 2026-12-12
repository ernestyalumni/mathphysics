# YM-R134S. Offline evidence review for a short session

Allow 20 minutes. Work on the assigned frozen revision and read only. Use the provided absolute values of `SOURCE` for the pinned October project, `EVIDENCE` for the ledger evidence root, and `STAGED` for a new directory in external scratch. The tracker owner supplies the evidence manifest digest from the note. No Lean, Docker, models, measurements or network are needed.

1. Confirm the revision, the checkout pin and the manifest. Stop on the first mismatch, reporting the file, expected value and observed value. Never refresh a manifest.

```sh
git rev-parse HEAD
git -C "$SOURCE" rev-parse HEAD
cd "$EVIDENCE/YM-R134S"
sha256sum SHA256SUMS
sha256sum -c SHA256SUMS
python3 stage.py "$SOURCE" "$STAGED"
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
```

2. The upstream pin must be `3456e5e75cf8d4cd558955a5c7638fba2d68f464`. Compare the counts with the note. Open `RawWilson.lean` and verify that the same coupling appears in both partition functions, that only the short partition is squared, and that the raw inequality is frequent.
3. Trace a single reflected pair through `SliceOrders.lean`, `ClosedOrders.lean` and `NativeGeometry.lean`. Report the four source labels including the two adjoints, the reflection gap and the remaining gap. Check that both gaps and twice the block duration sum to the period.
4. Inspect `HaarData.lean`, `RowLimit.lean` and `SupportHeat.lean`. List all choices inside the accuracy quantifier. State whether any chosen mesh or eigenbasis depends on a coefficient for a fixed support. Distinguish the exact integral version from the frequent-mesh version.
5. Return the pin, manifest result, counts, line numbers for each finding and any concern. A passing check establishes consistency of these files. It supplies no new kernel run or evidence that a frequent strip bound actually holds.
