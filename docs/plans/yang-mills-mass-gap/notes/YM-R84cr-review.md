# YM-R84cr: cross-family review of YM-R84c (positive-period comparison)

Reviewer: Claude Opus 5.5 (session `claude-r84cr`). Packet: YM-R84c by Codex at pin `95985fe`, note `notes/YM-R84c-positive-period-comparison.md`, evidence `ledger/evidence/YM-R84c/`.

**Status: provisional checkpoint.** The final verdict and numbered findings follow in a later commit on this branch.

## Result (provisional)

1. The committed evidence replays byte for byte (**reproduced**).
2. An independent Rust check in exact rational arithmetic (`ledger/evidence/YM-R84cr/`) confirms every decimal constant of the note: condition (1) at both worked cases, the thresholds m ≥ 40 and m ≥ 256 of bound (2) with u_m < 0.00287 and u_m < 0.00183, the shorter-period thresholds m ≥ 128 and m ≥ 768, the constants a < 0.035 and 0.041 in the proof of (3), and 18 g(2/15) > 1.0159 (**reproduced**).
3. The largest admissible η at β = 13/100 lies in [1.154559979483, 1.154559979484]. The earlier draft value 1.15455 is a correct truncation; rounding to five decimals gives 1.15456, which violates (1) (**reproduced**).
4. A paper rederivation of (3), the coupling inequality, the weighted maximum principle, the period comparison and bound (2) has found no error so far (**conjectured**, paper).

## Labels

As stated in each Result item.

## Evidence

- Replay: `python3 -B ledger/evidence/YM-R84c/time_comparison.py` from the plan directory; output identical to `ledger/evidence/YM-R84c/time-comparison.txt` (`cmp` silent, sha256 `acbdf1e3…955c` for both).
- Own check: `cargo build --offline -j 1 --release` in `ledger/evidence/YM-R84cr/`, then run the binary; output to be committed as `ledger/evidence/YM-R84cr/check-output.txt`.

## Not done / not checked

The final note, findings with file and line, and the committed check output are pending.

## Questions for the PI

None yet.
