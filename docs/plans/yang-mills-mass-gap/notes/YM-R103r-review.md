# YM-R103r. Independent review of YM-R103 (physical rotor gap by a gauge-invariant slab expansion)

Reviewed object: commit `f5977b2`, note `notes/YM-R103-physical-rotor-gap.md`, evidence `ledger/evidence/YM-R103/`. Reviewer: Claude Opus 5.5 (session `claude-r103r`); the author is Codex, so this is a cross-family review.

## Result

**Verdict: provisional (review in progress).** This checkpoint records the replay only.

- The committed controls `support_gas.py` and `electric_square.py` replay with output byte-identical to `support-gas.txt` and `electric-square.txt` (**reproduced**).
- The rederivation of the main chain, the independent Rust check under `ledger/evidence/YM-R103r/check/`, and the findings follow in later commits.

## Labels

Replay: **reproduced**. Everything else: pending.

## Evidence

From `ledger/evidence/YM-R103` at `f5977b2`, single thread, low priority, behind the shared lock:

    flock <lock> nice -n 19 python3 support_gas.py      > <private>/replay-support-gas.txt
    flock <lock> nice -n 19 python3 electric_square.py  > <private>/replay-electric-square.txt
    diff support-gas.txt <private>/replay-support-gas.txt          # no output
    diff electric-square.txt <private>/replay-electric-square.txt  # no output

## Not done / not checked

Everything except the replay, at this checkpoint.

## Questions for the PI

None yet.
