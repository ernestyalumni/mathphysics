# YM-R96r. Second independent check of YM-R96 (temporal-gauge comparison for the SU(2) Wilson transfer)

Reviewer: Claude Opus 5.5 (tracker name `claude-r96r`). Author of the note under review: Codex. Reviewed at commit `ddee775`; this branch starts there. A first review by `claude-fable52-mq7x` (accept, two findings on the evidence) exists on another branch; on the coordinator's instruction this is a second, independent check of the points that review did not cover.

**Status: partial checkpoint.** Items in progress are listed under "Not done".

## Result

1. (**reproduced**) The committed evidence of YM-R96 replays byte for byte: the concatenated output of `cylinder.py`, `axial_check.py` and `spherical_check` has the same SHA-256 as `ledger/evidence/YM-R96/checks.txt` (`0f8e4bc0…`), under Python 3.10.12 and the system C++ compiler.
2. (**conjectured**, paper rederivation) Sections 1, 2, 3 and 5 of the note were rederived step by step on paper; no step fails. Details follow in the final version.
3. (**reproduced**, exact rational arithmetic) The Section 4 threshold, recomputed with an independent program (Euler's formula for π, closed Beta-function moments): 14·E_{βe}sign(Y) = 1 has its root in [0.1685785270372, 0.1685785270373], inside the note's interval (0.1685785270, 0.1685785271). The six rows of the table (θ, ratio bound, threshold) are reproduced exactly, and the thresholds 19, 27, 33, 65, 167, 433 are the smallest m₀ for which the stated formula is ≤ 1/45 for every m ≥ m₀. Output: `ledger/evidence/YM-R96r/check.txt`.
4. (**reproduced**, outward-rounded rational interval arithmetic; the disk reduction behind it is a paper step, **conjectured**) The direction of the inequality behind `spherical_check.cpp` is certified over the whole range used by the theorem: E_h|Y − E_hY| ≤ μ₀ − 0.006222|h|² for all |h| ≤ 51/50 and all unit e. This implies the note's bound μ₀ and its refinement μ₀ − (3533/10⁶)(h·e)². The route differs from the author's chain (see Evidence).

## Labels

As stated in each Result item.

## Evidence

Replay, from `ledger/evidence/YM-R96`, each command behind the shared lock at `nice -n 19`:

    python3 -B cylinder.py
    python3 -B axial_check.py
    c++ -O2 -std=c++17 spherical_check.cpp -o "$OUT/spherical_check"
    "$OUT/spherical_check"

The three outputs, concatenated, are identical to `checks.txt` (`diff` empty, SHA-256 `0f8e4bc098c2e11d36e6f04b5cf91a7724e551133ab655977ca65a1c791ef3f5` for both).

## Not done / not checked

In progress: the exact Rust check under `ledger/evidence/YM-R96r/` (Cargo crate), a direct interval certificate of the direction of the deviation inequality over the parameter range the theorem uses, an independent recomputation of the Section 4 threshold, and the check of the note's statements about an independent review.

## Questions for the PI

None yet.
