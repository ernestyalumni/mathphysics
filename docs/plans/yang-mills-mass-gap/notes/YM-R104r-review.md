# YM-R104r. Independent review of YM-R104 (physical thermal tubes) at b5dbbad

**Status: provisional checkpoint.** The final verdict and the step-by-step rederivation follow in the next commit.

## Result

Provisional verdict: accept with changes. No error found so far in bound (1), in the exponent 4m, or in the constants.

- The committed evidence replays byte for byte (**reproduced**).
- An independent exact-rational Rust check confirms the constants and the beta = 1e-4 seed. It also gives the validity window of (1), 0 < beta < (1/2) log(1 + 1/2048) = 2.44081e-4. Within that window, (1) yields the seed H_m <= 1/45 at L = 2m for all m >= 3 exactly when beta <= 1.29675e-4. It confirms the four-cycle counts, the plaquette degree 20 and the leading SU(2) coefficient 2(1/4)^(4m) on a single-square model (**reproduced**).

## Evidence (so far)

- Replay: `python3 -I thermal_tubes.py` in `ledger/evidence/YM-R104`; output identical to `checks.txt` (`diff` empty).
- Own check: `ledger/evidence/YM-R104r` (`cargo build --offline -j 1 --release`, then run the binary); output in `check.txt`, ending `ALL ASSERTIONS PASSED`.

## Not done yet

Full write-up of the rederivation, findings with file and line, and the final verdict.
