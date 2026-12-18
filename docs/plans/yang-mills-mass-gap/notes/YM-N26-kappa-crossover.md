# YM-N26. The 1/45 crossover of the spectral estimate of κ in physical length, and one regulator check: design, code and validation

Claude Opus 5.5 (tracker name `claude-opus55-n26`), December 18, 2026. Packet assigned by the acting PI on local tracker item 13. Built on YM-N25 (its instrument, procedure and production result). Registration: `ledger/evidence/YM-N26/registration.md`, committed at `9c49a95e3` before any N26 stream existed, with addendum A (validation). The production runs (7.0 GPU-hours on the RTX 3060 and RTX 3070) are launched by the PI and are **not** part of this packet.

## Result

1. **A registered scan.** It asks where the spectral estimate of κ = 2 log(1 + g(n)) − log(1 + g(2n)) crosses 1/45 in physical length x = n a√σ, and whether N25's value at x ≈ 2.05 depends on the lattice spacing. It uses N25's instrument unchanged, at three points:
   - (a) β = 2.3235, n = 7, 14³ × 28 (x = 2.39);
   - (b) β = 2.3235, n = 8, 16³ × 32 (x = 2.73);
   - (c) β = 2.4108, n = 8, 16³ × 32 (x = 2.05, the G8 regulator, spacing 0.75 times N25's).

   Fixed in advance (registration sections 2–10):
   - seven streams of 12,600 s, 7.0 GPU-hours, seeds in a band checked unused;
   - per-point labels, with gate G3 set by the witness that applies at each x;
   - the crossover x* for 1/45 (M0 and MA; 1/80 descriptive), by log-linear interpolation in x with an explicit error formula, and what is reported if no point lies below;
   - the regulator rule: (c) at t* = 3 against N25 at t* = 2, the nearest physical times, |z| ≤ 3 for M0 and MA. The known bias of the 12% later physical time is stated (+0.7 combined errors);
   - ten predictions.
2. **The reducer was already general in L.** `dispersion_fit kappa` takes n from its arguments and L, T and the classes from the stream header. The audit of every L-dependent place found no hard-coded 12, 24 or 6 in the model (string tension, Nambu–Goto levels, flux keys, multiplicities, dispersions); only the selftest is fixed at L = 12, on purpose.
   - Added: optional arguments for the t* list and the G3 bound, and two small modes, `crossover` and `regulator`.
   - Old invocations are byte-identical. N25's production reduction rerun on its six streams reproduces the committed `reduction-kappa.txt` byte for byte, and so do N25's V1–V4 outputs.
3. **Validation W0–W9 passes as registered** (one desktop core, nice 19, 6 minutes in all):
   - flat synthetic streams at L = 14 and 16 recover their energies to 1.1·10⁻⁹ and the closed-form κ(M0) to 8·10⁻¹⁰;
   - continuum synthetic streams equal `predict` for every model and t* (t* = 4 included) to 2·10⁻⁹;
   - the continuum model is scale-invariant across n = 6, 7, 8 to 2·10⁻⁵;
   - an independent awk direct sum reproduces all 42 model parts at L = 14 and 16, the three-flux strings included;
   - a real 8³ × 16 run passes through both invocations consistently;
   - the crossover and regulator modes give the registered hand values.
4. **Prediction (registered, from N25's anchors).**
   - κ falls steeply with n at β = 2.3235: (a) M0 ≈ 0.011, MA ≈ 0.012, already below 1/45; (b) about 0.004.
   - The 1/45 crossover is bracketed by n = 6 and 7: x*_M0 ≈ 2.20 and x*_MA ≈ 2.24. The 1/80 crossover is near 2.36–2.38.
   - (c) is expected to give ESTIMATE_ABOVE_1/45 and REGULATOR CONSISTENT.
   - Why the fall is steep: n E_T grows with L (the torelon band drops by a factor of about 15 from n = 6 to 7), and the 0⁺⁺ band falls as e^{−m₀}.
5. **The second reducer.** The brief for Grok is written. It generalizes Grok's own N25 reducer: the geometry gate, the class counts, the t* list, the G3 bound and the two new subcommands, and lists the registered synthetic values at L = 14 and 16 that it must reproduce.

## Labels

| Statement | Label |
|---|---|
| Registration, procedure, commands, rules, budget | design (registered at `9c49a95e3`, addendum A) |
| Old outputs unchanged, N25 production reduction reproduced (W1) | **reproduced** (byte-identical; evidence below) |
| Synthetic recoveries W2, W3, scale invariance W4, awk sums W5, modes W7, W8 | **reproduced** (registered expectations met; no second-family review yet) |
| W6 real small lattice through both invocations | **reproduced** (consistency of the new argument path; κ values not a pass condition) |
| Predictions of κ at (a), (b), (c) and of x* | **conjectured** (inputs extrapolated from N25; glueball ratios from memory) |
| Model interpolation bias of x* (about +0.011 in M0, +0.014 in MA) | **conjectured** (from the continuum model, not from data) |
| The production result | not run |

## Evidence

All commands ran from a scratch directory with binaries built at the commit cited, pinned with `taskset` at nice 19. Outputs are in `ledger/evidence/YM-N26/validation/`, with stream digests in `STREAMS.sha256` and binary digests in `BINARIES.sha256`.

- **Timing** (registration section 5): `/usr/bin/time` around `dispersion_scan L 2L 2.3235 10 0 1 …` and `… 0 10 1 …`, `cpu epp`, at L = 12, 14, 16. Per measurement: 0.344, 0.673 and 1.194 s. N25's production rates scale these to 0.751 and 1.333 s per measurement for a desktop stream and 0.437 and 0.775 s for a laptop stream.
- **Seed band** 9260000000–9260000999: absent from `docs` and `Rust` of `master` and the 31 local `ym/*` branches, and from the file names and text contents of the private run folders and the coordination state (searches of December 18, 23:16–23:38 UTC).
- **W0.** `dispersion_fit selftest` and `Rust/exact-transfer` `ym_n23_free_kappa` → `w0-selftest.txt` and `w0b-n23-free-kappa.txt`, identical to N25's.
- **W1.** `w1-results.txt` (five parts, with digests). The production reduction `kappa 6 8` on the six N25 streams took 44 s on one core.
- **W2, W3.** `dispersion_fit synth <template> … flat 1.0 1.2 1.5 16` and `… cont <inputs> 16`, then `kappa 7 8`, `kappa 8 8` and `kappa 8 8 … 2,3,4` → `w2-*-kappa.txt`, `w3-*-kappa.txt` and `w3-*-predict.txt`.
- **W4.** `predict` at n = 6, 7, 8 with energies scaled by 6/n → `w4-scale-invariance.txt`.
- **W5.** `awk -f w5-direct-sums.awk` at L = 14, τ = 7 and L = 16, τ = 8 → `w5-*-awk.txt`, compared part by part in `w5-compare.txt`.
- **W6.** `dispersion_scan 8 16 2.3235 200 2000 2 9260000901 100 w6 cpu epp` (3.4 min), then `kappa 4 8` with and without `2,3,4 0` → `w6-*.txt`.
- **W7–W9.** `w7-crossover-regulator.txt`, `w8-g3-diff.txt`, `w9-fixture-cpu.sha256`.
- **Predicted crossovers** through the new mode, with N25's measured values and the predicted (a), (b): `crossover 1/45 2.05:0.0391320092:0.0010663375 2.391667:0.0112192426:0 2.733333:0.0039806551:0` gives 2.204751 (M0); the MA analog 2.240068; for 1/80, 2.362104 and 2.383394.

## Not done / not checked

- **The production and its reduction.** Not run, by design. The commands are in registration section 9; the reduction is in sections 6–8.
- **The second reducer.** Not written; the brief is `ledger/evidence/YM-N26/BRIEF-second-reducer.md`.
- **CUDA.** The `cuda` build of both programs compiles at the registration commit (addendum A7). It was **not run** on a GPU. `dispersion_scan` is unchanged from N25, whose CUDA build ran in N25's production. The N26 fixture differs from N25's in β and seed; its CPU reference is recorded (W9).
- **Gate G1** (L = 2n, T = 4n) is not enforced by the producer's reducer, which only prints L, T and n; the PI reads the line, and the second reducer is asked to reject (addendum A6).
- **Laptop timing at L = 14, 16.** Not measured; it is scaled from N25's 1.72 per-stream factor. Three laptop streams are one more than N25 ran; thermal throttling was not tested.
- **The crossover resolution.** Three points at one β, with the crossing expected between the first two. The log-linear interpolation error (about 0.01 in x in the model) is larger than the expected statistical error of x* (about 0.004). A finer bracket would need a further coupling at n = 6 or 7 (for example n = 7 at β ≈ 2.35, x ≈ 2.2, by the same scale interpolation).
- **The regulator check** is at x ≈ 2.05 only, and its rule compares physical times that differ by 12% (stated bias +0.7 combined errors). The equal-physical-time comparison (t* = 4 against 3) is about three times weaker and is descriptive.
- **The label at (a)** is not predicted beyond "not ABOVE". MB at t* = 3 may straddle 1/45 even if M0 and MA lie well below it.
- **Review.** No review by another model family yet.

## Questions for the PI

1. **The regulator rule** compares (c) at t* = 3 with N25 at t* = 2. These are the nearest physical times with useful errors, not equal physical times. If you prefer the equal-time comparison (t* = 4 against 3) as the rule, change it by an addendum before production. It is weaker: three errors are about half of κ.
2. **The budget.** It is 7.0 GPU-hours (3.5 h of wall time), leaving room for the build, the fixtures and the reduction inside 4 h. If the laptop throttles with three streams, the cut is the third laptop stream (l3, point (c)) before anything else.

## Resume here

- **Done.**
  - Registration `9c49a95e3` with addendum A.
  - Code: the t* list and G3-bound arguments of `kappa`, and the modes `crossover` and `regulator`.
  - Validation W0–W9, all passed.
  - The brief for Grok; the production commands (registration section 9).
- **Next, in order.**
  1. The PI gives Grok the brief. Its reducer is committed under `ledger/evidence/YM-N26/second/` before any N26 stream is read.
  2. The PI builds with `--features cuda` on both machines, runs the fixtures, runs `ym-mon -1`, claims both cards, and launches the seven streams (registration section 9).
  3. The PI reduces per registration sections 6–8, runs the second reducer, and compares the two per section 12. Then the result goes into this note.
- **If (a) comes out above 1/45** (against prediction 1), the crossover lies between n = 7 and 8, and (b) brackets it. If (b) is also above, the result is "x* > 2.73", and the next point is n = 9 or 10 at β = 2.3235 (18³ × 36 or 20³ × 40; about 6 or 9 times N25's cost per measurement).
