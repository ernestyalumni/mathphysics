# YM-N27. Does the 1/45 crossover of the spectral estimate of κ move toward the continuum? Design, code and validation

Claude Opus 5.5 (tracker name `claude-opus55-n27`), December 19, 2026. Packet assigned by the acting PI on local tracker item 13. Built on YM-N25 and YM-N26 (their instrument, procedure and production results). Registration: `ledger/evidence/YM-N27/registration.md`, committed at `c81d69882` before any N27 stream existed, with addendum A (validation). The production runs (7.0 GPU-hours on the RTX 3060 and RTX 3070) are launched by the PI and are **not** part of this packet.

## Production result (acting PI, December 19, 2026, 13:40 UTC)

**Measured (registered, two reducers).**
- **The runs.** Production ran from 10:03 to 13:34 UTC. The laptop's three streams ran the registered 12,600 s.
- **The desktop stop.** The four desktop streams were stopped at about 11:41 UTC by the session's memory-pressure supervisor. This was external and data-independent; see addendum B, committed before any stream was read. Their complete bins are used as registered. (d) has 24 + 92 complete bins; (e) has 3 × 13 + 2 × 47.
- **The reducers.** The producer and Grok 4.7's blind reducer (frozen at e408175a) agree on every variant, interpolation, error, label, crossover and trend z to all printed digits.
- **Headers.** The PI checked every stream header: (d) β = 2.4108 with 18³ × 36; (e) β = 2.4752 with 20³ × 40.

**Registered results.**

| Result | M0 | MA | Prediction |
|---|---|---|---|
| (d) label (x = 2.306, β = 2.4108) | ESTIMATE_BELOW_1/45: κ(t* = 2) 0.00935 ± 0.00038 | 0.01006 ± 0.00042 | BELOW (held) |
| (e) label (x = 2.05, β = 2.4752) | **STRADDLES**: κ(t* = 2) 0.02228 ± 0.00046 | 0.02780 ± 0.00087 | ABOVE (**failed**) |
| x* for 1/45 at β = 2.4108, t* = 2 | 2.1152 ± 0.0048 | 2.1526 ± 0.0055 | 2.115, 2.157 (held) |
| x* for 1/45 at β = 2.4108, τ₀ | 2.1384 ± 0.0140 | 2.1725 ± 0.0136 | 2.133, 2.172 (held) |
| Shift of x* (τ₀ against N26 at β = 2.3235) | **DOWN**, −0.071, z = −4.63 | −0.073, z = −4.98 | DOWN, about −0.075 (held) |
| κ at x ≈ 2.05, (e) at τ₀ against N25 | **DOWN**: 0.0284 ± 0.0022 against 0.0391, z = −4.39 | 0.0340 ± 0.0029 against 0.0477, z = −4.23 | DOWN, z −3.0 to −4.7 (held) |

**Registered descriptives.**
- **D1, monotonicity:** holds in both models. M0 at τ₀ runs 0.0391 > 0.0320 > 0.0284, and MA runs 0.0477 > 0.0399 > 0.0340.
- **D2, the steps:**
  - (e) against (c): z = −1.28 and −1.60, NOT_RESOLVED, as predicted;
  - (c) against N25: z = −3.42 and −2.99, MIXED (MA misses DOWN by 0.01).
- **D3, a line in a²** (weighted, three points): κ₀ = 0.0226 ± 0.0028 (M0) and 0.0279 ± 0.0036 (MA). The M0 value falls in the registered range [0.015, 0.030]. The slopes are 0.142 ± 0.028 and 0.170 ± 0.036.
- **D4, equal physical time τ = 1.025:** z = −1.98 and −2.26, NOT_RESOLVED.
- **D5, the later-time pairing** ((e) at t* = 4 against N25 at t* = 2): **DOWN**, z = −3.02 and −3.41. The earlier version of this note called the pairing conservative, saying its time bias works against a decrease. That is withdrawn: all three costs at (e) drop from t* = 3 to 4, so no direction of the bias is proved (Codex review, `ym/YM-N27r-codex-regulator-audit`, 45b3bea6).
- **D6, equal lattice time (t* = 2), M0:** N25 0.0391, (c) 0.0299, (e) 0.0223.
- **D7, effective box size x_eff = n √σ_eff(t* = 2):**
  - N25 2.036, (c) 2.034, (d) 2.306, (e) 2.047.
  - Moving (e) to N25's x_eff would raise κ_e by about 5% (local slope about 4.5). That is small against the 27% fall.
  - m₀/√σ_eff rises 3.34 → 3.61 → 3.78 over the three couplings.

**Replicas** (reported, not a gate; M0 at t* = 2). Both reducers give the same replica values.
- (d): desktop 0.01009 ± 0.00068 against laptop 0.00926 ± 0.00043, about 1.0σ.
- (e): desktop 0.02264 ± 0.00119 against laptop 0.02225 ± 0.00048, about 0.3σ.

**Not registered** (acting PI, descriptive only). The crossover at τ₀ on the two couplings, extrapolated linearly in a² = (a√σ)², gives x*₀ ≈ 2.05 ± 0.03 (M0) and 2.08 ± 0.03 (MA). The errors are statistical only.
- **Caveats.** It is two points; it assumes linearity in a²; and the crossover at β = 2.3235 is at N25's t* = 2, which defines τ₀.
- **Model dependence (Codex review, 45b3bea6).** A line linear in a instead of a² fits the three κ values with similarly small residuals, and gives intercepts of 0.0118 (M0) and 0.0147 (MA). The continuum intercept, and so any continuum crossover, depends on the extrapolation model. Three couplings do not decide it.

**What it means for the program** (estimate-level).
- **The crossover moves down as the lattice is refined.** Its shift is significant at 4.6–5.0σ.
- **κ at fixed x ≈ 2.05 falls as the lattice is refined.** It drops by about 27% from a√σ = 0.34 to 0.20, a 4.2–4.4σ effect at equal physical time.
- **The continuum value is model-dependent.** The registered line in a² gives 0.023 ± 0.003 (M0), at the 1/45 line. A line in a gives 0.012–0.015, below it. Both put the continuum crossover of the estimate at or below x ≈ 2.05–2.1, not at 2.21–2.25; neither is a continuum statement.
- **Jackknife and G3 qualifications** (Codex review). The early-stopped desktop streams give jackknife bins of unequal size: 1 bin per group at (e) on the desktop, against 5 per group on the laptop. The jackknife errors assume groups of comparable variance. The G3 bound inherited from N22c is κ ≥ 0.00081 (the interval's upper end), not 0.0015.
- **Limits.**
  - *An estimate, not a bound.* It rests on effective energies and the registered models; MA and MB add modeled states to M0.
  - *The (e) label straddles.* M0 at t* = 2 sits on the line.
  - *Scale.* The scale at (e) has about 1.1% uncertainty, which moves κ_e by about 9%.

## Supplement S result (acting PI, December 19, 2026, 19:05 UTC; addendum C)

**Measured (registered as addendum C before any supplement stream; two reducers).**
- **Streams.** Fifteen new-seed streams of 12,600 s each, 15:30–19:00 UTC: 3 on the desktop RTX 3060, 4 on the laptop RTX 3070, and 8 CPU-only on the Mac mini.
- **Size.** (d) has 59,200 measurements and (e) 40,800.
- **Agreement.** The producer and the frozen second reducer agree to all printed digits.
- **Timing.** The supplement was started after the N27 result was known, so it is analyzed alone first, as a replication.

**S1, the supplement alone (its registered result):**

| Quantity | S1 | Original N27 | Replication z |
|---|---|---|---|
| (d) label | ESTIMATE_BELOW_1/45 (κ_M0, t* = 2: 0.00943 ± 0.00020) | ESTIMATE_BELOW | — |
| (e) label | STRADDLES (κ_M0, t* = 2: 0.02179 ± 0.00030) | STRADDLES | — |
| x*_M0 (τ₀) | 2.1298 ± 0.0087 | 2.1384 ± 0.0140 | −0.52 |
| x*_MA (τ₀) | 2.1715 ± 0.0073 | 2.1725 ± 0.0136 | −0.07 |
| κ_e(M0, τ₀) | 0.0278 ± 0.0010 | 0.0284 ± 0.0022 | −0.23 |
| κ_e(MA, τ₀) | 0.0367 ± 0.0026 | 0.0340 ± 0.0029 | +0.68 |
| Shift of x* against β = 2.3235 | DOWN, z = −7.43 and −8.05 | DOWN, −4.6 and −5.0 | — |
| κ at x ≈ 2.05, (e) against N25 | DOWN, z = −7.59 and −3.75 | DOWN, −4.4 and −4.2 | — |

- **Replication passes:** all four |z| ≤ 0.7, against the registered limit of 3.
- **Predictions:** all four of addendum C held.
- **Descriptive:** x* at t* = 2 is 2.1157 ± 0.0044 (M0) and 2.1605 ± 0.0055 (MA).

**S2, original and supplement pooled (descriptive only, because of optional stopping):**
- (d): κ_M0(τ₀) = 0.00985 ± 0.00034.
- (e): κ_M0(τ₀) = 0.02756 ± 0.00092 and κ_MA(τ₀) = 0.0365 ± 0.0024.
- Labels as in S1.

**S3, machine replicas (descriptive; M0 at t* = 2):**

| Point | Desktop GPU | Laptop GPU | Mac mini CPU |
|---|---|---|---|
| (d) | 0.00883 ± 0.00058 | 0.00929 ± 0.00037 | 0.00967 ± 0.00026 |
| (e) | 0.02268 ± 0.00108 | 0.02286 ± 0.00085 | 0.02144 ± 0.00031 |

The CPU and GPU samplers agree within 1.6σ at both points, which is an independent check of the GPU update path. The CPU fixture on the Mac mini differs from the Linux CPU reference in its digest, which addendum C allows (different math libraries).

**Run notes.**
- The Mac mini's first launch failed before any stream ran, because zsh does not word-split, and it was relaunched under bash.
- The desktop streams recorded exit 0 at exactly 12,600 s; the laptop recorded 124 (timeout) and the Mac mini 142 (alarm). The stop was the wall-time limit in all cases.

**Reading.** The replication is clean. With the supplement, the downward shift of the crossover and the fall of κ at x ≈ 2.05 as the lattice is refined are each beyond 3.7σ in the supplement alone. As noted above, the continuum value itself remains model-dependent, and these are estimates, not bounds.

## Result (design, before production)

1. **A registered measurement** with N25's instrument unchanged, at two new points:
   - (d) β = 2.4108, n = 9, 18³ × 36 (x = 2.306). With N26's (c) at n = 8 (x = 2.05) it brackets the 1/45 crossover at the finer coupling.
   - (e) β = **2.4752**, n = 10, 20³ × 40 (x = 2.05): a third regulator at x ≈ 2.05, spacing 0.6 times N25's.

   Fixed in advance (registration sections 2–12):
   - seven streams of 12,600 s, **7.0 GPU-hours**: (d) on one desktop and one laptop stream, (e) on three desktop and two laptop streams; seeds 9270000001–04 and 9270000011–13 in a band checked unused;
   - the labels, with gate G3 void at both points;
   - the crossover at β = 2.4108 (x*_M0 and x*_MA for 1/45) at t* = 2, by N26's rule, and at the common physical time τ₀;
   - **the shift verdict**: x*(β = 2.4108, τ₀) against N26's x*(β = 2.3235), DOWN / UP / NOT_RESOLVED / MIXED at three combined errors;
   - **the regulator-trend verdict**: κ at x ≈ 2.05 at a√σ = 0.205 against a√σ = 0.342 (N25) at τ₀, same four outcomes; with (c) in between, a line in a², the comparison at equal physical time τ = 1.025, a conservative pairing and equal lattice time (all descriptive);
   - twelve predictions.
2. **The coupling of (e).** The program's scale rule (Teper, hep-th/9812187, Table 10, log-linear; YM-N08 design line 5, which also placed G6 and G8) gives a√σ = 0.205 at β = 2.475172, registered as 2.4752.
   - *The table's own error* is about 1.1% there (0.2660(21) at 2.4 and 0.1881(28) at 2.5). Teper's 16⁴ entry at 2.5 (0.1834(26)) would give 1.9% less.
   - *The program's own records agree.* YM-N06's torelon energies at L = 16, β = 2.45 and 2.50, inverted with Nambu–Goto as the reducer does, give a√σ = 0.2052 at 2.4752 (+0.1%). N25 and N26 (c) measured √σ_eff 0.71% and 0.78% below the nominal values, so the relative scale of the couplings holds to 0.08%.
   - *The consequence.* A 1.1% scale error at (e) moves κ_e by about 9%, because κ falls steeply with x (d ln κ/dx ≈ 3.5–4.5).
3. **A new reduction step: comparison at equal physical time.** At a fixed lattice time t*, a finer lattice samples an earlier physical time; effective masses fall with t, so κ rises with physical time, and an equal-t* comparison is biased toward a lower κ on the finer lattice. N26's regulator rule compared t* = 3 at (c) (τ = 0.77/√σ) with t* = 2 at N25 (0.68/√σ).
   - *The definition.* Every coupling is now evaluated at τ₀ = 0.6833/√σ, N25's t* = 2. That is lattice time t₀ = 8/3 at β = 2.4108 and 10/3 at β = 2.4752. ln κ is interpolated linearly in t between the two neighboring t*, inside every jackknife sample, so the error accounts for the correlation of the two variants.
   - *The code.* An optional sixth argument of `dispersion_fit kappa`, plus a mode `trend` for the verdicts.
4. **`dispersion_fit` needed no change for L = 18 or 20.** N26's audit holds at both sizes; the class counts (220/55 and 286/66) come from the header.
   - Old invocations are byte-identical: N26's (c) production reductions rerun on its three streams reproduce both committed files byte for byte.
5. **Validation X0–X10 passes as registered** (one desktop core at nice 19, about six minutes in all; addendum A):
   - `selftest` and the free-boson check are unchanged;
   - N26's (c) reductions are reproduced byte for byte;
   - on N26's real (c) streams the interpolated κ equals the awk value from the printed variants, and its jackknife error lies 10–12% below the first-order bound;
   - flat synthetic streams at L = 18 and 20 recover their energies to 1.1·10⁻⁹ and the closed-form κ to 1.2·10⁻⁹, at t* up to 5 and at t₀;
   - continuum synthetic streams equal `predict` at every t* and at t₀. One value of 24 is off by one unit in the tenth printed decimal (1.03·10⁻⁸ relative against a registered 10⁻⁸): the tolerance sat at the storage limit of a synthetic stream. Addendum A3 reads this as a pass; the PI may overrule;
   - the continuum model is scale-invariant from n = 8 to 10 to 1.3·10⁻⁷;
   - N26's independent awk direct sums reproduce all 42 model parts at L = 18 and 20;
   - `trend` and `crossover` give the registered hand values;
   - a real 18³ × 36 stream parses (G2 fails after 80 measurements, as allowed);
   - the CUDA build compiles and its `dispersion_fit` output is identical to the CPU build.
6. **The (c) value at τ₀, from existing data.** κ_c(τ₀) = 0.0320 ± 0.0018 (M0) and 0.0399 ± 0.0022 (MA), against N25's 0.0391 ± 0.0011 and 0.0477 ± 0.0013: z = −3.42 and −2.99 (descriptive; N25 and N26 data only).
   - *What it means.* At equal physical time, the N26 regulator effect is about 3 errors, larger than the −2.1 and −1.9 of N26's registered pairing.
7. **Predictions (registered).**
   - (d) below 1/45 in M0 and MA; κ_d(M0, 2) ≈ 0.0094.
   - The crossover at β = 2.4108: x*_M0 ≈ 2.115 and x*_MA ≈ 2.157 at t* = 2; 2.133 and 2.172 at τ₀.
   - **Shift DOWN** by about 0.075 at τ₀ (z ≈ −5 to −6).
   - (e) ESTIMATE_ABOVE_1/45.
   - **Regulator trend DOWN**, with a small margin (z −3.0 to −4.7 if the rise of m₀/√σ continues; −2.0 to −3.0 if it stops at (c)). This is the prediction most likely to fail.
8. **The brief for the second reducer** asks Grok for one optional argument (the τ₀ interpolation, inside the jackknife) and one subcommand (`trend`) in its N26 reducer, which is already general in L. It lists the registered synthetic values at L = 18 and 20.

## Labels

| Statement | Label |
|---|---|
| Registration, procedure, commands, rules, budget, the β of (e) | design (registered at `c81d69882`, addendum A) |
| β = 2.4752 gives a√σ = 0.205 by the program's scale rule; table error about 1.1% | **source-claims** (Teper's Table 10 as quoted in YM-N06 and YM-N08; not reopened here) |
| a√σ(2.4752) = 0.2052 from YM-N06's archived torelon energies | **reproduced** (arithmetic on archived values; one method) |
| Old outputs unchanged; N26 (c) production reductions reproduced byte for byte (X1) | **reproduced** (byte-identical; evidence below) |
| Synthetic recoveries X3, X4, scale invariance X6, awk direct sums X7, modes X8, interpolation X2 | **reproduced** (registered expectations met, X4 at the print resolution; no second-family review yet) |
| κ_c(τ₀) and the step (c) against N25 at τ₀ (z = −3.42, −2.99) | **reproduced** by one reducer (producer); the second reducer has not run it |
| Predictions for (d), (e), the shift and the trend | **conjectured** (inputs extrapolated from N25 and N26; model constants from memory) |
| The production result | not run |

## Evidence

All commands ran from a scratch directory, with binaries built at the registration commit and pinned with `taskset` at nice 19. Outputs are in `ledger/evidence/YM-N27/validation/`, with binary digests in `BINARIES.sha256` and stream digests in `STREAMS.sha256`.

- **Timing** (registration section 6): `/usr/bin/time` around `dispersion_scan L 2L β 10 0 1 …` and `… 0 10 1 …`, `cpu epp`, at L = 18 (β = 2.4108) and L = 20 (β = 2.4752). Measured per measurement: 2.140 s and 3.659 s (1.79 and 3.06 times 16³ × 32), with 110 MB and 173 MB resident. N26's production rates scale these to 232.8 s and 398.1 s per bin of 100 measurements on the desktop and 152.6 s and 260.9 s on the laptop.
- **Seed band** 9270000000–9270000999: absent from `docs` and `Rust` of `master` and the 36 other local `ym/*` branches, and from the file names and text contents of the private run folders and the coordination state (searches of December 19, 09:39–09:50 UTC).
- **Scale arithmetic** (registration section 2): awk on the quoted table values, and on YM-N06's archived aE_T(16) = 0.730 and 0.500 with σ from (σL)² − (2π/3)σ = E_T².
- **Interpolation bias of the crossover from the model** (registration section 8): `predict` on a 16³ template at n = 8 with (c)'s anchors scaled by n′/8, n′ = 8.00 … 9.00. The model crosses 1/45 at n′ = 8.2702 (M0) and 8.4267 (MA); log-linear interpolation between n′ = 8 and 9 gives 8.2872 and 8.4496. The bias is +0.0044 and +0.0059 in x.
- **X0–X10**: addendum A lists every check with its file.

## Not done / not checked

- **The production and its reduction.** Not run, by design. The commands are in registration section 10; the reduction is in sections 7–9.
- **The second reducer.** Not written. The brief is `ledger/evidence/YM-N27/BRIEF-second-reducer.md`. Its new jackknife interpolation can only be tested on data with noise; the PI compares it with the producer on N26's (c) streams.
- **CUDA.** The `cuda` build compiles at the registration commit (addendum A). It was **not run** on a GPU. `dispersion_scan` is unchanged since N25.
- **The CUDA context memory** per process was not measured. Four desktop streams need about 0.63 GB on the CPU side plus four contexts. The launch rule holds below 2.0 GB available.
- **Laptop timing at L = 18 and 20** was not measured. It is scaled from N26's measured laptop rate at L = 16 (factor 1.53 against the desktop).
- **The power of the trend test is limited.** κ_e(τ₀) is forecast at 6–9%, so the full span (a² from 0.117 to 0.042) is resolved only if κ at x ≈ 2.05 falls by about 20% or more. The step from (c) to (e) alone cannot be resolved. More streams at (e) would cut the error by at most 16% within this budget.
- **The interpolation in time** assumes ln κ linear over one lattice step. No curvature is resolved in N25 or N26; this was not tested further.
- **The scale.** It was not measured at β = 2.4752 before the run. The production's own x_eff = 10√σ_eff is the check (registration D7).
- **Review.** No review by another model family yet.

## Questions for the PI

1. **The verdicts are at τ₀ = 0.683/√σ** (N25's t* = 2), interpolated in t. N26's registered regulator pairing (t* = 3 against 2) remains a descriptive comparison. If you prefer a different reference time, change it by an addendum before production. At (e), τ₀ needs t* = 3 and 4, which sets the statistical demand.
2. **The split** gives (d) two streams and (e) five. (d) cannot do much better: (c)'s error limits x* at β = 2.4108. If memory or the budget forces a cut, the registered order drops (e) streams first (d4, d3, then l3).
3. **(c) against N25 at τ₀ is already z = −3.42 (M0) and −2.99 (MA)** from existing data. If the program wants a single number for "the regulator effect at x ≈ 2.05", this is it so far; N27's (e) tests whether it continues to a third coupling.

## Resume here

- **Done.**
  - Registration `c81d69882` with addendum A.
  - Code: the sixth argument `t0` of `kappa` and the mode `trend`.
  - Validation X0–X10.
  - The brief for Grok; the production commands (registration section 10).
- **Next, in order.**
  1. The PI gives Grok the brief. Its reducer is committed under `ledger/evidence/YM-N27/second/` before any N27 stream is read.
  2. The PI builds with `--features cuda` on both machines, runs the fixtures (CPU reference in addendum A), runs `ym-mon -1` (memory rule), claims both cards, and launches the seven streams (registration section 10).
  3. The PI reduces per registration sections 7–9 (including N26's (c) streams with t₀ = 8/3), runs the second reducer on the same inputs, and compares the two per section 13. Then the result goes into this note.
- **If (d) comes out above 1/45** (against prediction 1), the crossover at β = 2.4108 lies above x = 2.31, and the shift verdict is UP by the registered rule. The next point would then be n = 10 at β = 2.4108 (20³ × 40, x = 2.56).
- **If the trend is NOT_RESOLVED**, the next step with power is more statistics at (e) at t* = 3 and 4, or a fourth coupling at n = 12 (24³ × 48), which costs about 2.5 times (e) per measurement.
