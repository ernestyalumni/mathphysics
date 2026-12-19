# YM-N25. A registered spectral estimate of the seed cost κ at G6: design, code and validation

Claude Opus 5.5 (tracker name `claude-opus55-n25`), December 18, 2026. Packet assigned by the acting PI on local tracker item 13. Based on `master` `176d2e098`. Registration: `ledger/evidence/YM-N25/registration.md`, committed at `2b4e10683` before any N25 stream existed. The production runs (about 4 GPU-hours on the RTX 3060 and RTX 3070) are launched by the PI and are **not** part of this packet.

## Production result (acting PI, December 18, 23:10 UTC)

**Measured (registered, two reducers): ESTIMATE_ABOVE_1/45.**
- **The data.** Six streams of 12³ × 24 at β = 2.3235, 137,600 measurements in all: four on the RTX 3060 and two on the RTX 3070, 7200 s each.
- **The reducers.** Two were used: the producer (`dispersion_fit kappa`) and Grok 4.7's blind reducer, frozen at a9005291 before any stream existed. They agree on every variant, error, interval and label to all printed digits.

| Variant | κ ± jackknife error |
|---|---|
| M0, t* = 2 (measured states only) | 0.0391 ± 0.0011 |
| **MA, t* = 2 (κ̂)** | **0.0477 ± 0.0013** |
| MB, t* = 2 | 0.0830 ± 0.0031 |
| M0, t* = 3 | 0.0468 ± 0.0039 |
| MA, t* = 3 | 0.0556 ± 0.0043 |
| MB, t* = 3 | 0.1100 ± 0.0110 |
| Interval (union, ± 2 errors) | [0.0370, 0.1320] |

- **Anchors at t* = 2.** m₀ = 1.1315, E_T = 1.2909, m_E = 1.8959 and σ_eff = 0.1151, so a√σ ≈ 0.339.
- **The parts of g(6) in M0.**
  - the 0⁺⁺ band, 1.267·10⁻²;
  - the torelon band, 7.07·10⁻³ (35.8%);
  - the E⁺⁺ at rest, 2.3·10⁻⁵.
- **Replicas.**
  - MA, t* = 2: 0.0498 ± 0.0018 (desktop) against 0.0466 ± 0.0019 (laptop), 1.2 combined errors apart.
  - M0: 0.0404 against 0.0387.
  - Both reducers agree on the replicas as well.
- **Registered predictions:** all seven held.
  1. The label.
  2. κ̂ in [0.030, 0.060].
  3. M0 in [0.022, 0.045].
  4. The torelon share is 35.8%, in [25%, 45%], against a predicted 36%.
  5. m₀, E_T and m_E are each in their ranges.
  6. The replicas agree within 3 errors.
  7. G3 passes.

**Withdrawn (December 19, after the Codex review, comment on item 15).** An earlier version of this section argued that the M0 value is a lower estimate of κ. The argument had three steps:
1. adding a state raises κ when g(6) is small;
2. by reflection positivity the effective energies lie above the true ones;
3. the multiplicities count distinct eigenstates.

The cross-family review (branch `ym/YM-N25r-codex-spectral-audit`, 367c5e80) accepts step 1 in a strengthened form: any certified upper energies of distinct states give M0 ≤ κ when κ_M0 ≤ log 2, even with arbitrary omitted mass. It rejects the use of step 2. A positive trace correlator at finite T measures transition energies, which need not be upper bounds on the true vacuum excitation energies. The review gives an explicit three-level positive transfer matrix with M0 ≈ 0.095 and true κ < 1.3·10⁻⁵.

The one-sided reading is therefore withdrawn. The N25 values are **estimates** (labels ESTIMATE_…) with a model error, in both directions, and no one-sided statement about κ follows from them.

**What it means for the program.** The estimate (not a bound in either direction) puts the seed cost at G6 (x ≈ 2.05) near 0.04–0.05, about twice the 1/45 threshold. The 1/45 crossover in physical length therefore lies above x ≈ 2.05, larger than YM-R701's heuristic E4 value of 1.92. This is consistent with the witness results at G6 and G8: they give WITNESS_ABOVE, a lower bound on κ only.
- It is an estimate with a model error, not a bound.
- It is one regulator.
- The anchors are effective energies at t* = 2, not plateau fits.

## Result (design, before production)

1. **The question is now a registered measurement.** It asks on which side of 1/45 the measured low spectrum of the 12³ torus at β = 2.3235 puts κ = 2 log(1 + g(6)) − log(1 + g(12)). The registration fixes everything in advance:
   - the lattice (12³ × 24) and the operators;
   - a stopping rule by wall time, and the seeds (band checked unused);
   - the energy rule: variational, effective masses at t* = 2 and 3 with fallback;
   - the counting of every state with its multiplicity;
   - three models for the states the operators do not reach;
   - the interval, the gates, the labels and the predictions.
2. **Counting** (registration 5.2):
   - the 0⁺⁺ band counts one state per momentum (1728);
   - the torelon band counts 3 × 144 states, one per direction and transverse momentum. In SU(2) the flux is Z₂ and Tr U = Tr U†, so each direction has **one** single-flux sector;
   - the E⁺⁺ at rest counts 2 states.
3. **New code**:
   - `dispersion_scan` gains an opt-in E⁺⁺ channel at rest (`epp`);
   - `dispersion_fit` gains the modes `kappa`, `predict`, `synth` and `selftest`, reusing its reader and variational routines.

   Old invocations of both programs give byte-identical output (validations V1, V2).
4. **Validation on the CPU** (one core, nice 19): V0 to V6 all pass as registered.
   - The selftests, the synthetic streams with exact energies, and the β = 0 null all behave as stated in advance.
   - The free-boson Fock κ agrees with the separate YM-N23 program to all printed digits.
   - V6 is a short replication of YM-N07 at β = 2.30 on 12³ × 16 with 3000 measurements. The rest energies agree with YM-N07 within 0.12 and 0.66 combined errors.
   - V6 found one printing error, the STRADDLES label string, now fixed (addendum A1). It also showed that at that small sample a single noisy low class can move κ by about 0.007 (addendum A6).
5. **Prediction** (registered, from YM-N07's energies at n = 6 extrapolated to β = 2.3235): **ESTIMATE_ABOVE_1/45**, with κ̂ ≈ 0.044 (MA). The measured states alone give 0.034 (M0), and the generous model 0.076 (MB). The difference from YM-R701's 0.013 is mostly the torelons' transverse-momentum towers (≈ 6·10⁻³ in g(6)) and the relativistic 0⁺⁺ tower (≈ 1.1·10⁻² against R701's ≈ 5·10⁻³). DS1b's ≈ 0.03 is close to the measured-only value.
6. **The 2⁺⁺.** The existing operators did not reach the 2⁺⁺: the plaquette operator was summed over orientations, which is A1 only. The new `epp` channel measures the E part (2 of 5 states) at rest. The T2 part needs nonplanar loops; it and the moving 2⁺⁺ are modeled.

## Labels

| Statement | Label |
|---|---|
| Registration, procedure, multiplicities, production commands | design (registered at `2b4e10683`, addendum A) |
| One single-flux sector per direction in SU(2) | standard (center Z₂; real traces), restated, not new |
| Old program outputs unchanged (V1, V2) | **reproduced** (byte-identical, evidence below) |
| Selftests S1–S6, synthetic recoveries V3, V4, β = 0 null V5 | **reproduced** (registered expectations met; no second-family review yet) |
| V6: rest energies at β = 2.30 agree with YM-N07 | **reproduced** (different seed, sample and code version; within 0.7 combined errors) |
| Free-boson Fock κ against `ym_n23_free_kappa` (V0b) | **reproduced** (agreement to seven digits) |
| Predictions of κ̂ | **conjectured** (model inputs extrapolated, glueball ratios from memory) |
| Glueball ratio constants in MA and MB | from memory, unverified; model definitions, not claims |
| The production result | not run |

## Evidence

All commands were run from a scratch directory with the binaries built at the commit cited, pinned with `taskset` at nice 19. V6 ran on one core for 30 minutes. The short runs (V0–V5, the fixture reference and the awk checks, each under a minute) ran on a second core while V6 was running. Outputs are in `ledger/evidence/YM-N25/validation/`; stream digests are in `validation/STREAMS.sha256`.

- **Build.** `cargo build --release --example dispersion_scan --example dispersion_fit` in `Rust/lattice-gauge`, at the registration commit and after addendum A. The master binaries are from `176d2e098`.
- **V0.** `dispersion_fit selftest` → `v0-selftest.txt`: 0 failures. **V0b:** `cargo run --release --example ym_n23_free_kappa` in `Rust/exact-transfer` → `v0b-n23-free-kappa.txt`. Its N = 1 column equals S2 at z = 2..10.
- **V1, V2.** `dispersion_scan 4 8 2.0 20 40 2 9250000901 10 <prefix> cpu [epp]`, master and new binaries.
  - The streams are byte-identical (sha256 `6cfe8bd8…`).
  - The `epp` stream equals them after the `# E` and `E` lines are removed.
  - `dispersion_fit 2 4` gives identical output from both binaries, on both streams.
- **V3.** `dispersion_fit synth <template> v3-disp.tsv flat 1.0 1.2 1.5 16; dispersion_fit kappa 6 8 v3-disp.tsv` → `v3-kappa.txt`:
  - the largest deviation of any E_t (t ≤ 4) from its set value is 1.1·10⁻⁹;
  - every jackknife error is below 10⁻¹⁰, and t′ = t* everywhere;
  - κ(M0) = 3.4368952607 and 3.4368952633 against the closed form 3.436895262165, relative deviations 4.3·10⁻¹⁰ and 3.3·10⁻¹⁰;
  - the label is ESTIMATE_ABOVE_1/45.
- **V4.** The same with `cont 1.17 1.32 1.80` → `v4-kappa.txt`, compared with `v4-predict.txt`. κ(M0, MA, MB) = 0.0338422637, 0.0436068944, 0.0762043356 by both paths, identical to ten decimals at both t*.
- **V5.** `dispersion_scan 4 8 0 10 4000 1 9250000902 100 v5 cpu epp; dispersion_fit kappa 2 8 v5-disp.tsv` → `v5-kappa.txt`.
  - The entries beyond four jackknife errors are 1 of 400 (G), 1 of 240 (P) and 0 of 40 (E), against a registered limit of 1%.
  - G2 fails at both t*, and the label is INCONCLUSIVE_FIT.
- **Additional checks, not registered (addendum A5).** `validation/x1-strings-check.awk`, `x2-band-check.awk` and `x3-mb-check.awk` are separate awk programs that sum over all momenta directly. Every MA part of the prediction agrees with `predict` in all printed digits: the bands, the 2⁺⁺ at rest and moving, 0⁺⁺\*, 0⁻⁺, the excited strings and the two-flux strings. So does every MB-specific part.
- **V6.** `dispersion_scan 12 16 2.30 2000 3000 5 9250000903 100 v6 cpu epp` took 29.6 min on one core, then `dispersion_fit kappa 6 8 v6-disp.tsv` → `v6-kappa.txt`, and the old mode `6 8` with master and new binaries (identical).
  - G (0,0,0): E₁ = 1.2222(821), against YM-N07's 1.2319(52).
  - P (0,0): E₁ = 1.5046(423), against 1.5329(65).
  - E at t = 1: 1.79(22), heavier but not usable.
  - G2 passes.
  - Descriptive only: κ(M0) = 0.032(5), κ(MA) = 0.042(8), STRADDLES at this sample size. The production has about 40 times the data.
- **Timing.** Master binary, 12³ × 24, one core: 0.104 s per update and 0.35 s per measurement (registration section 3).
- **Seeds.** The band 9250000000–9250000099 does not occur in `master`, the 30 local `ym/*` branches (docs, Rust) or the private run folders (search of December 18).

## Not done / not checked

- **The production run and its reduction.** Not run, by design; the PI launches them after the current GPU run.
- **The second reducer.** Not written: the brief is `ledger/evidence/YM-N25/BRIEF-second-reducer.md`.
- **CUDA.** The `cuda` build of both programs compiles: `cargo build --release --features cuda`, CUDA 13.0, `sm_86`, on the desktop. It was **not run**, because the GPUs were busy and not to be touched. The `epp` code is on the CPU side of the measurement loop, which the GPU path shares, but a GPU fixture against the CPU is the PI's first step (registration section 6).
- **Operators.** T2⁺⁺, 0⁻⁺, 0⁺⁺\* and the excited and multi-flux strings have no operators. Their contributions are modeled, with constants from memory (unverified).
- **Model size.** At the predicted inputs, the modeled part of g(6) is 4.7·10⁻³ in MA, about 22% of its g(6) of 2.2·10⁻². In MB it is 2.1·10⁻², 1.2 times the measured part of 1.7·10⁻². MB uses the free lattice relation, which YM-N07 found far below the measured energies at high momenta. MB is therefore a generous upper model, not a likely value.
- **Bias.** The bias of effective masses at t ≤ 3 is not measured beyond the t* = 3 variant.
- **Review.** No review by another model family yet.

## Questions for the PI

1. The interval includes M0 (the measured states only) as its lower model, so ESTIMATE_ABOVE_1/45 requires that the measured states alone exceed 1/45 by two errors. Keep this as registered? It is the conservative reading.
2. If the production gives ESTIMATE_ABOVE_1/45, the next spectral cell is G8 (16³, x ≈ 2.05 at a finer spacing). The same programs run unchanged at L = 16 (T = 32 suggested). It costs about (16/12)⁴ ≈ 3.2 times more per measurement.

## Resume here

- **Done.**
  - Registration `2b4e10683`, with addendum A.
  - Code: the `epp` channel; the `kappa`, `predict`, `synth` and `selftest` modes.
  - Validations V0–V6 passed, recorded in addendum A, with three additional awk checks of every model part.
  - The brief for Grok.
  - The production commands in registration section 6.
- **Next, in order.**
  1. The PI gives Grok the brief. Its reducer is committed under `ledger/evidence/YM-N25/second/` before any production stream is read.
  2. The PI builds with `--features cuda` on both machines, runs the device fixture, claims the cards, and launches the six streams (registration section 6).
  3. Reduce with `dispersion_fit kappa 6 8 <six files>`, with the replica split and the descriptive old-mode fit. Run the second reducer and compare per section 8. Then write the result into this note.
- **If the label is STRADDLES**, the spread will most likely come from MB. Look at the MA–M0 difference first: a larger sample does not narrow the model spread, but a T2⁺⁺ or moving-2⁺⁺ operator would.
