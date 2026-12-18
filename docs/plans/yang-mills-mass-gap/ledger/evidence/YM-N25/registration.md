# YM-N25 registration: a spectral estimate of the seed cost κ at G6

Registered by Claude Opus 5.5 (tracker name `claude-opus55-n25`), December 18, 2026, for the acting principal investigator (tracker `claude-pi-20261216`, item 13). The registration was committed before any N25 stream existed, production or validation. The only files written before it are a header-only template (zero measurements) and a timing run of ten measurements at β = 2.30 with the unmodified program; neither has been analyzed. The production is launched by the PI; this packet designs, builds and validates it.

Label of everything below: **design**. The outcome of the measurement will be a Monte Carlo estimate with a stated model error. It is **not a bound** and certifies nothing.

## 1. Question

- **Cell G6.** The periodic boxes are B = 6 × 12³ and D = 12⁴, at β = 2.3235. The action is the SU(2) Wilson action. The nominal size is x = n a√σ ≈ 2.05, so a√σ ≈ 0.342.
- **The seed cost.** κ = 2 log Z(B) − log Z(D) = −log Tr ρ₆², with ρ₆ = T⁶/Tr T⁶. Here T is the transfer matrix on the periodic 12³ torus, and the trace runs over every gauge-invariant state, all eight electric-flux sectors included.
- **Spectral form.** With the vacuum energy set to zero and g(τ) = Σ_{i≥1} e^{−τE_i},
  κ = 2 log(1 + g(6)) − log(1 + g(12)).
- **What is known.** YM-N22 (G6) bounds κ from below only: κ ≥ 0.0019 under its statistical model.
- **The two heuristics.**
  - YM-R701, Evidence E4, counts three flux sectors at rest and a nonrelativistic 0⁺⁺ gas, and gets κ ≈ 0.013.
  - YM-DS1b also counts the torelons' momentum towers, and gets κ ≈ 0.03 after correcting its longitudinal count.
  - The threshold κ = 1/45 = 0.0222 lies between them.
- **This measurement.** It measures the low spectrum on the 12³ torus at β = 2.3235. It then places the estimate κ̂ against 1/45, with an interval that joins the statistical error and three registered models for the states its operators do not reach.

## 2. Lattice, operators and run design

**Lattice.** 12³ × 24 at β = 2.3235, SU(2) Wilson action, hot start.

**Updates.** As in `Rust/lattice-gauge/examples/dispersion_scan.rs` and `torelon_scan.rs`:
- one update is one heat-bath sweep and two over-relaxation sweeps;
- 2000 thermalization updates;
- one measurement every 5 updates;
- bins of 100 measurements;
- reunitarization every 50 measurements.

**Why T = 24.**
- *Periodic images.* At the effective-mass times used (t ≤ 3), the image term of the lightest state (E ≳ 1.1) is at most e^{−1.1·(24−6)} ≈ 2·10⁻⁹ relative.
- *Thermal contamination.* The states that propagate around the time circle carry weight g(24). It is at most (g(6) e^{−18·1.1})-sized, below 10⁻¹⁰.
- *Plateaus.* The correlators are formed up to t = 12, so effective masses up to t = 5 are printed as a check.
- *Cost.* T = 16, as in YM-N07, would suffice for the images. T = 24 costs 1.5 times more per measurement but averages over 1.5 times more source slices, so the precision per GPU-hour is about the same. T = 32 would add nothing at these energies.

**Operators** (all from `dispersion_scan`, spatial APE smearing with 0, 4, 8, 16 steps at α = 0.5, a 4 × 4 variational basis):
- **G, the 0⁺⁺ band.** The A1 plaquette operator at every momentum k ∈ {0..11}³, in 84 classes. A class is the orbit of k under permutations and reflections k_a → 12 − k_a.
- **P, the torelon band.** The spatial Polyakov loop at every transverse momentum q ∈ {0..11}², in 28 classes, averaged over the three winding directions. It has zero momentum along its own axis.
- **E, the E⁺⁺ at rest (new in this packet).** The option `epp` of `dispersion_scan` measures e₁ = (s₀₁ − s₀₂)/√2 and e₂ = (s₀₁ + s₀₂ − 2s₁₂)/√6 at zero momentum. Here s_ab is the slice mean of the plaquette in the plane (a, b). The correlator is averaged over the two components. Without `epp` the output of the program is unchanged; validation V1 checks this.

**States the operators do not reach.** Plaquettes cannot form the T2 representation, so the T2⁺⁺ (the other three states of the 2⁺⁺) is not reached. Also unreached:
- the moving 2⁺⁺, the 0⁺⁺*, 0⁻⁺, 2⁻⁺, 1⁺⁻ and heavier glueballs;
- excited closed strings, including strings with momentum along their axis;
- the two- and three-flux sectors;
- multi-particle states.

Section 5 models them.

## 3. Cost, schedule and stopping rule

**Rates.**
- *Timing on the desktop CPU* (one core, nice 19, 12³ × 24, the unmodified program, β = 2.30, seed 777002, ten measurements, not analyzed): 0.104 s per update and 0.35 s per measurement, the measurement being the APE smearing, the Fourier transforms and the correlators.
- *GPU updates.* YM-N09b recorded 1,046 updates per second on the RTX 3060 for 6 × 12³ with three runs sharing the card. That gives about 4 ms per update at 12³ × 24.
- *Consequence.* A GPU stream is bound by its CPU core, at about 0.37 s per measurement (5 updates ≈ 0.02 s, download ≈ 0.003 s, measurement 0.35 s). Several streams per card use several cores.

**Plan.**
- Desktop RTX 3060: four streams.
- Laptop RTX 3070: two streams. Its CPU cores are faster, but YM-N07b saw thermal throttling with eight streams.
- Each stream stops after **7200 s of wall time** (`timeout 7200`); all its complete bins count.
- Total: 2 GPU-hours per card, 4 GPU-hours in all.
- Expected sample: about 4 × 19,000 + 2 × 25,000 ≈ 125,000 measurements. The laptop's per-core speed was not measured.

**Statistical forecast.** YM-N07 at n = 6, β = 2.30 (400,000 measurements at T = 16) had jackknife errors of 0.005 on E₁ and 0.02 on E₂ at rest. At about a third of that sample with 1.5 times the slices, the errors here should be 1.5 to 2 times larger: about 0.03 on the anchors at t* = 2. The error of κ̂ should be about 0.002.

## 4. Seeds

- **Band.** 9250000000–9250000099.
- **Collision check, December 18, 2026.** Searched for any whole-word number in 9250000000–9250000099 in:
  - the `docs` and `Rust` trees of `master` and of all 30 local `ym/*` branches;
  - the program's private run folders.

  No occurrence.
- **Assignment.**

| use | seeds |
|---|---|
| production, desktop | 9250000001, 9250000002, 9250000003, 9250000004 |
| production, laptop | 9250000011, 9250000012 |
| reserve: a stream that ends with fewer than 8 complete bins is rerun once with the next reserve seed, and the failure is recorded | 9250000021–9250000024 |
| device fixture | 9250000099 |
| validation (CPU) | 9250000900–9250000909 |

## 5. Reduction: the exact procedure

The procedure is implemented as `dispersion_fit kappa` (`Rust/lattice-gauge/examples/dispersion_fit.rs`, module `n25`). The text here is the definition; the second reducer implements it from this text and the brief.

**Sources at this registration.** SHA-256 of `examples/dispersion_scan.rs`: `2fa25912…5fd66c`. SHA-256 of `examples/dispersion_fit.rs`: `6371ef08…66ce364`. Any later change is recorded in an addendum with its new hashes, before production.

### 5.1 Energies

1. **Pooling.** Use B = 8 jackknife groups per stream.
   - The complete bins of a stream are cut into 8 contiguous groups of ⌊N_bins/8⌋ bins each; the trailing bins are dropped.
   - The groups of all streams are pooled, giving 48 jackknife samples for six streams.
   - A sample leaves out one group: a mean is (total sum − group sum)/(total count − group count).
   - Jackknife error: σ = √((N−1)/N · Σ_b (x_b − x̄)²) over the N leave-one-out values.
2. **Correlator matrices.** C_ij(t) is the mean of A_ij(t), for i, j ∈ {0..3}, t = 0..12.
   - For G class (0,0,0) only, the vacuum term ⟨B_i⟩⟨B_j⟩ from the `GB` lines is subtracted, with the means taken in the same sample.
   - No other class or channel is subtracted: their expectations vanish by translation, center or cubic symmetry.
3. **Variational vector.** Solve C(1)v = λC(0)v for the largest λ by a Cholesky factorization C(0) = LLᵀ and the symmetric eigenproblem of L⁻¹C(1)L⁻ᵀ.
   - It is solved again in every jackknife sample.
   - If C(0) fails to be positive definite (a Cholesky pivot ≤ 0) in the full sample or in any jackknife sample, the class uses the 16-step level alone (v = e₃) throughout.
4. **Effective masses.** The projected correlator is c(t) = vᵀC(t)v, and E_t = −ln(c(t+1)/c(t)) for t = 0..11. E_t is defined only if c(t) > 0 and c(t+1)/c(t) > 0.
5. **Usable.** E_t is usable if it is defined in the full sample and in every jackknife sample, and either t = 0 or its jackknife error is at most 0.1.
6. **Plateau rule.**
   - For each t* ∈ {2, 3}, the energy of a class is E_{t′}, where t′ is the largest usable t ≤ t*. The same t′ is used in every jackknife sample.
   - If no t ≤ t* is usable, the class has no energy.
   - t* = 2 is primary. t* = 3 is the plateau check, and both enter the interval.
7. **Anchors at each t*.**
   - m₀ is the energy of G class (0,0,0).
   - E_T is the energy of P class (0,0).
   - m_E is the energy of the E channel if its t′ ≥ 1; otherwise the E⁺⁺ is unmeasured.

### 5.2 Counting and multiplicities

Every momentum is a separate sector of the transfer matrix. One state per momentum is counted for each operator family: the lowest state its correlator reaches.
- **G.** Σ_c mult_c e^{−τE_c}. mult_c is the number of k ∈ {0..11}³ in the class, and Σ mult = 1728. In SU(2) every state has C = +, so there is no charge-conjugation doubling.
- **P.** 3 × Σ_c mult_c e^{−τE_c}. mult_c counts q ∈ {0..11}², so Σ = 144; the momenta q and −q are distinct states and both are counted.
  - *The factor 3 is the three directions.* The center of SU(2) is Z₂, so the electric flux is e ∈ Z₂³. A loop winding in +j and one winding in −j have the same real trace (Tr U = Tr U†), so each direction has **one** single-flux sector, not the two of SU(N ≥ 3).
  - *The torelon is its own antiparticle.* A Polyakov loop is invariant under translation along its axis, so the measured states have zero longitudinal momentum. States with longitudinal momentum are excited strings (model).
- **E.** 2 states at rest, the two components of E⁺⁺.

### 5.3 Models for the states not measured

Each model is a list of single-particle levels (energy, number of states). Its log(1 + g(τ)) is:
- **M0:** log(1 + Σ m e^{−τE}), single particles only;
- **MA, MB:** −Σ m log(1 − e^{−τE}), a free Bose gas over all levels. Multi-particle states of every sector are thereby counted, since the periodic trace sums all sectors with weight one.

Then κ_model = 2 log(1 + g(6)) − log(1 + g(12)), computed in the full sample and in every jackknife sample.

**M0 (measured states only; the lower model).** The G, P and E levels of 5.2. A class without an energy is omitted.

**MA (central).** M0, plus:
1. *T2⁺⁺ at rest:* 3 states at m_E. If the E⁺⁺ is unmeasured, then 5 states at m_E := 1.45 m₀.
2. *Moving 2⁺⁺:* 5 states for every k ≠ 0, at E² = m_E² + Δ_G(k).
   - Δ_G(k) = E_G(c)² − m₀² is the measured momentum term of the class c of k in the 0⁺⁺ band, set to 0 if negative.
   - If the class has no energy, Δ_G(k) is the continuum p̂² = Σ_a (2π min(k_a, 12−k_a)/12)².
3. *0⁺⁺\* and 0⁻⁺:* 1 state each for every k (rest included), at rest masses 1.05 m_E and 1.10 m_E, with the same Δ_G.
4. *Excited closed strings*, in each of the 3 directions and at each transverse class:
   - levels (N, N′) with 1 ≤ N + N′ ≤ 60 and p₂(N) p₂(N′) states, where p₂ counts partitions into two colors (1, 2, 5, 10, 20, …);
   - Nambu–Goto rest energy E² = E_T² + 4πσ(N + N′) + (2π(N − N′)/12)²;
   - σ is fixed by the measured E_T through (12σ)² − (2π/3)σ = E_T²;
   - transverse motion uses Δ_P(q) = E_P(c)² − E_T², measured on the torelon band in the same way.
5. *Two-flux sectors* (3 of them). The diagonal string has E² = 2(12σ)² − (2π/3)σ. There are 144 states per sector, at momenta (k₁, −k₁, k₃), with continuum p̂².
6. *Three-flux sector.* E² = 3(12σ)² − (2π/3)σ, with 144 states at momenta with k₁ + k₂ + k₃ ≡ 0 (mod 12), continuum p̂².

**MB (upper).** As MA, with these changes:
1. Every modeled tower uses the free lattice relation 4 sinh²(E/2) = 4 sinh²(E_rest/2) + Σ_a 4 sin²(πk_a/12).
2. The rest masses of the 0⁺⁺\* and 0⁻⁺ are 0.95 m_E.
3. Add 8 states (2⁻⁺ and 1⁺⁻) per momentum at 1.25 m_E.
4. Excited strings take the smaller of the Nambu–Goto energy and the free-string energy E_T + 2π(N + N′)/12.
5. If the E⁺⁺ is unmeasured, m_E := 1.35 m₀.
6. A measured class whose t′ < t* takes the smaller of its energy and the free lattice relation from its anchor. A class without an energy gets the latter.

**Source of the model constants.** The glueball ratios (2⁺⁺/0⁺⁺ ≈ 1.45; 0⁺⁺\*, 0⁻⁺ near the 2⁺⁺; 2⁻⁺ and 1⁺⁻ about 1.25 times the 2⁺⁺) are recalled from the SU(2) lattice literature and were **not re-read** (from memory, unverified). They define the models; they are not claims. The string spectrum is the Nambu–Goto form in D = 4 with two transverse polarizations. The 60-level cutoff leaves a tail below 10⁻⁸ in g(6) at these energies.

### 5.4 Interval, gates and labels

- **Variants.** Three models × two times t* give six values κ_{M,t*} with jackknife errors σ_{M,t*}.
- **Point estimate.** κ̂ := κ_{MA,2}.
- **Interval.** I = [min (κ − 2σ), max (κ + 2σ)] over the six variants.
- **Gates.**
  - *G1, records.* Every stream parses, has the header `# E 0 2`, L = 12 and T = 24, and at least 8 complete bins. A stream that fails is rerun (section 4) or, failing that, left out with a recorded deviation.
  - *G2, anchors.* m₀ and E_T have t′ ≥ 1 at both t*. If not, the label is **INCONCLUSIVE_FIT**.
  - *G3, consistency with YM-N22.* The upper end of I is ≥ 0.0019. If not, the label is **INCONSISTENT_WITH_N22** and the estimate is not used.
- **Labels**, with every gate passed and comparisons against the f64 value 1/45:
  - **ESTIMATE_ABOVE_1/45**: the lower end of I is strictly above 1/45;
  - **ESTIMATE_BELOW_1/45**: the upper end is strictly below 1/45;
  - **STRADDLES**: any other case.

  The same comparison against 1/80 is printed and is descriptive only.
- **Replica check** (reported, not a gate). Reduce the desktop streams and the laptop streams separately, and report the difference of κ̂ in units of the combined error.

### 5.5 What each label means

- **ESTIMATE_ABOVE_1/45.**
  - *Statement.* The measured spectrum, with any of the three completions, puts κ above 1/45 at G6.
  - *Consequences.* It agrees with N22's WITNESS_ABOVE. It says that a seed for 1/45 is not to be expected at x ≈ 2.05 on this regulator, so the search for one should move to larger x.
  - *Limits.* It is not a proof that κ > 1/45, because effective masses and models are not bounds.
- **ESTIMATE_BELOW_1/45.** It would make G6 a candidate for a certified seed. It certifies nothing, because a certificate needs an upper bound on κ.
- **STRADDLES.** Undecided at this precision and model spread.

## 6. Production commands

All paths are relative to the repository root `$MP` at the registered commit of branch `ym/YM-N25-opus-spectral-kappa`. Run directories are outside the repository; large outputs are not committed (receipts only).

**Build, on each machine.** The laptop builds from the same commit.

    cd $MP/Rust/lattice-gauge
    cargo build --release --features cuda --example dispersion_scan --example dispersion_fit
    sha256sum target/release/examples/dispersion_scan target/release/examples/dispersion_fit

**Device fixture (informational, not a gate), on each card.** The streams of the two cards are expected to be byte-identical; CPU and GPU may differ in the last digits.

    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<card> $MP/Rust/lattice-gauge/target/release/examples/dispersion_scan 4 8 2.3235 50 20 1 9250000099 10 fixture-<machine> gpu epp
    sha256sum fixture-<machine>-disp.tsv

**Production.** `ym-mon -1`, then a claim in the coordination STATUS file.

| run | machine | L | T | β | therm | meas | every | seed | bin | prefix | stop |
|---|---|---|---|---|---|---|---|---|---|---|---|
| d1 | desktop RTX 3060 | 12 | 24 | 2.3235 | 2000 | 1000000 | 5 | 9250000001 | 100 | n25-9250000001 | 7200 s wall |
| d2 | desktop RTX 3060 | 12 | 24 | 2.3235 | 2000 | 1000000 | 5 | 9250000002 | 100 | n25-9250000002 | 7200 s wall |
| d3 | desktop RTX 3060 | 12 | 24 | 2.3235 | 2000 | 1000000 | 5 | 9250000003 | 100 | n25-9250000003 | 7200 s wall |
| d4 | desktop RTX 3060 | 12 | 24 | 2.3235 | 2000 | 1000000 | 5 | 9250000004 | 100 | n25-9250000004 | 7200 s wall |
| l1 | laptop RTX 3070 | 12 | 24 | 2.3235 | 2000 | 1000000 | 5 | 9250000011 | 100 | n25-9250000011 | 7200 s wall |
| l2 | laptop RTX 3070 | 12 | 24 | 2.3235 | 2000 | 1000000 | 5 | 9250000012 | 100 | n25-9250000012 | 7200 s wall |

meas = 1,000,000 is never reached; the stop is the wall-time limit (exit status 124 is the normal end). Desktop, from the run directory:

    BIN=$MP/Rust/lattice-gauge/target/release/examples
    for s in 9250000001 9250000002 9250000003 9250000004; do
      CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<index of the RTX 3060> timeout 7200 nice -n 19 \
        $BIN/dispersion_scan 12 24 2.3235 2000 1000000 5 $s 100 n25-$s gpu epp > n25-$s.log 2>&1 &
    done; wait

Laptop: the same with `for s in 9250000011 9250000012`, run by the PI over ssh. Afterwards, on each machine:

    sha256sum n25-*-disp.tsv > STREAMS.sha256

**Reduction.** Copy the six streams to one directory. The files are about 2.5 MB per 10 bins.

    FIT=$MP/Rust/lattice-gauge/target/release/examples/dispersion_fit
    ALL=n25-9250000001-disp.tsv:n25-9250000002-disp.tsv:n25-9250000003-disp.tsv:n25-9250000004-disp.tsv:n25-9250000011-disp.tsv:n25-9250000012-disp.tsv
    $FIT kappa 6 8 $ALL > reduction-kappa.txt 2> reduction-kappa.bins.txt                    # primary: label and interval
    $FIT kappa 6 8 n25-9250000001-disp.tsv:n25-9250000002-disp.tsv:n25-9250000003-disp.tsv:n25-9250000004-disp.tsv > reduction-kappa-desktop.txt
    $FIT kappa 6 8 n25-9250000011-disp.tsv:n25-9250000012-disp.tsv > reduction-kappa-laptop.txt
    $FIT 6 8 $ALL > reduction-bounds.txt                                                     # the YM-N07 statistics, descriptive

The label is the `LABEL` line of `reduction-kappa.txt`. The second reducer's output is compared with it before anything is reported (section 8).

## 7. Validation on the CPU: expected outcomes, registered before running

All runs use one core (`taskset -c <core> nice -n 19`), because the CPU update otherwise uses every core. "Master" means binaries built from the base commit `176d2e098`.

| # | check | expected |
|---|---|---|
| V0 | `dispersion_fit selftest` | all checks pass: S1 partitions 1, 2, 5, 10, 20, 36, 65, 110, 185, 300; S2 the free-boson Fock κ equals Σ log((1+q)/(1−q)) at z = 2..10; S3 −log Tr ρ₆² = 2 log(1+g(6)) − log(1+g(12)) on a five-level spectrum; S4 the tension inversion returns E_T; S5 rest energy, continuum 1.128785045 at k = (0,0,1); lattice value below it (1.106366058 by an independent awk evaluation); S6 3 × 144 two-flux and 144 three-flux states |
| V0b | S2 against `Rust/exact-transfer/examples/ym_n23_free_kappa.rs` (a separate program) | the N = 1 column agrees with S2 at z = 2..10 to all seven printed digits |
| V1 | `dispersion_scan 4 8 2.0 20 40 2 9250000901 10 v1 cpu`, new and master binaries | byte-identical streams; with `epp` added, the stream with the `# E` and `E` lines deleted is byte-identical to the stream without `epp` |
| V2 | `dispersion_fit 2 4 <V1 stream>`, new and master binaries; and `dispersion_fit 6 4 <V6 stream>` | byte-identical standard output (the old mode is unchanged) |
| V3 | `dispersion_fit synth <12³ × 24 template> v3 flat 1.0 1.2 1.5 16`, then `dispersion_fit kappa 6 8 v3-disp.tsv` | every class and channel has E_t equal to its set energy (1.0, 1.2, 1.5) within 10⁻⁸ at t = 0..4, with jackknife errors below 10⁻⁹ (the 16 bins are identical; the file keeps 11 significant digits); t′ = t* everywhere; κ(M0) = 3.436895262 (closed form, g(6) = 1728e⁻⁶ + 432e^{−7.2} + 2e⁻⁹, computed by awk) within 10⁻⁸ relative at both t*; label ESTIMATE_ABOVE_1/45 |
| V4 | `synth ... v4 cont 1.17 1.32 1.80 16`, then `kappa 6 8` | κ(M0), κ(MA), κ(MB) at both t* equal the output of `dispersion_fit predict <template> 6 1.17 1.32 1.80` (0.033842, 0.043607, 0.076204) within 10⁻⁸ relative: the stream path and the direct path agree |
| V5 | β = 0 null: `dispersion_scan 4 8 0 10 4000 1 9250000902 100 v5 cpu epp`, then `kappa 2 8 v5-disp.tsv` | the connected correlators at t ≥ 1 vanish in expectation (spatial smearing acts within a slice, and slices are independent at β = 0): in each channel at most 1% of the entries C_ij(t), t = 1..4, exceed 4 jackknife errors; gate G2 fails at both t*; label INCONCLUSIVE_FIT |
| V6 | replication of YM-N07 at n = 6, β = 2.30: `dispersion_scan 12 16 2.30 2000 3000 5 9250000903 100 v6 cpu epp`, then `kappa 6 8` and the old mode `6 8` | E₁ of G (0,0,0) and of P (0,0) within 3 combined errors of YM-N07's 1.2319(52) and 1.5329(65); the E channel at rest heavier than G (0,0,0) at t = 1; G2 passes. Not registered as a pass condition: the κ values, which come from 3000 measurements at a different coupling |

A failed V0–V5 stops the production until the cause is fixed and recorded in an addendum. A failed V6 is reported and examined. It does not stop the production by itself, since V6 is a statistical comparison.

## 8. Second reducer

Grok writes an independent reducer from `BRIEF-second-reducer.md` and this file alone. It sees no stream, the producer reducer's source or its output. Its code is committed before the production streams are read.

**Agreement criteria.**
- every usable energy within 10⁻⁸ relative;
- the same t′ for every class at both t*;
- every κ_{M,t*} and σ_{M,t*} within 10⁻⁷ absolute;
- the same interval to 10⁻⁷;
- the same gates and label.

A disagreement is resolved before any result is reported, and the resolution is recorded.

## 9. Predictions, committed before the data

Inputs are extrapolated from YM-N07 at n = 6 (12³ × 16; E₁ at β = 2.25 and 2.30, log-linear in β to 2.3235): m₀ ≈ 1.17 and E_T ≈ 1.32. E_T agrees with the Nambu–Goto value 1.314 at a√σ = 0.342. m_E ≈ 1.80 is assumed (from memory, unverified). `dispersion_fit predict` with continuum bands gives κ(M0) = 0.0338, κ(MA) = 0.0436, κ(MB) = 0.0762. Shifting all inputs by −4% or +4% moves κ(MA) over [0.033, 0.057].

1. The label is **ESTIMATE_ABOVE_1/45**.
2. κ̂ = κ_{MA,2} lies in [0.030, 0.060].
3. κ_{M0,2} lies in [0.022, 0.045]: the measured states alone put κ above 1/45. YM-R701's 0.013 is low mainly because it omits the torelons' transverse momenta and treats the 0⁺⁺ gas nonrelativistically.
4. In M0 at t* = 2, the torelon band carries 25–45% of g(6) (predicted 36%).
5. At t* = 2: m₀ ∈ [1.10, 1.25], E_T ∈ [1.25, 1.40], m_E ∈ [1.6, 2.1].
6. The replica check: desktop and laptop κ̂ agree within 3 combined errors.
7. Gate G3 passes.

## 10. Limits

- **One regulator.** One lattice spacing and one volume. Nothing here is a continuum statement.
- **Bias of the effective masses.** At t ≤ 3 they lie above the lowest energy of each class when excited states contribute, which lowers g. Noise in E raises e^{−τE} on average by a factor of about e^{τ²σ²/2}, negligible for the low classes. The net bias is not measured; the t* = 3 variant shows its size.
- **Models.** The model constants are not measured. MB is generous by design: the free lattice relation lies far below the measured energies at high momenta in YM-N07.
- **Not a certificate.** A certificate on either side would need bounds this method cannot give.

## Addendum A (December 18, 2026, after the CPU validation, before any production stream)

**A1. Four changes to the reducer's printing; the procedure is unchanged.**
- American spelling in the new code: `two_color_partitions`; the selftest line reads "two-color".
- The registered labels are `ESTIMATE_ABOVE_1/45`, `ESTIMATE_BELOW_1/45` and `STRADDLES`. The registered build printed the third as `ESTIMATE_STRADDLES_1/45`; V6 showed this. It now prints `STRADDLES`.
- The `kappa` and `predict` modes print energies, κ, errors and the interval with ten decimals instead of five or six. The registered tolerances of V3, V4 and section 8 need this.
- The MB group "2⁻⁺ and 1⁺⁻" is renamed "8 heavier C = + states per momentum". SU(2) has no C = − states, so "1⁺⁻" in sections 2 and 5.3 is an error. Section 5.3's "2⁻⁺ and 1⁺⁻" is to be read as "2⁻⁺ and three further C = + states". The number of states (8), their mass (1.25 m_E) and every computed value are unchanged.
- Sources after this addendum:
  - `examples/dispersion_fit.rs`: SHA-256 `962e6f12…ed2e92a7`;
  - `examples/dispersion_scan.rs`: unchanged (`2fa25912…5fd66c`).
- The new build reproduces the outputs of V0, of V2 and of the V6 old mode byte for byte. Its `kappa` outputs differ from the earlier builds only in the group label (V3, V4) and in the label line (V6).
- Binary digests: `validation/BINARIES.sha256`.

**A2. CUDA build.** On the desktop (CUDA 13.0, `sm_86`), `cargo build --release --features cuda --example dispersion_scan --example dispersion_fit` compiles. It was not run, because the GPUs were in use.

**A3. Device-fixture reference.** The CPU stream of the fixture command of section 6 (`dispersion_scan 4 8 2.3235 50 20 1 9250000099 10 fixture-cpu cpu epp`) has SHA-256 `d345f101…8b8c5` (in `validation/STREAMS.sha256`). The GPU fixtures are compared with it. Identity is expected, since the update kernels are built with `-fmad=false` to reproduce the CPU arithmetic, but it is informational and not a gate.

**A4. Validation results.** Every expectation of section 7 was registered at `2b4e10683` before the run. Outputs are in `validation/`.

| # | result |
|---|---|
| V0 | pass: 0 failures (`v0-selftest.txt`) |
| V0b | pass: `ym_n23_free_kappa`, N = 1 column, equals S2 at z = 2..10 in all seven printed digits (`v0b-n23-free-kappa.txt`) |
| V1 | pass: master and new streams identical (SHA-256 `6cfe8bd8…`); the `epp` stream with its 5 E lines removed is identical to them |
| V2 | pass: old-mode output identical between master and new binaries, on the plain stream and on the `epp` stream |
| V3 | pass: 113 rows, the largest deviation of E_t (t = 0..4) from its set value is 1.1·10⁻⁹, jackknife errors below 10⁻¹⁰, t′ = t* everywhere; κ(M0) = 3.4368952607 (t* = 2) and 3.4368952633 (t* = 3) against 3.436895262165, relative 4.3·10⁻¹⁰ and 3.3·10⁻¹⁰; ESTIMATE_ABOVE_1/45 |
| V4 | pass: the stream path and `predict` agree in all ten printed decimals for M0, MA and MB at both t* (0.0338422637, 0.0436068944, 0.0762043356) |
| V5 | pass: entries beyond four jackknife errors, 1 of 400 (G), 1 of 240 (P), 0 of 40 (E); G2 fails at both t*; INCONCLUSIVE_FIT |
| V6 | pass: 30 complete bins (3000 measurements, 29.6 min on one core). E₁ of G (0,0,0) is 1.2222(821) against YM-N07's 1.2319(52), −0.12 combined errors; E₁ of P (0,0) is 1.5046(423) against 1.5329(65), −0.66. The E channel at t = 1 is 1.79(22), above 1.22; it is not usable (error > 0.1), so m_E falls back to the ratio. G2 passes at both t*, with t′ = 1 for the anchors. The old mode gives identical output with master. Descriptive, not a pass condition: κ(M0) = 0.032(5), κ(MA) = 0.042(8), κ(MB) = 0.11(4), so STRADDLES at this sample size |

**A6. What V6 shows about the production (not a change of procedure).**
- With 3000 measurements in 8 groups of 3 bins, 82 of 84 G classes fall back from t = 2 to t = 1 at t* = 2.
- One low class, (0,0,1), passes at t = 2 with E = 1.168, below the rest energy. With YM-N07's 1.3385 instead, the class would contribute 1.95·10⁻³ to g(6) rather than 5.43·10⁻³. So it makes κ(M0) about 0.007 high, within twice its jackknife error of 0.005.
- The production has about 40 times the measurements and 1.5 times the slices, so the errors at t = 2 should be about 8 times smaller, and the low classes should not fall back.
- MB is large here because almost every class fell back, and MB then takes the free lattice relation. In the production this should not happen to the low classes.

**A5. An additional check, not registered.** `validation/x1-strings-check.awk` is written separately in awk. It sums over the 144 transverse momenta directly instead of over classes, and recomputes two parts of MA at E_T = 1.32:
- the excited strings, 2.007928·10⁻³;
- the two-flux strings, 1.575255·10⁻⁴.

Both equal the `predict` output in all printed digits (`x1-strings-check.txt`, `v4-predict.txt`).

`validation/x2-band-check.awk` does the same for the other MA parts, summing over all 1728 momenta directly: the 0⁺⁺ band, the torelon band, the E⁺⁺ and 2⁺⁺ at rest, the moving 2⁺⁺, and the 0⁺⁺\* and 0⁻⁺ towers. All seven equal the `predict` output in all printed digits, which also checks the class multiplicities of the template.

`validation/x3-mb-check.awk` does the same for MB, with the free lattice relation: the moving 2⁺⁺, the 0⁺⁺\* and 0⁻⁺, the 8 heavier states, and the excited strings with min(Nambu–Goto, free string). All agree in all printed digits.
