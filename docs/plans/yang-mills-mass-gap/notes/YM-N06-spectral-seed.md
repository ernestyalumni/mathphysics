# YM-N06: conditional spectral lower bound on the short-side cost κ(n)

Label: pre-registration of 2026-11-27 (everything down to "What it cannot show"), followed by the results of 2026-11-28 and the n = 16 results of 2026-11-29; unreviewed. Author: Claude Fable 5.2 (strategist).

**Audit correction, 2026-11-28 (YM-O07).** The spectral algebra is retained, but the archived finite-period effective masses and their +2-jackknife-error offsets are not certified energy upper bounds. Consequently the archived numbers below are conditional evaluations and exploratory crossings, not certified lower bounds on κ, confidence intervals, or exclusions of seeds. The blanket exclusion of n = 4, 6 for all β ≥ 2 is withdrawn. Archived fit outputs and measurements are preserved unchanged. Raw correlator streams are not present in the repository, so production uncertainty and correlations remain unresolved; `resample.py` supplies a paired path for future raw data, with cross-ensemble index sharing only under an explicit independently justified alignment group, and is validated only on synthetic data here.

## Why the direct measurement stalls

The estimator of YM-F03 is κ_β(n) = P(B) ∫₀^β [⟨a₀⟩_A − ⟨a₀⟩_B] dβ′ with A = n × (2n)³ and B = (2n)⁴. Its error is the plaquette error times the number of plaquettes, accumulated along the path in β. After six pairs from β = 0 and four pairs from β = 1.6 on an RTX 3060 the absolute error at n = 4 is 0.06 to 0.11. Twenty more GPU hours would reach about 0.065. The seed threshold is 1/80 = 0.0125. At n = 8 the same error costs 16 times the updates for an error 4 times larger.

## The quantity as a spectral sum

Let 𝖳 be the transfer operator in the short direction on the spatial torus (2n)³, with eigenvalues λ₀ > λ₁ ≥ … ≥ 0 (nonnegative and trace class on every finite torus), and

  s_t = Σ_{i≥1} (λ_i/λ₀)^t = Σ_{i≥1} e^{−t E_i}.

Then Z(n,2n,2n,2n) = λ₀ⁿ (1 + s_n) and Z(2n,2n,2n,2n) = λ₀²ⁿ (1 + s_{2n}), so

  κ(n) = 2 log Z(n,2n,2n,2n) − log Z(2n,2n,2n,2n) = 2 log(1 + s_n) − log(1 + s_{2n}).

Two lower bounds follow.

1. Σ x_i² ≤ (Σ x_i)² for nonnegative x_i gives s_{2n} ≤ s_n², hence κ(n) ≥ F(s_n) with F(s) = log[(1+s)²/(1+s²)]. F′(s) = 2(1−s)/[(1+s)(1+s²)], so F increases on [0,1] and F(1) = log 2.
2. With weights a_i = λ_iⁿ/Tr 𝖳ⁿ, the purity is Σ a_i² ≤ a₀ Σ a_i = a₀ = 1/(1 + s_n), hence κ(n) ≥ log(1 + s_n).

Together: **if** 0 ≤ s_low ≤ s_n, then κ(n) ≥ F(min(s_low, 1)). (If s_n ≤ 1 use bound 1 and monotonicity. If s_n > 1, bound 2 gives κ(n) > log 2 = F(1).) An exhaustive spectrum is not needed for such a lower sum. For any subset S of distinct excited eigenstates, with justified multiplicities d_i and genuine energy upper bounds U_i ≥ E_i,

  s_low = Σ_{i∈S} d_i exp(−n U_i) ≤ s_n.

The trace is basis independent, so no operator normalization is required. A finite-sample estimate or a statistical offset is not a genuine energy upper bound. For small s, F(s) = 2s − 2s² + O(s³).

**Necessary condition for the seed.** κ(n) ≤ 1/80 forces F(s_n) ≤ 1/80, that is s_n ≤ 0.00629. A single level of energy m then needs n·m ≥ 5.07. The three unit-flux torelon states of energy E_T need n·E_T ≥ 6.17. If a valid included-state lower sum gives F(min(s_low, 1)) > 1/80, then κ(n) > 1/80 and the seed is excluded at that coupling. A value at or below 1/80 does not decide. Conversely, certifying the seed requires an upper bound on κ(n), for example by controlling the entire excited trace; a lower bound on κ(n) cannot certify existence.

## Runs

SU(2) Wilson action, `examples/torelon_scan.rs` (one heat-bath and two over-relaxation sweeps per update, a measurement every 5 updates, 2000 thermalization updates), lattices (2n)³ × 16 with time as the long direction.

| n | Lattice | β | Replicas × measurements | Machine |
|---:|---|---|---|---|
| 4 | 8³ × 16 | 2.00, 2.05, 2.10, 2.15, 2.20, 2.25, 2.30 | 2 × 800,000 | Mac CPU |
| 6 | 12³ × 16 | 2.25, 2.30, 2.35, 2.40 | 1 × 200,000 | desktop RTX 3060 |
| 8 | 16³ × 16 | 2.35, 2.40, 2.45, 2.50 | 1 × 110,000 | desktop RTX 3060 |

The archived truncated-state model includes the three unit-flux torelons (one per spatial direction, energy E_T(2n)) and the zero-momentum 0++ glueball (energy m₀(2n)). Its plug-in sum, not a certified lower sum, is

  s_est = 3 e^{−n E_T} + e^{−n m₀}.

## Archived analysis and its corrected interpretation

The archived analysis ran `glueball_fit 16 20` on the `-tor` and `-plaq` streams. It used the periodic log ratio −ln[c(2)/c(1)], added two archived jackknife errors, and inserted the result into s_off = 3 exp[−n(E_T + 2δE_T)] + exp[−n(m₀ + 2δm₀)]. Secondary windows were [2,5] and [1,3]. The archived fitter held the variational vector and inverse covariance fixed across deletions; the current fitter instead refits both, including a new variational vector for every double deletion in its nested covariance. The archived outputs were not regenerated.

The old statement that a positive periodic correlator makes this log ratio an upper bound on the lowest energy is false. For the exact one-state periodic correlator

  C(t) = exp(−Et) + exp[−E(T−t)],   T = 16,

the ratio at t = 1 is 0.172196674134 < E for E = 0.2 and 0.498435781316 < E for E = 0.5. Thus even an exact noiseless log ratio can underestimate the energy. Moreover, adding two statistical errors does not create a deterministic upper bound or a calibrated confidence interval. We therefore write F(min(s_off, 1)) only as the value that would be a lower bound **if** the displayed energy offsets were genuine upper bounds for the included distinct states and their multiplicities were justified independently. Exhaustiveness of the truncated model is not required for that conditional lower-bound direction.

Adding momentum states through a free lattice dispersion is a separate exploratory spectral model, not an upper estimate or a certified bound.

## Historical pre-registered predictions

These were numerical expectations, not existence criteria. A heuristic crossing or its absence cannot decide whether a seed exists.

1. s_low reaches 0.00629 at n·a√σ between 1.7 and 2.1 for n = 4, 6 and 8, that is near β ≈ 2.20, 2.33 and 2.43 (a√σ from Teper, hep-th/9812187). The three crossings agree in units of n·a√σ within 15%.
2. At n = 4, β = 2.2 the conditional spectral value is below the direct estimate 0.157(104) plus two errors, and at β = 2.3 it is below 2.13.
3. E_T(L) lies within 15% of σL − π/(3L) wherever L·a√σ ≥ 2.5.

If prediction 1 fails, with the crossings drifting in n·a√σ by more than 30% from n = 4 to n = 8, that describes only failure of the historical heuristic crossing pattern. It does not disprove a fixed-physical-size seed or remove its mathematical possibility.

## Remark for YM-N02 (unreviewed)

The states with nonzero electric flux e ∈ ℤ₂³ contribute Σ_{e≠0} Tr_e 𝖳ⁿ / λ₀ⁿ to s_n, and Tr_e 𝖳ⁿ = (1/8) Σ_k (−1)^{k·e} Z_k, where Z_k is the partition function of the box n × (2n)³ with temporal center twist k. The seed therefore bounds the 't Hooft electric-flux free energies of that box from below. The twist ratios of YM-N02 measure exactly this part of s_n.

## What it cannot show

Monte Carlo certifies nothing. Even with certified energy upper bounds, a valid spectral lower bound would supply only a necessary condition for a seed, never evidence that a seed holds. Without those bounds the numerical evaluations do not exclude a seed at any coupling. States left out (momentum states, 2++, sectors with two or three units of flux) make a truncated lower sum weaker; a heuristic model that adds some of them remains incomplete.

## Results (2026-11-28)

All fifteen runs finished with the planned number of measurements. Fit outputs and their original printed tables are preserved in `ledger/evidence/YM-N06/`. The corrected scripts require separate output paths and write `reduction-audit.json` and `crossings-audit.json`; they do not overwrite the historical `reduction.json`, `reduction.txt`, `crossings.json`, or `crossings.txt`. Their printed numbers are a replay of archived central fits and printed errors, not a new raw-data analysis.

**Deviation from the pre-registration.** The scale. Teper's Table 10 has no entry at β = 2.25, 2.35 and 2.45, and the value I quoted for β = 2.2 was from memory (the table gives 0.467(10) on 8³×10, 0.3687(22) at 2.3, 0.2660(21) at 2.4 on 16⁴, 0.1834(26) and 0.1881(28) at 2.5). The crossing tables below therefore use the same-energy-derived scale a²σ = (aE_T + π/(3L))/L with L = 2n. This leading Nambu–Goto inversion is statistically and physically dependent on the measured torelon energy entering the spectral sum; it is not an independent scale calibration. The separate `analyze.py` comparison uses Teper table values where available and explicitly flagged logarithmic interpolation/extrapolation elsewhere. At tabulated couplings the two scale conventions give the following numerical comparison: 0.481 against 0.467(10), 0.366 against 0.3687(22), 0.2653 against 0.2660(21), 0.1880 against 0.1881(28). With Teper's values and interpolation in log a√σ the three crossings below are 1.84, 1.86 and 1.84.

### Conditional spectral-formula evaluations

Energies are the archived effective masses −ln c(2)/c(1). The offset uses each central energy plus two archived jackknife errors. The column F(s_off) is not an observed κ and is a lower bound on κ only under the missing certification premises.

| n | β | aE_T(2n) | am₀(2n) | s_off (+2SE offset) | conditional F(s_off) | n·a√σ (same energy) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2.00 | 3.85(49) | 2.161(16) | 0.00016 | 0.0003 | 2.82 |
| 4 | 2.05 | 3.55(19) | 2.009(13) | 0.00029 | 0.0006 | 2.71 |
| 4 | 2.10 | 2.668(38) | 1.849(9) | 0.00062 | 0.0012 | 2.37 |
| 4 | 2.15 | 2.199(16) | 1.668(6) | 0.00161 | 0.0032 | 2.16 |
| 4 | 2.20 | 1.723(7) | 1.519(4) | 0.00511 | 0.0102 | 1.93 |
| 4 | 2.25 | 1.299(3) | 1.372(3) | 0.02026 | 0.0397 | 1.69 |
| 4 | 2.30 | 0.924(1) | 1.226(2) | 0.08117 | 0.1495 | 1.45 |
| 6 | 2.25 | 2.100(37) | 1.366(10) | 0.00025 | 0.0005 | 2.56 |
| 6 | 2.30 | 1.517(16) | 1.221(11) | 0.00085 | 0.0017 | 2.19 |
| 6 | 2.35 | 1.085(4) | 1.097(4) | 0.00558 | 0.0111 | 1.88 |
| 6 | 2.40 | 0.740(3) | 0.975(3) | 0.03691 | 0.0711 | 1.58 |
| 8 | 2.35 | 1.536(16) | 1.086(8) | 0.00016 | 0.0003 | 2.53 |
| 8 | 2.40 | 1.061(7) | 0.968(6) | 0.00095 | 0.0019 | 2.12 |
| 8 | 2.45 | 0.730(4) | 0.861(4) | 0.00914 | 0.0181 | 1.78 |
| 8 | 2.50 | 0.500(2) | 0.769(3) | 0.05525 | 0.1045 | 1.50 |

The conditional offset curve crosses 1/80 (log-linear interpolation between neighboring sampled couplings) at the following archived central-fit values. These are fixed-offset exploratory statistics; the +2SE shift was not propagated through the crossing and is not an interval.

| n | β | n·a√σ |
|---:|---:|---:|
| 4 | 2.208 | 1.89 |
| 6 | 2.353 | 1.86 |
| 8 | 2.442 | 1.84 |

**Reading.** If the included-state energy upper bounds and multiplicities were independently certified, a value strictly above 1/80 would exclude the corresponding seed at that sampled coupling; a value at or below 1/80 would not decide. The present offsets are not energy upper bounds, so the archived output neither certifies nor excludes a seed. In particular, the sampled ranges are only n = 4: β = 2.00–2.30, n = 6: β = 2.25–2.40, and n = 8: β = 2.35–2.50; nothing here covers all β ≥ 2. The three central crossing values have range/mean = (1.890 − 1.839)/1.861666… ≈ 2.7395%. This descriptive spread is not a scaling-precision measurement: raw-data uncertainties, cross-ensemble correlations, scale systematics, fit-window bias, and the leading Nambu–Goto truncation were not propagated.

### Historical predictions: numerical comparison only

1. The exploratory crossings lie in [1.7, 2.1], with couplings 2.208, 2.353, 2.442 near the historical expectations 2.20, 2.33, 2.43. This is not validated scaling or a seed prediction.
2. At n = 4 the conditional offset value is 0.010 at β = 2.2 against the direct 0.177(100), and 0.150 at β = 2.3 against the direct 2.15(9). These compare different quantities; they do not bound the direct measurement or quantify the missing states.
3. With independent Teper-scale inputs at available tabulated couplings, the historical ratios of aE_T to a²σL − π/(3L) are 1.07, 0.96, 0.98, 0.97, 0.995 and 1.00 (the first uses the table value 0.467; historical `reduction.txt` used 0.469). Interpolated or extrapolated couplings are not independent scale tests. These comparisons do not validate the dispersion or Nambu–Goto truncations.

### The exploratory momentum-state model (labeled an estimate in the pre-registration)

Adding the glueball states of nonzero momentum on the (2n)³ torus with the free lattice dispersion cosh E(p) = cosh m₀ + Σᵢ(1 − cos pᵢ) gives:

| n | β | n·a√σ | κ(n) estimate |
|---:|---:|---:|---:|
| 4 | 2.00 | 2.82 | 0.029 |
| 4 | 2.10 | 2.37 | 0.066 |
| 4 | 2.20 | 1.93 | 0.150 |
| 6 | 2.25 | 2.56 | 0.020 |
| 6 | 2.30 | 2.19 | 0.036 |
| 8 | 2.35 | 2.53 | 0.0090 |
| 8 | 2.40 | 2.12 | 0.019 |

- **Within the sampled outputs only**, the glueball-momentum model stays above 1/80 for n = 4 and n = 6. At n = 8 its conditional curve crosses 1/80 at n·a√σ = 2.35 (β = 2.372); adding transverse torelon momenta (not pre-registered) gives a heuristic crossing at 2.42. No crossing at n = 4 or 6 in these sampled ranges is not evidence of absence elsewhere, and the n = 8 crossing is not evidence that a seed exists.
- The model does not exhibit a common crossing across n = 4, 6 and 8 in the sampled output. One visible feature is the counting: the 8³ torus at β = 2.0 has 512 momentum states in a band narrow compared with am₀ ≈ 2.2. This is a property of the heuristic truncated model, not a determination of the full trace or of the gap.
- With the continuum dispersion E(p)² = m₀² + p² and m₀/√σ between 3.5 and 3.9, the same sum passes 1/80 at a short side of 2.27 to 2.16 in units of 1/√σ. The n = 8 value 2.35 is 4% to 9% above that.
- At n = 4, β = 2.2 the estimate (0.150, or 0.204 with torelon momenta) agrees with the direct measurement 0.177(100). This is the only point where the two can be compared; at β = 2.3 the direct value 2.15(9) is far above any of these sums, at the deconfinement coupling of N_t = 4.
- The truncated strong-coupling formula κ ≈ 2(12n²u^{2n²} + 24n³u^{4n}) gives 0.005 at n = 4, β = 2.0, a factor of 6 below the estimate: its glueball energy −4 log u = 3.35 is far above the measured am₀ = 2.16.

### What follows for the program

- The archived numerical output neither certifies nor excludes a seed at n = 4, 6 or 8. The former blanket statement for n = 4, 6 and all β ≥ 2.0 was outside both the certified mathematics and the sampled ranges. The heuristic n = 8 crossing is an exploratory model output, not a numerical target whose existence has been established.
- For certified exclusion, the quantity to control is a justified lower sum over included distinct states in the excited trace Σ exp(−nE) of the short-direction transfer operator on the (2n)³ torus, not merely a fitted gap. Establishing F(min(s_low, 1)) as a bound requires the energy-upper-bound and multiplicity premises stated above. Certified existence instead needs an upper bound on κ(n), for example from an upper bound on the entire excited trace.
- Production crossing uncertainties remain **not done**. A future analysis must recover the raw paired streams, document block alignment and autocorrelation choices, propagate the same-energy scale and energy estimates jointly, and separately report independent Teper-scale comparisons. `resample.py` implements that paired block-bootstrap route without inventing missing cross-ensemble correlations. No new ensemble was run for this correction.

### Practical note

The current fitter rejects an incomplete final measurement rather than editing the input stream. Use only completed, preserved raw files; prepare derived equal-size blocking inputs separately when pooled replicas have unequal lengths.

## n = 16: pre-registration (2026-11-28, before any data of this run)

**Interpretation after YM-O07.** The preregistration below is preserved as written. Its “lower bound” means the exploratory spectral statistic formed from periodic-time fit estimates and fixed statistical offsets. Only a certified lower bound strictly above 1/80 can exclude a seed. The thermal-contamination estimate and the expected exclusion at β = 2.70 are hypotheses of the preregistration. A crossing alone does not decide the fixed-physical-size conjecture. Any change in the fitter or uncertainty calculation should be recorded separately from the preregistered procedure.

**Why.** The lower bound passed 1/80 at n·a√σ = 1.890, 1.856, 1.839 for n = 4, 6, 8, and the estimate with glueball momentum states passed it only at n = 8, at 2.35 (2.42 with torelon momenta). The statement that the seed can hold from a fixed physical short side on rests on three sizes within a factor of two. This run doubles n once more.

**Runs.** The same `torelon_scan` binary (same sha256 as in `ledger/evidence/YM-N06/BINARIES-desktop.sha256`), 32³ × 16, time as the long direction, updates on the RTX 3060. 10,000 thermalization updates from a hot start, a measurement every 10 updates. β = 2.55, 2.60, 2.65, 2.70; two replicas of 16,000 measurements each (seeds 8641 to 8644 and 8651 to 8654). A measurement costs 3.6 s of one CPU thread, measured beforehand on throwaway streams that are not analyzed; that fixes the statistics for about 20 hours.

**Analysis, fixed now.** `glueball_fit 16 20` on the two replicas of each `-tor` and `-plaq` stream.

- Primary, as before: the effective mass −ln c(2)/c(1) of the projected correlator plus two jackknife errors, for E_T and m₀; s_low = 3 e^{−n E_T} + e^{−n m₀} with n = 16; scale a²σ = (aE_T + π/(3L))/L with L = 32.
- Secondary A, the same physical time separation as the primary at n = 8, since the lattice spacing is about half: the effective mass −ln c(3)/c(2) plus two errors.
- Secondary B: the fit window [2,5].
- Estimates with momentum states exactly as in `analyze2.py` (free lattice dispersion).
- Crossings of 1/80 by log-linear interpolation between neighboring couplings, in the variable x = n·a√σ.

**Predictions.**

1. The lower bound (primary) passes 1/80 at x between 1.70 and 1.90. With secondary A it passes between 1.75 and 1.93, within 5% of 1.839.
2. The estimate with glueball momentum states passes 1/80 at x between 2.15 and 2.40, and not above the n = 8 value 2.354 by more than its interpolation error. Finer lattices have more momentum states below a fixed energy, but the free-dispersion sum converges to its continuum value, which gave 2.16 to 2.27 for m₀/√σ = 3.9 to 3.5.
3. E_T(32) lies within 5% of σL − π/(3L) with √σ from Teper's Table 10 at β = 2.6 and 2.7 (a√σ = 0.1326(30), 0.1005(20)).

If the primary crossing lies outside 1.66 to 2.03, more than 10% from 1.84, the fixed-physical-size statement fails at this size. If the 16 APE steps of the operator basis no longer project onto the ground states at this lattice spacing, the primary and secondary A crossings will differ by more than 5%; that is reported as a limitation of the operators, not as a result about κ.

**Known limitation, stated before the run.** The time extent 16 equals n. Thermal terms in the correlators are of relative order s₁₆, below 1% wherever the seed is not already excluded. At β = 2.70 the lattice is at about 0.88 of the deconfinement temperature for time extent 16 (critical coupling 2.7395(100), Teper, Table 14), so that point is expected to be excluded and is not used for energies beyond that statement.

### Addendum of 2026-11-29, before the n = 16 run ended and before any of its files was read

1. **Reduction script, fixed in advance.** `ledger/evidence/YM-N06/n16/reduce_n16.py` carries out the analysis above. Run on the archived n = 8 fits it reproduces the archived crossings (1.839 at β = 2.442; 2.354 and 2.422 for the two momentum-state models).
2. **Jackknife (YM-O07).** The fits will be made twice: with the pinned binary named in the pre-registration, and with the corrected `glueball_fit` of `master`, which refits the variational vector in every jackknife sample. Both are reported; the second is the one to read.
3. **Reading (YM-O07).** "Bound" and "lower bound" in the predictions mean the statistic F at the energies plus two jackknife errors. None of it is a certified bound.
4. **Prediction 2 after YM-N07.** The momentum-state model uses the free lattice dispersion relation, which the measured glueball energies do not follow (YM-N07: they follow sqrt(m² + p²) to 1% on the finer lattices, and the measured band is 0.34 to 0.62 of the model). The prediction is evaluated as written. Beside it the script prints the same sum with relativistic bands for the glueball and the torelons, labeled as not pre-registered; at n = 8 that variant crosses at x = 2.27, and the bands measured in YM-N07 cross at 2.23.

## n = 16: results (2026-11-29)

All eight streams finished with 16,000 measurements each. The run took 26.3 hours instead of 20, because the GPU was shared with other runs (5.9 s per measurement). The fits were made twice with `glueball_fit 16 20`, once with the pinned binary and once with the corrected fitter; the effective masses agree to every printed digit, and the errors of the window fits are 1.0 to 2.1 times larger with the corrected fitter. The numbers below are from the corrected fits. Fit outputs, both reductions, the checksums of the sixteen raw streams and of the binaries are in `ledger/evidence/YM-N06/n16/`. Everything here is a statistic of sampled correlators in the sense of YM-O07; nothing is a certified bound.

### The pre-registered statistics

x (same energy) is n·a√σ with a²σ = (aE_T + π/(3L))/L. x (Teper) uses a√σ = 0.1326(30) at β = 2.60 and 0.1005(20) at 2.70 from Teper's Table 10, and logarithmic interpolation at 2.55 (with 0.1881(28) at β = 2.50) and at 2.65.

| Estimator | β | aE_T(32) | am₀(32) | x (same energy) | x (Teper) | F(+2 err) |
|---|---:|---:|---:|---:|---:|---:|
| primary, −ln c(2)/c(1) | 2.55 | 0.957(10) | 0.729(7) | 2.814 | 2.53 | 0.00001 |
| | 2.60 | 0.717(6) | 0.689(7) | 2.449 | 2.12 | 0.00008 |
| | 2.65 | 0.522(4) | 0.672(5) | 2.107 | 1.85 | 0.00128 |
| | 2.70 | 0.391(3) | 0.692(7) | 1.841 | 1.61 | 0.01043 |
| secondary A, −ln c(3)/c(2) | 2.55 | 0.851(27) | 0.654(10) | 2.659 | 2.53 | 0.00004 |
| | 2.60 | 0.645(13) | 0.624(13) | 2.328 | 2.12 | 0.00019 |
| | 2.65 | 0.461(7) | 0.592(10) | 1.987 | 1.85 | 0.00311 |
| | 2.70 | 0.325(4) | 0.598(9) | 1.692 | 1.61 | 0.02880 |
| secondary B, window [2,5] | 2.55 | 0.817(25) | 0.658(9) | 2.607 | 2.53 | 0.00005 |
| | 2.60 | 0.637(17) | 0.600(18) | 2.315 | 2.12 | 0.00021 |
| | 2.65 | 0.453(11) | 0.587(13) | 1.971 | 1.85 | 0.00313 |
| | 2.70 | 0.343(8) | 0.587(14) | 1.734 | 1.61 | 0.01925 |

Crossings of 1/80, by log-linear interpolation between neighboring couplings:

| Statistic | Primary | Secondary A | Secondary B |
|---|---:|---:|---:|
| F(+2 err), x (same energy) | none: below 1/80 at all four couplings | 1.803 (β = 2.681) | 1.790 (β = 2.688) |
| F(+2 err), x (Teper) | below 1.61 | 1.69 | 1.66 |
| free-dispersion model, glueball momenta, x (same energy) | none: 0.01225 at β = 2.70 | 1.880 (β = 2.668) | 1.880 (β = 2.669) |
| the same with torelon momenta | 2.073 (β = 2.656) | 2.105 (β = 2.633) | 2.119 (β = 2.628) |
| relativistic bands, not pre-registered | 2.061 (β = 2.659) | 2.090 (β = 2.635) | 2.102 (β = 2.631) |

### The predictions

1. **First half not decided, second half holds.** The primary statistic stays below 1/80 through β = 2.70, where x = 1.841 and F = 0.0104, so its crossing lies below x = 1.841 and was not bracketed. Continuing the last two points log-linearly would put it at x = 1.82, β = 2.704; that is an extrapolation. With secondary A the crossing is at 1.803, inside [1.75, 1.93]. The next subsection shows that neither half could have failed by much.
2. **Fails.** The glueball-momentum model does not reach 1/80 in the sampled range with the primary energies and crosses at 1.880 with secondary A. Both are below the predicted interval [2.15, 2.40].
3. **Fails.** With the primary estimator, aE_T(32) is 1.353 times σL − π/(3L) at β = 2.60 and 1.346 times at β = 2.70, against a predicted 5%.

The falsifier (primary crossing outside 1.66 to 2.03) is not triggered. The operator clause compares the primary and secondary A crossings; with the extrapolated primary value they differ by 1%, so its trigger is not met either. The operators nevertheless do not project onto the ground states at these couplings, as the table of the next subsection shows. The trigger was badly chosen, for the reason that follows.

### The same-energy variable is an identity

With L = 2n,

  x² = n² a²σ = n² (aE_T + π/(6n))/(2n) = (n·aE_T + π/6)/2,

so the torelon term of the statistic is

  3 e^{−n E_T} = 3 exp(π/6 − 2x²)

for every n, every coupling and every estimator of E_T, by algebra. Alone it reaches s = 0.00629 at n·E_T = 6.167, that is at x = 1.829. The glueball term at rest moves the crossing up: the two-state curve 3 exp(π/6 − 2x²) + exp(−r x) = 0.00629 with r = m₀/√σ is solved by x = 1.872, 1.859, 1.852, 1.846 for r = 3.4, 3.6, 3.74, 3.9. Adding two errors to E_T moves it down by about n·δE_T/(2x).

The archived crossings 1.890, 1.856, 1.839 at n = 4, 6, 8, and 1.80 here, are therefore fixed to within a few percent by the definition of the scale. Their agreement is not a test of scaling, and prediction 1, its falsifier and the trigger of the operator clause were written in a variable that cannot move. The test is the crossing in an independent scale. With Teper's values the earlier crossings are 1.84, 1.86, 1.84 at n = 4, 6, 8. At n = 16 the pre-registered statistics cross below 1.61 (primary), at 1.69 (secondary A) and at 1.66 (secondary B): 8% to more than 12% lower.

### Why the early-time estimators are too high at this lattice spacing

Ratio of the torelon energy estimate to σL − π/(3L) with Teper's scale (the formula carries the scale error, 4.8% at β = 2.60 and 4.4% at 2.70), and the glueball estimate in units of √σ:

| β | −ln c(2)/c(1) | −ln c(3)/c(2) | cosh, t = 3 | cosh, t = 4 | window [4,8] | window [5,8] |
|---:|---:|---:|---:|---:|---:|---:|
| torelon, 2.60 | 1.353 | 1.217 | 1.091(34) | 1.036(58) | 0.998(45) | 0.942(72) |
| torelon, 2.70 | 1.346 | 1.119 | 1.057(14) | 0.971(17) | 0.981(19) | 0.994(27) |
| m₀/√σ, 2.55 | 4.62 | 4.14 | | | 4.01(21) | 4.35(35) |
| m₀/√σ, 2.60 | 5.20 | 4.71 | | | 3.98(21) | 4.14(32) |
| m₀/√σ, 2.65 | 5.82 | 5.13 | | | 4.19(25) | 4.34(30) |
| m₀/√σ, 2.70 | 6.89 | 5.95 | | | 4.47(23) | 4.09(28) |

From separation 4 on the torelon energy agrees with the Nambu–Goto value within the errors. At separation 1 it is 35% above, and the glueball estimate does not scale at all: am₀ = 0.73, 0.69, 0.67, 0.69 over a range in which a√σ falls by a factor of 1.57. The operator basis has at most 16 smearing steps at every coupling, so its physical size shrinks with the lattice spacing; at n = 4, 6, 8 the same estimator gave ratios 0.96 to 1.07. The glueball estimate keeps falling through separation 4. In the late windows it is 4.0 to 4.5 in units of √σ with errors of 5% to 8%, against the 3.4 to 3.9 used for the continuum estimate, and at the two finest couplings 16 time slices are only 1.6 to 1.85 in units of 1/√σ, so a plateau cannot be confirmed. Energies read too high make the statistic too small and move its crossing to finer lattices, which is the shift seen in the independent scale.

### Later windows (not pre-registered, written after the fits were read)

`late_time.py` evaluates the same two-state statistic with energies from later fit windows, and the same sum with relativistic bands E(p)² = E(0)² + p² for the glueball and the three torelons.

| Window | F(+2 err): β, x (Teper) | F(central): β, x (Teper) | relativistic bands: β, x (Teper) |
|---|---:|---:|---:|
| [3,6] | 2.672, 1.74 | 2.666, 1.77 | 2.607, 2.08 |
| [4,7] | 2.664, 1.78 | 2.655, 1.82 | 2.590, 2.19 |
| [4,8] | 2.663, 1.78 | 2.654, 1.83 | 2.596, 2.15 |
| [5,8] | 2.669, 1.75 | 2.656, 1.82 | 2.587, 2.22 |

With windows starting at separation 4 or 5 the two-state statistic crosses at x = 1.82 to 1.83 in Teper's scale (central energies; about 0.02 from the energy errors and 0.04 from the scale), against 1.84, 1.86, 1.84 at n = 4, 6, 8. The offset version is lower, 1.75 to 1.78, because two errors of aE_T are now 0.33 in the exponent. The sum with relativistic bands crosses at 2.15 to 2.22, against the measured-band crossings 2.70, 2.43, 2.23 at n = 4, 6, 8 (YM-N07) and the continuum estimate 2.16 to 2.31.

### What this says and does not say

- At n = 16 the pre-registered estimators are not usable: the operator basis does not reach the ground states at separations 1 and 2. Predictions 2 and 3 fail for that reason, not because of anything about κ.
- The agreement of the two-state crossings across n in the same-energy variable was built into the variable. In an independent scale, and with energies read where the torelon correlator has flattened, the four sizes give 1.84, 1.86, 1.84 and 1.82 to 1.83. That is the statement that the torelon of length 2n ≈ 3.7/√σ follows the Nambu–Goto formula and that the glueball term is a small correction; the selection of the windows at n = 16 was made after seeing the data.
- The two-state statistic leaves out every moving state. With relativistic bands the crossing sits near 2.2 at n = 16, as at n = 8; this run measured no moving state, and the glueball energies entering those bands may still lie above the ground state at the two finest couplings, which would make the band sum too small.
- The thermal terms were estimated in the pre-registration as below 1%. With the late-window energies and bands the excited trace is about 0.03 at β = 2.65 and 0.12 at β = 2.70, so the two finest points carry thermal contamination of that relative order.
- A run that could decide the n = 16 crossing needs smearing that grows with the lattice (the number of steps scaling as 1/a², up to about 64 here), a time extent of at least 32, and the momentum projections of YM-N07. None of that has been run.
