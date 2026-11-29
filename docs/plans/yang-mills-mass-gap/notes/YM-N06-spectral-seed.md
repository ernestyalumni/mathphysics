# YM-N06: spectral lower bound on the short-side cost κ(n)

Label: pre-registration of 2026-11-27 (everything down to "What it cannot show"), followed by the results of 2026-11-28; unreviewed. Author: Claude Fable 5.2 (strategist).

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

Together: if 0 ≤ s_low ≤ s_n, then κ(n) ≥ F(min(s_low, 1)). (If s_n ≤ 1 use bound 1 and monotonicity. If s_n > 1, bound 2 gives κ(n) > log 2 = F(1).) Every state put into s_low with an upper bound on its energy therefore gives a lower bound on κ(n). For small s, F(s) = 2s − 2s² + O(s³).

**Necessary condition for the seed.** κ(n) ≤ 1/80 forces F(s_n) ≤ 1/80, that is s_n ≤ 0.00629. A single level of energy m then needs n·m ≥ 5.07. The three unit-flux torelon states of energy E_T need n·E_T ≥ 6.17.

## Runs

SU(2) Wilson action, `examples/torelon_scan.rs` (one heat-bath and two over-relaxation sweeps per update, a measurement every 5 updates, 2000 thermalization updates), lattices (2n)³ × 16 with time as the long direction.

| n | Lattice | β | Replicas × measurements | Machine |
|---:|---|---|---|---|
| 4 | 8³ × 16 | 2.00, 2.05, 2.10, 2.15, 2.20, 2.25, 2.30 | 2 × 800,000 | Mac CPU |
| 6 | 12³ × 16 | 2.25, 2.30, 2.35, 2.40 | 1 × 200,000 | desktop RTX 3060 |
| 8 | 16³ × 16 | 2.35, 2.40, 2.45, 2.50 | 1 × 110,000 | desktop RTX 3060 |

States included: the three unit-flux torelons (one per spatial direction, energy E_T(2n)) and the zero-momentum 0++ glueball (energy m₀(2n)),

  s_low = 3 e^{−n E_T} + e^{−n m₀}.

## Analysis, fixed now

`glueball_fit 16 20` on the `-tor` and `-plaq` streams. Primary energy for the bound: the effective mass −ln c(2)/c(1) of the variationally projected correlator plus two jackknife errors. An effective mass of a positive correlator lies above the lowest energy in its channel, so this underestimates s. Secondary: the fit windows [2,5] and [1,3] as printed. An upper *estimate*, not a bound, adds glueball momentum states with the free lattice dispersion and is labeled as such.

## Predictions

1. s_low reaches 0.00629 at n·a√σ between 1.7 and 2.1 for n = 4, 6 and 8, that is near β ≈ 2.20, 2.33 and 2.43 (a√σ from Teper, hep-th/9812187). The three crossings agree in units of n·a√σ within 15%.
2. At n = 4, β = 2.2 the lower bound is below the direct estimate 0.157(104) plus two errors, and at β = 2.3 it is below 2.13.
3. E_T(L) lies within 15% of σL − π/(3L) wherever L·a√σ ≥ 2.5.

If prediction 1 fails, with the crossings drifting in n·a√σ by more than 30% from n = 4 to n = 8, the statement that the seed can hold from a fixed physical size on loses its numerical support.

## Remark for YM-N02 (unreviewed)

The states with nonzero electric flux e ∈ ℤ₂³ contribute Σ_{e≠0} Tr_e 𝖳ⁿ / λ₀ⁿ to s_n, and Tr_e 𝖳ⁿ = (1/8) Σ_k (−1)^{k·e} Z_k, where Z_k is the partition function of the box n × (2n)³ with temporal center twist k. The seed therefore bounds the 't Hooft electric-flux free energies of that box from below. The twist ratios of YM-N02 measure exactly this part of s_n.

## What it cannot show

Monte Carlo certifies nothing. The bound is a necessary condition for the seed: it says below which physical size κ ≤ 1/80 fails, not where it holds. States left out (momentum states, 2++, sectors with two or three units of flux) only raise κ.

## Results (2026-11-28)

All fifteen runs finished with the planned number of measurements. Fit outputs, the reduction scripts and their printed tables are in `ledger/evidence/YM-N06/`; `analyze.py` and `analyze2.py` reproduce `reduction.txt` and `crossings.txt` from the fit files.

**Deviation from the pre-registration.** The scale. Teper's Table 10 has no entry at β = 2.25, 2.35 and 2.45, and the value I quoted for β = 2.2 was from memory (the table gives 0.467(10) on 8³×10, 0.3687(22) at 2.3, 0.2660(21) at 2.4 on 16⁴, 0.1834(26) and 0.1881(28) at 2.5). The tables below therefore use the scale measured on the same lattice, a²σ = (aE_T + π/(3L))/L with L = 2n. It agrees with Teper's values where both exist: 0.481 against 0.467(10), 0.366 against 0.3687(22), 0.2653 against 0.2660(21), 0.1880 against 0.1881(28). With Teper's values and interpolation in log a√σ the three crossings below are 1.84, 1.86 and 1.84.

### The lower bound

Energies are the pre-registered effective masses −ln c(2)/c(1); the bound uses each energy plus two jackknife errors.

| n | β | aE_T(2n) | am₀(2n) | s_low | κ(n) ≥ | n·a√σ |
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

The bound passes 1/80 (log-linear interpolation between neighboring couplings) at

| n | β | n·a√σ |
|---:|---:|---:|
| 4 | 2.208 | 1.89 |
| 6 | 2.353 | 1.86 |
| 8 | 2.442 | 1.84 |

**Reading.** For n = 4, 6 and 8 the seed κ(n) ≤ 1/80 fails whenever the short side is below about 1.85/√σ (the transverse sides are twice that). The three crossings agree within 3% although the lattice spacing halves. This is the necessary condition only.

### Predictions

1. **Holds.** The crossings lie in [1.7, 2.1] and agree within 3% (allowed: 15%); the couplings 2.208, 2.353, 2.442 are near the predicted 2.20, 2.33, 2.43.
2. **Holds, without content.** At n = 4 the bound is 0.010 at β = 2.2 against the direct 0.177(100), and 0.150 at β = 2.3 against the direct 2.15(9). At β = 2.3 the bound is a factor of 14 below the direct value: three torelons and one glueball are a small part of the spectral sum there.
3. **Holds where it is a test.** With Teper's string tensions (β = 2.2, 2.3, 2.4, 2.5) the ratio of aE_T to a²σL − π/(3L) is 1.07, 0.96, 0.98, 0.97, 0.995 and 1.00 (the first with the table value 0.467; `reduction.txt` used 0.469). At the other couplings no independent scale exists, so nothing is tested.

### The estimate with momentum states (labeled an estimate in the pre-registration)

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

- At n = 4 and n = 6 the estimate stays above 1/80 over the whole measured range. At n = 8 it passes 1/80 at n·a√σ = 2.35 (β = 2.372); with the transverse momenta of the torelons added (not pre-registered) at 2.42.
- So the estimate does **not** scale between n = 4 and n = 8. The reason is the counting, not the gap: the 8³ torus at β = 2.0 has 512 momentum states in a band that is narrow compared with am₀ ≈ 2.2, and each of them counts in the trace. The seed is a statement about the whole excited trace, and a mass gap alone does not bound it.
- With the continuum dispersion E(p)² = m₀² + p² and m₀/√σ between 3.5 and 3.9, the same sum passes 1/80 at a short side of 2.27 to 2.16 in units of 1/√σ. The n = 8 value 2.35 is 4% to 9% above that.
- At n = 4, β = 2.2 the estimate (0.150, or 0.204 with torelon momenta) agrees with the direct measurement 0.177(100). This is the only point where the two can be compared; at β = 2.3 the direct value 2.15(9) is far above any of these sums, at the deconfinement coupling of N_t = 4.
- The truncated strong-coupling formula κ ≈ 2(12n²u^{2n²} + 24n³u^{4n}) gives 0.005 at n = 4, β = 2.0, a factor of 6 below the estimate: its glueball energy −4 log u = 3.35 is far above the measured am₀ = 2.16.

### What follows for the program

- A seed at n = 4 or n = 6 is not available anywhere in the scaling window β ≥ 2.0; if it exists there it sits at stronger coupling. The numerical target for Conjecture "small short-side cost at a bounded physical scale" is n ≥ 8 with a short side of about 2.2 to 2.4 in units of 1/√σ (about one fermi, transverse sides two).
- The quantity to control in a proof is the excited trace Σ e^{−nE} of the short-direction transfer operator on the (2n)³ torus, with its momentum multiplicities, not the gap.
- Next measurement, if wanted: n = 16 (32³ × 16 at β ≈ 2.6 to 2.7) to test whether the estimated crossing settles near 2.2 to 2.3; and the 2++ channel, which this estimate leaves out.

### Practical note

`glueball_fit` stops with a parse error on a stream whose last line is incomplete, which happens while `torelon_scan` is still writing or after it is killed. Drop the last line first.

## n = 16: pre-registration (2026-11-28, before any data of this run)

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
