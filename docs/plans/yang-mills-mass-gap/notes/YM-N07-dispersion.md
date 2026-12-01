# YM-N07: the glueball and torelon bands measured at every lattice momentum

Label: pre-registration of 2026-11-28, written before any data of the run; results of 2026-11-29, the pre-registration of the follow-up runs, and the n = 12 results of 2026-11-30 (prediction 3 fails, prediction 4 holds on the registered classes) are at the end. Codex independently replayed the n = 12 readout on December 1. Author: Claude Fable 5.2 (strategist); n = 12 reduction by Claude Opus 5.5 for review by the Codex principal investigator.

**Why.** YM-N06 found that the estimate of the short-side cost with glueball momentum states stays above 1/80 at n = 4 and 6 and passes it only at n = 8. That estimate assumes the free lattice dispersion relation cosh E(p) = cosh m₀ + Σ(1 − cos p_i) for the glueball at every momentum of the (2n)³ torus. The assumption carries the conclusion: at n = 4, β = 2.0 the 512 momentum states give 85 times the zero-momentum term. This run measures the energies instead.

**Quantity.** s_n = Σ over excited states of e^{−nE}, κ(n) ≥ F(min(s_low, 1)) for every s_low ≤ s_n, F(s) = log[(1+s)²/(1+s²)], seed condition s_n ≤ 0.00629 (as in YM-N06). Each momentum k of the spatial torus is a separate sector of the transfer operator, so the lowest state reached by the plaquette operator at momentum k, and by the Polyakov loop of each direction at transverse momentum q, are distinct terms of s_n:

  s_n ≥ 3 Σ_q e^{−n E_T(q)} + Σ_k e^{−n E_G(k)}.

For a correlator Σ A_j e^{−E_j t} with A_j ≥ 0, the effective masses E_0 = −ln c(1)/c(0) ≥ E_1 = −ln c(2)/c(1) are both at least the lowest energy, so inserting them gives lower estimates of the sum without a dispersion relation.

**Runs.** SU(2) Wilson action, `examples/dispersion_scan.rs` (same updates, schedule and smearing as `torelon_scan`: one heat bath and two over-relaxation sweeps per update, a measurement every 5 updates, 2000 thermalization updates), CPU only, low priority, eight jobs:
- n = 4: 8³ × 16, β = 2.00 and 2.10, 900,000 measurements each (seeds 8711, 8712), bins of 3000.
- n = 6: 12³ × 16, β = 2.25 and 2.30, 400,000 measurements each (seeds 8721, 8722), bins of 1000.
- n = 8: 16³ × 16, β = 2.35 and 2.40, two replicas of 170,000 measurements each (seeds 8731 to 8734), bins of 500. The counts come from a timing run with eight concurrent jobs (0.075, 0.175 and 0.40 s per measurement) and a budget of about 20 hours.

**Analysis, fixed now.** `dispersion_fit <n> 40 <files>` for one replica and `<n> 20` for two (40 jackknife bins per coupling). Per class of momenta: variational vector from C(1)v = λC(0)v on the full sample, effective masses E_0, E_1, E_2 with jackknife errors. Sums: zero-momentum states only (the bound of YM-N06); the free dispersion on the measured m₀ (the estimate of YM-N06); the measured glueball band; the measured glueball and torelon bands. In the E_1 sums a class uses E_1 only if it exists in every jackknife sample with an error of at most 0.1, otherwise E_0. Primary: F at s minus two jackknife errors, for the measured glueball and torelon bands with E_1. Secondary: the same with E_0 everywhere, which is weaker and less noisy.

**Predictions.**
1. n = 4, β = 2.00 and 2.10, and n = 6, β = 2.25 and 2.30: the primary value is above 1/80. The seed is excluded at these four points without a dispersion assumption.
2. The measured glueball band sum (E_1) lies between one half and twice the free-dispersion sum at all six points.
3. For the three lowest nonzero momentum classes, E_1 is within 5% of the free dispersion at all six points.
4. n = 8: at β = 2.40 the primary value is above 1/80. At β = 2.35 the glueball band with E_1 gives F between 0.006 and 0.014 (YM-N06 estimate 0.0090, and 0.0093 with torelon momenta), so this point does not decide the seed.

If prediction 2 fails downward (the measured band is below half the free band), the statement "no seed at n = 4 and 6 in the scaling window" of YM-N06 is withdrawn where the measured primary value is below 1/80. If it fails upward, the momentum multiplicity is larger than estimated and the n = 8 crossing moves to a larger box.

**What it cannot show.** Monte Carlo certifies nothing. Effective masses bound energies from above only for exact correlators; here they carry statistical errors, and the periodic time direction adds terms of relative order e^{−E(T−2t)}. States not reached by these two operators (2++, sectors with two or three units of flux, states with the torelon moving along its own axis) are still left out; they only raise s_n.


## Check of the program (2026-11-28, before the run)

`dispersion_scan 8 16 2.2 100 400 5 77 20` and `torelon_scan 8 16 2.2 100 400 5 77` give the same configurations. `dispersion_fit 4 20` at zero momentum prints E_0 = 1.6454(697), E_1 = 1.7388(3479), E_2 = 1.1285(10681); `glueball_fit 16 20` on the plaquette stream prints 1.645(70), 1.739(348), 1.129(1068). The torelon at zero momentum agrees within errors only (1.8185(492) against 1.797(87)), as expected: `torelon_scan` averages the three directions before forming the correlator, `dispersion_scan` after. At the first measurement the program checks Parseval's identity for the Fourier transform and stops if it fails.

## Addendum of 2026-11-29, before any file of the run was read

The audit corrections of YM-O07 were merged into `master` after this pre-registration was written. Two of them apply here, and both are adopted before the analysis.

1. **Jackknife.** `dispersion_fit` now solves the variational problem again in every jackknife sample, as `glueball_fit` does since YM-O07, instead of holding the vector of the full sample fixed. On the check streams above it prints E_1 = 1.7388(3441) at zero momentum; the corrected `glueball_fit 16 20` prints `[1,2]: am = 1.7388(3441)` for the two-point cosh fit on the same stream.
2. **Interpretation.** On a lattice with periodic time an effective mass is not an upper bound on an energy (YM-O07: c(t) = e^{−Et} + e^{−E(16−t)} at E = 0.2 gives −log[c(2)/c(1)] = 0.1722). The sums of this note are therefore exploratory statistics, not bounds, and "excluded" in the predictions means that the statistic is above 1/80 at that sampled point. Where a class has E·(T − 4) below 5, so that the periodic image changes E_1 by more than about e^{−5}, the report says so.

The runs, the classes, the fallback rule, the predictions and the primary quantity are unchanged.


## Results (2026-11-29)

Label: Monte Carlo statistics of sampled correlators at six sampled couplings, read under the rules of YM-O07; not bounds; unreviewed by a person. Evidence: `ledger/evidence/YM-N07/` (the six fit outputs, `reduce.py`, `reduction.txt`, `reduction.json`).

**Runs.** All eight jobs ended normally. The fits use 840,000 measurements at each n = 4 coupling (300 bins of 3000 make 40 jackknife bins of 7, so 20 bins are unused), 400,000 at each n = 6 coupling and 340,000 at each n = 8 coupling. No class has E_1·(T − 4) below 5, so the periodic image stays below e^{−5} everywhere.

**Sums.** s is the sum of e^{−nE} over the listed states; the seed line is s* = 0.00629, F(s*) = 1/80. "Primary" is the pre-registered quantity: glueball and torelon bands with E_1, falling back to E_0 by the fixed rule.

| n | β | four states at rest | free-dispersion model | measured G band | primary: G and P bands | F at s − 2 err | side of 1/80 | G band / model | classes on E_0 |
|---|------|----------|-------------|--------------|---------------|---------|-------|-------|----|
| 4 | 2.00 | 0.000169 | 0.01443(91) | 0.004947(90) | 0.004951(90) | 0.00950 | below | 0.343 | 22 of 50 |
| 4 | 2.10 | 0.000700 | 0.03540(111) | 0.013268(134) | 0.013759(142) | 0.02659 | above | 0.375 | 15 of 50 |
| 6 | 2.25 | 0.000288 | 0.00992(26) | 0.004675(39) | 0.004763(39) | 0.00933 | below | 0.471 | 32 of 112 |
| 6 | 2.30 | 0.000920 | 0.01741(37) | 0.008850(61) | 0.010467(64) | 0.02046 | above | 0.508 | 29 of 112 |
| 8 | 2.35 | 0.000175 | 0.00434(12) | 0.002447(17) | 0.002554(17) | 0.00503 | below | 0.564 | 49 of 210 |
| 8 | 2.40 | 0.001003 | 0.00943(18) | 0.005884(32) | 0.008645(39) | 0.01699 | above | 0.624 | 52 of 210 |

**The four predictions.**
1. Fails at two of four points. The primary value is below 1/80 at n = 4, β = 2.00 (0.00950) and at n = 6, β = 2.25 (0.00933), and above it at β = 2.10 and 2.30.
2. Fails downward at three of six points: the measured glueball band is 0.343, 0.375 and 0.471 of the free-dispersion sum at the three coarsest points, and 0.508 to 0.624 at the others.
3. Holds at five of six points and fails at n = 4, β = 2.10 (5.8% at momentum (1,1,1)). At all six points E_1 lies above the free relation, by 1.5 to 5.8% for the three lowest nonzero momenta.
4. The first half holds (0.01699 at β = 2.40). The second half fails downward: the glueball band at β = 2.35 gives F = 0.00488, below the predicted interval [0.006, 0.014].

Three of the four predictions fail, all in the same direction: the free lattice dispersion relation puts the moving glueball too low, so the model of YM-N06 overcounts the momentum states.

**What the glueball does instead.** With m = E_1 at rest, the energies at the lowest momenta are compared with sqrt(m² + p²), p = 2πk/L:

| n | β | (0,0,1) | (0,1,1) | (1,1,1) | (0,0,2) |
|---|------|-------|-------|-------|-------|
| 4 | 2.00 | −1.2% | −2.3% | −3.8% | −6.0% |
| 4 | 2.10 | −1.1% | −3.0% | −3.3% | −6.1% |
| 6 | 2.25 | −0.1% | −0.3% | −0.8% | −1.2% |
| 6 | 2.30 | −0.0% | −0.1% | −0.6% | −1.2% |
| 8 | 2.35 | +0.8% | +0.8% | +0.5% | +0.6% |
| 8 | 2.40 | +0.4% | +0.9% | +1.0% | +1.0% |

(E_1 of the class against sqrt(m² + p²); the statistical errors are 0.1 to 0.6%.) The same energies exceed the free lattice relation cosh E = cosh m + Σ(1 − cos p) by 1.5 to 7.1%. On the two finer lattices the moving glueball is a relativistic particle to about 1%. At n = 4 it is not: the energies lie 1 to 6% below the relativistic relation and 2 to 7% above the free lattice one.

**Consequence for YM-N06.** The pre-registration fixed it: where prediction 2 fails downward and the primary value is below 1/80, the statement "no seed at n = 4 and 6 in the scaling window" is withdrawn. YM-O07 had already withdrawn it as a claim about the theory; the data now show it was not even a property of the measured states, only of the dispersion model. With the measured bands the statistic lies on opposite sides of the seed line at the two couplings of every n.

**Where the statistic crosses the line.** Linear interpolation of log s in β between the two couplings (two points per n, so no error is attached):

| n | crossing β | n·a√σ, scale (a) | n·a√σ, scale (b) | with E_2 where usable |
|---|-------|---------|-------|-------|
| 4 | 2.023 | 2.87 (extrapolated) | 2.70 | β = 2.022 |
| 6 | 2.268 | 2.39 | 2.43 | β = 2.262 |
| 8 | 2.387 | 2.22 | 2.23 | β = 2.379 |

Scale (a) is the comparison table of YM-N06 `analyze.py` (a√σ at β = 2.2, 2.3, 2.4, 2.5, logarithmic interpolation; below 2.2 it is an extrapolation). Scale (b) is the Nambu–Goto formula σ = (E_T + π/(3L))/L with the torelon at rest measured in the same run. The short side at the crossing falls from about 2.7 to 2.2 as the lattice gets finer. A continuum model with relativistic bands for the scalar glueball and for the torelons (`continuum_estimate.py`) gives s = s* at a short side of 2.19 for m = 3.74 √σ (the SU(2) continuum value as I recall it from Teper, hep-th/9812187; not re-read today) and 2.16 to 2.31 for m between 3.9 and 3.4 √σ; the ratio measured here at n = 8 is 3.5 to 3.7. In that model the glueball band is 14 to 15 times its term at rest; the measured ratios at n = 8 are 15.1 and 12.8. So the n = 8 crossing is where the continuum model puts it, and the n = 4 value sits at a coupling where neither scale is reliable.

**Sensitivity, not pre-registered.** E_1 is not a plateau. Replacing E_1 by E_2 wherever E_2 has an error of at most 0.1 multiplies s by 1.00, 1.08, 1.10, 1.10, 1.17, 1.25 at the six points (central values only) and changes no side.

**Cross-check of the two update codes.** The CPU runs here and the GPU runs of YM-N06 share two lattices. Glueball at rest, E_1: 16³, β = 2.35: 1.0920(47) here, 1.086(8) there; β = 2.40: 0.9736(34) here, 0.968(6) there. Different seeds, machines and code paths agree within one error.

**What this does and does not say.**
- It is not evidence that a seed exists at n = 4 or 6. The sum covers two operator families. The 2⁺⁺ glueballs, excited scalars, states of two or three units of flux, torelons moving along their own axis and all multi-particle states are left out, and each of them raises s. A statistic is not a bound, and its biases do not all point one way. Downward: the energies inserted are effective masses at time separation 1 to 2, which sit above those at 2 to 3 (the E_2 column; up to 25% in s), and the fallback to E_0 raises the energy of the noisy classes. Upward: e^{−nE} is convex, so noise in E inflates each term on average (0.01 to 0.5% of s here, Table 5 of `reduction.txt`), and the periodic image lowers effective masses (below e^{−5} here). Choosing the variational vector on the same sample tends to lower E_0 and raise E_1. The downward effects are the larger ones in these runs, but the net bias is not measured.
- It does remove the reason YM-N06 gave for looking only at n ≥ 8. The measured states do not exclude a seed at n = 4 for β near 2.0 or at n = 6 for β near 2.25.
- The momentum states still carry the sum: the four states at rest are 3 to 12% of the primary value.

**Sector split with the measured bands (YM-R12).** At n = 8, β = 2.35 the primary sum 0.002554 divides into 0.000107 from the torelons (sectors of nonzero flux), 0.002286 from the glueball at nonzero momentum (zero flux, nonzero momentum) and 0.000161 from the glueball at rest (invariant sector). The states outside the invariant sector carry 0.00239, against the 0.00625 that a seed allows for 1 − w, and 96% of that comes from the momentum sectors. YM-R12 quoted 4.3e-3 and "all but 0.3%" from the model; the measured bands halve the first number and leave the conclusion that the sheared partition functions carry it.

**Hosted referee passes (2026-11-29; one sample each; the pre-registration and this Results section as first written).** DeepSeek V4 Pro: SOUND. It confirms the reading of the four predictions and calls the comparison of the n = 4 crossing in string units not meaningful. Gemini 4 Argon: OVERSTATED. It confirms the arithmetic of the tables, the four readings, the crossings and the rest-state fractions, and objects to three things: that "follow sqrt(m² + p²)" is false at n = 4 (accepted; the wording above is changed); that biases toward larger s exist, namely convexity under noise, the periodic image and the choice of the variational vector (accepted; now stated and sized above); and that the n = 4 crossing in string units means little (already marked). Asked for the one measurement that would change the conclusion most, DeepSeek names a direct measurement of κ(n) and Argon the 2⁺⁺ band. Kimi K3.1 Pro gave no report in three calls (output limit twice, one timeout). Gemini 4 Neon gave no output on this prompt in three calls of 4 to 8 minutes, though it answers a one-word prompt. No person has reviewed the section.

## YM-N07b: follow-up runs, pre-registered 2026-11-29

Written after the six fits above were read and before any file of the runs below existed. Run directories keep the same text (`PREREGISTRATION.md`).

**Runs.** Same program, update schedule, smearing and thermalization.
1. Mac, CPU, low priority, eight jobs, about 11 hours: couplings inside the pairs above. n = 4: β = 2.04 and 2.07, 600,000 measurements each (seeds 8761, 8762). n = 6: β = 2.27 and 2.285, 240,000 each (seeds 8771, 8772). n = 8: β = 2.37 and 2.385, two replicas of 110,000 each (seeds 8781, 8783 and 8782, 8784).
2. Laptop, RTX 3070, eight streams: n = 12, 24³ × 16, β = 2.47 (seeds 8741 to 8744) and 2.52 (seeds 8745 to 8748), bins of 100 measurements; each stream stops after 10 hours of wall time and all complete bins count.
3. Desktop, RTX 3060, eight streams, started when the n = 16 run of YM-N06 releases the card: the same two couplings, seeds 8751 to 8754 and 8755 to 8758, same stopping rule.

**Analysis.** `dispersion_fit` with 40 jackknife bins per coupling; primary statistic as above. At n = 12 the laptop and desktop streams are fitted separately first, then together.

**Predictions.**
1. Each of the six new values of s is within 15% of the log-linear interpolation of its pair: 0.00745 (n = 4, β = 2.04), 0.01013 (2.07), 0.00653 (n = 6, 2.27), 0.00826 (2.285), 0.00416 (n = 8, 2.37), 0.00600 (2.385).
2. With four couplings per n the crossing lies in β [2.00, 2.04] for n = 4, [2.25, 2.285] for n = 6, [2.37, 2.40] for n = 8.
3. n = 12: s(2.47) < s* < s(2.52) in the combined fit; the two machines agree within three combined errors at each coupling; the interpolated crossing lies at n·a√σ in [2.1, 2.5] on scale (a). Falsifier: both couplings on the same side of s*.
4. n = 12: for the three lowest nonzero momenta E_1 is within 3% of sqrt(E_1(0)² + p²).

**Limits stated in advance.** The n = 12 runs have about a tenth of the n = 8 statistics per coupling, so more classes fall back to E_0, which lowers s; the report gives their number. GPU streams and CPU streams are different Markov chains of the same algorithm.

**Deviations, recorded 2026-11-29 before any file of these runs was analyzed.** Under eight streams the laptop GPU sat at 89 °C with the driver's thermal slowdown active and the CPU at 96 °C. Streams 8743, 8744, 8747 and 8748 were stopped by hand 20 minutes after launch, with two complete bins each; those bins are set aside and not analyzed. The laptop contributes two streams per coupling (seeds 8741, 8742 and 8745, 8746), fitted with `dispersion_fit 12 20`; the combined n = 12 fit uses `dispersion_fit 12 4` on ten streams per coupling.

The Mac streams were stopped by hand on 2026-11-29 at 18:42 PST, 72 minutes after launch, because the machine was to be restarted; each had 12 to 18 complete bins and none was analyzed. The fragments are kept and not analyzed. If the queue is run again it uses the pre-registered lengths with fresh seeds (8861, 8862, 8871, 8872, 8881, 8883, 8882, 8884); analysis and predictions are unchanged. Predictions 1 and 2 wait for that run.

## YM-N07b at n = 12: results (2026-11-30)

Label: Monte Carlo statistics of sampled correlators at two sampled couplings, read under the rules of YM-O07; not bounds. Reduced by Claude (Opus 5.5) for review by the Codex principal investigator. Codex independently checked all twelve stream hashes and reproduced the 28 published fit files and both reduction outputs byte for byte on December 1. Evidence: `ledger/evidence/YM-N07/n07b/` (`fits.sh`, every fit output with the bins it used in `fits/BINS.txt`, `streams.py` and `streams.txt`, `reduce_n12.py`, `reduction-n12.txt` and `reduction-n12.json`, sha256 of binaries, crate source and streams). The Mac part (predictions 1 and 2) has not been run, so those two predictions stay open.

**Runs and completeness.** Twelve streams of 24³ × 16 were analyzed. Every one was stopped by the pre-registered 10-hour limit (exit 124). In every file each bin is whole and the bins are in order, and no file ends in a partial line, so nothing was trimmed.

| machine | β | seeds | complete bins of 100 measurements |
|---|---|---|---|
| laptop, RTX 3070 | 2.47 | 8741, 8742 | 240, 240 |
| laptop | 2.52 | 8745, 8746 | 240, 240 |
| desktop, RTX 3060 | 2.47 | 8751 to 8754 | 122, 122, 124, 122 |
| desktop | 2.52 | 8755 to 8758 | 123, 123, 122, 123 |

The update schedule is the same as in the first run: 2000 thermalization updates, then a measurement every 5 updates. The laptop streams come from a build of the same source on the laptop. The 24 files of the crate hash identically on both machines, and the small check run gives byte-identical streams on both; only the binary hashes differ. The four laptop streams stopped by hand on 2026-11-29 are not analyzed.

**Deviations.**
1. The deviation note of 2026-11-29 miscounts the desktop: it ran four streams per coupling, not eight. Under the pre-registered rule of 40 jackknife bins per coupling, the desktop fit is therefore `dispersion_fit 12 10`. That is the automatic fit of the run script, and a rerun reproduces it line for line. The combined fit has six streams per coupling, not ten, and its registered command `12 4` gives 24 jackknife bins, not 40. The 24-bin fit is the one reported. With 42 bins (`12 7`) no value moves by more than 0.1 error.
2. The miscount was noticed in a first pass of the fit script, after the combined sums had been printed. The correction follows from the registered rule, and none of the values it changes moves by more than 0.1 error.

**Thermalization and replica consistency** (checks chosen after the data):
- *Start of each stream.* Three vacuum observables were checked in each stream: the plaquette, the smeared plaquette, and the smeared torelon correlator at separation 0. For 33 of the 36 stream–observable pairs, the mean of the first 1000 measurements is within 2 errors of the mean from bin 20 on. The three exceptions are the torelon correlator of desktop streams 8752, 8753 and 8755, at +3.2, −4.4 and +3.9 errors. The three signs differ. These comparisons cannot establish that all slow modes have equilibrated. Dropping the first 20 bins of every stream moves the primary value by −0.25 and −0.13 errors.
- *First half against second half* of every stream. The archived reducer gives +1.1 and +1.4 in units obtained by combining the two reported errors in quadrature. The halves of each Markov chain can be correlated. With the full-sample choice of effective time fixed for every class, the second half lies 1.84% and 2.13% below the first at the two couplings. These are descriptive differences.
- *The six streams of each coupling.* Fitted alone, χ²/dof is 0.41 and 0.93 for the primary value and 0.44 to 1.47 for the energies at rest. For the vacuum observables, χ²/dof is 0.46 to 1.86 (5 dof).

**The statistic** (combined fit; x = n·a√σ on the Teper scale, Table 10 of hep-th/9812187 with logarithmic interpolation):

| β | x | four states at rest | free-dispersion model | measured G band | primary: G and P bands | F at s − 2 err | classes on E_0 |
|---|---|---|---|---|---|---|---|
| 2.47 | 2.50 | 0.000056 | 0.00118(5) | 0.000821(8) | 0.000876(8) | 0.00172 | 223 of 546 |
| 2.52 | 2.11 | 0.000410 | 0.00282(11) | 0.001964(20) | 0.003327(28) | 0.00652 | 226 of 546 |

The machines fitted separately give 0.000869(11) and 0.003362(30) on the laptop, and 0.000881(10) and 0.003294(32) on the desktop.

**The two predictions.**
- **Prediction 3 fails, and its falsifier is triggered.** Both couplings lie below s*, so there is no crossing between them, and the interval [2.1, 2.5] is not tested. The machines agree within 0.8 and 1.6 combined errors.
- **Prediction 4 holds.** E_1 at (0,0,1), (0,1,1) and (1,1,1) lies +0.4 to +1.9% above sqrt(m² + p²), at the two couplings. Refitting each moving energy with its rest energy in the same 24 delete-group samples gives standard errors of 0.41 to 0.58 percentage points on these excesses. The three-percent criterion applies to point estimates. At (0,0,2) the excess is +1.1 and +2.2%.

**The fallback classes do not matter.** The classes on E_0 are all at high momentum. At β = 2.47 the lowest glueball class among them is (6,6,6) and the lowest torelon class (7,7); at 2.52 they are (0,8,8) and (2,10). With E_0 they contribute below 10⁻¹⁴ to s. Even with the free-dispersion energy instead they would contribute below 4·10⁻⁸. The concern stated in advance, that fallbacks lower s, is therefore negligible at n = 12.

**Why the values are low: the energies at rest read high.** The table compares the torelon at rest with its Nambu–Goto energy, E/(σL − π/(3L)), and gives the glueball at rest as m/√σ. Both use the effective masses E_1 (separations 1 to 2) and E_2 (2 to 3) and the Teper scale.

| n | β | x | torelon E_1 | torelon E_2 | glueball E_1 | glueball E_2 |
|---|---|---|---|---|---|---|
| 6 | 2.30 | 2.21 | 0.991(4) | 0.986(13) | 3.34 | 3.33 |
| 8 | 2.35 | 2.51 | 1.018(4) | 0.988(17) | 3.49 | 3.45 |
| 8 | 2.40 | 2.13 | 1.000(2) | 0.973(5) | 3.66 | 3.51 |
| 12 | 2.47 | 2.50 | 1.064(4) | 0.998(12) | 3.98 | 3.88 |
| 12 | 2.52 | 2.11 | 1.109(3) | 1.050(5) | 4.29 | 3.97 |

- *The torelon reads high.* At these lengths the torelon at rest follows the Nambu–Goto form to about a percent, as it does at n = 6 and 8. At n = 12, E_1 lies 6 and 11% above it, at the same physical sizes as the two n = 8 points.
- *So does the glueball.* Teper's 0⁺⁺ mass at β = 2.5 on 20⁴, 0.723(23), is 3.84√σ, below the 4.29 read here at 2.52.
- *Cause.* This is the failure found at n = 16, in milder form. The smearing (16 APE steps) and the time separations (1 to 3 lattice spacings) are fixed in lattice units, so on the finer lattice they reach a shorter physical distance and excited states raise the effective masses.
- *Effect on the sum.* In e^{−nE} the excess is multiplied by n. At β = 2.52 the torelon excess alone lowers each torelon term by a factor of about e^{−12·0.076} = 0.40.

**Where the crossing lies, and how well that is known** (not pre-registered). The first two lines below extrapolate log s linearly in β beyond 2.52. The third line divides every energy by the torelon's ratio at its coupling. It is an illustration of a uniform bias, not a measurement.

| energies | crossing β | x, Teper scale |
|---|---|---|
| E_1 (the primary rule), extrapolated | 2.5439(5) | 1.94 |
| E_2 where its error is at most 0.1, extrapolated | 2.5246(3) | 2.07 |
| E_1 divided by the torelon's ratio, interpolated | 2.5077(2) | 2.20 |

Other sources of uncertainty on the first line are much smaller:
- statistical error: ±0.004 in x;
- the Teper scale's quoted errors: 1.8%, or ±0.035;
- log s linear in log x instead of in β: 1.937;
- scale (a) instead of Teper's: 1.939.

They are small against the spread from 1.94 to 2.20 that comes from the choice of energies, and that spread describes sensitivity to these choices. The total systematic uncertainty is unknown.

Across n, the primary statistic crosses at x = 2.87 (n = 4, extrapolated scale), 2.39 and 2.22. At n = 12 it does not cross between the sampled couplings: it is below s* down to x = 2.11, and extrapolation puts the crossing at 1.94. The data cannot separate a crossing that keeps falling from an estimator whose bias grows with n. Under the uniform-bias illustration the n = 12 crossing sits at 2.20, next to n = 8.

**What size the data inform.** The statistic uses two operator families and noisy effective energies. Finite temporal period, the choice of fitted classes and noise can change the sign of its error. A comparison with s* classifies the fitted statistic at that coupling. At n = 12 both sampled sizes give values below s*:
- x = 2.11: short side 0.94 fm for √σ = 440 MeV, temperature of the short direction 0.67 T_c (T_c = 0.709√σ, the SU(N) fit of hep-lat/0307017 at N = 2);
- x = 2.50: 1.12 fm, 0.56 T_c.

The n = 8 fit placed the crossing of the sampled statistic near 2.2/√σ by interpolation between two couplings (about 1 fm, 0.64 T_c in the adopted scale). The n = 12 results leave its evolution unresolved. Neither result excludes a physical size.

**States left out (uncontrolled).** Additional exact eigenstates contribute positively to the exact spectral sum. The relation between the fitted band sum and its exact counterpart has uncontrolled sign. The missing contributions include
- every state above the lowest in each momentum class of the two operator families. E_1 is not a plateau, and E_2 raises s by factors of 1.54 and 1.66 here;
- the other glueball channels (2⁺⁺, 0⁻⁺, 1⁺⁻ and others) at rest and in motion;
- torelons with flux in two or three directions, and excited strings;
- multi-particle states. In a free-gas approximation they add about s²/2, below 10⁻⁵ here.

The size of the first two is not measured. Neither a seed at n = 12 nor its absence follows from these data.

**Consequences.**
- The question left open by the first run, whether the crossing settles near 2.2/√σ, is not answered at n = 12 with these operators.
- Above β ≈ 2.45 the fixed operator basis loses accuracy. Any further point needs smearing that grows like 1/a² and energies taken at larger separations, which is the lesson of n = 16.
- No further scan is proposed here.
