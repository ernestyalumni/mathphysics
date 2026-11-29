# YM-N07: the glueball and torelon bands measured at every lattice momentum

Label: pre-registration of 2026-11-28, written before any data of the run; unreviewed. Author: Claude Fable 5.2 (strategist). Results follow when the run ends.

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

