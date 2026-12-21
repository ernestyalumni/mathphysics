# YM-NA1rs. Fixed-observable Wilson pilot result

## Result

The registered single SU(2) pilot at beta=2.3235, n=2, W=8, L=24
completed 300 outer configurations and 2,400 cube draws. The primary
fixed broad observable after five flow steps gives empirical lower
and upper energy ratios 0.40528 +/- 0.03534 and 0.47994 +/- 0.06634.
The paired gap ratio is 0.07466 +/- 0.05523. The registered
10-percent narrowness criterion returns **UNRESOLVED**. The physical
pilot therefore cannot resolve whether the selected finite-chain
energy approximates the conditional redraw energy to the registered
precision.

## Labels

- **Verified computation:** run completed on the desktop RTX 3060,
  both frozen reducers ran successfully, and independently computed
  statistics agree.
- **Empirical:** finite-sample endpoint and gap estimates and
  delete-block jackknife standard errors at the finite Wilson proxy.
- **Derived, conditional:** at exact outer equilibrium with appropriate
  conditional invariance, the fork expectation identities of NA1r
  bracket the exact energy.

## Evidence

### Acquisition and reduction

Registration e255ab8002554e16966408dc4e73b2080d5ca7f5 was accepted by the
PI before the run. It fixes the source and calibrated binary from
NA1rp, the seed pair, geometry, single flow level, decision rule, and
600-second cap. The exact one-shot acquisition was:

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 300 --cubes 8 --therm 500 --separation 5 --outer-or 4 --inner 20 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001000 --real 4 --device 0 --out pilot.txt
python3 reduce.py pilot.txt
python3 independent_reduce.py pilot.txt
```

BIN was the calibrated CUDA binary with logical device zero mapped
to the desktop RTX 3060 UUID. The complete raw file has 9,908
lines (300 O and 9,600 Z rows, seven header lines and the end
marker), size 2,107,102 bytes. The acquisition took 32.6 s as
reported by the sampler, 32.70 s wall time, with peak host RSS
112,860 KiB. The in-run resource sample showed 187 MiB GPU memory,
60 C, and no swap or memory stalls. After release the card was idle
with 15 MiB memory use. The primary and independent reducers ran in
0.50 and 0.32 s. All claims and releases are recorded in the private
coordination log. No repeat or partial run occurred.

Reader provenance is the same as NA1rp (see the receipt
1239368409f9747be232a6d4215c0bbfd32b72ea). For the local Qwen-assisted
reader, its six per-cube signed formulas were generated offline,
and aggregation and jackknife were corrected by Codex before data
with independently authored file parsing. The PI held the frozen
comparison gate and the third reader's output. All 132 mapped mean/SE fields agreed across the three readers; maximum scaled difference 1.8893153156567446e-15 at the frozen 1e-9 gate. The local reader independently returned UNRESOLVED for the broad primary.

### Primary fixed broad observable

All errors below are the preregistered empirical 25-block jackknife
standard errors. The variance V uses the observed value once per
outer configuration, and G is the paired signed difference U-L.

| Statistic | Estimate | Error |
|---|---:|---:|
| V | 25.0001609 | 1.8804239 |
| L | 10.1321699 | 0.7824393 |
| U | 11.9985768 | 1.1786499 |
| G | 1.8664069 | 1.3117080 |
| D (old redraw) | 11.2931712 | 0.7134434 |
| L/V | 0.4052842 | 0.0353360 |
| U/V | 0.4799400 | 0.0663419 |
| G/V | 0.0746558 | 0.0552345 |
| D/V | 0.4517239 | 0.0462255 |

The old point estimate lies between the two endpoint estimates:
D-L=1.1610012 and U-D=0.7054057. These signed point differences
do not establish a direction of finite-chain bias. The paired
gap is compatible with zero at three empirical errors. The lower
remains positive in the registered calculation, but

    L - 3 s_L = 7.78485197,
    G + 3 s_G = 5.80153096,
    0.10 (L - 3 s_L) = 0.77848520.

The inequality is false, giving the primary UNRESOLVED decision.
The pilot matches all four pre-data predictions: D/V in [0.25,0.55],
positive L, gap compatible with zero, and unresolved narrowness.

### Diagnostics

The center and four half-wave components were measured at the same
five flow steps, as registered. Each entry is estimate +/- empirical
jackknife standard error. Each diagnostic's same narrowness calculation
was also UNRESOLVED.

| Component | L/V | U/V | G/V | D/V |
|---|---:|---:|---:|---:|
| Center | 0.91223 +/- 0.26545 | 0.65867 +/- 0.27165 | -0.25356 +/- 0.32995 | 0.97528 +/- 0.23511 |
| Half wave 0 | 0.55317 +/- 0.06076 | 0.62253 +/- 0.07443 | 0.06936 +/- 0.07549 | 0.58318 +/- 0.06242 |
| Half wave 1 | 0.47323 +/- 0.06134 | 0.69781 +/- 0.11478 | 0.22457 +/- 0.10272 | 0.55773 +/- 0.06753 |
| Half wave 2 | 0.53275 +/- 0.07313 | 0.72590 +/- 0.12311 | 0.19315 +/- 0.08267 | 0.55764 +/- 0.06244 |
| Half wave 3 | 0.52240 +/- 0.05784 | 0.64338 +/- 0.08167 | 0.12097 +/- 0.07558 | 0.58062 +/- 0.04902 |

Weighted mean changes E[w(F_i-O)] on each equilibrium-start branch:

| Component | Equilibrium 1 | Equilibrium 2 |
|---|---:|---:|
| Center | 0.10995 +/- 0.18510 | 0.20985 +/- 0.20051 |
| Broad | -1.56726 +/- 1.51095 | 0.32160 +/- 1.29449 |
| Half wave 0 | 1.76540 +/- 0.63770 | 0.49528 +/- 0.46482 |
| Half wave 1 | -0.36848 +/- 0.51054 | -0.11970 +/- 0.59230 |
| Half wave 2 | -0.05042 +/- 0.67305 | 0.76564 +/- 0.49551 |
| Half wave 3 | 0.21841 +/- 0.64480 | 0.85914 +/- 0.58558 |

The diagnostic largest absolute weighted mean change-to-error ratio
is about 2.77 (half wave 0, branch 1). These are descriptive
stationarity diagnostics, not a quantified equilibrium or mixing bound.

### Seals

Raw file and readouts are retained externally, with timing, stderr,
monitor samples, provenance, and a verified SHA-256 manifest.

| Artifact | SHA-256 |
|---|---|
| GPU binary | ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04 |
| pilot.txt | 911b2377876ffaac0119feea2c8cbde1e22f72ca520cc2e72cc5656affce39b3 |
| pilot-primary.json | 217bf6652f9f0ac43b4da1fdfae21d81b49866d0d46301e06b6dac0b3d537483 |
| pilot-independent.json | 68c87effae3239ac35a4ca7875f56c06c0038c42ec69746abb9829ee3d5a8205 |

## Not done / not checked

The run is a finite-volume, single-coupling pilot under finite outer
burn-in and finite precision. Outer equilibrium error and the exact
coverage of the empirical bracket are unquantified. A tighter
bracket, proof of statement (N), and a continuum conclusion remain
open. The original NA1 decision remains UNDECIDED.

## Resume here

The single preregistered pilot is complete. Any subsequent measurement
requires a separate run table and pre-data decision rule, incorporating
the observed paired-gap and endpoint errors when planning sample size.
