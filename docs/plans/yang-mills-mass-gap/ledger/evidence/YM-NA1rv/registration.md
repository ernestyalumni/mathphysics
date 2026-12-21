# YM-NA1rv. One independent fixed-broad confirmation

**Status:** preregistered for final PI audit. A single confirmation
is eligible under the frozen NA1rs allocation model. No new
acquisition until the PI reviews this registration. There is
no further screen, no pooling, no sample-size extension or retry.

## Frozen allocation and selection

Source f0cbebf1c80c9b012b07071e699d0123f3e4b8d4 remains the
calibrated NA1rp producer, with GPU binary SHA-256
ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04.
The final t80 screen receipt at
ffb77838131012d576e72baba12a8d7ae0976551 records independent
energy and variance-decomposition agreement. Its allocation
design was frozen at 9343e62879a8534732464da0f395a6bde72f4a36
before either longer-inner screen.

The primary t80 result UNRESOLVED and diagnostic flag false
give

    L_hat = 10.0471436268,    G_hat = -0.2424433728,
    s_L = 0.2675659945,       s_G = 0.4497716420,
    M_plan = 0.10 L_hat - G_hat - (s_G+0.10 s_L)
           = 0.7706294939 > 0,
    L_plan = L_hat-s_L = 9.7795776323 > 0.

The signed point gap is noise-compatible with zero. It is not
an assertion that the exact expectation gap is negative.
The independently replayed within-cube variance coefficients
are B_L=1454.8837833 and B_G=4046.7117991. Raw outer coefficients
A_raw,L=-2.51018137 and A_raw,G=-5.08302573 are retained in
the receipt. Only the frozen planning calculation applies the
floor A_planning=0; this neither establishes zero population
outer variance nor guarantees cube-count error scaling.

By the fixed rule with K(C)=sqrt(A_G+B_G/C)+0.10 sqrt(A_L+B_L/C),
the 3.842 planning factor, N rounded up to a multiple of 25
and at least 300, and the 20% time reserve, both independent
allocation calculations selected C64, N1775. C8 and C16 are
cost-ineligible; C32 and C64 are eligible, and C64 has the
least projected time.

| Cubes C | Rounded N | With reserve (s) | Eligibility |
|---:|---:|---:|---|
| 8 | 14150 | 1595.86 | No |
| 16 | 7075 | 869.61 | No |
| 32 | 3550 | 508.24 | Yes |
| 64 | 1775 | 326.03 | Yes, selected |

There has been no adaptation of the criterion or numerical
threshold to produce this selection. The 3.842 factor was
specified before the screens, as a hypothetical normal
80% planning target, without a coverage claim.

## Exact run table (one confirmation)

| Parameter | Value |
|---|---|
| Law | SU(2) Wilson |
| beta | 2.3235 |
| n, W, L, J | 2, 8, 24, 4 |
| Outer configurations, cubes per configuration | 1775, 64 |
| Thermalization, separation (composites) | 500, 5 |
| Outer over-relaxation sweeps per composite | 4 |
| Inner composites, over-relaxations per composite | 80, 2 |
| Precision | 4 bytes per real |
| Flow epsilon, steps | 0.25, 5 |
| Outer seed, inner seed | 7311001300, 7311001301 |
| Machine | Desktop RTX 3060 |

The seed pair is independent of the pilot and all screens in
the pseudorandom stream model, and disjoint from the previous
7311000900/1, 7311001000/1, 7311001100/1 and 7311001200/1
pairs. Searches for prefix 731100130 in master, the NA1/NA1r
branch refs and the coordination file found no prior hits.

Exact command with BIN pointing to the calibrated GPU binary
and CUDA_VISIBLE_DEVICES set to the desktop RTX 3060 UUID:

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 1775 --cubes 64 --therm 500 --separation 5 --outer-or 4 --inner 80 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001300 --real 4 --device 0 --out confirmation.txt
```

The primary observable remains the raw broad weighted energy
after five steps; center and four half-wave components are
diagnostics only. No selection, ramps, other flow steps,
pooling or use of pilot/screen samples in confirmation
estimates. Report only the fresh confirmation data as its
decision.

## Runtime cap and sensitivity

Estimated acquisition cost from the t80 C32 rate and candidate
count ratio is 271.70 s, with 20% reserve 326.03 s, within the
single 600 s cap. For the no-cube-improvement sensitivity model
the same planning target would require N=3400; its C64 projection
with reserve 616.83 s exceeds the cap. The prescribed N1775
confirmation is selected by the frozen fitted rule. If the
floor underestimates true outer variation, the desired
precision may not be attained.

For resource acquisition use a fresh ym-mon sample, desktop
3060 UUID and STATUS entry, low priority, temperature and
progress monitoring, and release after exit. Stop after 600
wall-clock seconds or an actual resource failure. Preserve
partial and error output; no retry or partial-file reduction.
Only a complete file ending # END is eligible. No laptop GPU.

## Fixed reduction and decision

The existing producer, full independent Codex reader, and local
Qwen-assisted reader remain frozen. Run all three on the fresh
sealed file with the 1e-9 scaled comparison gate; exact agreement
on key fields and defined/undefined results. Qwen-assisted
provenance is as in NA1rp (six model-generated signed per-cube
formula contributions, pre-data repaired aggregation and
parser by Codex). Failure of any schema/reader agreement stops
interpretation.

Use the same raw signed terms, per-configuration averaging,
observed sample variance, 25 contiguous delete-block jackknife
and fixed empirical gate. Let G=U-L:

- REVIEW if G_hat < -3 s_G.
- EMPIRICALLY NARROW if L_hat-3 s_L > 0 and
  G_hat+3 s_G <= 0.10*(L_hat-3 s_L).
- Otherwise UNRESOLVED.

Report means and SEs of L,U,G,D,V and ratios, equilibrium-start
weighted mean changes and descriptive diagnostics. Report the
final primary status as observed and stop, even if the estimate
nearly passes. No confirmation top-up or second confirmation.

## Predictions before confirmation acquisition

At the fitted A_planning=0 and t80 B values, the projected
N1775 C64 errors are s_L=0.11317, s_G=0.18874.
The margin threshold 3(s_G+0.1 s_L) is about 0.60017.
At L near 10.05 an expected point estimate of true gap fraction
less than about 0.0403 would clear it. Under the no-cube-
improvement sensitivity case the errors would instead be
0.15556 and 0.26150, threshold 0.83116; a point gap fraction
under about 0.0173 would be needed.

Predict positive lower endpoint, old ratio D/V in [0.25,0.55],
and a measured broad signed gap consistent with a small
nonnegative expectation within three empirical errors.
The fitted planning model and t80 observations make
EMPIRICALLY NARROW the predicted primary classification,
with subjective confidence only moderate (approximately 60%)
given the uncertainty in the actual gap and outer variance.
UNRESOLVED remains plausible, especially under the
no-cube-improvement sensitivity model. These predictions,
including the class, will be compared with the actual
result without any change to the run or criterion.

## Scope

These are conditional-energy expectation bounds under exact
outer equilibrium and appropriate conditional invariance.
Finite thermalization, finite precision, dependence and
uncalibrated empirical jackknife errors remain separate.
The independent confirmation probes bracket narrowness for the
one predeclared physical Wilson test. No confidence coverage,
statement (N) or continuum result is established merely by
an EMPIRICALLY NARROW outcome.
