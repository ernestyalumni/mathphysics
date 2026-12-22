# YM-NA1 second reducer

`reduce_second.rs` is a blind reduction of the brief in this directory, extended by `BRIEF-ADDENDUM.md`. It uses the Rust standard library only. `rustc -O --edition 2021 -D warnings` completes with no warnings. The program reads each file twice and keeps per-configuration sums, not the cube rows. A run with 100 configurations and 2000 cubes per configuration (full and half) had a maximum resident set of 2816 KB.

`--final` is not a reduction mode. The brief's verdict is the class of each window pair inside one `(group, beta, n)`. `--group` reports those pairs. Nothing in the brief combines groups into one further verdict.

## Readings

The block index is 0-based. For configuration `i = 0 .. N/2 - 1` inside a half, the block is `floor(25 i / (N/2))`, which lands in `0 .. 24`. A 1-based index would produce a 26th block on the last configuration.

`N` must be even, and each half must contain at least 25 configurations. Otherwise the two halves or the 25 blocks are not defined, and the file is rejected. `n`, `window`, `side`, `configs`, and `cubes` are positive integers. `tests` must be 6 and `steps` must be four finite values, because the brief fixes 4 levels and 6 components. `beta` is a finite float. `seed` is required and is not used in the statistics. Unknown header keys are the settings the brief says are not needed.

The last non-empty line must be `# END`. Blank lines after it are ignored. Records after it reject the file. Header lines may sit anywhere before `# END`. The plaquette is read and not used.

The jackknife does not reselect the family or the ramp, and it does not recompute the training median or standard deviation. Selection uses the whole training half. The delete-one-block jackknife is only of `ln R` or `ln Omega` on the evaluation half, with that choice held fixed. The standard error is

```
sqrt( ((g-1)/g) * sum_b (theta_(b) - mean_b theta_(b))^2 )
```

with `g = 25`.

The run value is the arithmetic mean of the two directional logarithms. Its error is the arithmetic mean of the two jackknife standard errors. The phrase "added linearly, not in quadrature" is read as that average: the error of the average is `(e_AB + e_BA) / 2`, not `sqrt(e_AB^2 + e_BA^2) / 2`.

An exact tie takes the first candidate in this order: level `0..3` as listed in `steps`, then `center`, `broad`, `momentum`, and for ramps `w = 1`, `1/2`, `1/4`. Comparison is strict `<`.

For the momentum family each component is divided by its own training-half sample standard deviation, with no mean subtraction. `V` and `E` are then averaged with equal weight, and the ratio uses those averages. Ramps do the same after the clamp, with each component's own training median and standard deviation. The sample variance uses divisor `count - 1`. The sample standard deviation is its square root. An even count uses the average of the two central order statistics; an odd count uses the central one. A component with zero training standard deviation makes its momentum family, or its ramp, ineligible.

`Omega` is formed only for ramps with `V >= 0.6` on the training half. On the evaluation half the chosen ramp must have `V > 1/2` and `E > 0`. A non-finite logarithm rejects the file.

`q` must be positive and is used as written. `q > 1` is still used, and it is reported as `anomaly q_above_one`, because the brief calls `q` a probability. A corner coordinate outside `[1 - n, W - 1]` is still used. Each such coordinate increments `anomaly z_out_of_range`.

Check (a) uses full cubes only. For each of the 24 observables, `S_i` is the sum over cubes of `(X_ic - X_i) / q_ic`. The reported value is `mean(S) / (sample_sd(S) / sqrt(N))`, with divisor `N - 1`. It is not inflated by the autocorrelation time. If the mean is 0, the value is 0. If the mean is not 0 and the standard deviation is 0, the value is signed infinity.

Check (b) is the linear test on all 12 families, over the whole run, and only when every configuration has a matching `half` record. For each configuration, `g_i` is the average over its cubes of `(u_i - u_ic)^2 / (2 q)`. Then `E = 4 n^{-4} mean(g_i)`. Momentum components are divided by the full-sample standard deviation before that average, because this check is not split into halves. The paired difference is taken at configuration level:

```
diff = E_full - E_half
diff_err = 4 n^{-4} * sd(g_full - g_half) / sqrt(N)
rel = diff / E_full
rel_err = diff_err / |E_full|
```

`rel_err` scales the paired standard error by `E_full`. It is not a delta-method standard error of the ratio. No `half` records prints `check_b none`.

Check (c) is the integrated autocorrelation time of each observable along configuration index `i = 0 .. N - 1`:

```
gamma(t) = 1/(N - t) * sum_{i=0}^{N-t-1} (X_i - mean) (X_{i+t} - mean)
rho(t) = gamma(t) / gamma(0)
tau_int = 1/2 + sum of rho over the window
```

The window is Geyer's initial positive sequence: add pairs `(rho(1)+rho(2))`, `(rho(3)+rho(4))`, ... while the pair is strictly positive, and stop by lag `floor(N/2)`. This is the lattice convention in which the variance of the mean carries a factor `2 tau_int`, not the convention `1 + 2 sum rho`. The brief names no window parameter, so the positive-sequence rule is used instead of a free cutoff. A series that is still positive at the cap is reported and marked `anomaly autocorr_cap`. A constant series is `undefined`.

Pairs for `alpha` require the same group string, the same `beta` float64 value, and the same integer `n`, with `window_2 = 2 * window_1`. Then `J_2 = 2 J_1`. `alpha = -(ln R(J_2) - ln R(J_1)) / ln 2`. The error is `sqrt(e_1^2 + e_2^2) / ln 2`, with the runs treated as independent. `FALLING` if `alpha - 3 error > 1`, `LEVEL` if `alpha + 3 error < 1`, otherwise `UNDECIDED`. Every duplicate window is paired, and the duplication is reported. There is no verdict that merges pairs.

`AB` means train on the first half and evaluate on the second. `BA` is the opposite. `ln_R` and `ln_Omega` without a suffix are the run averages. Upper limits are `exp(ln + 3 * error)` of those averages.

## Tests

All synthetic files were deleted after the run. Targets below are exact values of the construction. Printed jackknife errors on a balanced design are roundoff around `1e-15`, where the leave-one-out replicates are the same multiset and the formula gives 0.

### Exact symmetric run

`N = 100`, `n = 1`, `W = 2`, `C = 1`, `q = 1`, both halves alternating `X = 0, 2`. Observable 0 has cube values `0` and `1` on those two `X` values. Every other observable is redrawn to `1`. Half-chain cubes copy `X`. `J = 2/1`.

| quantity | value |
| --- | --- |
| chosen linear family, both directions | `L0_center` |
| `ln R`, both directions and the average | `ln(49/200) = -1.40649706843741` |
| `ln R` error | `1.09e-15` (target 0) |
| chosen ramp, both directions | `L0_center`, `w = 1/2` |
| `ln Omega` | `ln(49/102) = -0.7331525151736445` |
| `ln Omega` error | `1.09e-15` (target 0) |
| `upper_R` | `0.24500000000000083` (target `49/200`) |
| `upper_Omega` | `0.4803921568627466` (target `49/102`) |

`w = 1/4` has the same ramp values as `w = 1/2` on this sample. The scan order keeps `w = 1/2`.

Check (a), observable `(level 0, k 0)`: mean `-0.5`, `z = -sqrt(99) = -9.9498743710662`. Every other observable has `z = 0`.

Check (b), `L0_center`: `E_full = 1`, `E_half = 0`, `rel = 1`, `rel_err = 1/sqrt(99) = 0.10050378152592121`. Each broad or non-momentum center channel: `E_full = 2`, `rel = 1`, `rel_err = 0`. Each momentum family: `E_full = 1.98 = 2 * 99/100` after scaling by the full-sample variance `100/99`, `rel = 1`, `rel_err` at roundoff (`1.5e-16`).

Check (c), every observable: `tau_int = 1/2`, window `0`, `rho(1) = -1`. The series is strictly alternating, so the first positive-sequence pair is 0 and the sum stops.

The same numbers are unchanged if all `Z` rows are written before the `O` rows. One corner coordinate set to 99 leaves the numbers unchanged and reports `anomaly z_out_of_range 1`.

### Factor `n^{-4}`

The same sample with `n = 2`, `W = 2`, so `J = 1/1`. `E` scales by `1/16` and `V` does not, so every ratio scales by `1/16` and the chosen family and ramp stay put.

| quantity | value |
| --- | --- |
| `ln R` | `ln(49/3200) = -4.179085790677191` |
| `ln Omega` | `ln(49/1632) = -3.505741237413426` |
| center `E_full` | `1/16 = 0.0625` |
| center `rel` | `1` |

### Factor `1/q`

The same sample with `q = 2` and no half records. `ln R = ln(49/400) = -2.0996442489973552`. `ln Omega = ln(49/204) = -1.4262996957335898`. `anomaly q_above_one 100`.

### Nonzero jackknife

`N = 50`. Each half is 10 values `X = 0` and 15 values `X = 4` on the center channel, with redraw `X - 1`, so `E = 2` and `V = 16` on the full half. `R = 1/8`. Leave-one-out deletes of a 0 and of a 4 are `ln(23/180)` (10 blocks) and `ln(69/560)` (15 blocks).

| quantity | value |
| --- | --- |
| linear family | `L0_center` |
| `ln R` | `ln(1/8) = -2.079441541679836` |
| jackknife error | `0.08728234601009818` |
| ramp | `L0_broad`, `w = 1` |
| `ln Omega` | `ln(48/25) = 0.6523251860396904` |
| ramp jackknife error | `0.4673675768382374` |

The ramp error is the same leave-one-out formula on the three broad values: 8 of `-10`, 9 of `0`, 8 of `10`, redrawn to 0, which clamps to `u in {0, 1/2, 1}` for every `w`. The tie goes to `w = 1`. Check (a) for the constant center shift is `-inf`. The broad channel has mean 0, so its value is 0. There is no half record.

Autocorrelation, matched to an independent implementation of the same definition: center channel `tau_int = 3.584539386260677`, window `6`; broad channel `tau_int = 3.3639617740369774`, window `6`.

### The two halves are not interchangeable

Both halves use `X in {0, 2}`, so the medians match and a ramp that is eligible on one half still has `V > 1/2` on the other. The cube values differ. Training on A and evaluating on B gives `ln R = ln(49/50) = -0.020202707317519466` and `ln Omega = ln(98/51) = 0.653141845946246`. The opposite direction gives `ln R = ln(49/200) = -1.40649706843741` and `ln Omega = ln(49/102) = -0.7331525151736445`. Both directions choose `L0_center` and `w = 1/2`. All four jackknife errors are roundoff around 0. The run `ln R` is the average of `ln(49/50)` and `ln(49/200)`.

### Group verdicts

Reference `R = 49/200` at `q = 1`. Scaling `q` scales every linear `R` by the same factor, so the chosen family stays `L0_center`.

| pair | construction | alpha | class |
| --- | --- | --- | --- |
| `J = 2` with `q = 1/4`, `J = 4` with `q = 1` | `R(J=2) = 4 R(J=4)` | `2` | `FALLING` |
| both `q = 1`, `J = 2` and `J = 4` | equal `ln R` | `0` (printed `-0`) | `LEVEL` |
| `J = 2` with `q = 1/2`, `J = 4` with `q = 1` | `R(J=2) = 2 R(J=4)` | `1` | `UNDECIDED` |

The alpha errors are roundoff around `1e-15`. `J = 2` with `J = 6` produces no pair. Two runs at the same window `J = 2`, plus one at `J = 4`, produce two `LEVEL` pairs and `anomaly duplicate_window`.

The `q = 1/4` run has `ln R = ln(49/50) = -0.020202707317519466` and `ln Omega = ln(49/102) + ln 4`. The `q = 1/2` run has `ln R = ln(49/100) = -0.7133498878774648`.

### Rejections

| file | result |
| --- | --- |
| no `# END` | exit 1, `incomplete file: missing # END` |
| a record after `# END` | exit 1, `data after # END` |
| `N = 51` | exit 1, `N=51 is odd` |
| `N = 40` | exit 1, `half length 20 < 25` |
| `--final` | exit 2 |
| missing path | exit 1 |

### Large stream

`C = 2000` copies of the exact symmetric cubes, including half records. `ln R`, `ln Omega`, the errors, the upper limits, every check (a) ratio, every check (b) relative difference, and every autocorrelation match the `C = 1` file. The check (a) mean scales by 2000, from `-0.5` to `-1000`, and the ratio does not. Resident set 2816 KB.

## Addendum

Two changes. A banner line, and `--without-center`. With the flag absent, stdout and stderr on the synthetic files below match the binary compiled from the program before this edit, byte for byte. `rustc -O --edition 2021 -D warnings` is clean. The synthetic files were deleted after the run.

### Readings

A banner is a `#` line whose first token is `YM-NA1` and whose tokens do not form name/value pairs. Pairing is the same test as a header: an even token count. The data line `# YM-NA1 window v1` has tokens `YM-NA1`, `window`, `v1`, so it is not pairs, and the words are not applied as header fields. `# YM-NA1` alone is the same kind of line. The banner is ignored only when it is physical line 1. The same line later in the file, after a blank line, or after `# END`, is an error: `title line starting with '# YM-NA1' is only allowed as the first line`. A line that does pair, such as `# YM-NA1 ignored`, is an ordinary header. `YM-NA1` is an unknown key and is ignored, which is the old rule for settings the brief does not use.

`--without-center` is recognized only as the first argument, then either one file or `--group NAME FILE...`. It removes the center family, `k = 0`, from both selections. Four centers drop out, leaving broad and momentum at each of the four levels: 8 linear families and 24 ramps. The scan order among what remains is unchanged: level as listed in `steps`, then broad before momentum, then `w = 1`, `1/2`, `1/4`, and the comparison is still strict `<`. Checks (a), (b), and (c) still cover all 24 observables and all 12 families, including center. The jackknife, the average of the two directions, alpha, and the class rule are the same functions of the families that were selected. When the flag is on, the run prints `mode without_center` immediately after `reducer YM-NA1-second`. When it is off, that line is absent, which is why the old output matches.

Usage text lists the flag. `--final` and the data-file errors are unchanged, including their exit codes. `--without-center --final` is the same error as `--final`. The flag after a filename is not recognized; that invocation is usage, exit 2.

### Tests

An independent evaluator, written against the same definitions and not against this program's intermediate sums, selected the family and the ramp, evaluated both directions, and ran the 25-block jackknife. It matches the program on every file below, with and without the flag, to `1e-8`. Closed forms below were checked to `1e-9`. Upper limits match `exp(ln + 3 error)` of the printed averages. On every file, the `check_a`, `check_b`, `check_c`, and `anomaly` lines are identical with and without the flag.

The symmetric file is the one in the first test section: `N = 100`, `n = 1`, `W = 2`, `C = 1`, `q = 1`, both halves alternating `X = 0, 2`, observable 0 redrawn to `0` or `1`, every other observable redrawn to `1`, half records copying `X`. Without the flag the numbers are the ones already recorded (`L0_center`, `ln(49/200)`, `ln(49/102)`, `w = 1/2`). With the flag every non-center family ties, and the scan keeps `L0_broad`, `w = 1/2`.

| quantity | value |
| --- | --- |
| linear family and ramp, both directions | `L0_broad`, `w = 1/2` |
| `ln R` | `ln(49/100) = -7.1334988787746478e-1` |
| `ln R` error | `1.6316879466126221e-15` (target 0) |
| `ln Omega` | `ln(49/51) = -4.0005334613699248e-2` |
| `ln Omega` error | `1.0198049666328888e-16` (target 0) |
| `upper_R` | `4.9000000000000238e-1` (target `49/100`) |
| `upper_Omega` | `9.6078431372549045e-1` (target `49/51`) |

`w = 1/4` ties `w = 1/2` on this sample. `w = 1` has Omega `49/50`, which is larger. Check (a) for `(level 0, k 0)` is still `z = -sqrt(99)`, mean `-0.5`. Check (b) for `L0_center` is still `E_full = 1`, `rel = 1`, `rel_err = 1/sqrt(99)`. The broad channels still have `E_full = 2`. Each momentum family still has `E_full = 1.98`. Every autocorrelation is still `1/2`.

A second file makes the runner-up unique. `C = 2`. Observable 13 (level 2, broad) has one cube on the center pattern and one cube redrawn to `1`. Every other observable has two copies of its symmetric-file redraw, so its ratios do not move. Center stays strictly best without the flag: `ln R = ln(49/200)`, `ln Omega = ln(49/102)`, same printed values as `C = 1`. With the flag, `L2_broad` at `w = 1/2` is strictly best among the 24 ramps and among the 8 linear families. Its linear ratio is `E = 3/2`, `V = 200/49`, `R = 147/400`. Its ramp ratio at `w = 1/2` and at `w = 1/4` is `Omega = 49/68`; `w = 1` is larger, and the tie keeps `w = 1/2`.

| quantity | value |
| --- | --- |
| family and ramp, both directions | `L2_broad`, `w = 1/2`, step `0.3` |
| `ln R` | `ln(147/400) = -1.0010319603292457e0` |
| `ln R` error | `3.2633758932252441e-15` (target 0) |
| `ln Omega` | `ln(49/68) = -3.2768740706548011e-1` |
| `ln Omega` error | `1.0877919644084146e-15` (target 0) |
| `upper_R` | `3.6750000000000360e-1` (target `147/400`) |
| `upper_Omega` | `7.2058823529411997e-1` (target `49/68`) |

A third file keeps the symmetric `X` and moves every broad observable to the far redraw `X = 0 → 2`, `X = 2 → 0` (`E = 8`, `R = 49/25` on the linear test, ramp Omega `196/51`). Momentum stays on the redraw-to-`1` pattern. Without the flag, center still wins both selections. With the flag, every broad loses to momentum, the four momentum families tie, and the scan keeps `L0_momentum`, `w = 1/2`. The ratios are the tied non-center ratios: `ln R = ln(49/100)`, `ln Omega = ln(49/51)`, with the same printed errors and upper limits as the `L0_broad` row above. The momentum scale cancels in `E / V`, so the linear ratio does not depend on dividing by the training standard deviation.

The `N = 50` file from the nonzero-jackknife section still selects `L0_center` and `L0_broad` at `w = 1` without the flag, with `ln R = ln(1/8)`, error `8.7282346010098183e-2`, `ln Omega = ln(48/25)`, error `4.6736757683823738e-1`. Those are the values already recorded. With the flag the center linear family is ineligible and the only remaining linear family is `L0_broad`, whose half is 8 values `-10`, 9 values `0`, and 8 values `10`, redrawn to `0`. `R = 12/25`. The ramp was already that family, so `ln Omega` and its error do not move. Checks stay put, including center `check_a` equal to `-inf`.

| quantity | value |
| --- | --- |
| linear family | `L0_broad` |
| `ln R` | `ln(12/25) = -7.3396917508020043e-1` |
| jackknife error | `6.5410616670738284e-3` |
| ramp | `L0_broad`, `w = 1` |
| `ln Omega` | `ln(48/25) = 6.5232518603969036e-1` |
| ramp jackknife error | `4.6736757683823738e-1` |

The two halves are not interchangeable on a file whose `X` alternates `0, 2` on both halves, while the cubes do not. Half A uses the symmetric redraws. Half B redraws every observable to `0`, so every family on B has linear `R = 49/50` and ramp Omega `98/51`, and the tie goes to center, then to broad once center is removed. Half A keeps center strictly ahead of the others (`R = 49/200` against `49/100`, Omega `49/102` against `49/51`).

| mode | direction | family | `ln R` | `ln Omega` |
| --- | --- | --- | --- | --- |
| default | train A, eval B | `L0_center`, `w = 1/2` | `ln(49/50)` | `ln(98/51)` |
| default | train B, eval A | `L0_center`, `w = 1/2` | `ln(49/200)` | `ln(49/102)` |
| `--without-center` | train A, eval B | `L0_broad`, `w = 1/2` | `ln(49/50)` | `ln(98/51)` |
| `--without-center` | train B, eval A | `L0_broad`, `w = 1/2` | `ln(49/100)` | `ln(49/51)` |

As real numbers the default run averages are `ln R = ln(49/100)` and `ln Omega = ln(49/51)`. The program prints the arithmetic means, `-7.1334988787746478e-1` and `-4.0005334613699262e-2`. The Omega print differs in the last digit from a direct `ln(49/51)`. The flag's run averages are the means of its two logarithms, printed `ln R = -3.6677629759749214e-1` and `ln Omega = 3.0656825566627338e-1`. All four jackknife errors are roundoff, from `1.7e-17` to `1.6e-15`.

Alpha uses those run averages. Pairs are `J = 2/1` with `J = 4/1`, same group, beta, and `n`. The class rule is unchanged. Alpha errors are roundoff and do not cross the `±3` error thresholds.

| pair | flag | alpha | class |
| --- | --- | --- | --- |
| both the symmetric redraw, `q = 1` | off or on | `0` | `LEVEL` |
| `J = 2` at `q = 1/4`, `J = 4` at `q = 1` | off or on | `2` | `FALLING` |
| `J = 2` at `q = 1/2`, `J = 4` at `q = 1` | off or on | `1` | `UNDECIDED` |
| `J = 2` symmetric, `J = 4` with center redrawn to the far cube (`R = 49/25`, so broad wins even with center in the scan) | off | `-1` | `LEVEL` |
| the same pair | on | `0` | `LEVEL` |

On the `q` pairs the flag adds the same constant to both logarithms, because the runner-up ratio is a fixed multiple of the center ratio, so alpha does not move. On the last pair the selected family itself changes at `J = 2` and does not change at `J = 4`, so alpha moves from `-1` to `0`. The single-file `q = 1/4` run is `ln R = ln(49/50)` and `ln Omega = ln(98/51)` with center, and `ln R = ln(49/25)`, `ln Omega = ln(196/51)` without it. `q = 2` still reports `anomaly q_above_one 100`. One full-cube corner set to 99 still leaves every statistic unchanged and reports `anomaly z_out_of_range 1`.

The banner `# YM-NA1 window v1`, the same banner with extra spaces, and `# YM-NA1` alone, each as line 1 of the symmetric file, reproduce that file's stdout aside from the path. `window` in the banner does not set the header `window`. A later banner is exit 1 with the title error, including a banner after a blank first line, a second banner, and a banner after `# END`.

Rejections that do not involve a banner match the previous binary's stdout, stderr, and exit code: missing `# END`, a record after `# END`, `N = 51`, `N = 40`, a missing path, and `--final`.
