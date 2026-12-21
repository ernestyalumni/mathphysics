# YM-NA1 second reducer

`reduce_second.rs` is a blind reduction of the brief in this directory. It uses the Rust standard library only. `rustc -O --edition 2021` completes with no warnings. The program reads each file twice and keeps per-configuration sums, not the cube rows. A run with 100 configurations and 2000 cubes per configuration (full and half) had a maximum resident set of 2816 KB.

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
