# YM-N27 second reducer (Grok 4.7)

Independent reducer in `reduce_independent.rs` in this directory. It is the frozen YM-N26 reducer plus one optional argument, an interpolation of κ in the effective-mass time, and one subcommand, `trend`. Standard library only. Built with `rustc -O --edition 2021 -D warnings` (no warnings). The brief’s path `ledger/evidence/YM-N27/second/` is overridden by the assignment: the file stays here and was not committed.

The N26 PI resolutions in `PI-RESOLUTIONS-n26.md` stay in force, including the N25 items they carry forward. Nothing in the model, the parser, the jackknife, the label rules, the crossover, or the regulator changed.

Production CLI:

```
reduce_independent <n> <groups per stream> <file>[:<file>...] [<t* list> [<G3 lower bound> [<t0>]]]
reduce_independent crossover <line> <x:kappa:sigma> ...
reduce_independent regulator <kappa:sigma> <kappa:sigma> ...
reduce_independent trend <value:error> <value:error> ...
```

With three arguments the t* list is `2,3` and the G3 bound is `0.0019`. With five or fewer arguments the successful reduction is the frozen N26 output. Local subcommands, not used by that argv: `selfcheck`, and `synth <flat|cont> <path> [bins [L [m0 eT mE]]]`.

The binary and the synthetic `*-disp.tsv` files were deleted after the checks. Reproduce with:

```
rustc -O --edition 2021 -D warnings reduce_independent.rs -o reduce_independent
./reduce_independent selfcheck
```

`selfcheck` prints `CHECKS_FAILED 0` and exits 0. That run includes the frozen N25 and N26 checks.

## What changed from the N26 reducer

1. **Optional sixth argument `t0`.** A decimal, or an integer fraction `p/q`. `t_lo = floor(t0)` and `w = t0 - t_lo`. `t_lo` must be in the t* list. `t_lo + 1` must be in the list unless `w = 0`. Otherwise the program exits 2 and does not read the streams. The fifth argument, the G3 bound, has to be present, because the optional arguments are nested. `8/3` is not accepted as a G3 bound.

2. **Interpolation.** For each of M0, MA, and MB, `ln κ(t0) = (1 - w) ln κ(t_lo) + w ln κ(t_lo + 1)`, in the full sample and in every jackknife sample, from that sample’s own κ. The printed central value is the full-sample one. The printed error is the existing jackknife formula, `√((N - 1)/N · Σ_b (q_b - q̄)²)`, applied to the interpolated samples. It is not a combination of the two printed errors. The same line also prints the first-order bound `κ(t0) · ((1 - w) σ_lo/κ_lo + w σ_hi/κ_hi)`. With `w = 0` the sample values are copied, so κ(t0) and its error are the t* = t_lo variant, bit for bit. The lines are appended after `COMPARE`. With five or fewer arguments they are absent.

3. **`trend`.** For each pair `(new, reference)`, `z = (v1 - v2) / √(e1² + e2²)`, the same quotient as `regulator`. `DOWN` if every z ≤ −3, `UP` if every z ≥ +3, `NOT_RESOLVED` if every |z| < 3, `MIXED` otherwise. `|z| = 3` is `DOWN` or `UP`.

4. **No L ≤ 16 assumption.** The N26 code already took L from the stream in the tension, the Nambu–Goto tower, the free-string cutoff, the flux keys, the dispersion, the class list, and the multiplicity sums. `STRING_CUTOFF` is 60 at every L. There is no array, table, or loop bound capped at 16. The synthetic writer accepts L = 18 and L = 20. Class counts are C(L/2 + 3, 3) and C(L/2 + 2, 2): 220 and 55 at L = 18, 286 and 66 at L = 20. Multiplicity sums are 5832 and 324, and 8000 and 400.

The usage text gained the sixth argument and the `trend` line. A successful reduction with five or fewer arguments does not print usage.

## Output added by the sixth argument

Numbers are `{:.16e}`, the same width as `VARIANT`.

```
INTERPOLATED t0 2.6666666666666665e0 t_lo 2 w 6.6666666666666652e-1
INTERPOLATED M0 <kappa> <jackknife sigma> BOUND <first-order bound>
INTERPOLATED MA <kappa> <jackknife sigma> BOUND <first-order bound>
INTERPOLATED MB <kappa> <jackknife sigma> BOUND <first-order bound>
```

If gate G2 fails at `t_lo`, or at `t_lo + 1` when `w ≠ 0`, the model lines are replaced by one line:

```
INTERPOLATED not computed
```

G2 at a listed t* is the N26 anchor rule: glueball class 0 and torelon class 0 both have t′ ≥ 1. A failure at some other listed t* does not suppress the interpolation. The label, the interval, and the variant lines are unchanged either way.

`trend` prints one `TREND z` line per pair and then `TREND DOWN`, `TREND UP`, `TREND NOT_RESOLVED`, or `TREND MIXED`.

## Checks

`selfcheck` applies the tolerances below. All of them passed (`CHECKS_FAILED 0`). Stream files were deleted by that run. The inherited N25 and N26 checks are the ones in `NOTES-n26.md` and still pass inside this binary.

### Backward compatibility, outside `selfcheck`

The frozen `reduce_independent_n26.rs` and this file were compiled separately. On synthetic streams written here, stdout and stderr were byte-identical, and the exit codes matched:

| invocation | lines | result |
|---|---|---|
| `6 8` flat 12³ × 24, 16 bins | 235 | identical |
| same, `2,3` | 235 | identical |
| same, `2,3 0.0019` | 235 | identical |
| same, `2,3 0` | 235 | identical |
| `6 8` continuum 12³ × 24, `2,3,4 0.0015` | 351 | identical |
| two flat files of 8 bins joined by `:` | 235 | identical |
| the N26 bracket `crossover` | 6 | identical |
| the N26 `regulator` example | 3 | identical |

The frozen binary rejects a sixth argument with exit 2. This binary accepts it and appends the `INTERPOLATED` lines. The comparison streams and both binaries were then removed.

### Classes, closed forms, direct κ

| L | G classes | P classes | sum G | sum P | two-flux | three-flux |
|---|---|---|---|---|---|---|
| 18 | 220 | 55 | 5832 | 324 | 972 | 324 |
| 20 | 286 | 66 | 8000 | 400 | 1200 | 400 |

Closed form `2 ln(1 + g(n)) − ln(1 + g(2n))`, with `g(τ) = L³ e^{−τ} + 3 L² e^{−1.2 τ} + 2 e^{−1.5 τ}`:

- L = 18, n = 9: `1.1071717866236133`. Absolute gap to `1.107171786624` is `3.867e−13`.
- L = 20, n = 10: `6.3044141957798672e−1`. Absolute gap to `0.630441419578` is `1.328e−14`.

Direct path, exact planted energies. Continuum gaps are absolute, all under `5e−11`. Flat MA and MB sit about `2e−9` and `1e−9` from the 10-decimal table, the same kind of gap `NOTES-n26.md` records for the producer’s 11-digit streams. The required tolerance is `1e−7` absolute. Every gap below is under that.

| point | M0 | MA | MB | largest \|Δ\| vs table |
|---|---|---|---|---|
| flat 18 | closed form above | `1.5795460347608656` | `1.4812423188692150` | `1.969e−9` |
| flat 20 | closed form above | `7.7203999442512783e−1` | `7.4170444493657961e−1` | `1.137e−9` |
| (d) | `9.7209892525412372e−3` | `1.1099159786216993e−2` | `1.3376570006024921e−2` | `4.746e−11` |
| (e) | `2.8121215085101885e−2` | `3.5901145753147221e−2` | `4.2843317802121056e−2` | `4.685e−11` |

### Parts of g(n)

Boltzmann weight g1 at τ = n. `{:.6e}` matches the two registered parts, and MA equals MB there to better than `1e−18`.

| point | 0++ band (measured G) | torelon band × 3 (measured P) |
|---|---|---|
| (d), τ = 9 | `3.85576295e−3` prints `3.855763e−3` | `1.01201416e−3` prints `1.012014e−3` |
| (e), τ = 10 | `7.28004927e−3` prints `7.280049e−3` | `6.86127517e−3` prints `6.861275e−3` |

The 0++ band is read as the measured glueball slot, all G classes. The torelon band is the measured P slot, which already carries the factor 3. A rest-state-only weight is far smaller (`e^{−9·0.918} ≈ 2.6e−4` at (d)).

### Streams at L = 18 and 20

Sixteen identical bins, count 100, B = 8, so s = 2. Stderr `complete_bins=16 group_size=2`. Every class has t′ = t* at every listed t*. The t* = 2 and 3 lines, and at (e) and the flat L = 20 stream the t* = 4 and 5 lines, match the table to the gaps below. The block before `INTERPOLATED` is byte-identical to the same reduction without t0. Jackknife σ of each κ is 0 or about `1e−17`. The formula gap of the interpolated central value against `exp((1 − w) ln κ_lo + w ln κ_hi)` of the printed variants is 0 (below `1e−18`).

| stream | t* | t0 | M0 gap | MA gap | MB gap | label | 1/80 |
|---|---|---|---|---|---|---|---|
| flat 18 | 2, 3 | 8/3 | `3.9e−13` | `1.961e−9` | `1.969e−9` | `ESTIMATE_ABOVE_1/45` | `ABOVE` |
| flat 20 | 2, 3, 4, 5 | 10/3 | `1.4e−14` | `1.125e−9` | `1.137e−9` | `ESTIMATE_ABOVE_1/45` | `ABOVE` |
| (d) | 2, 3 | 8/3 | `4.75e−11` | `1.38e−11` | `6.0e−12` | `ESTIMATE_BELOW_1/45` | `STRADDLES` |
| (e) | 2, 3, 4, 5 | 10/3 | `1.49e−11` | `4.69e−11` | `2.1e−12` | `ESTIMATE_ABOVE_1/45` | `ABOVE` |

M0 on the flat streams also matches its own closed form to a relative error under `1e−12`. The interpolated values equal the same table entries to the gaps in that table: on these streams κ does not depend on t* past roundoff, so the interpolation reproduces the variant.

Relative error of the effective mass against the planted energy, worst class:

| stream | t ≤ 4 | worst later time |
|---|---|---|
| flat 18 | `6.2e−15` | t = 17, `2.7e−9` |
| flat 20 | `6.2e−15` | t = 19, `1.6e−8` |
| (d) | `5.8e−15` | t = 17, `1.9e−10` |
| (e) | `2.1e−15` | t = 18, `9.4e−11` |

The registered window is t = 0..4, and the listed t* stop at 5. Those are inside `1e−8`. At L = 20, E = 1, the t = 19 mass is `1.00000001612`, relative error `1.612e−8`. That is roundoff of a correlator that has fallen to about `e^{−19}` against an O(1) t = 0 value. The N26 all-time check is unchanged and still covers L ≤ 16. The new stream check requires t ≤ 4, and separately requires the plateau energy at every listed t*.

Parsed weights, from `8/3` and `10/3` in f64:

- `8/3 = 2.6666666666666665`, t_lo = 2, w = `6.6666666666666652e−1`
- `10/3 = 3.3333333333333335`, t_lo = 3, w = `3.3333333333333348e−1`

`w` is one ulp below `2/3` and one ulp above `1/3`. The implementation uses that `w`, not a separately rounded rational. On these streams the two κ values agree, so the ulp does not move the result.

### Jackknife of the interpolation

Two L = 12 continuum streams, two identical bins each. Rests `(1.17, 1.32, 1.80)` and `(1.10, 1.24, 1.70)`. Each file reduced alone has two groups, so its κ is that spectrum. The pool uses one group per file (both bins summed). Leave-one-out is then the other file. A one-group file cannot form its own κ: the leave-one-out sample has no counts, every t is unusable, and G2 fails. That is existing N26 behavior, so the alone reductions use two groups.

Pooled κ at t* = 2 and t* = 3 differ. M0 is `4.130849e−2` and `4.155168e−2`. The separation is `2.4e−4`.

For `8/3`, the printed central value matches the inline formula to a gap of 0. The printed jackknife error matches a jackknife built from the two single-file interpolations to about `1e−16` absolute (the checker’s tolerance was `1e−8`). The error divided by the first-order bound is `0.999996` (M0), `0.999995` (MA), and `0.999993` (MB). None exceeds the bound. The same holds for `10/3` on t* = 3 and 4.

`w = 0` at t* = 3 on that pool, and at t* = 2 on the flat 12³ stream, reproduces the variant κ and its error with `==`, including a nonzero error on the pool (`7.5709056148168911e−3` for M0) and a zero error on the flat MA and MB lines.

On the identical-bin streams the jackknife error and the bound are both roundoff, sometimes a few `1e−16`, and the bound can be the smaller of the two because `κ · (σ/κ)` is not bit-identical to `σ`. That comparison is not the 1% test. The two-spectrum pool is.

### G2 suppresses the interpolation

An L = 4 flat stream with the connected correlator set to 0 for t ≥ 2 has t′ = 0 at t* = 2 and 3. G2 fails, the label is `INCONCLUSIVE_FIT`, and the appended lines are:

```
INTERPOLATED t0 2.6666666666666665e0 t_lo 2 w 6.6666666666666652e-1
INTERPOLATED not computed
```

No `INTERPOLATED M0` line. The lines before that pair match the reduction without t0.

`10/3` on a t* list of `2,3` exits 2 with `t0 requires t* = 4 in the t* list` and empty stdout. `8/3`, `10/3`, `2`, `2.0`, and `4/2` parse. `abc`, `8/0`, `8/3/2`, and an empty token do not. A repeated t* uses the first occurrence: on `2,3,2` the index of t* = 2 is 0. On the flat 12³ stream, t* list `3,2` with `8/3` matches t* list `2,3` to a gap of 0.

### Trend and the two-point crossover

| command | z | verdict |
|---|---|---|
| `0.0282:0.0029` against `0.0391320092:0.0010663375`, and `0.0368:0.0034` against `0.0476600363:0.0013369901` | `−3.5380568444263343`, `−2.9725599371334339` | `MIXED` |
| `2.1332:0.0124` against `2.209561:0.006325` | `−5.4857149935008556` | `DOWN` |
| `0.035:0.003` against `0.0391:0.0011` | `−1.2831309650450315` | `NOT_RESOLVED` |
| `0.05:0.001` against `0.04:0.001` | `7.0710678118654764` | `UP` |

Each z is within `5e−5` of the registered four-decimal value. The CLI prints those lines and exits 0. One value, exit 2.

Boundary cases in `selfcheck`: z = −3 exactly is `DOWN`; z = +3 exactly is `UP`; z = −3 together with z = 0 is `MIXED`; z = −2.999 is `NOT_RESOLVED`; equal values with both errors 0 give z = 0 and `NOT_RESOLVED`; unequal values with both errors 0 give −∞ and `DOWN`. A negative error or a non-finite value is a usage error.

`crossover 1/45 2.05:0.0298666416:0.0007699431 2.30625:0.00936:0.0004` is `BRACKETED`, one downward crossing, `x* = 2.1152937703883770`, `σ = 4.8768153094210093e−3`. The gaps to `2.115294` and `0.004877` are `2.3e−7` and `1.8e−7`. The crossover code is the N26 code. The CLI prints the same `x*`.

## Ambiguities and the reading used

N26 items 1 through 19, as accepted in `PI-RESOLUTIONS-n26.md`, are unchanged. The new readings are these.

1. **Line format.** The producer’s registration describes prose lines (`INTERPOLATED M0: kappa = … +- …`). This reducer keeps the N26 token layout. Formatting is not part of the N26 agreement criterion. The numbers on an `INTERPOLATED M0` line are, in order, the full-sample κ, the jackknife error, and the first-order bound.

2. **Parsing `t0`.** `p/q` is two integers, optional sign, divided in f64. A decimal is an f64 parse. `w = t0 − floor(t0)` in that f64, including the one-ulp gap from `1/3` and `2/3` recorded above. `4/2` is `w = 0`. A non-positive result, a zero denominator, or `floor(t0) < 1` is a usage error.

3. **Which copy of a repeated t*.** The first occurrence in the list. The list is not sorted.

4. **`w = 0`.** The interpolated sample is that jackknife sample’s κ at `t_lo`, not `exp(ln κ)`. The printed error is therefore the variant’s error by `==`. The bound still uses the written formula. With `w = 0` it does not read κ or σ at `t_lo + 1`, and that t* is not required.

5. **Which G2.** The interpolation looks only at `t_lo` and, when `w ≠ 0`, at `t_lo + 1`. The global label is still `INCONCLUSIVE_FIT` if any listed t* fails G2. The variants are still printed.

6. **κ not usable in the logarithm.** If G2 passes but the full-sample κ at an endpoint is not strictly positive and finite, that model prints `INTERPOLATED MA not computed` (or M0 or MB) and the other models are still computed. A non-finite jackknife sample makes that model’s error `nan`, because `jackknife_sigma` already returns `nan` when any sample is non-finite. Neither case appears in the registered synthetics.

7. **Central value versus jackknife mean.** The printed κ(t0) is the full-sample interpolation. The error is the jackknife scatter about the mean of the leave-one-out interpolations, the same formula as every other κ. It is not the scatter about the full-sample value, and it is not `κ · ((1 − w) σ_lo/κ_lo + w σ_hi/κ_hi)`. That expression is only the printed bound.

8. **The 1% check.** Read as: on a stream whose κ actually changes with t*, the jackknife error does not exceed the bound by more than a factor 1.01. The two-spectrum pool is under the bound (ratios `0.99999`). On identical bins both numbers are roundoff, and the inequality is not applied below `1e−12`.

9. **`trend` and the regulator.** Same z, including 0 when the values match and both errors are 0, and ±infinity when they differ and both errors are 0. `±infinity` follows `DOWN` or `UP` when every pair does. A non-finite z from any other cause is `MIXED`. Inputs must be finite and the error must be ≥ 0. The value itself may be negative: an x* is not required to be a positive κ. An odd count, or fewer than one pair, is a usage error (exit 2).

10. **`|z| = 3`.** `NOT_RESOLVED` is strict. z = −3 is `DOWN`. z = +3 is `UP`. One pair at 3 and another inside (−3, 3) is `MIXED`, because the “every” conditions all fail.

11. **Order of the verdict tests.** `DOWN`, then `UP`, then `NOT_RESOLVED`, else `MIXED`. A set that meets an earlier test is not reclassified.

12. **Beta.** Still not tested. N26 item 2 stands. The header is free text.

13. **Crossover.** Unchanged. Two points are already legal. The new registered bracket is the first downward crossing in increasing x, the N26 rule.
