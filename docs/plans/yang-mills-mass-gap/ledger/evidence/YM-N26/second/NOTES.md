# YM-N26 second reducer (Grok 4.7)

Independent reducer in `reduce_independent.rs` in this directory. It is the YM-N25 reducer generalized from the 12³ × 24 torus to L³ × T with L = 2n and T = 2L, plus the crossover and the regulator check. Standard library only. Built with `rustc -O --edition 2021 -D warnings` (no warnings). The brief’s path `ledger/evidence/YM-N26/second/` is overridden by the assignment: the file stays here and was not committed.

The N25 PI resolutions in `PI-RESOLUTIONS-n25.md` stay in force. The model, the parser, the jackknife, and the label rules are the N25 readings with L taken from the stream.

Production CLI:

```
reduce_independent <n> <groups per stream> <file>[:<file>...] [<t* list> [<G3 lower bound>]]
reduce_independent crossover <line> <x:kappa:sigma> ...
reduce_independent regulator <kappa:sigma> <kappa:sigma> ...
```

With three arguments the t* list is `2,3` and the G3 bound is `0.0019`. Local subcommands, not used by that argv: `selfcheck`, and `synth <flat|cont> <path> [bins [L [m0 eT mE]]]`. Default bins 16, L = 12, continuum rests 1.17, 1.32, 1.80. L must be even and at least 2. The stream is written with T = 2L and tmax = L.

The binary and the synthetic `*-disp.tsv` files were deleted after the checks. Reproduce with:

```
rustc -O --edition 2021 -D warnings reduce_independent.rs -o reduce_independent
./reduce_independent selfcheck
```

`selfcheck` prints `CHECKS_FAILED 0` and exits 0. The frozen N25 file, compiled and run on its own, also prints `CHECKS_FAILED 0`.

## What changed from the N25 reducer

1. **Gate G1.** L, T, and tmax still come from the header. The gate requires L = 2n (n is the first command-line argument), T = 2L, and tmax = T/2. The N25 extra test `tmax >= 4` is removed; tmax = T/2 is the whole tmax test. At the registered points tmax is 12, 14, or 16. A mismatch is a hard error and the reduction stops. The other integrity checks are unchanged: contiguous classes, class 0 at zero momentum, multiplicity sums L³ and L², `# E 0 2`, at least B complete bins, and one schema across files.

2. **L in the formulas.** Tension, Nambu–Goto, the free-string cutoff, the two- and three-flux rest energies, the flux keys, the continuum momenta, and the lattice dispersion already took L as an argument. The constant `LATTICE_L = 12` is gone. The synthetic writer, the direct path, and the flat closed form now take L. The closed form is `2 ln(1 + g(n)) − ln(1 + g(2n))` with `g(τ) = L³ e^{−τ} + 3 L² e^{−1.2 τ} + 2 e^{−1.5 τ}`.

3. **Effective-mass times.** Optional fourth argument, a comma-separated list, each integer ≥ 1. Default `2,3`. The first entry is primary: it is printed first, and with the default list the point estimate is still the `VARIANT 2 MA` line. There is no extra named field. G2 requires t′ ≥ 1 for both anchors at every listed t*. The interval is the min of κ − 2σ and the max of κ + 2σ over the three models and every listed t*. Whitespace around commas is accepted. An empty entry, a non-integer, or a value below 1 is a usage error (exit 2).

4. **Gate G3.** Optional fifth argument, a finite f64, default `0.0019`. The label is `INCONSISTENT_WITH_N22` when the upper end of the interval is strictly below that bound. No `GATE` line is printed, so `2,3` and `2,3 0.0019` produce the same bytes as three arguments.

5. **Files argument.** Only the third argument is the file list, split on `:`. That is the usage in the brief and in both registrations.

6. **Classes.** The writer uses the same enumeration as `dispersion_scan.rs` `classes`: momenta in first-seen order of k = 0 .. L^dims − 1, each component folded by `min(k, L − k)`, then sorted. Counts are C(L/2 + 3, 3) glueball classes and C(L/2 + 2, 2) torelon classes.

7. **`crossover`.** The line is a decimal or `p/q` (`1/45` is the f64 `1.0/45.0`). Points are sorted by increasing x (stable). The first downward neighbors are κ_i > line ≥ κ_{i+1}. Then a = ln κ_i, b = ln κ_{i+1}, l = ln line, and the brief’s formulas give x* and σ(x*). Output is `CROSSOVER` lines in `{:.16e}`.

8. **`regulator`.** Arguments are pairs `(new, reference)`. For each pair, z = (κ₁ − κ₂) / √(σ₁² + σ₂²). `CONSISTENT` when every |z| ≤ 3, otherwise `DIFFERS`. z is printed signed, in `{:.16e}`.

Nothing else in the procedure changed. Printing of energies, variants, the interval, the label, and `COMPARE 1/80` is the N25 format.

## Checks

`selfcheck` applies the tolerances below. All of them passed (`CHECKS_FAILED 0`). Stream files were deleted by that run.

### N25 checks, still in `selfcheck`

These are the frozen checks, now calling the general code at L = 12, n = 6, t* = 2, 3, G3 bound 0.0019. The numbers match `NOTES-n25.md`.

- p₂(0..9) = 1, 2, 5, 10, 20, 36, 65, 110, 185, 300.
- Classes at L = 12: 84 glueball, 28 torelon; sums 1728 and 144; class 0 is zero momentum.
- Tension at E_T = 1.32: σ = 1.1751232934897958e−1. Inversion returns 1.3199999999999998e0.
- Rest 1, key (0,0,1): continuum 1.128785044997, lattice 1.106366058467. Lattice is below continuum.
- Two-flux states 432, three-flux states 144.
- Free boson, |k| ≤ 2000. Fock κ matches the direct sum to better than 1e−12 at z = 2..10. Seven-digit forms: z = 2 `3.746400e−1`, 3 `1.556010e−1`, 4 `6.384160e−2`, 5 `2.577978e−2`, 6 `1.027038e−2`, 7 `4.048394e−3`, 8 `1.582625e−3`, 9 `6.146402e−4`, 10 `2.374442e−4`. At z = 5, Fock 2.5779777669488187e−2 against direct 2.5779777669488323e−2. At z = 6, 1.0270382609254893e−2 against 1.0270382609254025e−2.
- Jacobi largest eigenvalue 4.724752504035, residual 2.001e−15, norm 1.
- In-memory GEVP, max relative error over t = 0..11: E = 1 without vacuum 6.661e−16; E = 1 with vacuum 5.084e−12; E = 1.2 `1.110e−15`; E = 1.5 `2.961e−16`; E = 4.8 `9.252e−16`.
- Flat direct M0 3.4368952621649638 against closed form 3.4368952621649629.
- Continuum direct at m₀ = 1.17, E_T = 1.32, m_E = 1.80: M0 0.0338422636868164, MA 0.0436068943709967, MB 0.0762043356179407. Absolute gaps to the ten-decimal constants are about 1e−11.
- MA g(6) parts: G 1.083527e−2, P 6.191130e−3, E 4.079901e−5, T2 6.119851e−5, moving 2.068525e−3, star 2.701288e−4, pseudo 1.676309e−4, strings 2.007928e−3, two-flux 1.575255e−4, three-flux 3.308524e−6. A5 still matches g(6); the ratios g/ℓ/κ over the printed refs are 1.000000 / 1.000002 / 2.000000 for strings and the same for two-flux.
- Fallback: MA stays 0.0436068943709967. MB moves from 0.0762043356179407 to 0.1068344690242437.
- Unmeasured E: MA equals 1.45 m₀, both 0.0474236389366999. MB equals 1.35 m₀, both 0.1223785799116480. The gap to 1.45 m₀ on MB is 2.981e−2.
- Flat stream, 16 identical bins, B = 8: `complete_bins=16 group_size=2`.

```
VARIANT 2 M0 3.4368952621649593e0  1.1749496091904413e-15
VARIANT 2 MA 1.1932683584300666e1  0
VARIANT 2 MB 9.3429639475436375e0  0
VARIANT 3 M0 3.4368952621649616e0  2.3498992183808826e-15
VARIANT 3 MA 1.1932683584300696e1  4.6997984367617653e-15
VARIANT 3 MB 9.3429639475436677e0  0
INTERVAL 3.4368952621649567e0 1.1932683584300705e1
```

M0 versus the closed form: 3.553e−15 at t* = 2 and 1.332e−15 at t* = 3. Label `ESTIMATE_ABOVE_1/45`, `COMPARE 1/80 ABOVE`.

- Continuum stream: M0 3.3842263686816414e−2, MA 4.3606894370996740e−2 (t* = 3: 4.3606894370996657e−2), MB 7.6204335617940711e−2 (t* = 3: 7.6204335617940752e−2). Interval 3.3842263686816414e−2 to 7.6204335617940752e−2. Absolute gaps to the ten-decimal constants: 1.318e−11, 2.900e−11, 1.794e−11.
- Two files of 8 bins: pooled M0 at t* = 2 is 3.4368952621649602. Both stderr lines say `complete_bins=8 group_size=1`.
- Seventeen bins: `complete_bins=17 group_size=2`, M0 3.4368952621649593.
- E written as zero: stream MA 12.8472527618153531 against direct 12.8472527618154775; stream MB 9.4390717850376316 against direct 9.4390717850376813. G2 passes. Label `ESTIMATE_ABOVE_1/45`.
- Continuum with the connected correlator zero for t ≥ 3: t′ = 1. MA 0.0436068943709966. MB 0.1068344690242435 against direct 0.1068344690242437.
- A stream with no `# E 0 2` is a hard error. The message contains `missing header `# E 0 2``.

### Geometry, classes, flux, tension

| L | G classes | P classes | sum G | sum P | two-flux | three-flux |
|---|---|---|---|---|---|---|
| 12 | 84 | 28 | 1728 | 144 | 432 | 144 |
| 14 | 120 | 36 | 2744 | 196 | 588 | 196 |
| 16 | 165 | 45 | 4096 | 256 | 768 | 256 |

The class counts equal C(L/2 + 3, 3) and C(L/2 + 2, 2). Class 0 is zero momentum. Both flux families satisfy the momentum conditions.

Tension inversion, absolute error below 1e−12:

| L | E_T | σ |
|---|---|---|
| 14 | 1.534720 | 1.1509582546090287e−1 |
| 16 | 1.774877 | 1.1509582448293292e−1 |
| 16 | 0.968203 | 6.4741406716128963e−2 |

Gate messages, each a hard error:

- n = 7 on an L = 16, T = 32 header: `G1 requires L=2n=14 and T=2L=32, found L=16 T=32`.
- n = 7 on L = 14, T = 24: `G1 requires L=2n=14 and T=2L=28, found L=14 T=24`.
- n = 7 on L = 14, T = 28, tmax = 10: `tmax=10 is inconsistent with T=28`.
- n = 7 on L = 14, T = 28, tmax = 14 with no class list: `missing G or P classes` (the geometry gate has already passed).
- CLI `reduce_independent 7 8` on a real 12³ × 24 stream exits 1: `G1 requires L=2n=14 and T=2L=24, found L=12 T=24`.

### Flat spectrum at L = 14 and 16

Sixteen identical bins, count 100, B = 8, so s = 2. Every class has t′ = t* and every effective mass is within 1e−8 relative of the planted energy. Jackknife σ of each energy is below 1e−8. Label `ESTIMATE_ABOVE_1/45`, `COMPARE 1/80 ABOVE`. The checker’s absolute tolerance against the registered table is 1e−7. The writer uses `{:.17e}`, so these streams sit on the closed form. The table values are the producer’s 11-significant-digit streams; the gap is a few times 10⁻⁹.

Closed forms: L = 14, n = 7, `2.5786239582594273`; L = 16, n = 8, `1.7720915886625985`. Both are within 1e−12 of the registered closed forms 2.578623958259 and 1.772091588663. Stream M0 matches its closed form to a relative error of about 3e−15 (t* = 2) and 1e−15 (t* = 3) at L = 14, and 2e−15 and 5e−16 at L = 16.

L = 14, n = 7:

```
VARIANT 2 M0 2.5786239582594201e0  0
VARIANT 2 MA 6.2233829346579093e0  0
VARIANT 2 MB 5.3015387463293129e0  0
VARIANT 3 M0 2.5786239582594237e0  0
VARIANT 3 MA 6.2233829346579297e0  2.3498992183808826e-15
VARIANT 3 MB 5.3015387463293333e0  2.3498992183808826e-15
INTERVAL 2.5786239582594201e0 6.2233829346579341e0
```

Absolute gaps to the table 2.5786239568, 6.2233829294, 5.3015387409: 1.459e−9, 5.258e−9, 5.429e−9.

L = 16, n = 8:

```
VARIANT 2 M0 1.7720915886625945e0  0
VARIANT 2 MA 3.1683974915434998e0  0
VARIANT 2 MB 2.8604159322146119e0  1.1749496091904413e-15
VARIANT 3 M0 1.7720915886625976e0  0
VARIANT 3 MA 3.1683974915435074e0  1.1749496091904413e-15
VARIANT 3 MB 2.8604159322146194e0  1.1749496091904413e-15
INTERVAL 1.7720915886625945e0 3.1683974915435096e0
```

Absolute gaps to the table 1.7720915873, 3.1683974882, 2.8604159288: 1.363e−9, 3.34e−9, 3.415e−9.

### Continuum spectrum at (a), (b), (c)

Direct path (exact planted energies) and the 16-bin stream. Checker tolerance 5e−10 absolute on the direct path and 1e−7 absolute on the stream, against the registered table. Every class has t′ = t* at every listed t*, and every effective mass is within 1e−8 relative of √(rest² + Σ (2π min(k, L − k)/L)²).

| point | path | M0 | MA | MB | |Δ| vs table, largest |
|---|---|---|---|---|---|
| (a) | direct | 1.1219242609370012e−2 | 1.2091679326412929e−2 | 1.5362295567406556e−2 | 3.3e−11 |
| (b) | direct | 3.9806550868535196e−3 | 4.0945612791284313e−3 | 4.5717893913221541e−3 | 2.1e−11 |
| (c) | direct | 4.0257190189677598e−2 | 4.8905731259140585e−2 | 6.1320630971192829e−2 | 4.1e−11 |

Stream at t* = 2 (t* = 3 agrees through the digits shown; the last bit of a few MB lines moves by about 1e−17):

| point | M0 | MA | MB | label | 1/80 |
|---|---|---|---|---|---|
| (a) | 1.1219242609370012e−2 | 1.2091679326412899e−2 | 1.5362295567406509e−2 | ESTIMATE_BELOW_1/45 | STRADDLES |
| (b) | 3.9806550868535196e−3 | 4.0945612791284209e−3 | 4.5717893913221402e−3 | ESTIMATE_BELOW_1/45 | BELOW |
| (c) | 4.0257190189677598e−2 | 4.8905731259140515e−2 | 6.1320630971192752e−2 | ESTIMATE_ABOVE_1/45 | ABOVE |

Intervals:

- (a) `1.1219242609370003e−2` to `1.5362295567406621e−2`
- (b) `3.9806550868535196e−3` to `4.5717893913221671e−3`
- (c) `4.0257190189677598e−2` to `6.1320630971192933e−2`

Point (c) with t* = 2, 3, 4 repeats the same three κ values at t* = 4 (MA 4.8905731259140633e−2, MB 6.1320630971192912e−2, σ about 1e−17). The `CLASS 2`, `CLASS 3`, `VARIANT 2`, and `VARIANT 3` lines are byte-identical to the invocation with t* = 2, 3. Label stays `ESTIMATE_ABOVE_1/45`.

G3 bound 0 at (a) and (b), and 0.0015 at (c), produce the same stdout as the default bound 0.0019, because each interval’s upper end is above 0.0019. A bound of 100 on the L = 12 flat stream, and a bound of 0.10 on (c), give `INCONSISTENT_WITH_N22` with the `VARIANT` lines unchanged. On the flat stream, `COMPARE 1/80` stays `ABOVE`.

### Parts of g(n)

Direct Boltzmann weights g(τ) at τ = n. The checker requires the `{:.6e}` form (seven significant digits) to match the registered table. Measured G, P, E, and the 2⁺⁺ at rest agree between MA and MB to better than 1e−18. MA’s heavier slot is 0.

Point (a), L = 14, τ = 7. MA then MB, in the brief’s row order:

```
5.13791232e-3  4.84327269e-4  3.44649488e-6  5.16974232e-6
2.33832411e-4  2.67013716e-5  1.46614485e-5  0
1.35909090e-4  3.84643360e-6  3.30439163e-8

5.13791232e-3  4.84327269e-4  3.44649488e-6  5.16974232e-6
9.02615429e-4  2.98853101e-4  2.98853101e-4  1.17486741e-4
4.21647412e-4  1.06925073e-5  1.43628871e-7
```

Point (c), L = 16, τ = 8:

```
1.30861318e-2  7.22658418e-3  2.29486185e-5  3.44229277e-5
1.25185574e-3  1.58373944e-4  9.55250287e-5  0
2.37507371e-3  1.97564123e-4  4.38450439e-6

1.30861318e-2  7.22658418e-3  2.29486185e-5  3.44229277e-5
2.81042279e-3  8.87860141e-4  8.87860141e-4  5.12662326e-4
4.87128488e-3  3.11784956e-4  8.35167127e-6
```

Each value prints as the registered seven-digit string (`5.137912e-3`, `4.843273e-4`, and so on through `8.351671e-6`).

### Crossover and regulator

`1/45` parses as 2.2222222222222223e−2, equal to `1.0/45.0`.

Registered bracket `2.05:0.04:0.001`, `2.391667:0.012:0.0005`, `2.733333:0.004:0.0003`:

```
CROSSOVER status BRACKETED
CROSSOVER between 2.0499999999999998e0 2.3916670000000000e0
CROSSOVER x* 2.2168038561299137e0
CROSSOVER sigma 6.8196641351936389e-3
CROSSOVER downward 1
CROSSOVER crossings 1
```

x* is within 1.4e−7 of 2.216804 and σ within 3.4e−7 of 0.006820. The same x* comes back if the three points are passed out of order.

Registered extrapolation `2.05:0.04:0.001`, `2.39:0.03:0.001`:

```
CROSSOVER status NO_POINT_BELOW
CROSSOVER exceeds 2.3900000000000001e0
CROSSOVER x* 2.7446816823290834e0
CROSSOVER sigma 8.6191372584527387e-2
CROSSOVER downward 0
CROSSOVER crossings 0
```

x* is within 3.2e−7 of 2.744682 and σ within 3.7e−7 of 0.086191.

Other crossover cases exercised in `selfcheck`:

- Both points above the line and κ not decreasing, `(2.0, 0.03)` then `(2.5, 0.04)`: `NO_POINT_BELOW`, extrapolation `none`.
- First point already below and κ decreasing, `(2.0, 0.01)` then `(2.5, 0.005)`: `FIRST_AT_OR_BELOW`, x* = 1.4239984532774752, which is below 2.0.
- First point below and κ rising, `(2.0, 0.01)` then `(3.0, 0.05)`: `FIRST_AT_OR_BELOW`, extrapolation `none`, downward 0, upward 1.
- Two downward crossings, κ = 0.05, 0.01, 0.04, 0.005 at x = 1, 2, 3, 4: status `BRACKETED` on the first pair, x* = 1.5038592728251845, downward 2, upward 1, crossings 3.
- One point is a usage error.

Regulator:

```
REGULATOR z 7.4524131352509881e-1
REGULATOR z 8.1623945713582868e-1
REGULATOR CONSISTENT
```

```
REGULATOR z -3.9867823844787456e0
REGULATOR DIFFERS
```

The z values are within 5e−5 of 0.7452, 0.8162, and −3.9868. Further cases: z = 3 exactly (`0.03:0` against `0:0.01`) is `CONSISTENT`; z = 3.00001 is `DIFFERS`; equal κ with both σ = 0 gives z = 0 and `CONSISTENT`; an odd number of arguments is a usage error.

### Backward compatibility, outside `selfcheck`

On three synthetic 12³ × 24 streams written by this file’s `synth` (flat 16 bins, continuum 16 bins, and two flat files of 8 bins joined by `:`), `reduce_independent_n25 6 8 <files>` and `reduce_independent 6 8 <files>` have identical stdout and identical stderr. Stdout is 235 lines. The same bytes come back from `reduce_independent 6 8 <flat> 2,3` and from `reduce_independent 6 8 <flat> 2,3 0.0019`. Stderr on the 16-bin file is `cmp-flat-disp.tsv complete_bins=16 group_size=2`. The comparison files and both binaries were then removed.

## Ambiguities and the reading used

N25 items 1 through 32, as accepted in `PI-RESOLUTIONS-n25.md`, are unchanged. The new readings are these.

1. **tmax ≥ 4.** The N25 gate also required tmax ≥ 4. The brief requires tmax = T/2 and nothing further, so a stream with L = 2n, T = 2L, and tmax = T/2 is accepted even when tmax < 4. Every registered point has tmax = L ≥ 12.

2. **Beta.** Registration section 2 names the point’s β as part of G1. The brief’s gate is L, T, tmax, and the integrity checks it lists. Beta is parsed only as part of the free header text and is not tested. Addendum A6 leaves the β and the printed L, T, n line to the PI.

3. **No GATE line.** The producer prints a G3 line, and its W8 outputs differ only in that line. This reducer keeps the N25 stdout, so the bound appears only by changing the label when it bites. Three arguments, `2,3`, and `2,3 0.0019` are byte-identical.

4. **File arguments.** The third argument is the whole file list, split on `:`. A later argument is the t* list or the G3 bound.

5. **t* order.** The list is used in the order given. It is not sorted. A repeated t* is computed again and printed again. A t* past the last stored correlator still uses the plateau rule: the largest usable t that exists and is ≤ t*.

6. **Primary t*.** The first listed t* is the one printed first. The N25 point estimate κ̂ = κ(MA, t* = 2) is the `VARIANT 2 MA` line whenever 2 is that first entry, which it is for every registered command.

7. **G3 bound.** Any finite f64 is accepted, including 0 and a negative number. Pass is `hi ≥ bound`. Fail is `hi < bound`. A non-finite bound is a usage error.

8. **Crossover sort.** “In increasing x” is read as a stable sort on x. Tied x keep their input order.

9. **Which crossing is the result.** If the point with the smallest x has κ ≤ line, the status is `FIRST_AT_OR_BELOW` and the extrapolation uses the first two points. Otherwise, if any downward neighbor pair exists, the status is `BRACKETED` on the first such pair. Otherwise the status is `NO_POINT_BELOW`, the line `exceeds` the largest x, and the extrapolation uses the last two points.

10. **“none”.** The extrapolation is `none` when the pair’s κ does not strictly decrease. Equal κ is included.

11. **How a crossing is counted.** A downward crossing is κ_i > line ≥ κ_{i+1}. An upward crossing is κ_i < line ≤ κ_{i+1}. `downward` and `crossings` (the sum) are both printed. The reported x* is the first downward crossing, under the priority in item 9.

12. **Two points.** Fewer than two points is a usage error. The registered commands have two or three.

13. **Signs in the crossover.** κ must be positive, because the formula takes ln κ. σ must be finite and ≥ 0. x must be finite. The line must be positive and finite. `p/q` is f64 division, so `1/45` matches the label threshold `1.0/45.0`.

14. **Regulator pairs.** The arguments are (new, reference), (new, reference), …. z uses that order, so the sign is the sign of κ_new − κ_reference. An odd count is a usage error. `|z| ≤ 3` is `CONSISTENT`, including equality. A non-finite z is `DIFFERS`.

15. **Both sigmas zero.** If κ₁ = κ₂ and both σ are 0, z = 0. If the κ differ and both σ are 0, z is ±infinity and the verdict is `DIFFERS`.

16. **Crossover and regulator do not read streams.** They evaluate the numbers on the command line. They do not subtract the model interpolation error or the known physical-time bias. Those stay in the registration text.

17. **Writer precision.** Synthetic correlators are `{:.17e}`, as in the N25 reducer. The registered flat table is the producer’s stream at 11 significant digits. Agreement is the brief’s 1e−7 absolute test. The numbers are in the flat-spectrum section above.

18. **Parts.** As in N25 item A5, the printed parts are the Boltzmann weights g(τ), the `g1` slot, at τ = n. The seven-digit comparison is `{:.6e}`.

19. **String range, MB fallback, bad streams, non-finite κ.** Still the N25 readings accepted by the PI: N + N′ = 60 is included; MB replacement is G and P only; a bad stream aborts; non-finite κ with G2 passing is `INCONCLUSIVE_FIT`; G2 is applied before the interval test.
