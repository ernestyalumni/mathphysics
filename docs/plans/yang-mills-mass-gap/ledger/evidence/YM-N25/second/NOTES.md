# YM-N25 second reducer (Grok 4.7)

Independent reducer in `reduce_independent.rs` in this directory. Standard library only. Built with `rustc -O --edition 2021` (also with `-D warnings`; no warnings). The brief’s path `ledger/evidence/YM-N25/second/` is overridden by the assignment: the file stays here and was not committed.

Production CLI: `reduce_independent <n> <groups per stream> <file>[:<file>...]`. Production is `reduce_independent 6 8` plus the six streams. Extra local subcommands, not used by that argv: `selfcheck`, and `synth <flat|cont> <path> [bins]`.

The binary and the synthetic `*-disp.tsv` files were deleted after the checks. Reproduce with:

```
rustc -O --edition 2021 reduce_independent.rs -o reduce_independent
./reduce_independent selfcheck
```

`selfcheck` prints `CHECKS_FAILED 0` and exits 0. A separate production-argv smoke test on a 16-bin flat stream printed the same VARIANT / INTERVAL / LABEL / COMPARE block as the flat stream check, and `complete_bins=16 group_size=2` on stderr.

## What the program does

Parser. Header lines starting with `# ` supply `L`, `T`, `tmax`, the G classes (`# G c k0 k1 k2 mult`), the P classes (`# P c k0 k1 mult`), and `# E 0 2`. Data lines are `kind`, bin, class, count, then values. G, P, and E carry `W = 10*(tmax+1)` upper-triangle sums, ordered `i`, then `j ≥ i`, then `t`. GB carries four vacuum sums. A bin is complete when its GB line (exactly four finite values) arrives and every G class, every P class, and the E line are present with the same count and exactly `W` finite values. Later lines do not revive a finished bin. Truncated or unparseable data lines are ignored. The first data line of a kind wins; a later duplicate is ignored. Completion order is stream order.

Integrity (hard error, `error: ...` on stderr, exit 1, whole reduction stops). `L = 12`, `T = 24`, `tmax = T/2 ≥ 4`, `# E 0 2` present, class indices contiguous from 0, class 0 at zero momentum, sum of G multiplicities = `L³ = 1728`, sum of P multiplicities = `L² = 144`, identical schema across files, at least `B` complete bins, header after data is fatal, a duplicate class header is fatal, a malformed `# G` / `# P` / `# E` header is fatal. The spectral time `n` is the CLI argument, not `L`. Model formulas use the file’s `L`, which must be 12.

Groups. For each file, `s = floor(N/B)`, group `b` sums bins `[b·s, (b+1)·s)`, the tail after `B·s` is dropped, and groups are pooled in file order. Means are count-weighted. The reported energy and κ are the full-sample values. The jackknife error uses the leave-one-out values only: `σ = sqrt(((n−1)/n) Σ (x_b − x̄)²)` with `x̄` the mean of those leave-one-out values. An empty leave-one-out (only if `B = 1` and one group has all the counts) is undefined; it is not a Cholesky failure.

Correlators. `C_ij(t)` is the mean of `A_ij(t)`, symmetrized. G class 0 subtracts `mean(GB_i)·mean(GB_j)` at every `t`, both means from the same sample.

GEVP. Cholesky `C(0) = LLᵀ` fails if a pivot (Schur complement) is `≤ 0` or non-finite. `M = L⁻¹ C(1) L⁻ᵀ` is symmetrized. A Jacobi solver takes the algebraically largest eigenvalue. `v = L⁻ᵀ w`. If Cholesky fails in the full sample or in any jackknife sample that has data, every existing sample of that class uses `v = (0,0,0,1)`.

Effective mass. `E_t = −ln(c(t+1)/c(t))` when `c(t) > 0`, the ratio is positive, and the result is finite. Usable when defined in the full sample and every jackknife sample, and `t = 0` or `σ ≤ 0.1`. For `t* ∈ {2, 3}`, `t′` is the largest usable `t ≤ t*`, the same `t′` in every sample. No usable `t` means no energy. Fell back means `t′ < t*`.

Anchors. `m₀` is G class 0, `E_T` is P class 0. `m_E` is the E energy when `t′ ≥ 1`; otherwise E++ is unmeasured. Gate G2: both anchors have `t′ ≥ 1` at both `t*`.

Models. One `contribute` path builds M0, MA, and MB in the full sample and in each jackknife sample from that sample’s own energies and anchors.

- M0: `ℓ(τ) = ln(1 + Σ m e^{−τE})`. MA and MB: `ℓ(τ) = −Σ m ln(1 − e^{−τE})` via `ln_1p`. `κ = 2ℓ(n) − ℓ(2n)`, `n = 6`. Vacuum energy 0 is not added.
- Measured: G uses `m = mult` (omitted by M0 and MA if there is no energy). P uses `m = 3·mult` (the factor 3 is applied here; the header multiplicity does not include it). E uses `m = 2` when measured.
- MB replacement, G and P only: fell back → `min(E, E_lat(anchor, key))`; no energy → `E_lat(anchor, key)`. The anchor is that sample’s measured effective mass. `min` is NaN if either argument is NaN.
- If E is unmeasured, MA sets `m_E := 1.45 m₀` and MB sets `m_E := 1.35 m₀`, and the rest 2++ copy is five states. If E is measured, the copy is three states at `m_E` (`m = 3`) plus the measured E++ (`m = 2`).
- Per G class: if `c ≠ 0`, moving 2++ tower at `m_E` with `m = 5·mult`. Every class, including 0: tower at `r* m_E` with `m = mult` and at `r_ps m_E` with `m = mult`. MA: `r* = 1.05`, `r_ps = 1.10`. MB: both 0.95. MB only: tower at `1.25 m_E` with `m = 8·mult`.
- Tower: MB is always `E_lat(rest, key)`. MA, when the class has an energy, is `sqrt(rest² + max(0, E_c² − anchor²))` using the raw measured `E_c` (including a fell-back value, not the MB replacement). Otherwise `E_cont(rest, key)`.
- Tension: `c = 2π/3`, `σ = (c + sqrt(c² + 4 L² E_T²)) / (2 L²)`.
- Excited strings: `N, N′` from 0 through 60 inclusive with `N+N′ ≥ 1`. `rest² = E_T² + 4πσ(N+N′) + (2π(N−N′)/L)²`. MB replaces `rest` by `min(sqrt(rest²), E_T + 2π(N+N′)/L)` before the tower. `m = 3·mult·p₂(N)·p₂(N′)`. `p₂` is the coefficient of `x^N` in `Π (1−x^k)^{−2}`, from the ordinary partition function. Products that exceed `2^53` are stored as `f64`; those Boltzmann weights are negligible for ten-decimal κ.
- Two-flux: `d₂ = sqrt(2(Lσ)² − cσ)`, keys `(k₁, (L−k₁) mod L, k₃)` for `k₁, k₃ ∈ 0..L−1`, energy `E_cont` (MA) or `E_lat` (MB), `m = 3`. Count 432.
- Three-flux: `d₃ = sqrt(3(Lσ)² − cσ)`, keys `(k₁, k₂, (2L−k₁−k₂) mod L)`, `m = 1`. Count 144.
- `E_lat`: `4 sinh²(E/2) = 4 sinh²(rest/2) + Σ 4 sin²(π k_a/L)`. At zero momentum this returns `|rest|`.

Interval and label. Six variants. `I = [min(κ−2σ), max(κ+2σ)]`. If G2 fails, or if `I` is non-finite, the label is `INCONCLUSIVE_FIT`. Else if `hi < 0.0019`, `INCONSISTENT_WITH_N22`. Else if `lo > 1.0/45.0`, `ESTIMATE_ABOVE_1/45`. Else if `hi < 1.0/45.0`, `ESTIMATE_BELOW_1/45`. Else `STRADDLES`. The point estimate is the `VARIANT 2 MA` line. A descriptive line `COMPARE 1/80 ABOVE|BELOW|STRADDLES|UNDEFINED` uses the same strict test against `1.0/80.0`. Floats print as `{:.16e}` (17 significant digits). A missing energy prints `t′` as `-` and the numbers as `nan`. Stderr, one line per file: `<path> complete_bins=<N> group_size=<s>`.

Synthetic writer used only by `selfcheck` and `synth`. Amplitude

```
[[1.0, 0.30, 0.10, 0.00],
 [0.20, 1.00, 0.30, 0.10],
 [0.10, 0.20, 1.00, 0.30],
 [0.00, 0.10, 0.20, 1.00]]
```

Vacuum vector for G class 0 is the dyadic `b = (0.5, 0.25, 0.125, 0.0625)`. Sums are `count` times the exact outer product of the four exponentials `E + 0.6 s`, written `{:.17e}`.

## Checks

All of the following passed in one `selfcheck` run (`CHECKS_FAILED 0`). Stream files were deleted by that run. Tolerances below are the ones the checker applied.

### Combinatorics and dispersion

- `p₂(0..9) = 1, 2, 5, 10, 20, 36, 65, 110, 185, 300`.
- Classes: 84 glueball, 28 torelon; multiplicity sums 1728 and 144; class 0 is zero momentum.
- Tension at `E_T = 1.32`: `σ = 1.1751232934897958e−1`. Inversion `sqrt((Lσ)² − cσ)` returns `1.3199999999999998e0` (absolute error about `2e−16`).
- Registration S5, rest 1, key `(0,0,1)`: continuum `1.128785044997` (registered `1.128785045`), lattice `1.106366058467` (registered `1.106366058`). Lattice is below continuum. Absolute tolerance `5e−10`.
- Two-flux states 432, three-flux states 144, and both key families satisfy the momentum conditions (`k₁+k₂ ≡ 0 (mod L)` and `k₁+k₂+k₃ ≡ 0 (mod L)`).

### Free Bose gas

One boson on a ring, `ω_k = sqrt(z² + (πk)²)`, `|k| ≤ 2000`, `τ = 1` and `2`. Fock `κ = 2ℓ(1) − ℓ(2)` matches `Σ_k ln((1+e^{−ω})/(1−e^{−ω}))` to better than `1e−12`.

| z | Fock κ | direct sum | seven digits |
|---|--------|------------|--------------|
| 2 | (identity holds) | | `3.746400e−1` |
| 3 | | | `1.556010e−1` |
| 4 | | | `6.384160e−2` |
| 5 | `2.5779777669488187e−2` | `2.5779777669488323e−2` | `2.577978e−2` |
| 6 | `1.0270382609254893e−2` | `1.0270382609254025e−2` | `1.027038e−2` |
| 7 | | | `4.048394e−3` |
| 8 | | | `1.582625e−3` |
| 9 | | | `6.146402e−4` |
| 10 | | | `2.374442e−4` |

The brief’s examples are `2.577978e−2` at `z = 5` and `1.027038e−2` at `z = 6`. Printed ten-digit forms are `2.5779777669e−2` and `1.0270382609e−2`, inside `5e−9` of those examples. The identity holds at every integer `z` from 2 through 10.

### GEVP

Jacobi on a fixed 4×4: largest eigenvalue `4.724752504035`, residual `2.001e−15`, eigenvector norm 1.

In-memory projected masses, maximum relative error over `t = 0..11`, tolerance `1e−10`:

| planted E | vacuum subtraction | max relative error |
|-----------|--------------------|--------------------|
| 1.0 | no | `6.661e−16` |
| 1.0 | yes | `5.084e−12` |
| 1.2 | no | `1.110e−15` |
| 1.5 | no | `2.961e−16` |
| 4.8 | no | `9.252e−16` |

### Flat spectrum, direct

Closed form `g(6) = 1728 e^{−6} + 432 e^{−7.2} + 2 e^{−9}`, and the same at `τ = 12`: `κ = 3.4368952621649629`. Direct M0: `3.4368952621649638`. Absolute difference `9e−16`. Both round to the registered ten decimals `3.436895262`.

### Continuum spectrum, direct

Inputs `m₀ = 1.17`, `E_T = 1.32`, `m_E = 1.80`, continuum dispersion on every class.

| model | full precision | rounds to |
|-------|----------------|-----------|
| M0 | `0.0338422636868164` | `0.0338422637` |
| MA | `0.0436068943709967` | `0.0436068944` |
| MB | `0.0762043356179407` | `0.0762043356` |

Absolute differences from the ten-decimal constants are `1.3e−11`, `2.9e−11`, and `1.8e−11`. That is the rounding of the printed constants. The checker accepts `< 5e−11`.

MA single-particle `g(6)` parts at this point: G `1.083527e−2`, P `6.191130e−3`, E `4.079901e−5`, T2 `6.119851e−5`, moving `2.068525e−3`, star `2.701288e−4`, pseudo `1.676309e−4`, strings `2.007928e−3`, two-flux `1.575255e−4`, three-flux `3.308524e−6`.

Addendum A5 reference sums, compared three ways:

| piece | g(6) | Bose ℓ(6) | κ piece `2ℓ(6)−ℓ(12)` | ratios g / ℓ / κ over the printed ref |
|-------|------|-----------|------------------------|----------------------------------------|
| strings | `2.0079276927e−3` | `2.0079319216e−3` | `4.0158553855e−3` | `1.000000` / `1.000002` / `2.000000` |
| two-flux | `1.5752547638e−4` | `1.5752582925e−4` | `3.1505095277e−4` | `1.000000` / `1.000002` / `2.000000` |

A5 matches `g(6)`, the Boltzmann weight. It does not match Bose `ℓ(6)` and it does not match the κ piece (that ratio is 2).

### Fallback and unmeasured E, direct

Same continuum point. Forcing every G and P class to count as fell back: MA stays `0.0436068943709967`. MB moves from `0.0762043356179407` to `0.1068344690242437`.

E omitted: MA equals the measured-E model with `m_E = 1.45 × 1.17`, both `0.0474236389366999`. MB equals `m_E = 1.35 × 1.17`, both `0.1223785799116480`. The same MB formula at `1.45 m₀` differs by `2.981e−2`.

### Synthetic streams

Sixteen identical bins, count 100, `B = 8`, so `s = 2`, `complete_bins=16`, `group_size=2`. On the clean streams every class has `t′ = 2` at `t* = 2` and `t′ = 3` at `t* = 3`. Every defined effective mass is within `1e−8` relative of the planted energy, and every jackknife σ is `< 1e−8`. Label `ESTIMATE_ABOVE_1/45`, `COMPARE 1/80 ABOVE`.

Flat stream (a truncated data line and a garbage line were appended; they did not change the bin count):

```
VARIANT 2 M0 3.4368952621649593e0  1.1749496091904413e-15
VARIANT 2 MA 1.1932683584300666e1  0
VARIANT 2 MB 9.3429639475436375e0  0
VARIANT 3 M0 3.4368952621649616e0  2.3498992183808826e-15
VARIANT 3 MA 1.1932683584300696e1  4.6997984367617653e-15
VARIANT 3 MB 9.3429639475436677e0  0
INTERVAL 3.4368952621649567e0 1.1932683584300705e1
```

M0 versus the closed form: absolute error `3.553e−15` at `t* = 2` and `1.332e−15` at `t* = 3`. Flat MA and MB are large because every glueball sits at `E = 1` and the extra towers add. The registered flat check is M0 only.

Continuum stream, both `t*`, σ about 0. Stream values agree with the direct full-precision values to about `1e−16`:

```
M0  3.3842263686816414e-2
MA  4.3606894370996740e-2   (t*=3: 4.3606894370996657e-2, σ 1.84e-17)
MB  7.6204335617940711e-2   (t*=3: 7.6204335617940752e-2)
INTERVAL 3.3842263686816414e-2 7.6204335617940752e-2
```

Absolute error against the rounded ten-decimal constants: M0 `1.318e−11`, MA `2.900e−11`, MB `1.794e−11`. All ten printed decimals match. Checker tolerance `5e−10`.

Other stream checks:

- Two files of 8 bins, `B = 8`, `s = 1`. Pooled M0 at `t* = 2` is `3.4368952621649602`. Both stderr lines say `complete_bins=8 group_size=1`.
- Seventeen flat bins: `complete_bins=17 group_size=2`, one bin dropped, M0 `3.4368952621649593`.
- E correlators written as zero: E is unmeasured, G2 still passes. Stream MA `12.8472527618153531` versus direct `12.8472527618154775`. Stream MB `9.4390717850376316` versus direct `9.4390717850376813`. Label `ESTIMATE_ABOVE_1/45`. These are the flat spectrum with E omitted, so they are large; the comparison is stream against `contribute`, not against the continuum predictions.
- Continuum with the connected correlator zero for `t ≥ 3`: `t′ = 1` at both `t*`, masses match the planted energies at `t ≤ 1`, and `t ≥ 2` is undefined. MA `0.0436068943709966` (matches the registered MA and the direct no-fallback MA). MB `0.1068344690242435` versus direct fell-back MB `0.1068344690242437`. Label `ESTIMATE_ABOVE_1/45`.
- A stream with no `# E 0 2` is a hard error. The message contains `missing header `# E 0 2``.

CLI smoke, production argv, after `synth flat` of 16 bins: stderr `tmp-n25-cli-disp.tsv complete_bins=16 group_size=2`, and the VARIANT / INTERVAL / LABEL / COMPARE block matches the flat stream above. That file and the binary were then removed.

## Ambiguities and the reading used

These are choices. The numerical checks confirm the physics readings (Bose versus Boltzmann, inclusive string cutoff at the ten-decimal level, rest-mass form of the MB string cutoff, A5 as `g(6)`). Several parser and label readings are not forced by the synthetic numbers.

1. String range. The registration inequality is `1 ≤ N+N′ ≤ 60`. The brief’s `0..60` can be read as exclusive of 60. This reducer includes `N+N′ = 60`. The tail is about `1e−15` in κ, so ten decimal places do not distinguish 59 from 60.

2. MB excited-string minimum. Applied to the rest energy, then the tower (`E_lat` of that rest). The continuum MB match to `0.0762043356` confirms this.

3. MB fallback scope. The brief limits the replacement to G and P. Registration 5.3 MB.6 says “a measured class,” which can be read as including E. This reducer follows the brief: E is never replaced. The registered predict numbers have no fallback, so they do not decide this. The fallback stream only checks that the stream path matches `contribute`.

4. Anchors. Class index 0, after requiring the key to be zero momentum. The moving 2++ tower is gated on `c ≠ 0`. The writer numbers zero momentum as class 0.

5. Bin order. Complete bins stay in GB-arrival order. They are not sorted by bin index. The writer emits `0, 1, 2, …`, so the two orders coincide on its streams.

6. Unequal counts inside a bin. The bin is discarded. The registration does not say this.

7. Duplicate data lines. The first is kept. A second GB does not revive a finished or discarded bin.

8. Bad lines. Data lines that do not parse are ignored, including a truncated tail. A malformed `# G`, `# P`, or `# E` header is fatal. A header after data has started is fatal. A line that starts with `#` but not `# ` is ignored. A duplicate class header is fatal.

9. The 1/80 line. Format is `COMPARE 1/80 ABOVE|BELOW|STRADDLES|UNDEFINED`, the same strict interval test against `f64` `1.0/80.0`. It is printed even when the label is `INCONCLUSIVE_FIT`, provided the interval is finite; otherwise `UNDEFINED`.

10. Non-finite κ. If G2 passes but any κ or σ is non-finite (for example `E ≤ 0`, so the Bose logarithm is invalid), the label is `INCONCLUSIVE_FIT`. NaN comparisons would otherwise fall through to `STRADDLES`. This is a resolution. The synthetic energies are positive, and production energies are near 1.

11. Vacuum subtraction. Applied at every `t`. GB has no time index.

12. Jackknife center. `x̄` is the mean of the leave-one-out replicates. The printed energy and κ are the full-sample values.

13. Width. `W = 10*(tmax+1)`, from the writer’s pair order.

14. Geometry gate. `L = 12` and `T = 24` are hard errors. `tmax` must equal `T/2`.

15. Multiplicity integrity. Contiguous class indices and the sums `L³` and `L²` are required. A mismatch rejects the file.

16. Printing. Scientific `{:.16e}`, not ten fixed decimals. Agreement with the producer is numeric (registration section 8), not byte-identical.

17. Replicas. One invocation does not compare desktop and laptop. The PI runs the reducer three times. Seeds are not special-cased.

18. Basis. Size 4 and the one-level vector `e₃` are fixed (smearing levels `0, 4, 8, 16`).

19. Cholesky. The pivot is the Schur complement. A non-finite pivot is a failure even though `NaN ≤ 0` is false in IEEE.

20. Logarithm. `log` in the registration is the natural logarithm. The free-boson identity and the `z = 5, 6` examples confirm it.

21. `E_lat` sign. The formula uses `sinh²`, so it is even in the rest mass. All masses used here are positive.

22. Flux keys. Enumerated explicitly, `m = 3` and `m = 1`, loops inclusive of `0..=L−1`. `(L−k₁) mod L` is 0 when `k₁ = 0`. `(2L−k₁−k₂) mod L` stays non-negative. Counts 432 and 144, and the κ match, confirm this.

23. Unmeasured E in M0. M0 omits E. Only MA and MB add the five-state fallback.

24. MA tower shift. `max(0, E_c² − anchor²)` uses the measured `E_c`, including fell-back measured values. MB towers ignore `E_c` and disperse the rest mass with `E_lat`.

25. Thresholds. `1/45` is `f64` `1.0/45.0`. `0.0019` is the `f64` literal. Pass is `hi ≥ 0.0019`; fail is `hi < 0.0019`.

26. Gate order. G2 is applied before the interval test. A finite interval whose anchor has `t′ = 0` is still `INCONCLUSIVE_FIT`. If an energy exists at `t′ = 0` the program still prints it. If an anchor has no energy, the variants are `nan`, the interval is `nan`, and the label is `INCONCLUSIVE_FIT`.

27. A bad stream aborts. The reducer does not drop one file and continue. The PI can omit that file from the argument list and record the deviation. Success stderr is only the bin/group lines. Usage errors exit 2.

28. `selfcheck` and `synth` stay in the file so the checks can be rerun. `reduce_independent 6 8 <files>` does not enter them.

29. Point estimate. `κ̂ = κ(MA, t* = 2)` is the `VARIANT 2 MA` line. There is no extra named field.

30. Jackknife anchors. Each leave-one-out sample uses that sample’s own `m₀` and `E_T`, not the full-sample anchors.

31. Addendum A1. The middle label is `STRADDLES`, not `ESTIMATE_STRADDLES_1/45`. SU(2) has no `C = −`. The phrase “2−+ and 1+−” is read as “2−+ and three further `C = +` states.” The count stays 8 at `1.25 m_E`.

32. x2/x3 group numbers. The registration says they matched `predict` and does not give the numbers. They were not recomputed from `validation/` (that directory is closed).
