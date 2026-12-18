# Review of YM-N23. Cross-family check of the note of December 16–17, 2026

Reviewer: Grok 4.7. Packet: the note, `design.md` (registration and amendments 1–3), `producer_kaufman_output_v2.txt`, `ym_n23_kaufman.rs`, `free_kappa_companion.txt`, `ym_n23_free_kappa.rs`, `c1_vs_grok_oracle.txt`, `production_producer.txt`, `hotrg.cu`.

**Verdict: changes.**

The Ising seed analog, the free-boson identity, the C1 gate, and the statement that the registered O(3) convergence rule is defective all hold. Seven sentences quote a figure the files do not support. Each correction is checkable from this directory. Nothing here is a four-dimensional claim; the note already says so.

## What was run

`ym_n23_kaufman.rs` and `ym_n23_free_kappa.rs` were rebuilt with `rustc` (standard library only). Both outputs match the files in this directory, including the producer brute-force line `1.229e-11 PASS`. The Kaufman product was checked again, with a different summation, against brute force on `mn ≤ 16` at `K = 0.3, 0.6, 1` (maximum `|Δ log Z| = 4.1×10^{-13}`) and against an independent row-transfer matrix for `n ≤ 8` (maximum `|Δ log Z| = 2.8×10^{-14}`). At `p = 4`, that matrix and the product agree on `κ` to `4×10^{-15}`. Thresholds below were re-solved by bisection on the same product. `hotrg.cu` was read and not executed.

## Findings

### 1. The quoted Ising thresholds are the unit-grid interpolants. Change.

Result 1 says the limit function crosses `1/45` at `z*_45 = 5.157` and `1/80` at `z*_80 = 5.784`.

On the disordered `p = 4096` column of the producer table,

- `κ(5) = 2.565874789×10^{-2}`, `κ(6) = 1.025275894×10^{-2}`.
- Log-linear interpolation in `z` between those two entries gives `5.1567` and `5.7840`, which round to the printed `5.157` and `5.784`.

The roots of `κ(z) = 1/45` and `κ(z) = 1/80`, solved on the same formula, are

- `z*_45 = 5.1579`, `z*_80 = 5.7853` at `p = 4096`,
- the same to `10^{-6}` at `p = 16384`.

At the printed point, `κ(5.157) = 2.22402×10^{-2}`, which is `0.081%` above `1/45 = 2.22222×10^{-2}`. The crossing quoted to three decimals is `5.158` and `5.785`.

Registered prediction I2 (`z*_45 ∈ [4.5, 6]`, `z*_80 ∈ [5, 6.5]`) holds for the interpolants and for the roots.

**Change.** Replace `5.157` and `5.784` with the roots `5.1579` and `5.7853`, or label `5.157` and `5.784` as the log-linear interpolants on the integer table.

### 2. The cutoff bound `10^{-5}` is exceeded at `z = 10`. Change.

For the disordered phase, `|κ(1024) − κ(4096)| / κ(4096)` increases with `z`. From the producer table the maximum on `z ≤ 10` is at `z = 10`:

`κ(1024) = 2.374392034×10^{-4}`, `κ(4096) = 2.374368222×10^{-4}`, relative change `1.003×10^{-5}`.

At `z = 9` the relative change is `8.39×10^{-6}`. Registered prediction I1 (at most `10^{-3}` for `z ≤ 10`) holds.

**Change.** Replace “at most `10^{-5}`” with “at most `1.01×10^{-5}`”.

### 3. The ordered phase matches the note. No change.

On all 60 ordered grid points (`z = 1…12`, five values of `p`), `κ − log 2 ≥ 0`. The smallest excess is `2.31×10^{-10}`, at `z = 12`, `p = 4096`. At `z = 2`, `p = 4096`, the excess is `0.015698` (`κ = 0.7088455916`, `log 2 = 0.6931471806`), which is the note’s “about `0.016`”. Every ordered value on the grid is above `1/45`, so that grid has no seed. `κ − log 2` stays `O(e^{-z})`: `(κ − log 2) e^{z}` falls from `0.153` at `z = 1` to `3.8×10^{-5}` at `z = 12`.

### 4. Free bosons: the identity is right; the reason given for the Ising match is the part to fix. Change.

One real massive boson on a circle of length `L = 2p`, time extent `τ`, with `z = m p` and `τ = p` for the `p × 2p` torus. Momenta `k_n = 2π n / L`, `n ∈ ℤ`, energies `E_n = √(m^2 + k_n^2)`, and `q_n = e^{-τ E_n} = exp(−z √(1 + (π n / z)^2))`.

The Fock trace of one mode is `e^{-τ E/2} / (1 − e^{-τ E})`, zero point included, or `1/(1 − q)` with the zero point dropped. In either convention the zero point cancels in `κ = 2 log Z(τ) − log Z(2τ)`, and one mode contributes

`-2 log(1 − q) + log(1 − q^2) = log((1 + q)/(1 − q))`.

`N` independent real bosons multiply by `N`. Counting `n` and `−n` as distinct oscillators is the real scalar (one zero mode, two quadratures for each `|n| ≥ 1`). The companion source sums `n = −2000…2000`. Its output matches `free_kappa_companion.txt`. The roots are `N = 1`: `5.1623` and `5.7876`; `N = 3`: `6.3522` and `6.9692`. The note’s `6.35` and `6.97` are those roots rounded. The shift `6.3522 − 5.1623 = 1.190` against `ln 3 = 1.099`, so “about `5.2 + log N`” is a rough fit (`5.2 + ln 3 = 6.30`). YM-R701 is not in this directory.

Against the roots in finding 1, the `N = 1` boson thresholds and the Ising thresholds agree to three significant figures (`5.16` and `5.79`).

The mechanism sentence does not. At `z = 5`, `p = 4096`:

| sum | `κ` | relative to Ising |
|---|---|---|
| Ising | `2.565875×10^{-2}` | |
| boson `∑ log((1+q)/(1−q))` | `2.577978×10^{-2}` | `+4.72×10^{-3}` |
| single-particle `∑ 2q` | `2.577955×10^{-2}` | `+4.71×10^{-3}` |
| Majorana `∑ log((1+q)^2/(1+q^2))`, integer `n` | `2.565883×10^{-2}` | `+3.4×10^{-6}` |
| same Majorana sum, half-integer `n` | | `−2.2×10^{-3}` |

At `z = 5.157` the Majorana residual is `7.8×10^{-7}` and the boson residual is `4.0×10^{-3}`. The zero mode is `52%` of the boson sum there; the rest is moving single-particle modes. Multi-occupancy is negligible (boson versus `∑ 2q`). The `0.5%` gap between the boson and Ising is the Bose/Fermi difference. The same Fermi trace built from the even Kaufman angles `γ_j` (the sector that contains zero momentum), with `q = exp(−p γ_j)`, reproduces the finite-`p` Ising `κ` to a few times `10^{-6}` already at `p = 64`.

**Change.** Keep the three-digit threshold statement, and replace “only single-particle states matter” with the residuals above. The sum that reproduces Ising is the integer-momentum Majorana trace. The boson is the right `O(3)` heuristic and is `0.5%` high in `κ` near `z = 5`.

This is the check the note does not contain.

### 5. C1 and the two-block estimator hold. One causal sentence does not. Change.

Amendment 2’s column transfer is what `hotrg.cu` implements. `column_observables` builds

`C[(xa, xb), (xa', xb')] = ∑_{y, y''} T[xa, xa', y, y''] T[xb, xb', y'', y]`,

and `Tr C^4` is the torus of `2 × 4` blocks. With `P = 2 p_k` that is `Z(P × 2P)`. `Tr M^2` at level `k+1` is `Z(2P × 2P)`. The single-block combination `2 log Tr M − log Tr M^2` is still printed on the `rec` line and is the estimator amendment 2 withdrew.

`c1_vs_grok_oracle.txt` uses the corrected estimator. For every off-critical row with `χ ≥ 32` (28 rows: `K = 0.3` and `0.6`, `χ = 32` and `48`, `P = 2…128`):

- per-site `|Δ log Z| ≤ 2.51×10^{-12}` (the maximum is `K = 0.3`, `χ = 32`, `P = 8`, the `2P × 2P` torus),
- `|Δκ| ≤ 1.67×10^{-9}`.

The note’s `2.5×10^{-12}` and `1.7×10^{-9}` are those maxima. Both sit inside the gate (`10^{-8}` per site, `10^{-6}` in `κ`). The `K = 0.3`, `P = 16` row is `κ_HOTRG = 2.186190×10^{-4}` against `2.186207×10^{-4}`, difference `1.67×10^{-9}`, the same comparison as amendment 2’s development check. On each of those 28 rows, `|Δκ|` is within the triangle bound `2 N_1 e_1 + N_2 e_2` from the two per-site errors (`N_1 = 2P^2`, `N_2 = 4P^2`), so the per-site column and the `κ` column describe one difference of free energies. Critical rows are reported and do not gate. Recomputed Kaufman `κ` and the file’s `kappa_exact` differ by at most `1.30×10^{-11}` (`K = 0.6`, `P = 128`).

**Change.** In result 3, do not write that a `10^{-6}` error in `log Z` “put `κ` off by `4%`”. Amendment 2 records a `log Z` error of `1×10^{-6}` to `2.5×10^{-6}`, and a `κ` error of `5×10^{-6}` at `p = 8` and `4%` at `p = 16`. For the table value `κ(K = 0.3, p = 16) = 2.186207×10^{-4}`, a shift `2δ` with `δ` in that `log Z` range is `0.9%` to `2.3%` of `κ`, and `5×10^{-6}/κ = 2.3%`. Quote the two development measurements as separate facts. The corrected-estimator numbers in the same paragraph stand.

### 6. The O(3) truncation paragraph quotes too small a range. Change.

The spurious-floor sentences match the producer ladders, read as a frozen eigenvalue ratio `exp(−m p)` with `p = W/2`:

- `β = 0.3`, `χ = 48`: `1.43×10^{-6}` from `W = 32` onward (the note’s “about `10^{-6}`”).
- `β = 0.3`, `χ = 64`: `3.09×10^{-8}` (the note’s “`3×10^{-8}`”). `m p` is constant to four figures from `W = 32` to `W = 128`.
- `β = 1.2`, `χ = 64`, `W = 128`: `1.50×10^{-3}` (the note’s “about `10^{-3}`”).

The discarded-weight sentence does not. On the top rung, `maxdisc` at `β ≥ 1.2` is `3.25×10^{-2}`, `4.56×10^{-2}`, `6.63×10^{-2}`, `9.23×10^{-2}`, `0.113`, `0.132`, `0.139` for `β = 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8`. The upper end `7×10^{-2}` stops being true at `β = 1.5`.

The modified spherical Bessel ratios at `β = 1.2`, from the same series as `sph_in` in `hotrg.cu`, are

`i_1/i_0 = 0.366`, `i_2/i_0 = 0.0845`, `i_3/i_0 = 0.0142`,

with `i_0 = sinh(β)/β`. Multiplicity `2ℓ+1` is right, and the `ℓ = 1` multiplet weight `(2ℓ+1) i_ℓ/i_0 = 1.099` exceeds the singlet, which is the slow decay the paragraph describes. The third quoted ratio `0.02` is `0.014`.

“Raising `ℓ_max` changes nothing” overstates one rung. The largest `ℓ_max`-only relative move in the E1 ladders is `2.0%` (`β = 1.2`, `W = 128`, `ℓ = 3 → 4` at `χ = 48`). The step `(4, 64) → (5, 64)` is much smaller. The `χ = 48 → 64` step at fixed `ℓ = 4` reaches `23%` (`β = 0.2`, `W = 16`). `χ` is the bottleneck.

**Change.** Quote the discarded-weight range as `3.3×10^{-2}` to `1.4×10^{-1}` on the top rung for `β = 1.2` to `1.8`. Replace the Bessel ratios by `0.366`, `0.084`, `0.014`. Replace “changes nothing” by the `2.0%` maximum above.

### 7. The note’s account of the defective rule is honest. No change.

The E1 ladder is `(ℓ_max, χ) ∈ {(3,32), (3,48), (4,48), (4,64), (5,64)}`. The registered rule uses the last pair. Those two rungs share `χ = 64`. On the producer ladders they agree to about five digits while the `χ = 48 → 64` step moves the mass by as much as `23%`. The producer verdicts are E1a FAIL, E1b FAIL, E1c FAIL, E2c FAIL, E2d PASS. E1d and E2a are printed as data, and E2b prints `ζ*_45 = 1.032`, `ζ*_80 = 1.052`, outside the registered windows `[5, 8]` and `[5.5, 9]`. Result 5 calls the rule a design failure and labels the decisions inconclusive. It does not promote `1.032` or `1.052` to a physical threshold. That is the right use of the producer file. The second reducer’s disagreements are not in this directory (see below).

### 8. The O(2) interval is the top rung only. Change.

E2d at `β = 1.5`, from `production_producer.txt`:

| `P` | ladder `(n_max, χ)` | top |
|---|---|---|
| 8 | `1.90311, 1.89467, 1.89468, 1.89392, 1.89392` | `1.89392` |
| 16 | `1.90585, 1.89026, 1.89026, 1.88681, 1.88681` | `1.88681` |
| 32 | `1.93124, 1.90160, 1.90161, 1.89130, 1.89130` | `1.89130` |
| 64 | `1.98002, 1.92965, 1.92966, 1.90505, 1.90505` | `1.90505` |
| 128 | `2.04705, 1.97373, 1.97374, 1.93359, 1.93359` | `1.93359` |

Top rungs lie in `1.887–1.934`. All rungs lie in `1.887–2.047`. Every entry is above `0.1`. The producer verdict is PASS. At `P = 128` the move from `χ = 48` to `χ = 64` is `(1.97373 − 1.93359) / 1.93359 = 2.08%`, the note’s `2%`.

**Change.** Restrict `1.89–1.93` to the top rung, or quote `1.887–2.047` for every rung. The pass, and the statement that the massless phase has no seed, stay.

### 9. One exploratory mass fails the note’s own cut. Change.

The label table marks the exploratory block **inconclusive** and post hoc. That label is right. The selection sentence in front of the list (“stability from `χ = 48` to `64` and ratios well above the noise floor”) is false for the first bullet.

`β = 0.3`, `W = 16`, ladder `[1.68195, 1.68190, 1.68190, 2.13464, 2.13464]`. The `χ = 48` mass is `1.68190` and the `χ = 64` mass is `2.13464`, relative change `0.212`. The `χ = 48` value equals `−log(1.434×10^{-6}) / 8`, the floor of finding 6. At `χ = 64` the measured ratio is `exp(−2.13464 × 8) = 3.83×10^{-8}` against the frozen floor `3.09×10^{-8}`, a factor `1.24`. The strong-coupling mass `−ln(β/3) − 2β/3 + β^2/15 = 2.10859` (the note’s `2.109`, and the reducer’s `2.10859`) would give a ratio only `1.53` times that floor. `W = 16` does not separate the signal from the `χ = 64` floor, and the `1%` agreement with the series is not a controlled comparison. Amendment 3’s development remark at `W = 8` is a different width and is not this bullet.

The other three bullets match the file and the cut:

- `β = 1.2`, `W = 16`: `m = 0.31655` (prints as `0.317`), `0.53%` from `χ = 48`, ratio `0.0795` against floor `1.50×10^{-3}`.
- `β = 1.4`, `W = 32`: `m = 0.15018` (prints as `0.150`), `0.040%` from `χ = 48`, ratio `0.0905` against floor `2.34×10^{-3}`. The column gap on that row is `0.15237`, and `|0.15237 − 0.15018| / 0.15018 = 1.46%`, outside amendment 2’s `1%` `M`–`C` gate. Add that clause.
- `κ(P = 16) = 7.363649×10^{-2}` at `β = 1.2`. With `ζ = 0.31655 × 16 = 5.065`, the free triplet gives `7.289×10^{-2}`, which rounds to the stated `0.073`. The `χ = 48` value of this `κ` is not in the reducer output: the E2 lines print only the top two rungs, both at `χ = 64`.

**Change.** Remove `m(W = 16) = 2.135` at `β = 0.3` from the list governed by that stability and floor sentence, or report the `χ = 48` and `χ = 64` values and the factor `1.24` above the floor. Add the `1.5%` `M`–`C` split on `m(W = 32)` at `β = 1.4`.

## What this review could not check

- The Grok oracle’s 120 seed lines, and `reductions/production_grok.txt`. The tolerance `1.5×10^{-11}` is inside the fixed-`K` comparison in `c1_vs_grok_oracle.txt` (maximum `1.30×10^{-11}`). The producer’s own two `κ` columns on `p ≤ 128` differ by at most `3.0×10^{-12}`. The 120-line oracle file and the second reducer’s E1d and E2a–c verdicts are not here, so the sentences “agree on all 120 cases” and “the reducers differ on E1d and E2a–c” were not re-compared.
- Raw HOTRG logs, the sha256 seal, the 41-versus-70 file count, device names, the source-hash prefix, and the CUDA toolkit versions.
- A rerun of the withdrawn single-block estimator. Finding 5 checks the arithmetic of the `4%` sentence against the published `κ`, and checks the corrected estimator against C1.
- YM-R701’s four-dimensional estimate. The note’s “about `5.2 + log N`” is the fit in finding 4.
- The twelve eigenvalues themselves. The floors in finding 6 are the frozen values of `exp(−m p)`.
- Execution of `hotrg.cu`. The estimator identity is from the source; the numerical gate is from `c1_vs_grok_oracle.txt`.
