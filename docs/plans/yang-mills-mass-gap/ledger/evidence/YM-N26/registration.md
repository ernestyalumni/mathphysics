# YM-N26 registration: the 1/45 crossover of the spectral estimate of κ in physical length, and one regulator check

Registered by Claude Opus 5.5 (tracker name `claude-opus55-n26`), December 18, 2026, for the acting principal investigator (tracker `claude-pi-20261216`, item 13). The registration is committed before any N26 stream exists, production or validation. Before it, only these were run: four timing runs of at most ten measurements each with the unmodified program, which wrote header-only files (no bin; section 3), and the `predict` mode, which reads no stream (section 10). The production is launched by the PI; this packet designs, builds and validates it.

Label of everything below: **design**. The outcomes will be Monte Carlo estimates with a stated model error. They are **not bounds** and certify nothing.

## 1. Question

YM-N25 measured the low spectrum of the 12³ torus at β = 2.3235 (cell G6, n = 6, x = n a√σ ≈ 2.05) and estimated the seed cost κ = 2 log(1 + g(n)) − log(1 + g(2n)), with g(τ) = Σ_{i≥1} e^{−τE_i} over the spectrum of the transfer matrix on the (2n)³ torus. It found κ̂ = κ_{MA,2} = 0.0477 ± 0.0013 and κ_{M0,2} = 0.0391 ± 0.0011 (measured states only): ESTIMATE_ABOVE_1/45. The seed needs κ ≤ 1/45 at fixed physical length, so the 1/45 crossover lies at larger x.

This packet asks two questions with the same instrument:

1. **Where is the crossover?** At β = 2.3235, the same measurement on the (2n)³ torus at n = 7 and n = 8 places κ at x ≈ 2.39 and 2.73. With N25's n = 6, the three points give x* for 1/45 (and 1/80, descriptive) by interpolation.
2. **Is N25's value a property of the regulator?** At β = 2.4108 (cell G8 of YM-N08), n = 8 is the same physical length x ≈ 2.05 at a lattice spacing 0.75 times smaller. Its κ is compared with N25's by a rule fixed here.

**The points.**

| point | β | n | torus L³ = (2n)³ | T | x = n a√σ (nominal) |
|---|---|---|---|---|---|
| N25 (done) | 2.3235 | 6 | 12³ | 24 | 2.05 |
| (a) | 2.3235 | 7 | 14³ | 28 | 2.391667 |
| (b) | 2.3235 | 8 | 16³ | 32 | 2.733333 |
| (c) | 2.4108 | 8 | 16³ | 32 | 2.05 |

**The scale.** x = n a√σ with the program's scale table as used by YM-N08 to place its cells: a√σ = 2.05/6 = 0.341667 at β = 2.3235 (G6) and 2.05/8 = 0.25625 at β = 2.4108 (G8). The ratio of the two spacings is r = 0.75. Teper's Table 10 (hep-th/9812187), as opened and quoted in YM-N06, gives a√σ = 0.3687(22) at β = 2.3 and 0.2660(21) at 2.4, and 0.1834(26) or 0.1881(28) at 2.5. Log-linear interpolation gives 0.3415 at 2.3235 and 0.2555 or 0.2562 at 2.4108, so r = 0.748 to 0.750. N25's own effective tension σ_eff = 0.1151 (from E_T at L = 12) gives a√σ = 0.3393 at β = 2.3235, 0.7% below the nominal value. The crossover is reported in the nominal x; x* × 0.993 converts it to N25's σ_eff scale. In lattice units the crossover is n* = x*/0.341667, which does not depend on the scale.

## 2. What is inherited from YM-N25, and every change

**Inherited unchanged** (N25 registration sections 2, 5, 8 and addendum A, read with L = 2n in place of 12):
- the update (one heat-bath and two over-relaxation sweeps), 2000 thermalization updates, a measurement every 5 updates, bins of 100 measurements, reunitarization every 50 measurements, hot start;
- the operators: the G band (A1 plaquette operator at every k ∈ {0..L−1}³), the P band (spatial Polyakov loops at every transverse q ∈ {0..L−1}², three directions averaged), the E⁺⁺ at rest (`epp`), four APE smearing levels 0, 4, 8, 16 at α = 0.5;
- the reduction of N25 section 5: jackknife pooling with B = 8 groups per stream, the variational vector, effective masses, the usability rule (jackknife error at most 0.1 unless t = 0), the plateau rule with fallback to the largest usable t ≤ t*, the anchors, the counting and multiplicities, the models M0, MA and MB with all constants, the interval, gates G1–G3 and the labels;
- the second-reducer agreement criteria of N25 section 8.

**Changes, all listed.**
1. **The points**: L = 2n = 14, 16 and T = 4n = 28, 32, at the two couplings of the table above.
2. **Gate G1 (records)**: every stream parses, has the header `# E 0 2`, has L = 2n, T = 4n and the point's β in its first header line, and at least 8 complete bins.
3. **Gate G3 (consistency with a witness)**: its lower bound is a per-point argument of the reducer. At (c), the YM-N22c witness at G8 gives κ ≥ 0.0015 (its result note: "κ ≥ about 0.0015 under the statistical model"; −log 0.998476 = 0.001525), and the bound is **0.0015**. At (a) and (b) no witness exists at those x; a witness at smaller x does not bound κ at larger x, so the bound is **0** and G3 is void.
4. **Effective-mass times at (c)**: the label of (c) uses t* ∈ {2, 3}, as at N25. A second invocation with t* ∈ {2, 3, 4} gives the t* = 4 variants for the regulator comparisons (section 8). The t* = 2 and 3 variants are identical in the two invocations (validation W6).
5. **The stopping rule**: 12,600 s of wall time per stream (`timeout 12600`), all complete bins counted.
6. **Seeds**: a new band (section 4).
7. **New reduction steps**: the crossover (section 7) and the regulator check (section 8), computed by two new modes of `dispersion_fit`.

## 3. Code: generalization and audit

**`dispersion_fit kappa` already takes n from its arguments and L, T, tmax and the classes from the stream header.** Every place where 12, 24 or 6 could be hard-coded was checked in `Rust/lattice-gauge/examples/dispersion_fit.rs` (module `n25`) as it stands at the N25 tip:

| place | form in the code | general in L? |
|---|---|---|
| tension from the torelon | `sigma_from_torelon(et, h.l)`: (σL)² − (2π/3)σ = E_T² | yes |
| Nambu–Goto levels | E² = E_T² + 4πσ(N + N′) + (2π(N − N′)/L)², `lf = l as f64` | yes |
| free string (MB) | E_T + 2π(N + N′)/L | yes |
| two- and three-flux rest energies | √(2(σL)² − (2π/3)σ), √(3(σL)² − (2π/3)σ) | yes |
| flux-key enumeration | (k₁, (L − k₁) mod L, k₃) and (k₁, k₂, (2L − k₁ − k₂) mod L), k ∈ 0..L−1 | yes |
| multiplicity sums | asserted equal to `h.l.pow(3)` and `h.l.pow(2)` | yes |
| class enumeration | read from the stream header, written by `dispersion_scan` from `classes(l, dims)` | yes |
| dispersion relations | p_a = 2π min(k_a, L − k_a)/L; 4 sin²(πk_a/L) | yes |
| spectral times | n from the argument; τ = n and 2n | yes |
| effective-mass times | constant `T_STARS = [2, 3]` | now an optional argument |
| gate G3 bound | constant `N22_LOWER = 0.0019` | now an optional argument |
| `selftest` | fixed checks at L = 12 (S4–S6) | unchanged on purpose (V0 must stay byte-identical); L = 14, 16 are checked by W2–W5 |

The program writes no L-specific constant elsewhere; `dispersion_scan` was already general and is unchanged (SHA-256 `2fa25912…5fd66c`, as at N25).

**Changes to `dispersion_fit.rs`** (SHA-256 at this registration `120e4dbc…16ed3da2`, against N25's `962e6f12…ed2e92a7`; every later change goes into an addendum with its new hash before production):
1. `kappa <n> <bins> <files> [<t* list> [<G3 lower bound>]]`. The optional t* list is comma-separated, each t* ≥ 1, the first primary; default `2,3`. The optional bound defaults to 0.0019. With neither, every printed line is as before: the two lines that name the t* list print it as "2, 3", and the G3 lines print 0.0019.
2. `crossover <line> <x:κ:error> …` (section 7).
3. `regulator <κ:error> <κ:error> …` (section 8).
4. The file header documents the three.

## 4. Seeds

- **Band.** 9260000000–9260000999.
- **Collision check, December 18, 2026, 23:16–23:25 UTC.** Searched for any whole-word number 9260000000–9260000999 in the `docs` and `Rust` trees of `master` and of all 31 local `ym/*` branches: no occurrence. File names in the program's private run folders: none containing the band. The search of the contents of those folders (text files under 5 MB) was still running at this commit; its outcome is recorded in addendum A, and a hit would move the band before any production stream.
- **Used before this registration**: 9260000950–9260000953, the four timing runs of section 5. They wrote header-only files (no complete bin), which carry only the class lists; those at L = 14 and 16 served as templates for the `predict` runs of section 10. Nothing else was read from them.
- **Assignment.**

| use | seeds |
|---|---|
| (a), desktop d1 / laptop l1 | 9260000001 / 9260000011 |
| (b), desktop d2 / laptop l2 | 9260000002 / 9260000012 |
| (c), desktop d3, d4 / laptop l3 | 9260000003, 9260000004 / 9260000013 |
| reserve: a stream that ends with fewer than 8 complete bins is rerun once with the next reserve seed, and the failure is recorded | 9260000021–9260000027 |
| device fixture | 9260000099 |
| validation (CPU) | 9260000900–9260000909 |
| timing (used, section 5) | 9260000950–9260000953 |

## 5. Cost, schedule and stopping rule

**Timing** (desktop CPU, one core at nice 19, the unmodified program, β = 2.3235, `cpu epp`; ten updates alone, then ten updates and ten measurements; wall time by `/usr/bin/time`):

| lattice | 10 updates | 10 updates + 10 measurements | per measurement | ratio to 12³ × 24 | volume ratio | resident memory |
|---|---|---|---|---|---|---|
| 12³ × 24 | 1.10 s | 4.54 s | 0.344 s | 1 | 1 | 24 MB |
| 14³ × 28 | 2.10 s | 8.83 s | 0.673 s | 1.96 | 1.85 | 42 MB |
| 16³ × 32 | 3.66 s | 15.60 s | 1.194 s | 3.47 | 3.16 | 70 MB |

The 12³ × 24 value reproduces N25's 0.35 s. The measurement grows a little faster than the volume because the correlator sums grow as L³T².

**Production rates.** N25's production gave 187.5 bins per desktop stream and 322.5 per laptop stream in 7200 s: 0.384 s and 0.223 s per measurement, a laptop factor of 1.72. Scaled by the measured ratios: 0.751 s (desktop) and 0.437 s (laptop) per measurement at 14³ × 28; 1.333 s and 0.775 s at 16³ × 32. The GPU update and the download are a small part (about 0.04 s per measurement at 12³ × 24, about 0.13 s at 16³ × 32).

**Plan.** Seven streams for 12,600 s (3.5 h) each, all started together:

| stream | machine | point | seed | expected measurements |
|---|---|---|---|---|
| d1 | desktop RTX 3060 | (a) 14³ × 28, β = 2.3235 | 9260000001 | 16,800 |
| d2 | desktop RTX 3060 | (b) 16³ × 32, β = 2.3235 | 9260000002 | 9,450 |
| d3 | desktop RTX 3060 | (c) 16³ × 32, β = 2.4108 | 9260000003 | 9,450 |
| d4 | desktop RTX 3060 | (c) 16³ × 32, β = 2.4108 | 9260000004 | 9,450 |
| l1 | laptop RTX 3070 | (a) | 9260000011 | 28,800 |
| l2 | laptop RTX 3070 | (b) | 9260000012 | 16,300 |
| l3 | laptop RTX 3070 | (c) | 9260000013 | 16,300 |

- Per point: (a) about 45,600 measurements, (b) about 25,700, (c) about 35,200. Each point has streams on both machines, so each has a replica check.
- **GPU time: 2 cards × 3.5 h = 7.0 GPU-hours**, plus two fixtures of a few seconds. Wall time 3.5 h for the streams; with the build, the fixtures and the reduction (about 15 minutes), under 4 h.
- Memory: at most 70 MB per stream on the CPU side at 16³ × 32 plus the CUDA context. With four streams the desktop needs well under 1.5 GB; it had 2.8 GB available at 23:15 UTC. `ym-mon -1` before the launch decides; if less than 1.5 GB is available, the PI holds the launch rather than change the plan.
- If the budget forces a cut, (c) goes first (keep (a) and (b) as the PI ordered): drop d3, d4 and l3; then (a) and (b) are unchanged.

**Why T = 4n.** The transfer-matrix spectrum on the L³ torus does not depend on T; T controls the image terms, the thermal contamination and the number of source slices.
- *Images.* The effective masses use t ≤ 4 (t* ≤ 4 at (c)), so the image term of the lightest state is at most e^{−E(T−2·5)}: e^{−1.1·18} ≈ 2·10⁻⁹ at (a), e^{−1.1·22} ≈ 3·10⁻¹¹ at (b), e^{−0.85·22} ≈ 8·10⁻⁹ at (c).
- *Thermal states.* Their weight is of order g(T) ≈ g(n)·e^{−(T−n)m₀}, below 10⁻¹⁰ at every point.
- *Cost.* The cost per measurement is about proportional to T, and so is the number of source slices; the precision per GPU-hour does not depend on T at these energies. T = 4n keeps N25's geometry T = 2L, so the correlators reach t = 2n and the printed effective masses are comparable.

**Statistical forecast.** The error of κ is dominated by the low classes; δκ ≈ n κ δE, and δE scales as 1/√(measurements × slices) because the signal-to-noise ratio of a momentum-projected glueball correlator does not grow with the volume. From N25 (relative error of κ_{M0,2} 2.7% from 137,600 measurements of 24 slices):
- (a): 2.7% × (7/6) × √(137,600·24 / (45,600·28)) ≈ 5% of κ, about 0.0006;
- (b): 2.7% × (8/6) × √(137,600·24 / (25,700·32)) ≈ 7%, about 0.0003;
- (c), t* = 3: the effective mass at t = 3 at β = 2.4108 has the same signal-to-noise per slice as N25's at t = 2 (m₀t ≈ 3.4 in both), so about 2.7% × (8/6) × √(137,600·24 / (35,200·32)) ≈ 6%, about 0.0025. With N25's 0.0011 the combined error is about 0.0027, and three combined errors are about 0.008, 20% of κ.
- (c), t* = 4 against N25's t* = 3: about 0.008 combined; three errors are about 0.024, half of κ. This comparison is weak and is descriptive (section 8).

## 6. Reduction: the exact procedure

The procedure is N25's section 5, implemented as `dispersion_fit kappa`; the text of N25 section 5 with L = 2n in place of 12 is the definition. Every error formula, explicitly:

- **Jackknife.** The complete bins of each stream are cut into B = 8 contiguous groups of ⌊N_bins/8⌋ bins; trailing bins are dropped. The groups of all streams of a point are pooled (N = 8 × number of streams). A leave-one-out mean is (total sum − group sum)/(total count − group count). For any quantity q (an energy, a κ), with q_b its value in leave-one-out sample b and q̄ the mean of the q_b: σ_q = √((N − 1)/N · Σ_b (q_b − q̄)²). The printed central value is the full-sample value. Every κ is recomputed in every leave-one-out sample from that sample's own energies and anchors.
- **Interval.** I = [min (κ − 2σ), max (κ + 2σ)] over the three models and the t* of the invocation.
- **Replica check** (reported, not a gate): z_rep = (κ̂_desktop − κ̂_laptop)/√(σ_desktop² + σ_laptop²), each from a separate reduction of that machine's streams; at (c) the desktop has two streams.
- **Regulator comparison** (section 8): z = (κ_c − κ_N25)/√(σ_c² + σ_N25²), the two points being independent samples.
- **Crossover error** (section 7): first-order propagation of the two independent jackknife errors.

There is no pooled standard error of the kind found ambiguous in YM-N22c: every error above is a jackknife error of one pooled sample, or a combination of independent errors in quadrature.

**Commands** (from the run directory, after the production; the PI copies the streams of both machines into one directory):

    FIT=$MP/Rust/lattice-gauge/target/release/examples/dispersion_fit
    A=n26a-9260000001-disp.tsv:n26a-9260000011-disp.tsv
    B=n26b-9260000002-disp.tsv:n26b-9260000012-disp.tsv
    C=n26c-9260000003-disp.tsv:n26c-9260000004-disp.tsv:n26c-9260000013-disp.tsv
    $FIT kappa 7 8 $A 2,3 0      > reduction-a.txt  2> reduction-a.bins.txt     # label of (a)
    $FIT kappa 8 8 $B 2,3 0      > reduction-b.txt  2> reduction-b.bins.txt     # label of (b)
    $FIT kappa 8 8 $C 2,3 0.0015 > reduction-c.txt  2> reduction-c.bins.txt     # label of (c)
    $FIT kappa 8 8 $C 2,3,4 0.0015 > reduction-c-t234.txt                       # t* = 4 variants for section 8
    $FIT kappa 7 8 n26a-9260000001-disp.tsv 2,3 0 > replica-a-desktop.txt
    $FIT kappa 7 8 n26a-9260000011-disp.tsv 2,3 0 > replica-a-laptop.txt
    $FIT kappa 8 8 n26b-9260000002-disp.tsv 2,3 0 > replica-b-desktop.txt
    $FIT kappa 8 8 n26b-9260000012-disp.tsv 2,3 0 > replica-b-laptop.txt
    $FIT kappa 8 8 n26c-9260000003-disp.tsv:n26c-9260000004-disp.tsv 2,3 0.0015 > replica-c-desktop.txt
    $FIT kappa 8 8 n26c-9260000013-disp.tsv 2,3 0.0015 > replica-c-laptop.txt

**Labels per point** (N25 section 5.4 with the G3 bound of section 2): INCONCLUSIVE_FIT (gate G2), INCONSISTENT_WITH_N22 (gate G3, only possible at (c)), ESTIMATE_ABOVE_1/45, ESTIMATE_BELOW_1/45 or STRADDLES; 1/80 descriptive. The `LABEL` line of `reduction-a.txt`, `reduction-b.txt` and `reduction-c.txt`.

## 7. The crossover

**Points.** At β = 2.3235: x₆ = 2.05 (N25, from `production/reduction-kappa.txt` of YM-N25), x₇ = 2.391667 (a), x₈ = 2.733333 (b), each with κ_{M,t*} ± σ_{M,t*} from its reduction.

**Rule.** For a line ℓ ∈ {1/45, 1/80} and a variant (M, t*), take the first pair of neighbors (x_i, x_{i+1}) in increasing x with κ_i > ℓ ≥ κ_{i+1}, and interpolate log κ linearly in x. With a = ln κ_i, b = ln κ_{i+1}, l = ln ℓ:

    x* = x_i + (x_{i+1} − x_i) (a − l)/(a − b),
    σ(x*) = (x_{i+1} − x_i)/(a − b)² · √( ((l − b) σ_i/κ_i)² + ((a − l) σ_{i+1}/κ_{i+1})² ).

The error propagates the two independent jackknife errors to first order; it does not include the interpolation error (below).

**Registered results.**
- **x*_M0** and **x*_MA** for 1/45: variants (M0, t* = 2) and (MA, t* = 2). These are the results of the packet.
- Descriptive: the same for 1/80, for t* = 3, and for MB.

**If no point lies at or below the line**, the result is "x* > 2.733333 (n = 8)", and the same formula through the last two points is printed as an extrapolation, labeled descriptive. If the points cross the line more than once (κ not decreasing), the first downward crossing is reported and the number of crossings is printed. If N25's point were itself below the line (it is not, for either line), the result would be "x* ≤ 2.05".

**Command:**

    $FIT crossover 1/45 2.05:<κ>:<σ> 2.391667:<κ>:<σ> 2.733333:<κ>:<σ>

with (κ, σ) from the `VARIANT t*=2 M0` (or MA) lines of N25's `reduction-kappa.txt`, `reduction-a.txt` and `reduction-b.txt`. N25's values: M0 0.0391320092 ± 0.0010663375; MA 0.0476600363 ± 0.0013369901; at t* = 3: M0 0.0467677634 ± 0.0038925393, MA 0.0555868011 ± 0.0043136427; MB 0.0829809319 ± 0.0031063465 (t* = 2), 0.1100210330 ± 0.0110130941 (t* = 3).

**Interpolation error, from the model (descriptive).** The continuum model of `predict` depends on n and the energies only through nE (and through the momenta near the zone edge), so the model curve κ(x) at fractional n can be computed at n = 6 with all energies scaled by n/6. With N25's anchors (m₀ = 1.1315, σ_eff = 0.1151, m_E = 1.8959): the model crosses 1/45 at n = 6.432 (M0) and 6.526 (MA), where log-linear interpolation between its values at n = 6 and 7 gives 6.465 and 6.566. The interpolation therefore overestimates x* by about 0.011 (M0) and 0.014 (MA) in the model. This is reported with the result and not subtracted.

## 8. The regulator check

**Physical time.** At (c) the lattice spacing is r = 0.75 times N25's, so a lattice time t* is the physical time t* · a√σ: N25's t* = 2 and 3 are 0.683 and 1.025 in units of 1/√σ; at (c), t* = 2, 3, 4 are 0.513, 0.769 and 1.025. Effective masses decrease with t, so κ rises with the physical time of t* (at N25 from 0.0391 to 0.0468 in M0 between t* = 2 and 3). A comparison at equal lattice t* would mix this bias with the lattice-spacing effect.

**Rule, fixed in advance.** Compare (c) at t* = 3 with N25 at t* = 2, the nearest pair of physical times with an error small enough to be useful:

    REGULATOR CONSISTENT if |z| ≤ 3 for both
      z_M0 = (κ_c(M0, 3) − 0.0391320092)/√(σ_c(M0, 3)² + 0.0010663375²),
      z_MA = (κ_c(MA, 3) − 0.0476600363)/√(σ_c(MA, 3)² + 0.0013369901²);
    otherwise REGULATOR DIFFERS, reported with the sign of z.

- **Known bias.** The physical time at (c) is 0.086/√σ later, which raises κ_c. Interpolating N25's own t*-dependence linearly in physical time, the expected shift is +0.25 × (0.0468 − 0.0391) ≈ +0.0019 (M0) and +0.25 × (0.0556 − 0.0477) ≈ +0.0020 (MA), about 0.7 combined errors. It is stated, not subtracted.
- **Descriptive comparisons** (not part of the rule): (c) at t* = 4 against N25 at t* = 3 (equal physical time 1.025, but about three times the error); (c) at t* = 2 against N25 at t* = 2 (equal lattice time).
- The label of (c) itself (ESTIMATE_ABOVE / BELOW / STRADDLES) is reported as well.

**Command** (κ and σ of (c) from the `VARIANT t*=3 M0` and `VARIANT t*=3 MA` lines of `reduction-c.txt`):

    $FIT regulator <κ_c(M0,3)>:<σ> 0.0391320092:0.0010663375 <κ_c(MA,3)>:<σ> 0.0476600363:0.0013369901

**What a DIFFERS outcome would mean.** N25's κ at x ≈ 2.05 depends on the lattice spacing beyond three errors, so the crossover found at β = 2.3235 (section 7) is a statement about that regulator only. What a CONSISTENT outcome means: at the 20% level, no dependence on the lattice spacing between a√σ = 0.34 and 0.26 is seen at this x.

## 9. Production commands

All paths are relative to the repository root `$MP` at the commit of this registration (or of a later addendum) on branch `ym/YM-N26-opus-kappa-crossover`. Run directories are outside the repository; large outputs are not committed (digests and reductions only).

**Build, on each machine** (the laptop builds from the same commit):

    cd $MP/Rust/lattice-gauge
    cargo build --release --features cuda --example dispersion_scan --example dispersion_fit
    sha256sum target/release/examples/dispersion_scan target/release/examples/dispersion_fit

**Device fixture (informational, not a gate), on each card:**

    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<card> $MP/Rust/lattice-gauge/target/release/examples/dispersion_scan 4 8 2.4108 50 20 1 9260000099 10 fixture-<machine> gpu epp
    sha256sum fixture-<machine>-disp.tsv

The CPU reference digest is recorded by validation W9.

**Production.** `ym-mon -1` on both machines, then a claim of both cards in the coordination STATUS file. Desktop, from its run directory:

    BIN=$MP/Rust/lattice-gauge/target/release/examples
    export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<index of the RTX 3060>
    timeout 12600 nice -n 19 $BIN/dispersion_scan 14 28 2.3235 2000 1000000 5 9260000001 100 n26a-9260000001 gpu epp > n26a-9260000001.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 16 32 2.3235 2000 1000000 5 9260000002 100 n26b-9260000002 gpu epp > n26b-9260000002.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 16 32 2.4108 2000 1000000 5 9260000003 100 n26c-9260000003 gpu epp > n26c-9260000003.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 16 32 2.4108 2000 1000000 5 9260000004 100 n26c-9260000004 gpu epp > n26c-9260000004.log 2>&1 &
    wait

Laptop (run by the PI over ssh), from its run directory:

    BIN=$MP/Rust/lattice-gauge/target/release/examples
    export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<index of the RTX 3070>
    timeout 12600 nice -n 19 $BIN/dispersion_scan 14 28 2.3235 2000 1000000 5 9260000011 100 n26a-9260000011 gpu epp > n26a-9260000011.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 16 32 2.3235 2000 1000000 5 9260000012 100 n26b-9260000012 gpu epp > n26b-9260000012.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 16 32 2.4108 2000 1000000 5 9260000013 100 n26c-9260000013 gpu epp > n26c-9260000013.log 2>&1 &
    wait

meas = 1,000,000 is never reached; exit status 124 at 12,600 s is the normal end. Afterwards, on each machine, `sha256sum n26*-disp.tsv > STREAMS.sha256`. Expected sizes: about 0.39 MB per bin at 14³ × 28 and 0.59 MB per bin at 16³ × 32, so at most about 115 MB per stream.

**Reduction:** section 6, then sections 7 and 8.

## 10. Predictions, committed before the data

**Inputs.**
- (a), (b): m₀ = 1.1315 and m_E = 1.8959 in lattice units, as measured at N25 (t* = 2); E_T from Nambu–Goto at the new L with N25's σ_eff = 0.1150958: E_T(14) = 1.534720, E_T(16) = 1.774877.
- (c): the same, scaled by r = 0.75 (σ by r²): m₀ = 0.848625, m_E = 1.421925, E_T(16) = 0.968203.
- `dispersion_fit predict` (continuum bands, no fallback), and the same with every input 4% lower and higher:

| point | M0 | MA | MB | MA range at ∓4% |
|---|---|---|---|---|
| (a) n = 7 | 0.011219 | 0.012092 | 0.015362 | [0.0091, 0.0162] |
| (b) n = 8 | 0.003981 | 0.004095 | 0.004572 | [0.0030, 0.0056] |
| (c) n = 8 | 0.040257 | 0.048906 | 0.061321 | [0.0378, 0.0633] |

The predicted M0 at (c) equals the n = 6 prediction with N25's anchors (0.040260) to 10⁻⁴: the continuum model depends on n and the energies only through nE.

**Registered predictions.**
1. **(a) lies below 1/45 in the measured states.** κ_{M0,2} + 2σ < 1/45 and κ_{MA,2} + 2σ < 1/45, so the label is not ESTIMATE_ABOVE_1/45. κ_{M0,2} ∈ [0.008, 0.016] and κ_{MA,2} ∈ [0.009, 0.018]. (The label itself is STRADDLES or ESTIMATE_BELOW_1/45 depending on MB at t* = 3, which is not predicted.)
2. **(b)**: label ESTIMATE_BELOW_1/45, and BELOW for 1/80. κ_{M0,2} and κ_{MA,2} ∈ [0.0025, 0.0065].
3. **(c)**: label ESTIMATE_ABOVE_1/45. κ_{M0,2} ∈ [0.025, 0.045] and κ_{MA,2} ∈ [0.030, 0.055] (t* = 2 is an earlier physical time than at N25, so lower than N25's value); κ_{M0,3} ∈ [0.033, 0.050].
4. **Regulator: CONSISTENT**, with z_M0 and z_MA positive (the known bias of section 8).
5. **Crossover, 1/45**: bracketed between n = 6 and n = 7. From N25's values and the predicted (a): x*_M0 = 2.20 and x*_MA = 2.24; each lies in [2.15, 2.30].
6. **Crossover, 1/80** (descriptive): x*_M0 and x*_MA lie in [2.30, 2.55] (predicted 2.36 and 2.38, bracketed between n = 6 and 7; a measured κ at (a) above 0.0125 would move it between n = 7 and 8).
7. **Anchors at t* = 2**: (a) m₀ ∈ [1.08, 1.22], E_T ∈ [1.45, 1.65]; (b) m₀ ∈ [1.08, 1.22], E_T ∈ [1.65, 1.95]; (c) m₀ ∈ [0.78, 0.95], E_T ∈ [0.90, 1.05].
8. **Torelon share of g(n)** in M0 at t* = 2: (a) 4–15% (predicted 8.6%); (b) below 3% (predicted 1.0%); (c) 25–45% (predicted 35.6%).
9. **Replica checks**: |z_rep| ≤ 3 at all three points.
10. **Gates**: G1 and G2 pass at all three points; G3 passes at (c).

## 11. Validation on the CPU: expected outcomes, registered before running

All runs use one core (`taskset -c <core> nice -n 19`). "N25 build" means binaries built from the N25 tip `57903b511`; "new build" means binaries from the commit of this registration. Outputs go to `ledger/evidence/YM-N26/validation/`. Templates are header-only streams, `dispersion_scan L 2L 2.3235 0 0 1 <seed> 100 templateL cpu epp` for L = 12, 14, 16 with seeds 9260000902, 9260000903, 9260000904 (no update, no bin; the classes do not depend on the seed). W1 reuses N25's validation seed 9250000901 on purpose, to reproduce N25's V1 stream.

| # | check | expected |
|---|---|---|
| W0 | `dispersion_fit selftest` (new build); `ym_n23_free_kappa` in `Rust/exact-transfer` (the free-boson check) | output byte-identical to N25's `v0-selftest.txt` (0 failures); the N = 1 column of `ym_n23_free_kappa` equals S2 at z = 2..10 in all seven printed digits |
| W1 | old invocations, new build against the N25 build: (i) `dispersion_scan 4 8 2.0 20 40 2 9250000901 10 <prefix> cpu` and the same with `epp`; (ii) `dispersion_fit 2 4` on both streams; (iii) `kappa 6 8` on N25's six production streams, and the same with the explicit defaults `2,3 0.0019`; (iv) `synth` of N25's V3 and V4 from a 12³ × 24 template, then `kappa 6 8`; (v) `predict <12³ template> 6 1.17 1.32 1.80` | (i) streams with SHA-256 `6cfe8bd8…` and `11d205e3…` (N25 `STREAMS.sha256`); (ii) identical output; (iii) standard output byte-identical to N25's committed `production/reduction-kappa.txt`, both invocations; (iv) the synthetic streams have N25's digests `f6c71114…` and `6a3e660a…`, and the outputs are byte-identical to N25's `v3-kappa.txt` and `v4-kappa.txt`; (v) identical to N25's `v4-predict.txt` |
| W2 | flat synthetic at L = 14 and 16: `synth <template> w2-L flat 1.0 1.2 1.5 16`, then `kappa 7 8` (L = 14) and `kappa 8 8` (L = 16) | every class and channel has E_t equal to its set energy within 10⁻⁸ at t = 0..4; t′ = t* everywhere; κ(M0) equals the closed form 2 ln(1 + g(n)) − ln(1 + g(2n)), g(τ) = L³e^{−τ} + 3L²e^{−1.2τ} + 2e^{−1.5τ}, within 10⁻⁸ relative at both t*: **2.578623958259** (L = 14, n = 7) and **1.772091588663** (L = 16, n = 8) (computed by awk); label ESTIMATE_ABOVE_1/45 |
| W3 | continuum synthetic at the predicted inputs of section 10: `synth <template> w3-x cont <m₀> <E_T> <m_E> 16` for (a), (b), (c), then `kappa 7 8`, `kappa 8 8`, and at (c) also `kappa 8 8 <stream> 2,3,4` | κ(M0), κ(MA), κ(MB) at every t* equal `predict` with the same inputs within 10⁻⁸ relative (the stream path and the direct path agree at L = 14 and 16, and at t* = 4) |
| W4 | scale invariance of the continuum model: `predict` at L = 2n for n = 7 and 8 with m₀ = 1.2 · 6/n, m_E = 1.8 · 6/n and E_T the Nambu–Goto energy at L = 2n with σ = 0.11 · (6/n)², against `predict` at L = 12 (n = 6) with m₀ = 1.2, m_E = 1.8 and E_T the Nambu–Goto energy at L = 12 with σ = 0.11 | κ(M0) and κ(MA) agree within 10⁻⁴ relative (they differ only by the multiplicities of momenta at the zone edge, whose weight is about e^{−20}); κ(MB) is not scale-invariant and is only reported |
| W5 | `validation/w5-direct-sums.awk` (written in awk, independently: every momentum summed directly, three-flux included) at L = 14, τ = 7 and L = 16, τ = 8 with the inputs of (a) and (c) | every part printed by `predict` (0⁺⁺ band, torelon band, E⁺⁺, 2⁺⁺ at rest and moving, 0⁺⁺\*, 0⁻⁺, excited strings, two- and three-flux strings, and the MB parts) equals the awk value in all seven printed digits |
| W6 | small real lattice: `dispersion_scan 8 16 2.3235 200 2000 2 9260000901 100 w6 cpu epp` (20 bins), then `kappa 4 8 w6-disp.tsv` and `kappa 4 8 w6-disp.tsv 2,3,4 0` | both parse; G2 passes at every t*; every `VARIANT t*=2` and `t*=3` line and its parts are byte-identical between the two invocations; the class rows differ only by the added t′ column; the second prints `GATE G3 passes (upper end >= 0)`. Not a pass condition: the κ values (x = 1.37) |
| W7 | `crossover 1/45 2.05:0.04:0.001 2.391667:0.012:0.0005 2.733333:0.004:0.0003`; `crossover 1/45 2.05:0.04:0.001 2.39:0.03:0.001`; `regulator 0.041:0.0023 0.0391:0.0011 0.050:0.0025 0.0477:0.0013`; `regulator 0.030:0.002 0.0391:0.0011` | BRACKETED between 2.05 and 2.391667, x* = **2.216804 ± 0.006820**; NO_POINT_BELOW with extrapolation **2.744682 ± 0.086191**; CONSISTENT with z = **0.7452** and **0.8162**; DIFFERS with z = **−3.9868** (all computed by awk from the formulas of sections 6–8) |
| W8 | `kappa 7 8 <W3 (a) stream> 2,3 0` and `kappa 8 8 <W3 (c) stream> 2,3 0.0015` against `kappa 7 8 <same>` and `kappa 8 8 <same>` | identical apart from the G3 line |
| W9 | device-fixture reference: `dispersion_scan 4 8 2.4108 50 20 1 9260000099 10 fixture-cpu cpu epp` | its SHA-256 is recorded (informational; the GPU fixtures are compared with it) |

A failed W0–W5, W7 or W8 stops the production until the cause is fixed and recorded in an addendum. A failed W6 is examined and reported; it does not stop the production by itself unless it shows a defect of the code.

## 12. Second reducer

Grok writes an independent generalization of its N25 reducer from `BRIEF-second-reducer.md` of this packet, this registration, N25's registration, its own N25 reducer and notes, and `dispersion_scan.rs`. It sees no N26 stream, no output of the producer's reducer on N26 data, and no producer source other than `dispersion_scan.rs`. Its code is committed before the production streams are read.

**Agreement criteria** (as N25 section 8, applied at every point): every usable energy within 10⁻⁸ relative; the same t′ for every class at every t*; every κ_{M,t*} and σ_{M,t*} within 10⁻⁷ absolute; the same interval to 10⁻⁷; the same gates and label; the crossovers x* and their errors within 10⁻⁶; the regulator z values within 10⁻⁴ and the same verdict. A disagreement is resolved before any result is reported, and the resolution is recorded.

## 13. Limits

- **Few points.** The crossover rests on three couplings at one β and log-linear interpolation; the model curve (section 7) puts the interpolation error near 0.01 in x.
- **Effective masses.** As at N25: effective masses at t ≤ 3 lie above the lowest energy of each class, which lowers κ; the t* = 3 variant shows the size.
- **Models.** The model constants are not measured (N25 section 5.3, from memory, unverified).
- **One regulator check, at one x.** The comparison at (c) tests the lattice spacing at x ≈ 2.05 only, not at the crossover.
- **Not a certificate.** A certified seed needs an upper bound on κ, which this method cannot give.

## Addendum A (December 18, 2026, after the CPU validation, before any production stream)

**A1. No change of code or procedure.** The validation found nothing to fix. The sources are those of the registration commit `9c49a95e3`: `dispersion_fit.rs` SHA-256 `120e4dbc…16ed3da2`, `dispersion_scan.rs` `2fa25912…5fd66c`. Binary digests: `validation/BINARIES.sha256`; stream digests: `validation/STREAMS.sha256`.

**A2. Seed band.** The content search of the program's private run folders (every text file under 5 MB, archives, videos and PDFs excluded) and of the coordination state folder finished at 23:38 UTC: no occurrence of 9260000000–9260000999. The band stands.

**A3. Validation results.** Every expectation of section 11 was registered at `9c49a95e3` before the run (desktop CPU, one core at nice 19, 23:34–23:40 UTC). Outputs are in `validation/`.

| # | result |
|---|---|
| W0 | pass: `selftest` output byte-identical to N25's `v0-selftest.txt` (0 failures); `ym_n23_free_kappa` output identical to N25's `v0b-n23-free-kappa.txt`, its N = 1 column equal to S2 at z = 2..10 in all seven printed digits (`w0-selftest.txt`, `w0b-n23-free-kappa.txt`) |
| W1 | pass, all five parts (`w1-results.txt`): (i) streams `6cfe8bd8…` and `11d205e3…` from both builds; (ii) old-mode output identical; (iii) `kappa 6 8` on N25's six production streams byte-identical to N25's `production/reduction-kappa.txt`, also with the explicit defaults `2,3 0.0019`; (iv) N25's V3 and V4 streams reproduced (`f6c71114…`, `6a3e660a…`) and their `kappa` outputs byte-identical to N25's; (v) `predict` identical |
| W2 | pass: 157 rows at L = 14 and 211 at L = 16; largest deviation of E_t (t = 0..4) from its set value 1.1·10⁻⁹, jackknife errors 0, t′ = t* everywhere. κ(M0) = 2.5786239568 (t* = 2) and 2.5786239595 (t* = 3) against 2.578623958259, relative 5.7·10⁻¹⁰ and 4.8·10⁻¹⁰; 1.7720915873 and 1.7720915898 against 1.772091588663, relative 7.7·10⁻¹⁰ and 6.4·10⁻¹⁰. ESTIMATE_ABOVE_1/45 (`w2-14-kappa.txt`, `w2-16-kappa.txt`) |
| W3 | pass: at (a), (b) and (c) the stream path equals `predict` for M0, MA and MB at every t* (2, 3; and 4 at (c)); the largest relative deviation is 2.0·10⁻⁹, all others 0 at ten decimals (`w3-*-kappa.txt`, `w3-*-predict.txt`) |
| W4 | pass: κ(M0) at n = 7 and 8 differs from n = 6 by 5.7·10⁻⁶ and 6.0·10⁻⁶ relative, κ(MA) by 1.8·10⁻⁵ and 1.9·10⁻⁵ (limit 10⁻⁴). n = 7 and 8 agree with each other to 2·10⁻⁶; the common offset from n = 6 is the zone edge, where min(k, L − k) = 6 has one value of k at L = 12 and two at L ≥ 14. MB differs by −14% and −22%, as expected from the lattice dispersion (`w4-scale-invariance.txt`) |
| W5 | pass: all 42 parts (21 at (a), L = 14; 21 at (c), L = 16), MA and MB, equal the awk direct sums in all seven printed digits, including the two- and three-flux strings (`w5-compare.txt`, `w5-a-awk.txt`, `w5-c-awk.txt`) |
| W6 | pass: 20 bins of 8³ × 16 at β = 2.3235 (3.4 min); both invocations parse; G2 passes at t* = 2, 3, 4 (anchors t′ = 1 for the 0⁺⁺, 2 or 3 for the torelon); the 48 lines of the t* = 2 and 3 variants with their parts are identical between the two invocations, and the 51 class rows are identical once the third t′ column is removed; `GATE G3 passes (upper end >= 0)` (`w6-*.txt`). Descriptive: κ(M0, 2) = 0.73 ± 0.04 at x = 1.37; the E⁺⁺ is not usable in so short a run |
| W7 | pass: x* = 2.216804 ± 0.006820 (bracketed); NO_POINT_BELOW with extrapolation 2.744682 ± 0.086191; z = 0.7452 and 0.8162, CONSISTENT; z = −3.9868, DIFFERS; all equal to the registered values (`w7-crossover-regulator.txt`) |
| W8 | pass: the outputs with and without the explicit G3 bound differ only in the G3 line (`w8-g3-diff.txt`) |
| W9 | recorded: the CPU fixture `dispersion_scan 4 8 2.4108 50 20 1 9260000099 10 fixture-cpu cpu epp` has SHA-256 `4e669d09e896d0e2ba2657441c9ed56e32a34f016a26217389b05815e164a3a4` (`w9-fixture-cpu.sha256`). N25's GPU fixture on the desktop differed from its CPU reference (informational there too) |

**A4. The registered predictions through the crossover mode** (a computation on the predicted κ at (a) and (b) with zero error and N25's measured values; no N26 data). For 1/45: x*_M0 = 2.204751, x*_MA = 2.240068; for 1/80: 2.362104 and 2.383394; all bracketed between n = 6 and n = 7. They agree with the hand values of section 10 (2.20, 2.24, 2.36, 2.38).

**A5. Ready for production.** The second reducer is to be written from `BRIEF-second-reducer.md` and frozen before any N26 stream is read; then section 9.

**A6. Gate G1 in the producer's reducer.** `dispersion_fit kappa` prints L, T and n on its first line but does not itself reject a stream with L ≠ 2n or T ≠ 4n; it never did. The PI checks that line for each reduction of section 6. The second reducer rejects such a stream (brief, item 1), so a wrong n would also show as a disagreement.

**A7. CUDA build.** `cargo build --release --features cuda --example dispersion_scan --example dispersion_fit` compiles at `9c49a95e3` (CUDA 13.0, desktop). It was **not run** on a GPU. The `cuda`-feature `dispersion_fit` gives output identical to the CPU build on W0 (`selftest`), W3 (a) and W6. `dispersion_scan` is unchanged since N25, whose CUDA build ran its production.

**A8. Two corrections of wording in the preamble** (no change of procedure). "section 3" for the timing runs should read "section 5". "the `predict` mode, which reads no stream" should read "which reads only the class lists of the header-only timing files (no measurement)". In section 5, "well under 1.5 GB" is optimistic: the CUDA context adds host memory per process that was not measured here (typically a few hundred MB), so four desktop streams may need up to about 1.5 GB. The launch rule (hold below 1.5 GB available) is unchanged.
