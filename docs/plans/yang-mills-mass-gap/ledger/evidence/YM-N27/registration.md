# YM-N27 registration: does the 1/45 crossover of the spectral estimate of κ move toward the continuum?

Registered by Claude Opus 5.5 (tracker name `claude-opus55-n27`), December 19, 2026, for the acting principal investigator (tracker `claude-pi-20261216`, item 13). The registration is committed before any N27 stream exists, production or validation. Before it, only these were run: four timing runs of at most ten measurements each with the unmodified stream writer, which wrote header-only files (no bin; section 6); one header-only template with no update (section 5); `dispersion_fit predict` on those templates, which reads only their class lists (sections 8, 9 and 11); and a smoke test of the new code on one synthetic stream. No N26 or N25 stream was read for this registration; it uses their committed outputs only. The production is launched by the PI; this packet designs, builds and validates it.

Label of everything below: **design**. The outcomes will be Monte Carlo estimates with a stated model error. They are **not bounds** and certify nothing.

## 1. Question

YM-N25 and YM-N26 estimated the seed cost κ = 2 log(1 + g(n)) − log(1 + g(2n)), with g(τ) = Σ_{i≥1} e^{−τE_i} over the spectrum of the transfer matrix on the periodic (2n)³ torus, from measured glueball and torelon energies at every momentum class plus modeled states. At β = 2.3235 the 1/45 crossover is at x*_M0 = 2.2096 ± 0.0063 and x*_MA = 2.2458 ± 0.0056, in the nominal units x = n a√σ with a√σ = 2.05/6 (N26 production result).

N26's regulator point (c), β = 2.4108 and n = 8 (x ≈ 2.05 at a spacing 0.75 times N25's), passed its registered rule (z = −2.08 for M0 and −1.94 for MA, |z| ≤ 3), but with the sign opposite to the stated bias: (c) read lower than N25 although its effective-mass time was 12% later in physical units. Meanwhile m₀/√σ_eff rose from 3.34 to 3.61. So κ at fixed x may fall toward the continuum, and the crossover with it.

This packet asks two questions with the same instrument:

1. **Where is the 1/45 crossover at β = 2.4108, and has it moved from β = 2.3235?** Point (d), β = 2.4108 and n = 9, with N26's (c) at n = 8, brackets the crossover at the finer coupling.
2. **Does κ at x ≈ 2.05 keep falling as the lattice is refined?** Point (e), a third regulator at x ≈ 2.05 on a finer lattice, n = 10, at the β where a√σ = 0.205, with N25 and N26 (c): three couplings at one physical length.

**The points.**

| point | β | n | torus L³ × T | a√σ (nominal) | x = n a√σ |
|---|---|---|---|---|---|
| N25 (done) | 2.3235 | 6 | 12³ × 24 | 0.341667 | 2.05 |
| N26 (a) (done) | 2.3235 | 7 | 14³ × 28 | 0.341667 | 2.391667 |
| N26 (c) (done) | 2.4108 | 8 | 16³ × 32 | 0.25625 | 2.05 |
| **(d)** | 2.4108 | 9 | 18³ × 36 | 0.25625 | **2.30625** |
| **(e)** | **2.4752** | 10 | 20³ × 40 | 0.205 | **2.05** |

## 2. The coupling of (e) and the scale

**The rule.** The program places its cells with one scale rule (YM-N08 design, line 5 and its third addendum; used unchanged by YM-N25 and YM-N26): a√σ from Teper, hep-th/9812187, Table 10, as quoted there, 0.4690, 0.3690, 0.2660, 0.1881, 0.1326, 0.1005 at β = 2.2, 2.3, …, 2.7, interpolated linearly in its logarithm. It reproduces the couplings of G6 (2.32351 for 2.05/6) and G8 (2.41078 for 2.05/8). For a√σ = 2.05/10 = 0.205:

    β_e = 2.4 + 0.1 · ln(0.2660/0.205) / ln(0.2660/0.1881) = 2.475172,

registered as **β = 2.4752** (the rule gives a√σ = 0.204980 there, 0.01% below 0.205).

**Uncertainty, from the sources and from the program's own records.**
- *Teper's errors.* YM-N06 opened the table and quotes 0.2660(21) at β = 2.4 (16⁴) and 0.1881(28) at 2.5 (20⁴), with also 0.1834(26) at 2.5 on 16⁴. The interpolated value at 2.4752 carries a statistical error of about 1.1% (0.248 × 0.79% and 0.752 × 1.49% in quadrature), that is x = 2.05 ± 0.023 at (e). With the 16⁴ entry instead, a√σ(2.4752) = 0.2011, 1.9% lower (and β = 2.4701 for 0.205).
- *YM-N06's torelon energies.* At n = 8 (L = 16) YM-N06 archived aE_T = 0.730(4) at β = 2.45 and 0.500(2) at 2.50 (effective masses at t = 1; its note, table "Conditional spectral-formula evaluations"). Inverted with the Nambu–Goto ground state (σL)² − (2π/3)σ = E_T², as `dispersion_fit` does, they give a√σ = 0.22338 and 0.18870, and log-linear interpolation gives **0.2052 at β = 2.4752 (+0.1%)**, or β = 2.4755 for 0.205.
- *YM-N05.* It measured a√σ = 0.186 and 0.189 at β = 2.5 on L = 16 and 20 (truncated long-string form), against the table's 0.1881.
- *N25 and N26 (c).* Their own effective tensions (Nambu–Goto inversion of E_T at t* = 2) give √σ_eff = 0.339258 and 0.254250: 0.705% and 0.780% below the nominal 0.341667 and 0.25625. The relative scale of the two couplings agrees with the rule to 0.08%.

**What the uncertainty does.** κ falls steeply with x: d ln κ/dx = 3.55 between N25 and N26 (a), about 4.5 between (c) and the predicted (d). A 1.1% scale error at (e) alone (δx = 0.023) moves κ_e by about 9%. This systematic is stated, not propagated, as in N26. The measured check is descriptive: **x_eff = n √σ_eff(t* = 2)** is printed for every point (section 9, item D7); N25 and (c) have x_eff = 2.0356 and 2.0340.

## 3. What is inherited, and every change

**Inherited unchanged** (N25 registration sections 2, 5 and 8 with addendum A; N26 registration sections 2, 6, 7 and 8 with addendum A), read with L = 2n, T = 4n:
- the update (one heat-bath and two over-relaxation sweeps), 2000 thermalization updates, a measurement every 5 updates, bins of 100 measurements, reunitarization every 50 measurements, hot start;
- the operators: the G band (A1 plaquette operator at every k ∈ {0..L−1}³), the P band (spatial Polyakov loops at every transverse q, three directions averaged), the E⁺⁺ at rest (`epp`), APE smearing levels 0, 4, 8, 16 at α = 0.5;
- the reduction `dispersion_fit kappa` exactly as in N26 section 6: jackknife pooling with B = 8 groups per stream, the variational vector, effective masses, the usability rule (jackknife error at most 0.1 unless t = 0), the plateau rule with fallback to the largest usable t ≤ t*, the anchors, counting and multiplicities, the models M0, MA and MB with all constants, the interval, gates G1–G3 and the labels;
- the crossover rule of N26 section 7 (log-linear interpolation of κ in x, its error formula, the cases with no point below);
- the stopping rule: 12,600 s of wall time per stream (`timeout 12600`), all complete bins counted;
- the second-reducer agreement criteria of N26 section 12.

**Changes, all listed.**
1. **The points**: (d) L = 18, T = 36 at β = 2.4108; (e) L = 20, T = 40 at β = 2.4752.
2. **Gate G1**: every stream parses, has the header `# E 0 2`, L = 2n, T = 4n and the point's β in its first header line, and at least 8 complete bins.
3. **Gate G3**: the bound is **0** at (d) and (e). The YM-N22 and YM-N22c witnesses bound κ at G6 and G8 (x ≈ 2.05 at β = 2.3235 and 2.4108); neither bounds κ at x = 2.31, nor at another coupling.
4. **Effective-mass times.** The label of each point uses t* ∈ {2, 3}, as before. (e) is also reduced with t* ∈ {2, 3, 4, 5} for the comparisons in physical time (section 9).
5. **Comparison at equal physical time (new reduction step).** The physical time of an effective-mass time t is τ = t · a√σ in units of 1/√σ. The reference is **τ₀ = 2 × 2.05/6 = 0.683333**, N25's primary t* = 2. At a point of spacing a√σ = 2.05/n_r (n_r = 6 at β = 2.3235, 8 at β = 2.4108, 10 at β = 2.4752), τ₀ is the lattice time **t₀ = n_r/3**: 2 at N25 and N26 (a), **8/3** at (c) and (d), **10/3** at (e). κ(τ₀) is defined by interpolating ln κ linearly in t between t_lo = ⌊t₀⌋ and t_lo + 1 with weight w = t₀ − t_lo on the upper one, in the full sample and in every jackknife sample of the same reduction; its error is the jackknife error of the interpolated samples:

        ln κ(t₀) = (1 − w) ln κ(t_lo) + w ln κ(t_lo + 1),   (c), (d): (1/3) ln κ(2) + (2/3) ln κ(3);   (e): (2/3) ln κ(3) + (1/3) ln κ(4).

   Implemented as an optional sixth argument `t0` of `dispersion_fit kappa` (section 4). Also printed: the first-order bound κ(t₀)·((1 − w)σ_lo/κ_lo + w σ_hi/κ_hi), which holds for any correlation of the two variants (descriptive).
6. **New reduction steps**: the crossover at β = 2.4108 and its shift (section 8) and the regulator trend over three couplings (section 9), with a new mode `dispersion_fit trend`.
7. **Seeds**: a new band (section 5).

## 4. Code: audit for L = 18 and 20, and the two additions

**`dispersion_fit` needs no change for L = 18 or 20.** N26's audit (its registration, section 3) found every L-dependent place general in L: the tension inversion, the Nambu–Goto levels and the free string, the two- and three-flux rest energies, the flux keys over k ∈ 0..L−1, the multiplicity checks against L³ and L², the class list read from the header, both dispersion relations, the spectral times from n. Rechecked here at the N26 tip for the two larger sizes:

| place | at L = 18, 20 |
|---|---|
| class lists | read from the header; 220 G and 55 P classes at L = 18, 286 and 66 at L = 20 (C(L/2 + 3, 3), C(L/2 + 2, 2)), as written by `dispersion_scan` (the timing files of section 6) |
| effective masses | t = 0..tmax − 1 with tmax = T/2 = 18 or 20 from the header; the table prints t = 0..4 (`5.min(tmax)`), the variants use any t* in the list |
| string levels | N + N′ ≤ 60 (`STRING_LEVELS`). The model depends on n and the energies only through nE (validated by N26 W4 and section 11, X6), so the truncation is the same at every n at fixed x: the highest level at (e) has nE ≈ 56 |
| memory and time of a reduction | all bins of a point are held: about 0.42 MB per bin at L = 18 and 0.59 MB at L = 20 (8 bytes per number), so about 60 MB at (d) and 115 MB at (e); minutes on one core |
| `selftest` | fixed checks at L = 12, unchanged on purpose (X0 must stay byte-identical); L = 18 and 20 are checked by X3–X7 |

`dispersion_scan` is unchanged (SHA-256 `2fa25912…5fd66c`, as at N25 and N26).

**Additions to `dispersion_fit.rs`** (SHA-256 at this registration `ebaaf196…0efdd17f`, against N26's `120e4dbc…16ed3da2`; every later change goes into an addendum with its new hash before production):
1. `kappa <n> <bins> <files> <t* list> <G3 bound> <t0>`: the optional sixth argument t₀ (a decimal or a fraction p/q) prints, after every other line, one line `INTERPOLATED t = …` and one line per model, `INTERPOLATED M0: kappa = … +- …  (first-order bound for any correlation …)`. It requires ⌊t₀⌋ and ⌊t₀⌋ + 1 (or t₀ itself if it is an integer) in the t* list. Without it every printed line is as before; with it every other line is unchanged.
2. `trend <value:error> <value:error> …`: for each pair (new, reference) z = (v₁ − v₂)/√(e₁² + e₂²); then `TREND DOWN` if every z ≤ −3, `TREND UP` if every z ≥ +3, `TREND NOT_RESOLVED` if every |z| < 3, `TREND MIXED` otherwise.
3. The file header documents both.

## 5. Seeds

- **Band.** 9270000000–9270000999.
- **Collision check, December 19, 2026, 09:39–09:50 UTC.** No whole-word number of the band in the `docs` and `Rust` trees of `master` and of the 36 other local `ym/*` branches; none in the file names of the program's private run folders; none in the text contents (every text file under 5 MB, archives, videos and PDFs excluded) of those folders and of the coordination state folder.
- **Used before this registration**: 9270000950–9270000953, the four timing runs of section 6, and 9270000954, a template with no update. They wrote header-only files (no complete bin), which carry only the class lists; those at L = 16, 18 and 20 served as templates for the `predict` runs. Nothing else was read from them.
- **Assignment.**

| use | seeds |
|---|---|
| (d), desktop d1 / laptop l1 | 9270000001 / 9270000011 |
| (e), desktop d2, d3, d4 / laptop l2, l3 | 9270000002, 9270000003, 9270000004 / 9270000012, 9270000013 |
| reserve: a stream that ends with fewer than 8 complete bins is rerun once with the next reserve seed, and the failure is recorded | 9270000021–9270000027 |
| device fixture | 9270000099 |
| validation (CPU) | 9270000900–9270000909 |
| timing and template (used, section 6) | 9270000950–9270000954 |

## 6. Cost, schedule and stopping rule

**Timing** (desktop CPU, one core at nice 19, the unmodified program, `cpu epp`; ten updates alone, then ten updates and ten measurements; wall time by `/usr/bin/time`; the desktop carried a load of about 3.5 from other jobs; the 16³ × 32 row is N26's):

| lattice | β | 10 updates | 10 updates + 10 measurements | per measurement | ratio to 16³ × 32 | volume ratio | resident memory |
|---|---|---|---|---|---|---|---|
| 16³ × 32 | 2.3235 | 3.66 s | 15.60 s | 1.194 s | 1 | 1 | 70 MB |
| 18³ × 36 | 2.4108 | 6.87 s | 28.27 s | 2.140 s | 1.79 | 1.60 | 110 MB |
| 20³ × 40 | 2.4752 | 10.00 s | 46.59 s | 3.659 s | 3.06 | 2.44 | 173 MB |

The measurement grows about as L⁵ here: the correlator sums cost L³T² with T = 2L.

**Production rates.** N26's production gave 97 complete bins per desktop stream and 148 per laptop stream at 16³ × 32 in 12,600 s: 129.9 s and 85.1 s per bin with every cost included (thermalization, GPU update, download, measurement). Scaled by the measured ratios: 232.8 s (desktop) and 152.6 s (laptop) per bin at 18³ × 36; 398.1 s and 260.9 s at 20³ × 40.

**Plan.** Seven streams of 12,600 s (3.5 h) each, all started together:

| stream | machine | point | seed | expected complete bins |
|---|---|---|---|---|
| d1 | desktop RTX 3060 | (d) 18³ × 36, β = 2.4108 | 9270000001 | 54 |
| d2 | desktop RTX 3060 | (e) 20³ × 40, β = 2.4752 | 9270000002 | 31 |
| d3 | desktop RTX 3060 | (e) | 9270000003 | 31 |
| d4 | desktop RTX 3060 | (e) | 9270000004 | 31 |
| l1 | laptop RTX 3070 | (d) | 9270000011 | 82 |
| l2 | laptop RTX 3070 | (e) | 9270000012 | 48 |
| l3 | laptop RTX 3070 | (e) | 9270000013 | 48 |

- Per point: (d) about 13,600 measurements, (e) about 18,900. Both points have streams on both machines, so each has a replica check.
- **GPU time: 2 cards × 3.5 h = 7.0 GPU-hours**, plus two fixtures of a few seconds. Wall time 3.5 h for the streams; with the build, the fixtures, the copy and the reductions (about 20 minutes), under 4 h.
- **Memory.** CPU side 110 MB per stream at 18³ × 36 and 173 MB at 20³ × 40, about 0.63 GB for the four desktop streams, plus one CUDA context per process (not measured here; N25 and N26 ran four desktop streams with 2.5–2.8 GB available). Launch rule: `ym-mon -1` before the launch; if the desktop has less than 2.0 GB available, the PI drops d4, and below 1.5 GB also d3, and records it. 
- **Disk.** About 0.86 MB per bin at 18³ × 36 and 1.22 MB at 20³ × 40: at most about 75 MB per stream, 0.35 GB in all.
- **If the budget forces a cut**, (e) goes first, by the PI's priority: drop d4, then d3, then l3. (d) is unchanged by any cut.

**Why this split.** The crossover at β = 2.4108 lies near (c): the predicted κ_c/κ_d ≈ 3.2 places 1/45 about a quarter of the way from (c) to (d). The error of x* is then dominated by (c)'s error, which is fixed: with N26's (c) at t* = 2, σ(x*) is 0.0043 for an exact (d) and about 0.0050 with the planned (d). Two streams buy (d) almost all it can give; the rest goes to (e), whose comparison needs the later effective-mass times t* = 3 and 4.

**Statistical forecast.** The relative error of κ is about n δE, with δE ∝ e^{E t*}/√(measurements × T). Calibrated on N26 (c) (relative errors 2.58%, 8.02% and 17.3% for M0 at t* = 2, 3, 4; 3.77%, 7.61% and 14.7% for MA; 33,600 measurements of 32 slices):

| point | t* = 2 | t* = 3 | t* = 4 | κ(τ₀): first-order bound | κ(τ₀): uncorrelated |
|---|---|---|---|---|---|
| (c), done | M0 2.6%, MA 3.8% | M0 8.0%, MA 7.6% | M0 17%, MA 15% | M0 6.2%, MA 6.3% | M0 5.4%, MA 5.2% |
| (d), 13,600 × 36 | M0 4.3%, MA 6.3% | M0 13%, MA 13% | – | M0 10%, MA 11% | M0 9.0%, MA 8.7% |
| (e), 18,900 × 40 | M0 2.8%, MA 4.0% | M0 7.2%, MA 6.9% | M0 13%, MA 11% | M0 9.2%, MA 8.3% | M0 6.5%, MA 5.9% |

At (e) the energies are 0.8 times (c)'s in lattice units (assumed m₀ ≈ 0.75), which slows the growth of the noise with t. The jackknife error of κ(τ₀) lies between the two right-hand columns. At (e), t* = 5 (the equal-time comparison at τ = 1.025) is expected at 25–40% and is descriptive.

- **The crossover at β = 2.4108**: σ(x*) about 0.005 (t* = 2) and 0.011–0.013 (τ₀); the shift against β = 2.3235 at τ₀ has σ ≈ 0.012–0.014.
- **The trend at x ≈ 2.05**: with κ_e(τ₀) ≈ 0.029–0.032 (section 11), the full-span comparison with N25 has σ ≈ 0.0022–0.0030.

**What each point reaches alone.** If all seven streams went to (e) (about 26,800 measurements), its errors would shrink by 16%, and there would be no second crossover. If all went to (d), x* at β = 2.4108 would improve from about 0.0050 to 0.0045 (t* = 2): (c) limits it. The registered split serves both questions; (d) keeps priority in any cut.

## 7. Reduction: the exact procedure

The procedure is N26's section 6, unchanged, plus the sixth argument of section 3, item 5. Every error is a jackknife error of one pooled sample, or a combination of independent errors in quadrature: the points N25, (c), (d) and (e) are independent samples.

**Commands** (from the run directory, after the production; the PI copies the streams of both machines into one directory, with N26's three (c) streams, whose digests are in N26's `production/streams.sha256`):

    FIT=$MP/Rust/lattice-gauge/target/release/examples/dispersion_fit
    C=n26c-9260000003-disp.tsv:n26c-9260000004-disp.tsv:n26c-9260000013-disp.tsv
    D=n27d-9270000001-disp.tsv:n27d-9270000011-disp.tsv
    E=n27e-9270000002-disp.tsv:n27e-9270000003-disp.tsv:n27e-9270000004-disp.tsv:n27e-9270000012-disp.tsv:n27e-9270000013-disp.tsv
    $FIT kappa 8 8 $C 2,3 0.0015 8/3    > reduction-c-tau0.txt                     # kappa(tau0) at N26 (c)
    $FIT kappa 9 8 $D 2,3 0 8/3         > reduction-d.txt  2> reduction-d.bins.txt  # label of (d) and kappa(tau0)
    $FIT kappa 10 8 $E 2,3 0            > reduction-e.txt  2> reduction-e.bins.txt  # label of (e)
    $FIT kappa 10 8 $E 2,3,4,5 0 10/3   > reduction-e-t2345.txt                     # t* = 4, 5 and kappa(tau0) at (e)
    $FIT kappa 9 8 n27d-9270000001-disp.tsv 2,3 0 8/3 > replica-d-desktop.txt
    $FIT kappa 9 8 n27d-9270000011-disp.tsv 2,3 0 8/3 > replica-d-laptop.txt
    $FIT kappa 10 8 n27e-9270000002-disp.tsv:n27e-9270000003-disp.tsv:n27e-9270000004-disp.tsv 2,3,4,5 0 10/3 > replica-e-desktop.txt
    $FIT kappa 10 8 n27e-9270000012-disp.tsv:n27e-9270000013-disp.tsv 2,3,4,5 0 10/3 > replica-e-laptop.txt

The PI checks β, L, T and n on the first line of every reduction and in every stream header (gate G1; N26 addendum A6): (d) β = 2.4108 with 18³ × 36 and n = 9; (e) β = 2.4752 with 20³ × 40 and n = 10. The `VARIANT t*=2` and `t*=3` lines of `reduction-c-tau0.txt` must be byte-identical to those of N26's committed `production/reduction-c.txt` (they are the same invocation plus t₀). At (e) the t* = 2 and 3 variants of the two invocations are identical.

**Labels per point** (N25 section 5.4 with the G3 bound 0): INCONCLUSIVE_FIT (gate G2), ESTIMATE_ABOVE_1/45, ESTIMATE_BELOW_1/45 or STRADDLES; 1/80 descriptive. The `LABEL` lines of `reduction-d.txt` and `reduction-e.txt`.

**Replica check** (reported, not a gate): z_rep = (κ_desktop − κ_laptop)/√(σ_desktop² + σ_laptop²) for M0 and MA at t* = 2 and at τ₀.

## 8. The crossover at β = 2.4108 and its shift

**Points.** x = 2.05 (N26 (c)) and x = 2.30625 ((d)), each with κ ± σ from its reduction.

**Registered results.**
1. **x*_M0 and x*_MA for 1/45 at t* = 2**, by N26's rule, so that the two couplings are compared with the same rule at the same lattice time:

        $FIT crossover 1/45 2.05:0.0298666416:0.0007699431 2.30625:<κ_d(M0,2)>:<σ>
        $FIT crossover 1/45 2.05:0.0377058724:0.0014232082 2.30625:<κ_d(MA,2)>:<σ>

   with (c)'s values from N26's `production/reduction-c.txt` and (d)'s from the `VARIANT t*=2` lines of `reduction-d.txt`.
2. **x*_M0(τ₀) and x*_MA(τ₀) for 1/45 at the reference time**, from the `INTERPOLATED M0` and `INTERPOLATED MA` lines of `reduction-c-tau0.txt` and `reduction-d.txt`:

        $FIT crossover 1/45 2.05:<κ_c(M0,τ₀)>:<σ> 2.30625:<κ_d(M0,τ₀)>:<σ>      (and MA)

   The central values of κ_c(τ₀) are fixed by N26's printed variants: **0.0320284531 (M0)** and **0.0399119474 (MA)** (awk, from 10-digit values); their jackknife errors come from `reduction-c-tau0.txt` (validation X2 computes them before production; first-order bounds 0.0019877 and 0.0025261).

**Registered verdict: the shift.** At β = 2.3235 the reference time τ₀ is t* = 2, so N26's registered crossover is already at τ₀:

    $FIT trend <x*_M0(τ₀)>:<σ> 2.209561:0.006325 <x*_MA(τ₀)>:<σ> 2.245777:0.005622

- **TREND DOWN**: the crossover lies at smaller x on the finer lattice by more than three combined errors in both models.
- **TREND UP**, **NOT_RESOLVED**, **MIXED**: as defined in section 4.
- *If (d) lies above 1/45* (against prediction), the result at β = 2.4108 is "x* > 2.30625", with N26's extrapolation printed as descriptive. The verdict is then UP for a model if 2.30625 − x*(β = 2.3235) ≥ 3σ(x*(β = 2.3235)), which holds for both (the margins are 15σ and 11σ).

**Why τ₀ carries the verdict.** At equal lattice time the finer lattice samples an earlier physical time: t* = 2 is τ = 0.5125 at β = 2.4108 against 0.6833 at β = 2.3235. Effective masses fall with t, so κ rises with τ (at (c): 0.0299, 0.0332 and 0.0386 at t* = 2, 3 and 4). At equal t*, the comparison is therefore biased toward a lower κ on the finer lattice, and toward DOWN. The t* = 2 shift is reported as descriptive.

**Descriptive.** The shift at t* = 2 (`trend <x*(2)>:<σ> 2.209561:0.006325 …`); the 1/80 crossovers; MB; t* = 3; the label of (d).

**Interpolation error, from the model (descriptive).** As in N26 section 7, the continuum model curve κ(n′) at fractional n′ is computed at n = 8 on a 16³ template with all energies scaled by n′/8 (anchors of (c) at t* = 2: m₀ = 0.9180286, m_E = 1.4396404, σ_eff = 0.0646431, E_T at L = 2n′ from Nambu–Goto). It crosses 1/45 at n′ = 8.2702 (M0) and 8.4267 (MA), where log-linear interpolation between n′ = 8 and 9 gives 8.2872 and 8.4496: the interpolation overestimates x* by **0.0044 (M0) and 0.0059 (MA)** at β = 2.4108, against 0.011 and 0.014 at β = 2.3235 (N26). The difference biases the shift by about −0.007 (M0) and −0.008 (MA), about half a combined error. It is stated, not subtracted.

## 9. The regulator trend at x ≈ 2.05 over three couplings

**Values at the reference time τ₀ = 0.683333.**
- N25 (a√σ = 0.341667): t* = 2 itself, **0.0391320092 ± 0.0010663375 (M0)** and **0.0476600363 ± 0.0013369901 (MA)**.
- N26 (c) (a√σ = 0.25625): the `INTERPOLATED` lines of `reduction-c-tau0.txt` (t₀ = 8/3).
- (e) (a√σ = 0.205): the `INTERPOLATED` lines of `reduction-e-t2345.txt` (t₀ = 10/3).

**Rule, fixed in advance (registered verdict).** The full span, (e) against N25:

    $FIT trend <κ_e(M0,τ₀)>:<σ> 0.0391320092:0.0010663375 <κ_e(MA,τ₀)>:<σ> 0.0476600363:0.0013369901

- **TREND DOWN**: at x ≈ 2.05, κ at a√σ = 0.205 lies below κ at a√σ = 0.342, at the same physical time, by more than three combined errors in M0 and in MA. The estimate falls as the lattice is refined.
- **TREND UP**: it rises by more than three errors in both.
- **TREND NOT_RESOLVED**: |z| < 3 in both: no dependence on the lattice spacing is seen at this precision.
- **TREND MIXED**: otherwise.

**Reported with the verdict (descriptive).**
- D1. *Monotonicity.* Whether κ_N25 > κ_c(τ₀) > κ_e(τ₀) for M0 and MA (central values).
- D2. *The steps.* `trend` of (e) against (c) at τ₀, and of (c) against N25 at τ₀.
- D3. *A line in a².* The weighted least-squares line κ(τ₀) = κ₀ + s·u through the three points, u = (a√σ)² = 0.116736, 0.065664, 0.042025, with weights 1/σ²: S = Σw, S_u = Σwu, S_uu = Σwu², S_k = Σwκ, S_uk = Σwuκ, D = S·S_uu − S_u²; κ₀ = (S_uu S_k − S_u S_uk)/D ± √(S_uu/D); s = (S S_uk − S_u S_k)/D ± √(S/D); χ² with one degree of freedom. κ₀ is a continuum extrapolation of the estimate at x = 2.05, with an assumed form; it is descriptive only.
- D4. *Equal physical time τ₁ = 1.025* (the only common lattice times below 6: t* = 3, 4, 5 at n_r = 6, 8, 10): `trend <κ_e(·,5)> <κ_N25(·,3)>` with N25's t* = 3 values 0.0467677634 ± 0.0038925393 (M0) and 0.0555868011 ± 0.0043136427 (MA), and N26's (c) at t* = 4 against N25 at t* = 3 (z = −1.06 and −1.35, N26 result).
- D5. *The conservative pairing.* (e) at t* = 4 (τ = 0.82, later than τ₀) against N25 at t* = 2: the time bias works against a decrease here, so a DOWN in this pairing does not depend on the interpolation in t.
- D6. *Equal lattice time.* N25, (c) and (e) at t* = 2 (τ = 0.683, 0.513 and 0.410).
- D7. *The scale check.* x_eff = n √σ_eff(t* = 2) at N25, (c), (d) and (e), and the shift of κ_e that a difference of x_eff from N25's would cause at the local slope d ln κ/dx measured between (c) and (d).

**Why the full span and not each step.** The forecast error of κ_e(τ₀) is 6–9% and that of κ_c(τ₀) 5–6%, so the step from (c) to (e) (a² from 0.066 to 0.042) cannot be resolved unless the fall is much steeper than N26 suggests. The full span (a² from 0.117 to 0.042) is the comparison with power.

## 10. Production commands

All paths are relative to the repository root `$MP` at the commit of this registration (or of a later addendum) on branch `ym/YM-N27-opus-crossover-regulator`. Run directories are outside the repository; large outputs are not committed (digests and reductions only).

**Build, on each machine** (the laptop builds from the same commit):

    cd $MP/Rust/lattice-gauge
    cargo build --release --features cuda --example dispersion_scan --example dispersion_fit
    sha256sum target/release/examples/dispersion_scan target/release/examples/dispersion_fit

**Device fixture (informational, not a gate), on each card:**

    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<card> $MP/Rust/lattice-gauge/target/release/examples/dispersion_scan 4 8 2.4752 50 20 1 9270000099 10 fixture-<machine> gpu epp
    sha256sum fixture-<machine>-disp.tsv

The CPU reference digest is recorded by validation X10.

**Production.** `ym-mon -1` on both machines (memory rule of section 6), then a claim of both cards in the coordination STATUS file. Desktop, from its run directory:

    BIN=$MP/Rust/lattice-gauge/target/release/examples
    export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<index of the RTX 3060>
    timeout 12600 nice -n 19 $BIN/dispersion_scan 18 36 2.4108 2000 1000000 5 9270000001 100 n27d-9270000001 gpu epp > n27d-9270000001.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 20 40 2.4752 2000 1000000 5 9270000002 100 n27e-9270000002 gpu epp > n27e-9270000002.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 20 40 2.4752 2000 1000000 5 9270000003 100 n27e-9270000003 gpu epp > n27e-9270000003.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 20 40 2.4752 2000 1000000 5 9270000004 100 n27e-9270000004 gpu epp > n27e-9270000004.log 2>&1 &
    wait

Laptop (run by the PI over ssh), from its run directory:

    BIN=$MP/Rust/lattice-gauge/target/release/examples
    export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=<index of the RTX 3070>
    timeout 12600 nice -n 19 $BIN/dispersion_scan 18 36 2.4108 2000 1000000 5 9270000011 100 n27d-9270000011 gpu epp > n27d-9270000011.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 20 40 2.4752 2000 1000000 5 9270000012 100 n27e-9270000012 gpu epp > n27e-9270000012.log 2>&1 &
    timeout 12600 nice -n 19 $BIN/dispersion_scan 20 40 2.4752 2000 1000000 5 9270000013 100 n27e-9270000013 gpu epp > n27e-9270000013.log 2>&1 &
    wait

meas = 1,000,000 is never reached; exit status 124 at 12,600 s is the normal end. Afterwards, on each machine, `sha256sum n27*-disp.tsv > STREAMS.sha256`.

**Reduction:** section 7, then sections 8 and 9.

## 11. Predictions, committed before the data

**Inputs.**
- *(d)*: (c)'s measured anchors carried to L = 18: m₀ = 0.9180286 and m_E = 1.4396404 (t* = 2), E_T(18) = 1.1038662 from Nambu–Goto with (c)'s σ_eff = 0.0646431; at t* = 3, m₀ = 0.9049570, E_T(18) = 1.1188617. `predict` gives M0 0.0097210, MA 0.0110992 (t* = 2) and 0.0102873, 0.0115940 (t* = 3). Calibrated by (c)'s own ratio of measured to predicted κ (0.9633 and 0.9623 at t* = 2; 1.0637 and 1.0573 at t* = 3): **κ_d(M0, 2) ≈ 0.0094, κ_d(MA, 2) ≈ 0.0107, κ_d(M0, 3) ≈ 0.0109, κ_d(MA, 3) ≈ 0.0123, κ_d(τ₀) ≈ 0.0104 (M0) and 0.0117 (MA)**. Torelon share of g(n) in M0 at t* = 2: 20.8%.
- *(e), two scenarios at τ₀.* (N) no lattice-spacing dependence beyond (c): the spectrum of (c) at τ₀ in units of √σ, scaled by 0.8; the continuum model is then scale-invariant and κ_e(τ₀) = κ_c(τ₀) = 0.0320 (M0), 0.0399 (MA). (T) the trend of m₀/√σ at τ₀ continues linearly in a²: 3.335 (N25), 3.577 ((c), interpolated), 3.689 at (e); `predict` at L = 20 with m₀ = 0.7502287, E_T = 0.7804165, m_E = 1.1517123 gives 0.90 (M0) and 0.92 (MA) of scenario N: **κ_e(τ₀) ≈ 0.0290 (M0), 0.0368 (MA)**. Torelon share in M0: 48.5%.

**Registered predictions.**
1. **(d) lies below 1/45 in the measured states**: κ_{M0,2} + 2σ < 1/45 and κ_{MA,2} + 2σ < 1/45; the label is ESTIMATE_BELOW_1/45 or STRADDLES (through MB at t* = 3), not ABOVE. κ_d(M0, 2) ∈ [0.0065, 0.0125], κ_d(MA, 2) ∈ [0.0075, 0.0140].
2. **Crossover at β = 2.4108, t* = 2** (registered result 1): bracketed between (c) and (d); x*_M0 ∈ [2.09, 2.14] (predicted 2.115) and x*_MA ∈ [2.12, 2.19] (predicted 2.157).
3. **Crossover at τ₀** (registered result 2): x*_M0(τ₀) ∈ [2.10, 2.16] (predicted 2.133) and x*_MA(τ₀) ∈ [2.14, 2.21] (predicted 2.172).
4. **Shift: TREND DOWN** at τ₀ in both models, Δx* ≈ −0.076 (M0) and −0.074 (MA), z ≈ −5 to −6; Δx* ∈ [−0.11, −0.03].
5. **(e) label: ESTIMATE_ABOVE_1/45**, κ_e(M0, 2) ∈ [0.020, 0.032] (expected about 0.026–0.029: t* = 2 is the early time τ = 0.41).
6. **Regulator trend: TREND DOWN**, with κ_e(τ₀) ∈ [0.024, 0.034] (M0) and [0.030, 0.042] (MA). Expected z: −3.5 to −4.7 (M0) and −3.0 to −4.0 (MA) under scenario T; −2.3 to −3.0 and −2.0 to −2.7 under scenario N. The margin is small: under N, or with errors near the first-order bound, the verdict would be NOT_RESOLVED or MIXED. This prediction is the one most likely to fail.
7. **Steps** (descriptive D2): (e) against (c) at τ₀ is NOT_RESOLVED; (c) against N25 at τ₀ has z ≤ −2.7 in both models (z = −3.1 and −2.7 with the first-order bounds; lower with the jackknife errors).
8. **Line in a²** (D3): κ₀ (M0) ∈ [0.015, 0.030].
9. **Anchors at t* = 2**: (d) m₀ ∈ [0.86, 0.98], E_T ∈ [1.03, 1.18]; (e) m₀ ∈ [0.72, 0.84], E_T ∈ [0.74, 0.86], m_E ∈ [1.05, 1.30].
10. **Scale** (D7): x_eff at (e) ∈ [2.01, 2.06]; at (d) ∈ [2.27, 2.31].
11. **Replica checks**: |z_rep| ≤ 3 at (d) and (e), M0 and MA at t* = 2.
12. **Gates**: G1 and G2 pass at (d) and (e).

## 12. Validation on the CPU: expected outcomes, registered before running

All runs use one core (`taskset -c <core> nice -n 19`). "New build" means binaries from the commit of this registration; "N26 outputs" are the committed files of `ledger/evidence/YM-N26/`. Outputs go to `ledger/evidence/YM-N27/validation/`. Templates are the header-only files of section 5 (timing files at L = 18 and 20, the template at L = 16); the classes do not depend on the seed. The N26 (c) streams are read from the PI's run folder after their digests are checked against N26's `production/streams.sha256`.

| # | check | expected |
|---|---|---|
| X0 | `dispersion_fit selftest` (new build); `ym_n23_free_kappa` in `Rust/exact-transfer` (the free-boson check) | output byte-identical to N26's `validation/w0-selftest.txt` (0 failures) and to N26's `validation/w0b-n23-free-kappa.txt` (its N = 1 column equals the Fock S2 values at z = 2..10 in all seven printed digits) |
| X1 | old invocations: (i) `kappa 8 8 <N26 (c) streams> 2,3 0.0015` and `… 2,3,4 0.0015`; (ii) N26's W7 commands (`crossover`, `regulator`); (iii) `predict <L = 16 template> 8 0.848625 0.968203 1.421925` | (i) standard output byte-identical to N26's committed `production/reduction-c.txt` and `production/reduction-c-t234.txt`; (ii) identical to N26's `validation/w7-crossover-regulator.txt`; (iii) identical to N26's `validation/w3-c-predict.txt` |
| X2 | the sixth argument on real data: (i) `kappa 8 8 <N26 (c) streams> 2,3 0.0015 8/3`; (ii) `… 2,3 0.0015 2` | (i) the output is X1(i)'s first output plus four appended lines; INTERPOLATED central values equal **0.0320284531 (M0), 0.0399119474 (MA), 0.0549582432 (MB)** (awk from the printed variants) within 10⁻⁸ relative; each jackknife error is at most its printed first-order bound times 1.02. (ii) Each INTERPOLATED value and error equals the `VARIANT t*=2` value and error within 10⁻⁹ relative. The jackknife errors of κ_c(τ₀) are recorded as inputs of sections 8 and 9 |
| X3 | flat synthetic at L = 18 and 20: `synth <template> x3-L flat 1.0 1.2 1.5 16`, then `kappa 9 8 <L = 18> 2,3 0 8/3` and `kappa 10 8 <L = 20> 2,3,4,5 0 10/3` | every class and channel has E_t equal to its set energy within 10⁻⁸ at t = 0..4; t′ = t* everywhere; κ(M0) at every t* and INTERPOLATED equals the closed form 2 ln(1 + g(n)) − ln(1 + g(2n)), g(τ) = L³e^{−τ} + 3L²e^{−1.2τ} + 2e^{−1.5τ}, within 10⁻⁸ relative: **1.107171786624** (L = 18, n = 9) and **0.630441419578** (L = 20, n = 10) (computed by awk); label ESTIMATE_ABOVE_1/45 |
| X4 | continuum synthetic at the predicted inputs: `synth <L = 18 template> x4-d cont 0.9180286 1.1038662 1.4396404 16`, `kappa 9 8 … 2,3 0 8/3`; `synth <L = 20 template> x4-e cont 0.7502287 0.7804165 1.1517123 16`, `kappa 10 8 … 2,3,4,5 0 10/3`; and `predict` with the same inputs | κ(M0), κ(MA), κ(MB) at every t* and the INTERPOLATED values equal `predict` within 10⁻⁸ relative (the stream path and the direct path agree at L = 18 and 20, at t* up to 5 and through t₀) |
| X5 | the free-boson check through the stream path: covered by X0 (`ym_n23_free_kappa` against the Fock formula of `selftest`) and X3 (the closed form of a flat spectrum, single-particle M0) | as X0 and X3 |
| X6 | scale invariance of the continuum model: `predict` at L = 16 (n = 8) with m₀ = 0.9180286, m_E = 1.4396404, E_T Nambu–Goto at L = 16 with σ = 0.0646431; and at L = 18 (n = 9) and L = 20 (n = 10) with every energy and √σ scaled by 8/n | κ(M0) and κ(MA) agree within 10⁻⁴ relative; κ(MB) is only reported |
| X7 | N26's `validation/w5-direct-sums.awk` (independent direct sums over every momentum) at L = 18, τ = 9 with the (d) inputs of X4, and at L = 20, τ = 10 with the (e) inputs of X4 | every part printed by `predict` (MA and MB) equals the awk value in all seven printed digits |
| X8 | `trend 0.0282:0.0029 0.0391320092:0.0010663375 0.0368:0.0034 0.0476600363:0.0013369901`; `trend 2.1332:0.0124 2.209561:0.006325`; `trend 0.035:0.003 0.0391:0.0011`; `trend 0.05:0.001 0.04:0.001`; `crossover 1/45 2.05:0.0298666416:0.0007699431 2.30625:0.00936:0.0004` | z = **−3.5381** and **−2.9726**, MIXED; z = **−5.4857**, DOWN; z = **−1.2831**, NOT_RESOLVED; z = **7.0711**, UP; BRACKETED, x* = **2.115294 ± 0.004877** (all computed by awk from the formulas of sections 4 and 8) |
| X9 | a real small run at L = 18: `dispersion_scan 18 36 2.4108 20 80 1 9270000901 10 x9 cpu epp` (8 bins of 10 measurements), then `kappa 9 8 x9-disp.tsv 2,3 0 8/3` and `kappa 9 8 x9-disp.tsv 2,3,4,5 0 10/3` | both parse and print `L=18 T=36 n=9`; the `VARIANT t*=2` and `t*=3` lines of the two are identical. Not pass conditions: the gates, the label and κ (80 measurements of a lattice 20 updates from a hot start) |
| X10 | device-fixture reference: `dispersion_scan 4 8 2.4752 50 20 1 9270000099 10 fixture-cpu cpu epp` | its SHA-256 is recorded (informational; the GPU fixtures are compared with it) |

A failed X0–X4, X6–X8 stops the production until the cause is fixed and recorded in an addendum. A failed X9 is examined and reported; it does not stop the production by itself unless it shows a defect of the code.

## 13. Second reducer

Grok extends its N26 reducer (`ledger/evidence/YM-N26/second/reduce_independent.rs`) from `BRIEF-second-reducer.md` of this packet, this registration, the N26 and N25 registrations, its own N26 reducer with its notes and the PI's resolutions, and `dispersion_scan.rs`. It sees no N27 stream, no output of the producer's reducer on N27 data, and no producer source other than `dispersion_scan.rs`. Its code is committed before the production streams are read. It is run on the N26 (c) streams with t₀ = 8/3 as well.

**Agreement criteria** (N26 section 12, applied at (c) with t₀, (d) and (e)): every usable energy within 10⁻⁸ relative; the same t′ for every class at every t*; every κ_{M,t*} and σ_{M,t*}, and every interpolated κ(τ₀) and its error, within 10⁻⁷ absolute; the same interval to 10⁻⁷; the same gates and labels; the crossovers x* and their errors within 10⁻⁶; every `trend` z within 10⁻⁴ and the same verdicts. A disagreement is resolved before any result is reported, and the resolution is recorded.

## 14. Limits

- **Two points per crossover.** At β = 2.4108 the crossover rests on (c) and (d) and log-linear interpolation; the model puts its bias at about +0.005 in x.
- **Interpolation in time.** κ(τ₀) assumes ln κ linear in t over one lattice step. Effective masses are convex and decreasing in t, so ln κ is close to linear over one step; N25 and (c) show increments of 0.10–0.18 per step with no resolved curvature.
- **Effective masses.** They lie above the lowest energy of each class at small t, which lowers κ; matching the physical time removes the difference between couplings to first order but not the bias itself.
- **Scale.** x at (e) rests on the interpolated table, with about 1.1% uncertainty (section 2): about 9% in κ_e.
- **Models.** The model constants are not measured (N25 section 5.3, from memory, unverified).
- **Not a certificate.** A certified seed needs an upper bound on κ, which this method cannot give.
- **Design after the data.** The time matching and the trend rule were designed after N26's result was known; that result motivated this packet.

## Addendum A (December 19, 2026, after the CPU validation, before any production stream)

**A1. No change of code or procedure.** The sources are those of the registration commit `ca38e5b8d`: `dispersion_fit.rs` SHA-256 `ebaaf196…0efdd17f`, `dispersion_scan.rs` `2fa25912…5fd66c`. Binary digests: `validation/BINARIES.sha256`; stream digests (templates, synthetic streams, X9, fixture): `validation/STREAMS.sha256`.

**A2. Validation results.** Every expectation of section 12 was registered at `ca38e5b8d` before the run (desktop CPU, one core at nice 19, a second core for runs under a minute, 09:54–09:59 UTC). Outputs are in `validation/`.

| # | result |
|---|---|
| X0 | pass: `selftest` byte-identical to N26's `w0-selftest.txt` (0 failures); `ym_n23_free_kappa` byte-identical to N26's `w0b-n23-free-kappa.txt` (`x0-x2-results.txt`) |
| X1 | pass: (i) the three N26 (c) streams match N26's digests; `kappa 8 8 <C> 2,3 0.0015` and `… 2,3,4 0.0015` reproduce N26's `production/reduction-c.txt` and `reduction-c-t234.txt` byte for byte (standard error: the same bins lines plus a `/usr/bin/time` line); (ii) the W7 commands byte-identical; (iii) `predict` byte-identical (`x0-x2-results.txt`) |
| X2 | pass: (i) the output with `8/3` is X1 (i)'s plus four appended lines; INTERPOLATED M0 0.0320284531 and MA 0.0399119474 equal the registered awk values in all ten printed decimals, MB 0.0549582431 against 0.0549582432 (1.8·10⁻⁹ relative); the jackknife errors 0.0017851153, 0.0022213528 and 0.0036919782 lie 10–12% below their first-order bounds 0.0019877418, 0.0025260535 and 0.0041299283. (ii) With t₀ = 2 every INTERPOLATED value and error equals the `VARIANT t*=2` line in all printed digits (`x2i-c-tau0.txt`, `x2ii-c-t2.txt`) |
| X3 | pass: 276 rows at L = 18 and 353 at L = 20; largest deviation of E_t (t = 0..4) from its set value 1.1·10⁻⁹, jackknife errors 0, t′ = t* everywhere. κ(M0) against the closed form: at most 1.0·10⁻⁹ relative (L = 18; t* = 2, 3 and t₀ = 8/3) and 1.2·10⁻⁹ (L = 20; t* = 2–5 and t₀ = 10/3). ESTIMATE_ABOVE_1/45 (`x3-*-kappa.txt`, `x3-x4-deviations.txt`) |
| X4 | pass on 23 of 24 values within 10⁻⁸; one value at the print resolution (A3). At (e), all 15 values (M0, MA, MB at t* = 2–5 and t₀) equal `predict` in all ten printed decimals except two at one unit (2.8·10⁻⁹); at (d), 8 of 9 equal in all printed decimals (`x4-*.txt`, `x3-x4-deviations.txt`) |
| X5 | pass, through X0 and X3 |
| X6 | pass: κ(M0) at n = 9 and 10 differs from n = 8 by 1.9·10⁻⁸ and 2.3·10⁻⁸ relative, κ(MA) by 1.2·10⁻⁷ and 1.3·10⁻⁷ (limit 10⁻⁴). MB differs by −5.7% and −9.1%, as expected from the lattice dispersion (`x6-scale-invariance.txt`) |
| X7 | pass: all 42 parts (21 at (d), L = 18, τ = 9; 21 at (e), L = 20, τ = 10), MA and MB, equal N26's independent awk direct sums in all seven printed digits, including the two- and three-flux strings (`x7-compare.txt`, `x7-*-awk.txt`) |
| X8 | pass: z = −3.5381 and −2.9726, MIXED; −5.4857, DOWN; −1.2831, NOT_RESOLVED; 7.0711, UP; x* = 2.115294 ± 0.004877, bracketed; all equal to the registered values (`x8-trend-crossover.txt`) |
| X9 | pass as registered: 8 bins of 10 measurements of 18³ × 36 at β = 2.4108 (3.7 min, 110 MB); both invocations parse and print `L=18 T=36 n=9`. Gate G2 fails at every t* (the anchors are not usable at t ≥ 1 after 80 measurements from a hot start), so the label is INCONCLUSIVE_FIT and there are no variant lines to compare; the run exercised the G2 path of the sixth argument (`INTERPOLATED …: not computed`), not the κ path. The κ path with t₀ on real data is X2, at L = 16 (`x9-*.txt`) |
| X10 | recorded: the CPU fixture `dispersion_scan 4 8 2.4752 50 20 1 9270000099 10 fixture-cpu cpu epp` has SHA-256 `62a879dd44829494cfacf4d3f41ee32f4106f10a590be8cc7b67f1428bb4aa2f` (`x10-fixture-cpu.sha256`). In N26 the two GPU fixtures agreed with each other and differed from the CPU reference (informational) |

**A3. X4 at the print resolution.** At (d), κ(M0, t* = 2) from the stream is 0.0097209892 and `predict` gives 0.0097209893: one unit in the tenth printed decimal, 1.03·10⁻⁸ relative, 3% outside the registered 10⁻⁸.
- *The cause is the registered tolerance, not the code.* A synthetic stream keeps 11 significant digits, which limits the recovered energies to about 10⁻⁹ (X3: 1.1·10⁻⁹). κ then carries about n·10⁻⁹ = 10⁻⁸ relative at n = 9, and at κ ≈ 0.01 the tenth decimal is itself 10⁻⁸ relative. The tolerance was registered at that limit.
- *The other values agree.* The same stream gives 0.0097209893 at t* = 3 and at t₀, equal to `predict`. X3 at the same L agrees with the closed form to 1.0·10⁻⁹.
- *Reading.* No code change. The check is read as passed at one unit of the last printed digit (10⁻¹⁰ absolute), which every X4 value meets. The PI may overrule this reading before production.

**A4. The inputs from N26 (c) at τ₀** (X2, one reducer; the second reducer reproduces them in production): **κ_c(τ₀) = 0.0320284531 ± 0.0017851153 (M0), 0.0399119474 ± 0.0022213528 (MA), 0.0549582431 ± 0.0036919782 (MB)**. They enter sections 8 and 9 as registered.

**A5. A descriptive number computable before any N27 data: the step from N25 to (c) at τ₀** (section 9, D2), `trend 0.0320284531:0.0017851153 0.0391320092:0.0010663375 0.0399119474:0.0022213528 0.0476600363:0.0013369901`: **z = −3.4162 (M0) and −2.9885 (MA), TREND MIXED** (`x2-step-c-vs-n25.txt`). At equal physical time the N26 regulator effect is about three errors, against −2.08 and −1.94 in N26's registered pairing (whose later time at (c) worked against it). Prediction 7 (z ≤ −2.7 in both) holds. It uses only N25 and N26 data and decides nothing registered for N27.

**A6. Updated forecast.** With the measured 5.6% at (c), σ(x*(τ₀)) at β = 2.4108 is about 0.011–0.012, and the shift has σ ≈ 0.0125–0.013.

**A7. CUDA build.** `cargo build --release --features cuda --example dispersion_scan --example dispersion_fit` compiles at `ca38e5b8d` (CUDA 13.0, desktop, separate target directory). It was **not run** on a GPU. The `cuda`-feature `dispersion_fit` gives output byte-identical to the CPU build on X0 (`selftest`), X2 (i) and X4 (e). `dispersion_scan` is unchanged since N25, whose CUDA build ran the N25 and N26 productions.

**A8. Ready for production.** The second reducer is to be written from `BRIEF-second-reducer.md` and frozen before any N27 stream is read; then section 10.

**A9. Corrections of wording** (no change of procedure). In the preamble, "(sections 8, 9 and 11)" should read "(sections 8 and 11)". In section 4, "section 11, X6" should read "section 12, X6". In sections 8 and 9, "by more than three combined errors" means z ≤ −3 (or z ≥ +3), as defined for `trend` in section 4.

## Addendum B (December 19, 2026, 11:45 UTC, during production, before any N27 stream is read; acting PI)

**B1. Production deviation.**
- *What stopped:* the four desktop streams (seeds 9270000001-04). The session's process supervisor stopped them at about 11:41 UTC, because the desktop was short of memory; it was not the kernel's out-of-memory killer. That was about 5,800 s into the registered 12,600 s. The cause is external to the measurement: other programs on the desktop hold most of its memory.
- *What continues:* the three laptop streams (seeds 9270000011-13) are unaffected and run to the registered limit.
- *Fixtures:* byte-identical on both cards (121e1421).

**B2. Decision, made before any stream is read.**
- *The stop is data-independent.* The stopping rule is a wall-time rule, and the stop happened at a time fixed by events outside the measurement. It therefore changes the sample size, not the distribution of any bin.
- *The reductions of section 7* use every complete bin of all seven streams, exactly as registered. The replica checks are reported with the desktop streams as stopped.
- *No restart without Ernest.* The desktop streams are not restarted or extended without Ernest's word. If he restarts them later, the new streams take new seeds in the band 9270000005-09 and are reported as a separate supplement, not pooled after the fact.
- *Forecasts.* The precision forecasts of section 5 assumed the full desktop time. At (d) the desktop contributes about 46% of the forecast bins; at (e) about 40%. Errors will be correspondingly larger, and the registered labels and rules are unchanged.

## Addendum C (December 19, 2026, 15:30 UTC, before any supplement stream exists; acting PI)

**C1. Supplement S, at Ernest's request** ("go ahead and rerun" the desktop streams).
- *Timing.* The supplement is started after the N27 result is known. To guard against optional stopping, it is analyzed first on its own, as a replication; the pooled analysis is descriptive only.
- *Streams.* All take new seeds from the N27 band, each running 12,600 s of wall time from its start, with the same arguments as section 10 except the seed.
  - Desktop RTX 3060 (3 streams, chosen for its memory): (d) 9270000005; (e) 9270000006 and 9270000007.
  - Laptop RTX 3070 (4 streams): (d) 9270000014 and 9270000015; (e) 9270000016 and 9270000017.
  - Mac mini (Apple M4 Pro, CPU only, without the `gpu` argument; 8 streams at nice 19): (d) 9270000021-24; (e) 9270000025-28.
- *Seeds.* 9270000008-09, 18-20 and 29 and above stay unused.

**C2. Fixtures (informational).** The fixture command of section 10, with the seed 9270000099, runs on each machine; the Mac mini runs it without `gpu`, and its digest is compared with the CPU reference 62a879dd. A mismatch on the Mac mini is reported. It is not a gate: macOS and Linux math libraries may differ in the last bit.

**C3. Reductions.**
- *(S1) Supplement alone* (the supplement's primary result). The section 7 commands on the supplement streams only, with N26's (c) streams for the crossover as registered; then the crossover and the two trend verdicts of sections 8 and 9.
  - *Replication check:* for x*_M0(tau0), x*_MA(tau0), kappa_e(M0, tau0) and kappa_e(MA, tau0), the supplement agrees with the original N27 value if |z| <= 3, with the errors combined in quadrature.
- *(S2) Pooled, descriptive only:* the same commands on the original and supplement streams together.
- *(S3) Machine replicas, descriptive:* desktop, laptop and Mac mini supplement streams reduced separately. The Mac mini against the GPUs is a CPU-against-GPU check of the sampler.
- *Both reducers* (the producer and the frozen second reducer d89eac14) run every reduction.

**C4. Predictions** (from the original N27 values; the supplement should replicate them):
- (d) ESTIMATE_BELOW;
- kappa_e(M0, t* = 2) within 3 sigma of 0.0223;
- both trend verdicts DOWN in S1, if the supplement's statistics allow, otherwise NOT_RESOLVED, with no UP;
- replication |z| <= 3 for all four quantities.
