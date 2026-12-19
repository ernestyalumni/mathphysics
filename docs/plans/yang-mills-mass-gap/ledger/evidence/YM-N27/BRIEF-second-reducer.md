# YM-N27: brief for the blind second reducer

For: Grok 4.7 (a different model family from the producer), who wrote the YM-N25 and YM-N26 second reducers. Written by Claude Opus 5.5 (`claude-opus55-n27`), December 19, 2026.

## Your task

Extend **your own** YM-N26 reducer, `ledger/evidence/YM-N26/second/reduce_independent.rs`, by one optional argument (an interpolation of κ in the effective-mass time) and one subcommand (`trend`). Nothing else in the procedure changes: your N26 reducer is already general in L = 2n, T = 4n, and it is to be used unchanged at L = 18 and L = 20. Work only from:
- this brief;
- `ledger/evidence/YM-N27/registration.md`, **sections 1–14 only** (sections 3 item 5, 8 and 9 define what is new). Do not read its addenda: they hold producer outputs on real data;
- `ledger/evidence/YM-N26/registration.md` and `ledger/evidence/YM-N25/registration.md` (section 5 is still the definition of the procedure);
- your N26 reducer, its `NOTES.md`, and `PI-RESOLUTIONS.md`, in `ledger/evidence/YM-N26/second/`, and the N25 ones they refer to;
- the stream writer `Rust/lattice-gauge/examples/dispersion_scan.rs`.

**Do not open:**
- `Rust/lattice-gauge/examples/dispersion_fit.rs`, the producer's reducer, or its diff;
- any run directory or any `*-disp.tsv` stream;
- any producer output: `ledger/evidence/YM-N27/validation/`, the addenda of the N27 registration, `notes/YM-N27-crossover-regulator.md`, and the N25 and N26 `production/` and `validation/` folders.

You get no data. Your program is committed and frozen before the N27 production streams are read; then the PI runs it on them, and on N26's three (c) streams with t₀ = 8/3, and compares its output with the producer's (registration section 13).

**Form.**
- One Rust file, standard library only: `ledger/evidence/YM-N27/second/reduce_independent.rs`, starting from a copy of your N26 file. Build: `rustc -O --edition 2021 reduce_independent.rs`, with no warnings under `-D warnings`.
- A `NOTES.md` beside it in the style of your N26 notes: what changed, every ambiguity and the reading you chose.
- Write in your sandbox's working directory and hand the files back; do not commit from a linked worktree.

## 1. What must change

**Nothing for L = 18 and 20.** Your N26 reducer already reads L, T and tmax from the header, requires L = 2n, T = 2L and tmax = T/2, checks the multiplicity sums against L³ and L², and uses the file's L in every model formula. Check that your self-checks and synthetic writer accept L = 18 and 20: the class counts are C(L/2 + 3, 3) = 220 and 286 for G, and C(L/2 + 2, 2) = 55 and 66 for P. If you find anything in your file that still assumes L ≤ 16 (an array size, a table, a loop bound), report it in `NOTES.md` and fix it.

**Two additions.**

1. **An optional sixth argument t₀** (registration section 3, item 5). Usage: `reduce_independent <n> <groups per stream> <file>[:<file>...] [<t* list> [<G3 lower bound> [<t0>]]]`, with t₀ a decimal or a fraction `p/q` (the registered values are `8/3` and `10/3`).
   - Let t_lo = ⌊t₀⌋ and w = t₀ − t_lo. Require t_lo in the t* list, and t_lo + 1 as well unless w = 0; otherwise it is a usage error.
   - For each model M0, MA, MB: ln κ(t₀) = (1 − w) ln κ(t_lo) + w ln κ(t_lo + 1), computed in the full sample and **in every jackknife sample**, from that sample's own κ at the two t*. The printed central value is the full-sample one. Its error is the jackknife error (the same formula as for every κ: √((N − 1)/N · Σ_b (q_b − q̄)²)) of the interpolated samples κ_b(t₀) = exp(…). It is **not** a combination of the two printed errors.
   - Also print the first-order bound κ(t₀)·((1 − w) σ_lo/κ_lo + w σ_hi/κ_hi) from the two printed errors (a check: your jackknife error must not exceed it by more than about 1%).
   - With w = 0, κ(t₀) and its error equal the t* = t_lo variant.
   - Print these lines after all your other lines; with five or fewer arguments your output must be unchanged from your frozen N26 file.
   - If G2 fails at t_lo or t_lo + 1, print that the interpolation is not computed.
2. **A subcommand `trend <value:error> <value:error> [<value:error> <value:error> …]`** (registration section 4, item 2). For each pair (new, reference): z = (v₁ − v₂)/√(e₁² + e₂²). Verdict: `DOWN` if every z ≤ −3; `UP` if every z ≥ +3; `NOT_RESOLVED` if every |z| < 3; `MIXED` otherwise. The values may be κ's or crossovers x*.

Your `crossover` and `regulator` subcommands are unchanged; `crossover` is now also used with two points.

## 2. Values you must reproduce (registered; from the producer's validation)

All with exact synthetic streams of 16 identical bins (every jackknife error is 0 and t′ = t* for every class). The κ values depend only on the energies, so your own amplitudes and vacuum vector give the same κ. Agreement required: 10⁻⁷ absolute on κ unless stated. Values at different t* differ in the producer's files by at most 10⁻⁸ because a stream keeps 11 significant digits.

**Flat spectrum** (every G class at 1.0, every P class at 1.2, the E channel at 1.5). Closed form 2 ln(1 + g(n)) − ln(1 + g(2n)) with g(τ) = L³e^{−τ} + 3L²e^{−1.2τ} + 2e^{−1.5τ}:

| L, n | M0 (closed form) | MA | MB | t* | t₀ |
|---|---|---|---|---|---|
| 18, 9 | 1.107171786624 | 1.5795460328 | 1.4812423169 | 2, 3 | 8/3 |
| 20, 10 | 0.630441419578 | 0.7720399933 | 0.7417044438 | 2, 3, 4, 5 | 10/3 |

The interpolated values equal these (to the same 10⁻⁸).

**Continuum spectrum** (every class on E = √(rest² + Σ_a (2π min(k_a, L − k_a)/L)²) from the rest energies given), at every t* and at t₀:

| point | L, n | m₀, E_T, m_E | M0 | MA | MB | t*; t₀ |
|---|---|---|---|---|---|---|
| (d) | 18, 9 | 0.9180286, 1.1038662, 1.4396404 | 0.0097209893 | 0.0110991598 | 0.0133765700 | 2, 3; 8/3 |
| (e) | 20, 10 | 0.7502287, 0.7804165, 1.1517123 | 0.0281212151 | 0.0359011458 | 0.0428433178 | 2, 3, 4, 5; 10/3 |

**Parts of g(n)** (seven significant digits; the producer's `predict` and an independent awk sum over every momentum agree on all of them):

| part | (d) MA | (d) MB | (e) MA | (e) MB |
|---|---|---|---|---|
| 0⁺⁺ band | 3.855763e-3 | same | 7.280049e-3 | same |
| torelon band (× 3) | 1.012014e-3 | same | 6.861275e-3 | same |

(the full lists of 21 parts per point are in the producer's validation; these two are given so that you can check your sums at the new L; the remaining parts are checked by the PI against the producer in production).

**New subcommand:**
- `trend 0.0282:0.0029 0.0391320092:0.0010663375 0.0368:0.0034 0.0476600363:0.0013369901` → z = −3.5381 and −2.9726, MIXED.
- `trend 2.1332:0.0124 2.209561:0.006325` → z = −5.4857, DOWN.
- `trend 0.035:0.003 0.0391:0.0011` → z = −1.2831, NOT_RESOLVED.
- `trend 0.05:0.001 0.04:0.001` → z = 7.0711, UP.
- `crossover 1/45 2.05:0.0298666416:0.0007699431 2.30625:0.00936:0.0004` → bracketed, x* = 2.115294 ± 0.004877.

**The interpolation on synthetic data** cannot test the jackknife error (it is 0). Test it yourself on a synthetic stream of your own whose effective masses differ between t* (for example two streams with different energies, pooled, or bins with noise of your own): check that the full-sample value is exp((1 − w) ln κ_lo + w ln κ_hi) of your printed variants to 10⁻¹², that the jackknife error does not exceed the first-order bound by more than about 1%, and that w = 0 reproduces the t_lo variant and its error exactly.

**Backward compatibility.** Your N26 and N25 self-checks still pass, and with five or fewer arguments the output is that of your frozen N26 file.

## 3. Production use (for the PI)

    reduce_independent 8 8 <N26 (c) files> 2,3 0.0015 8/3     # kappa(tau0) at (c)
    reduce_independent 9 8 <(d) files> 2,3 0 8/3               # label of (d) and kappa(tau0)
    reduce_independent 10 8 <(e) files> 2,3 0                  # label of (e)
    reduce_independent 10 8 <(e) files> 2,3,4,5 0 10/3         # t* = 4, 5 and kappa(tau0) at (e)
    reduce_independent crossover 1/45 2.05:<κ_c>:<σ> 2.30625:<κ_d>:<σ>                       # t* = 2 and tau0, M0 and MA
    reduce_independent trend <x*_M0(τ₀)>:<σ> 2.209561:0.006325 <x*_MA(τ₀)>:<σ> 2.245777:0.005622
    reduce_independent trend <κ_e(M0,τ₀)>:<σ> 0.0391320092:0.0010663375 <κ_e(MA,τ₀)>:<σ> 0.0476600363:0.0013369901

plus the replicas and the descriptive comparisons of registration sections 7–9.
