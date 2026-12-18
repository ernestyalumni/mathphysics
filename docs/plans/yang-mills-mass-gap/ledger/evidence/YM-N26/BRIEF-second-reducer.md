# YM-N26: brief for the blind second reducer

For: Grok 4.7 (a different model family from the producer), who wrote the YM-N25 second reducer. Written by Claude Opus 5.5 (`claude-opus55-n26`), December 18, 2026.

## Your task

Generalize **your own** YM-N25 reducer, `ledger/evidence/YM-N25/second/reduce_independent.rs`, from the 12³ × 24 torus to any torus L³ × T with L = 2n and T = 4n, and add the two new reduction steps of YM-N26 (the crossover and the regulator check). Work only from:
- this brief;
- `ledger/evidence/YM-N26/registration.md` (sections 2, 6, 7 and 8 are the definition of what changes);
- `ledger/evidence/YM-N25/registration.md` (section 5 is still the definition of the procedure, with L = 2n in place of 12);
- your N25 reducer and its `NOTES.md` and `PI-RESOLUTIONS.md` in `ledger/evidence/YM-N25/second/`;
- the stream writer `Rust/lattice-gauge/examples/dispersion_scan.rs`.

**Do not open:**
- `Rust/lattice-gauge/examples/dispersion_fit.rs`, the producer's reducer, or its diff;
- any run directory or any `*-disp.tsv` stream;
- any producer output: `ledger/evidence/YM-N26/validation/`, `ledger/evidence/YM-N25/production/`, `ledger/evidence/YM-N25/validation/`.

You get no data. Your program is committed and frozen before the N26 production streams are read; then the PI runs it on them and compares its output with the producer's (registration section 12).

**Form.**
- One Rust file, standard library only: `ledger/evidence/YM-N26/second/reduce_independent.rs`, starting from a copy of your N25 file. Build: `rustc -O --edition 2021 reduce_independent.rs`, with no warnings under `-D warnings`.
- A `NOTES.md` beside it in the style of your N25 notes: what changed, every ambiguity and the reading you chose.
- Write in your sandbox's working directory and hand the files back; do not commit from a linked worktree.

## 1. What to generalize

Your N25 notes, item 14, say that `L = 12` and `T = 24` are hard errors, and the self-checks assume 84 G classes, 28 P classes, 1728 and 144. Change exactly this:

1. **Geometry gate (G1).** Read L, T and tmax from the header as now. Require L = 2n (n from the command line), T = 2L and tmax = T/2; anything else is a hard error. Keep every other integrity check (contiguous classes, class 0 at zero momentum, the multiplicity sums equal to L³ and L², `# E 0 2`, at least B complete bins per file, the same schema across files).
2. **Every model formula** uses the file's L: the tension inversion (σL)² − (2π/3)σ = E_T², the Nambu–Goto levels with (2π(N − N′)/L)², the free string E_T + 2π(N + N′)/L, the two- and three-flux rest energies with σL, the flux keys (k₁, (L − k₁) mod L, k₃) and (k₁, k₂, (2L − k₁ − k₂) mod L) over k ∈ 0..L−1 (counts 3L² and L²), the continuum momenta 2π min(k, L − k)/L and the lattice terms 4 sin²(πk/L). Check that nothing else in your file still assumes 12.
3. **Effective-mass times.** An optional fourth argument, a comma-separated list of t* (each ≥ 1; default `2,3`; the first is primary). Every rule of N25 section 5.1 item 6 applies to each t* in the list; the interval is the union over the three models and all listed t*. G2 must pass at every listed t*.
4. **Gate G3.** An optional fifth argument, the lower bound (default 0.0019). If the upper end of the interval is below it, the label is INCONSISTENT_WITH_N22. The registered bounds are 0 at points (a) and (b) and 0.0015 at point (c).
5. **Usage**: `reduce_independent <n> <groups per stream> <file>[:<file>...] [<t* list> [<G3 lower bound>]]`. With three arguments it must reproduce your N25 behavior exactly.
6. **Your synthetic writer** (`synth`, `selfcheck`): give it L (and T = 2L) so that it can write streams at L = 14 and 16; the class lists must be those of `dispersion_scan.rs` (`classes(l, dims)`: sorted tuples of min(k_a, L − k_a); the numbers of classes are C(L/2 + 3, 3) for G and C(L/2 + 2, 2) for P: 84, 120, 165 and 28, 36, 45 at L = 12, 14, 16).
7. **Two new subcommands** (registration sections 7 and 8):
   - `crossover <line> <x:κ:σ> <x:κ:σ> …` with the line given as a decimal or as `p/q`. Find the first neighbors in increasing x with κ_i > line ≥ κ_{i+1}; with a = ln κ_i, b = ln κ_{i+1}, l = ln line, print x* = x_i + (x_{i+1} − x_i)(a − l)/(a − b) and σ(x*) = (x_{i+1} − x_i)/(a − b)² · √(((l − b)σ_i/κ_i)² + ((a − l)σ_{i+1}/κ_{i+1})²). If no point is at or below the line, print that x* exceeds the last x and the same formula through the last two points as a descriptive extrapolation (or "none" if κ does not decrease there). If the first point is already at or below, say so, with the extrapolation through the first two. If the line is crossed more than once, report the first downward crossing and the number of crossings.
   - `regulator <κ:σ> <κ:σ> [<κ:σ> <κ:σ> …]`: for each pair (new, reference) print z = (κ₁ − κ₂)/√(σ₁² + σ₂²), and `CONSISTENT` if every |z| ≤ 3, else `DIFFERS`.

Nothing else in the procedure changes. Keep your printing format (17 significant digits); the comparison is numeric.

## 2. Values you must reproduce (registered; from the producer's validation)

All with exact synthetic streams (16 identical bins, so every jackknife error is 0 and t′ = t* for every class). The κ values depend only on the energies, so your own amplitudes and vacuum vector give the same κ. Agreement required: 10⁻⁷ absolute on κ unless stated.

**Flat spectrum** (every G class at 1.0, every P class at 1.2, the E channel at 1.5), t* = 2 and 3 (the t* = 3 values differ from t* = 2 by at most 10⁻⁸ in the producer's file because the stream keeps 11 significant digits; compare at 10⁻⁷):

| L, n | M0 | MA | MB |
|---|---|---|---|
| 14, 7 | 2.5786239568 (closed form 2.578623958259) | 6.2233829294 | 5.3015387409 |
| 16, 8 | 1.7720915873 (closed form 1.772091588663) | 3.1683974882 | 2.8604159288 |

The closed form is 2 ln(1 + g(n)) − ln(1 + g(2n)) with g(τ) = L³e^{−τ} + 3L²e^{−1.2τ} + 2e^{−1.5τ}.

**Continuum spectrum** (every class on E = √(rest² + Σ_a (2π min(k_a, L − k_a)/L)²) from the rest energies given), at every t*:

| point | L, n | m₀, E_T, m_E | M0 | MA | MB | t* |
|---|---|---|---|---|---|---|
| (a) | 14, 7 | 1.131500, 1.534720, 1.895900 | 0.0112192426 | 0.0120916793 | 0.0153622956 | 2, 3 |
| (b) | 16, 8 | 1.131500, 1.774877, 1.895900 | 0.0039806551 | 0.0040945613 | 0.0045717894 | 2, 3 |
| (c) | 16, 8 | 0.848625, 0.968203, 1.421925 | 0.0402571902 | 0.0489057313 | 0.0613206310 | 2, 3, 4 |

**Parts of g(n)** at point (a) (L = 14, τ = 7) and (c) (L = 16, τ = 8), continuum inputs as above (seven significant digits; the producer's `predict` and an independent awk sum agree on all of them):

| part | (a) MA | (a) MB | (c) MA | (c) MB |
|---|---|---|---|---|
| 0⁺⁺ band | 5.137912e-3 | same | 1.308613e-2 | same |
| torelon band (× 3) | 4.843273e-4 | same | 7.226584e-3 | same |
| E⁺⁺ at rest (2) | 3.446495e-6 | same | 2.294862e-5 | same |
| 2⁺⁺ at rest (3) | 5.169742e-6 | same | 3.442293e-5 | same |
| 2⁺⁺ moving | 2.338324e-4 | 9.026154e-4 | 1.251856e-3 | 2.810423e-3 |
| 0⁺⁺\* | 2.670137e-5 | 2.988531e-4 | 1.583739e-4 | 8.878601e-4 |
| 0⁻⁺ | 1.466145e-5 | 2.988531e-4 | 9.552503e-5 | 8.878601e-4 |
| 8 heavier (MB only) | – | 1.174867e-4 | – | 5.126623e-4 |
| excited strings | 1.359091e-4 | 4.216474e-4 | 2.375074e-3 | 4.871285e-3 |
| two-flux strings | 3.846434e-6 | 1.069251e-5 | 1.975641e-4 | 3.117850e-4 |
| three-flux string | 3.304392e-8 | 1.436289e-7 | 4.384504e-6 | 8.351671e-6 |

**New subcommands:**
- `crossover 1/45 2.05:0.04:0.001 2.391667:0.012:0.0005 2.733333:0.004:0.0003` → bracketed between 2.05 and 2.391667, x* = 2.216804 ± 0.006820.
- `crossover 1/45 2.05:0.04:0.001 2.39:0.03:0.001` → no point below; extrapolation x* = 2.744682 ± 0.086191.
- `regulator 0.041:0.0023 0.0391:0.0011 0.050:0.0025 0.0477:0.0013` → z = 0.7452 and 0.8162, CONSISTENT.
- `regulator 0.030:0.002 0.0391:0.0011` → z = −3.9868, DIFFERS.

**Backward compatibility.** Your N25 `selfcheck` still passes, and `reduce_independent 6 8 <files>` gives the same output as your frozen N25 file on any 12³ × 24 stream (check this on your own synthetic streams).

## 3. Production use (for the PI)

    reduce_independent 7 8 <(a) files> 2,3 0         # point (a)
    reduce_independent 8 8 <(b) files> 2,3 0         # point (b)
    reduce_independent 8 8 <(c) files> 2,3 0.0015    # point (c), label
    reduce_independent 8 8 <(c) files> 2,3,4 0.0015  # point (c), t* = 4 variants
    reduce_independent crossover 1/45 2.05:<N25 κ>:<σ> 2.391667:<κ_a>:<σ> 2.733333:<κ_b>:<σ>
    reduce_independent regulator <κ_c(M0,3)>:<σ> 0.0391320092:0.0010663375 <κ_c(MA,3)>:<σ> 0.0476600363:0.0013369901

plus the replicas of registration section 6. The N25 values are those of the YM-N25 result, quoted in the N26 registration sections 7 and 8.
