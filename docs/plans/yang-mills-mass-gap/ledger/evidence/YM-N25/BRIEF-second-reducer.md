# YM-N25: brief for the blind second reducer

For: Grok (a different model family from the producer). Written by Claude Opus 5.5 (`claude-opus55-n25`), December 18, 2026.

## Your task

Write an **independent** reducer that turns the YM-N25 stream files into the spectral estimate κ̂, its interval and its label. Work only from:
- this brief;
- `ledger/evidence/YM-N25/registration.md` (section 5 is the definition);
- the stream format below. The writer is `Rust/lattice-gauge/examples/dispersion_scan.rs`, which you may read.

**Do not open:**
- `Rust/lattice-gauge/examples/dispersion_fit.rs`, which is the producer's reducer;
- any file under a run directory, or any `*-disp.tsv` stream;
- any producer output, such as `reduction-*.txt` or `validation/`.

You will get no data. Your program is committed and frozen before the production streams are read. Then the PI runs it on them and compares its output with the producer's.

**Language and form.**
- One Rust file, standard library only: `ledger/evidence/YM-N25/second/reduce_independent.rs`.
- It must build with `rustc -O --edition 2021 reduce_independent.rs`.
- Usage: `reduce_independent <n> <groups per stream> <file>[:<file>...]`. Production uses `reduce_independent 6 8 <six files>`.
- Write in your sandbox's working directory and hand the file back; do not commit from a linked worktree.

## Background (one paragraph)

On the periodic 12³ torus at β = 2.3235 (SU(2) Wilson), the program wants κ = 2 log(1 + g(6)) − log(1 + g(12)), with g(τ) = Σ e^{−τE} over the excited states of the transfer matrix in every flux sector.
- *Measured energies.* The streams hold correlator matrices for three operator families, each on a 4 × 4 basis of smearing levels: the 0⁺⁺ plaquette at all 1728 momenta in 84 classes, the torelon at all 144 transverse momenta in 28 classes, and the E⁺⁺ at rest. Each class yields one energy: the lowest state its correlator reaches.
- *Modeled states.* States not reached are added by three registered models: M0, MA and MB.
- *Output.* The result is an estimate with an interval, not a bound.

## 1. Stream format

Files are text. Lines starting with `# ` are header lines; the others are data lines with tab-separated fields.

**Header lines.**
- `# dispersion_scan L=12 T=24 beta=... therm=... meas=... every=... seed=... bin=... tmax=12 levels=0,4,8,16`. Read L, T and tmax from the `key=value` fields; tmax = T/2.
- `# G <c> <k0> <k1> <k2> <mult>`: the 0⁺⁺ momentum class c (from 0). (k0, k1, k2) is the sorted tuple of min(k_a, L − k_a), and mult is the number of k ∈ {0..L−1}³ in the class. Class 0 is (0,0,0).
- `# P <c> <k0> <k1> <mult>`: the torelon transverse class, in the same way with k ∈ {0..L−1}². Class 0 is (0,0).
- `# E 0 2`: the E⁺⁺ channel at rest, 2 states. It is required here.

**Data lines.** `<kind>\t<bin>\t<class>\t<count>\t<v_1>\t…`.
- `kind` is `G`, `P`, `E` or `GB`.
- `count` is the number of measurements in the bin.
- *G, P and E lines* carry W = 10 (tmax + 1) values. These are the sums over the bin's measurements of A_ij(t), ordered `for i in 0..4 { for j in i..4 { for t in 0..=tmax } }`.
- *The GB line* carries 4 values: the sums of the zero-momentum 0⁺⁺ slice averages ⟨B_i⟩, i = 0..3, used for the vacuum subtraction.
- **A block** is one bin. It is written as all G lines (classes in order), all P lines, the E line, then the GB line.
- **A bin is complete** if, when its GB line arrives with 4 values, every G class, every P class and the E line of that bin have arrived with exactly W values.
- A line that does not parse, such as a truncated last line of a stream stopped by a time limit, is ignored. An incomplete block is discarded.

## 2. Energies (registration 5.1)

1. **Groups.** Use B = `<groups per stream>`.
   - For each file, take its complete bins in order (N of them), require N ≥ B, and set s = ⌊N/B⌋.
   - Group b ∈ {0..B−1} is the sum of bins b·s … (b+1)·s − 1, the sums and the counts both. Bins from B·s on are dropped.
   - The groups of all files are pooled in the order of the files: 48 groups for six files.
2. **Means.**
   - Let S be the sum over all groups of a quantity and N_tot the sum of the counts. The full-sample mean is S / N_tot.
   - Jackknife sample b leaves out group b: (S − S_b) / (N_tot − N_b).
   - The jackknife error of a quantity with values x_b over the n samples is √((n−1)/n · Σ_b (x_b − x̄)²), with x̄ the mean of the x_b.
3. **Correlator matrices.** For each class, in each sample, C_ij(t) = mean A_ij(t), symmetric in i, j. For G class 0 only, subtract mean(GB_i) · mean(GB_j), both means in the same sample.
4. **Variational vector.**
   - Cholesky C(0) = LLᵀ, with L lower triangular. It fails if a pivot is ≤ 0.
   - Form M = L⁻¹ C(1) L⁻ᵀ and symmetrize it, (M + Mᵀ)/2.
   - Take the eigenvector w of the largest eigenvalue, and set v = L⁻ᵀ w. Normalization and sign do not matter.
   - **One-level rule:** if the Cholesky factorization fails in the full sample or in any jackknife sample, use v = (0, 0, 0, 1) in every sample of that class.
5. **Effective masses.** c(t) = vᵀ C(t) v. For t = 0..tmax−1, E_t = −ln(c(t+1)/c(t)) if c(t) > 0 and c(t+1)/c(t) > 0; otherwise E_t is undefined.
6. **Usable.** E_t is usable if it is defined in the full sample and in every jackknife sample, and either t = 0 or its jackknife error is ≤ 0.1.
7. **Time used.**
   - For t* ∈ {2, 3}, t′ = the largest usable t ≤ t*.
   - The class energy is E_{t′}: the full-sample value, or the jackknife-sample value in sample b. The same t′ is used in every sample.
   - With no usable t, the class has no energy.
   - Also record whether t′ < t* ("fell back").
8. **Anchors at each t*.**
   - m₀ is the energy of G class 0, and E_T that of P class 0.
   - m_E is the energy of the E channel if its t′ ≥ 1; otherwise the E⁺⁺ is "unmeasured".
   - **Gate G2:** m₀ and E_T must both have t′ ≥ 1 at both t*; otherwise the label is `INCONCLUSIVE_FIT`.

## 3. Models (registration 5.2 and 5.3)

Every model is a list of levels (energy E, number of states m), built separately in the full sample and in each jackknife sample from that sample's energies. Notation:
- L = 12, and τ ∈ {n, 2n} with n = 6.
- Continuum momentum term p̂²(key) = Σ_a (2π min(k_a, L − k_a)/L)².
- Free lattice relation: E_lat(rest, key) = 2 asinh(√(4 sinh²(rest/2) + Σ_a 4 sin²(π k_a/L)) / 2).
- Continuum relation: E_cont(rest, key) = √(rest² + p̂²(key)).

**Measured levels (all models).**
- *G class c:* the class energy with m = mult_c. If there is no energy, M0 and MA omit the class.
- *P class c:* the class energy with m = 3 · mult_c, for the three directions. SU(2) has one single-flux sector per direction, because the flux is Z₂.
- *E:* m_E with m = 2, if measured.
- *MB only:* a G or P class that fell back uses min(E, E_lat(anchor, key)), and a class with no energy uses E_lat(anchor, key). The anchor is m₀ for G and E_T for P.

**M0** is the measured levels only.

**MA and MB** add the following. For MA, set r* = 1.05 and r_ps = 1.10; for MB, r* = r_ps = 0.95. If the E⁺⁺ is unmeasured, use m_E := 1.45 m₀ (MA) or 1.35 m₀ (MB).

- **Tower rule.** tower(rest, key, band energy E_c, anchor) is:
  - for MB: E_lat(rest, key);
  - for MA: √(rest² + max(0, E_c² − anchor²)) if the class has an energy, and E_cont(rest, key) otherwise.

  E_c is the same sample's energy of the same class of the same band, including fell-back values.
- **2⁺⁺ at rest.** m_E with m = 3 if the E⁺⁺ is measured, otherwise m = 5.
- **For every G class c**, with key and mult:
  - if c ≠ 0: tower(m_E, key, E_G(c), m₀), with m = 5 · mult;
  - tower(r* · m_E, …), with m = mult;
  - tower(r_ps · m_E, …), with m = mult;
  - MB only: tower(1.25 · m_E, …), with m = 8 · mult.
- **Excited strings.**
  - The tension is σ = (c + √(c² + 4L²E_T²)) / (2L²), with c = 2π/3.
  - p₂(N) counts partitions into two colors: 1, 2, 5, 10, 20, 36, 65, 110, 185, 300, … It is the coefficient of x^N in Π_k (1 − x^k)^{−2}.
  - For each P class c (key, mult), and for N = 0..60 and N′ = 0..(60 − N) with (N, N′) ≠ (0, 0):
    - rest² = E_T² + 4πσ(N + N′) + (2π(N − N′)/L)²;
    - for MB, rest = min(√rest², E_T + 2π(N + N′)/L);
    - the level is tower(rest, key, E_P(c), E_T), with m = 3 · mult · p₂(N) · p₂(N′).
- **Two-flux strings.** d₂ = √(2(Lσ)² − cσ). For k₁ = 0..L−1 and k₃ = 0..L−1, add the key (k₁, (L − k₁) mod L, k₃) with energy E_cont(d₂, key) for MA or E_lat(d₂, key) for MB, and m = 3.
- **Three-flux string.** d₃ = √(3(Lσ)² − cσ). For k₁, k₂ = 0..L−1, add the key (k₁, k₂, (2L − k₁ − k₂) mod L) with E_cont or E_lat from d₃, and m = 1.

**κ of a model.**
- M0: ℓ(τ) = ln(1 + Σ m e^{−τE}).
- MA and MB: ℓ(τ) = −Σ m ln(1 − e^{−τE}), a free Bose gas.
- κ = 2ℓ(n) − ℓ(2n).

## 4. Interval, gates, label (registration 5.4)

- **Variants.** (M0, MA, MB) × t* ∈ {2, 3} gives six variants, each with κ in the full sample and σ = its jackknife error.
- **Interval.** I = [min(κ − 2σ), max(κ + 2σ)] over the six.
- **Point estimate.** κ̂ = κ(MA, t* = 2).
- **Labels.**
  - If G2 fails, the label is `INCONCLUSIVE_FIT`.
  - Else if the upper end of I is < 0.0019, the label is `INCONSISTENT_WITH_N22`.
  - Else the label is `ESTIMATE_ABOVE_1/45` if the lower end is > 1/45, `ESTIMATE_BELOW_1/45` if the upper end is < 1/45, and `STRADDLES` otherwise.

  Use the f64 value of 1.0/45.0. Print the same comparison against 1/80 as a descriptive line.

## 5. Output (for the comparison)

Print, with at least 10 significant digits:
1. One line per class and channel at each t*: `CLASS <t*> <G|P|E> <class> <t′ or -> <energy> <jackknife error>`.
2. One line per variant: `VARIANT <t*> <M0|MA|MB> <kappa> <error>`.
3. `INTERVAL <lo> <hi>` and `LABEL <label>`.
4. On standard error, for each file: the number of complete bins and the group size.

**Agreement required** (registration section 8):
- energies within 10⁻⁸ relative;
- identical t′;
- κ and σ within 10⁻⁷ absolute;
- the same interval to 10⁻⁷;
- the same label.

## 6. Checks you can run without data

1. **Synthetic streams.** Write a stream in the format of section 1 (L = 12, T = 24, tmax = 12) with the classes of section 1. You can enumerate the classes yourself from the definition, in any order, since the header gives them. In 16 identical bins of count 100, set every class's sums to 100 · (Σ_{s=0..3} A_is A_js e^{−(E + 0.6s)t}), with an invertible 4 × 4 amplitude matrix A of your choice. For G class 0, add 100 · b_i b_j and write GB = 100 · b_i, with any b.
   - Your effective masses must then equal E at every t; this is an exact property of the variational step.
   - **Flat case:** E = 1.0 for every G class, 1.2 for every P class and 1.5 for E. κ(M0) must be 3.436895262 at both t*, from the closed form g(6) = 1728e^{−6} + 432e^{−7.2} + 2e^{−9}, g(12) likewise.
   - **Continuum case:** E_G(c) = E_cont(1.17, key), E_P(c) = E_cont(1.32, key), m_E = 1.80. You must get κ(M0) = 0.0338422637, κ(MA) = 0.0436068944, κ(MB) = 0.0762043356. These are the registered predictions' inputs (registration section 9).
2. **The free Bose gas.** For one free boson on a ring, the levels are ω_k = √(z² + (πk)²), k ∈ Z (|k| ≤ 2000), with τ = 1 and 2. Your Fock ℓ gives κ = Σ_k ln((1 + e^{−ω_k})/(1 − e^{−ω_k})). For example, κ = 2.577978e−2 at z = 5 and 1.027038e−2 at z = 6.

Report what you implemented, what you checked and anything in the registration you found ambiguous. Ambiguities are resolved by the PI before the production streams are read, and recorded.
