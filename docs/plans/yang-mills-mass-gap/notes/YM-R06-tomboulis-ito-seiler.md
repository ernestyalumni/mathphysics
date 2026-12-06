# YM-R06 — Tomboulis 2007 and the Ito–Seiler objection

- Author: Claude Fable 5.2 subagent (session claude-fable52-digest)
- Date: 2026-12-05
- Sources: arXiv:0707.2179v1, arXiv:0711.4930v1, arXiv:0712.2620v1 (§3.1). The PDFs are kept outside the repository under `Data/Public/papers/yang-mills/`, as the packet prescribes.
- Packet: `tasks/YM-R06.md`, with one addition by the strategist of 2026-12-05 (the section "Relation to the flux part of the seed", §3.7 below).
- Status: unreviewed; needs review by a different model family (packet: T3).

Shorthand of this note (not of the papers): **T** = arXiv:0707.2179v1, **IS** = arXiv:0711.4930v1, **Reply** = arXiv:0712.2620v1; "T (5.15)" is equation (5.15) of T. `R = Z^(−)_Λ(β) / Z_Λ(β)` is the exact ratio of the twisted to the untwisted partition function on the original lattice Λ. `ρ_n(α) = Z^(−)_{Λ^(n)}({c̃_j(n,α)}) / Z_{Λ^(n)}({c̃_j(n,α)})` is the same ratio for the interpolating one-plaquette model on the n times decimated lattice Λ^(n).

## 1. Result

1. Read in full: T (Tomboulis, "Confinement for all values of the coupling in four-dimensional SU(2) gauge theory", 48 pages), IS (Ito and Seiler, "On the recent paper on quark confinement by Tomboulis", 10 pages) and the Reply (Tomboulis, "Reply to arXiv:0711.4930[hep-th] by Ito and Seiler", 6 pages); arXiv lists only version 1 of each on 2026-12-05. **source-claims**
2. Claimed chain: decimations of Migdal–Kadanoff type with ζ = b^(d−2), 0 < r ≤ 1 bound Z and Z⁺ = (Z + Z^(−))/2 from above, T (3.4), (4.12); a second rule bounds them from below, T (3.7), (4.13); an interpolation parameter α tuned at each step reproduces Z, and separately Z⁺, exactly on Λ^(n), T (3.35), (4.26); if one value of α serves both, then R = ρ_n(α∗) with coefficients below the decimation coefficients c^U_j(n), T (5.17), (3.42), which are said to flow to strong coupling for every β when d ≤ 4; hence T (5.23) and the area law T (6.12). **source-claims**
3. Objection: IS (3.2), the existence of t∗ with α(t∗) = α⁺(t∗), "is not proved"; T reduces it (T (5.14), Appendix C) to the inequality T (5.15) = IS (3.5), A ≥ A⁺, which IS find unproved at large β, so that the integrand of IS (3.8) (the derivative T (C.8)) is not shown to be bounded. **source-claims**
4. Reply: it concedes that T (5.15) has no proof at weak coupling ("not a priori clear whether it holds at large β"); it disputes that T (5.15) is used there (it is invoked only on Λ^(n), n ≥ n_0, at strong coupling) and rejects IS Remark 2.2(2) on the parameter r. None of the three papers writes out the strong-coupling proof of T (5.15). **source-claims**
5. Derived here from T (5.13): the equation T (5.14) for t is the equation `ρ_n(α^(n)(t)) = R`. The existence step is therefore equivalent to the statement that the exact ratio R lies in the range of the decimated family, which is the conclusion T (5.23) restricted to the admissible α; T (5.15) concerns the family on Λ^(n) only and carries no information on R; what Appendix C of T lacks is a bound that keeps the branch t(λ) of T (C.7) inside the domain of t up to λ = 1. **conjectured**
6. Exact preservation of the partition function by the block kernel of the program (§3.6): verdict "cannot supply it". **conjectured**
7. Seed, (a): T concerns only the single-plane twist ratio R (the class of r_k with one twisted plane), for SU(2) with the Wilson action at a fixed β, on periodic lattices whose sides are multiples of b^n with n ≥ n_0(β); the area law is asserted as the lattice grows at fixed β. **source-claims**
8. Seed, (b) and (c): a complete version would give the finite-lattice inequality T (5.23) and an area law at fixed coupling, and not a bound 1 − r_k ≤ ε on a box of fixed physical size uniformly in the lattice spacing; the step attacked by IS is needed for every nontrivial lower bound on R in T and, by item 5, is that bound. Three GAPs are recorded in §3.7. **conjectured**

## 2. Labels

| # | Statement | Label | Basis |
|---|---|---|---|
| 1 | Papers, versions, page counts | source-claims | arXiv abstract pages and PDFs, §3.1, §3.9 |
| 2 | The claimed chain of T | source-claims | T, read in full; §3.3 |
| 3 | The objection of IS | source-claims | IS pp. 6–9; §3.4 |
| 4 | Concessions and disputes of the Reply | source-claims | Reply pp. 1, 4–6; §3.4 |
| 5 | T (5.14) is the equation ρ_n(α^(n)(t)) = R; consequences | conjectured | derived in §3.5 from T (5.13), (C.6); not reviewed |
| 6 | Verdict of §3.6 | conjectured | argument of §3.6; not reviewed |
| 7 | Which ratio T concerns, on which lattices, in which limit | source-claims | T (4.1), (5.17), (5.23), (6.1)–(6.2), (6.12)–(6.14); §3.7(a) |
| 8 | No uniform bound at fixed physical size; the attacked step is needed | conjectured | §3.7(b), (c); two estimates derived here from T (6.24), (2.36), (6.14) |

Nothing in this note is **verified** or **kernel-checked**. Statements 2–4 and 7 report what the papers say and do not assert that it is true.

## 3. Evidence

### 3.1 Papers and versions read

| Short name | arXiv | Version read | Date | Pages | Author(s) and title, as on the abstract page |
|---|---|---|---|---|---|
| T | 0707.2179 [hep-th] | v1 (only version listed) | 15 Jul 2007 | 48 | E. T. Tomboulis, "Confinement for all values of the coupling in four-dimensional SU(2) gauge theory" |
| IS | 0711.4930 [hep-th] | v1 (only version listed) | 30 Nov 2007 | 10 | K. R. Ito, E. Seiler, "On the recent paper on quark confinement by Tomboulis" |
| Reply | 0712.2620 [hep-th] | v1 (only version listed) | 17 Dec 2007 | 6 | E. T. Tomboulis, "Reply to arXiv:0711.4930[hep-th] by Ito and Seiler" |

The identifier of the Reply was a candidate from memory in the packet; it was confirmed on its abstract page (title, author, date). All three were read page by page from the rendered PDF pages; text copies made with `pdftotext -layout` were used to locate passages and to copy quotations.

### 3.2 Conventions

- Equation and page numbers are the printed ones of the versions in §3.1; printed page numbers equal PDF page numbers in all three.
- Formulas below are transcriptions from the PDF pages, written in plain text; they are not verbatim source. Text in quotation marks is verbatim.
- T numbers its propositions II.1, II.2, III.1–III.3, IV.1–IV.5, V.1, V.2 (roman numeral = section).
- Misprints noticed, for the benefit of reviewers: the Reply lists IS in its reference [3] under the number arXiv:0707.2179, which is T's own number; the Reply (p. 5) quotes IS as writing "p. 28" where IS (p. 7) writes "page 27"; the passage is at the top of p. 27 of T. IS write T (5.15) with a strict inequality, IS (3.5).
- IS present a simplified version: r = 1, `c̃_j(α) = α c_j(1)`, `h(α,t) = exp[−t(1−α)/α]`, IS (2.6a–c), and a single decimation step (their Claim 2.1, p. 5).

### 3.3 The claimed argument of T

**Setting (T §2, pp. 4–5).** Periodic hypercubic lattice Λ ⊂ Z^d with side L_μ in direction μ, in units of the spacing a; gauge group SU(2); plaquette action `A_p(U_p, β) = (β/2) Re χ_{1/2}(U_p)`, `β = 4/g²`, T (2.1). Character expansion `exp A_p(U, β) = Σ_j d_j F_j(β) χ_j(U)`, T (2.2), with `F_j(β) = (2/β) I_{d_j}(β)`, `d_j = 2j + 1`, T (2.4); normalized coefficients `c_j = F_j / F_0`, T (2.5); `exp A_p = F_0 f_p`, `f_p(U, β) = 1 + Σ_{j≠0} d_j c_j(β) χ_j(U)`, T (2.6). Normalized partition function `Z_Λ(β) = ∫ dU_Λ Π_p f_p(U_p, β)`, T (2.7). `1 ≥ c_j(β) ≥ 0`, T (2.8), which gives reflection positivity in planes with and without sites. On the lattice Λ^(n) of spacing b^n a (integer b ≥ 2) the same form with coefficients c_j(n) is `Z_{Λ^(n)}({c_j(n)})`, T (2.9); `g_p = f_p − 1`, T (2.10); norm `‖g(n)‖ = Σ_{j≠0} d_j² c_j(n)`, T (2.11).

**The decimation maps (T §2.1, pp. 6–8).** The lattice is divided into cells of side ba. Elementary step in direction κ: in each 3-cell of length ba along κ, the b − 1 interior plaquettes perpendicular to κ are removed, `A_p → 0`, T (2.15), and the plaquette on the cell boundary that receives them is renormalized, `A_p → ζ_0 A_p`, T (2.16). After all directions and all plaquette orientations, each 2-face of side ba is tiled by b² plaquettes whose action carries the total factor `ζ = ζ_0^(d−2)`, T (2.17). The bonds interior to each 2-face are integrated out exactly, and the result is renormalized by a second parameter r. The rule for one step Λ^(n−1) → Λ^(n):

```text
f_p(U, n−1) → F_0(n) f_p(U, n) = F_0(n) [1 + Σ_{j≠0} d_j c_j(n) χ_j(U)]      T (2.18)
c_j(n) = ĉ_j(n)^(b² r)                                                        T (2.19)
F_0(n) = F̂_0(n)^(b²)                                                          T (2.20)
ĉ_j(n) = F̂_j(n) / F̂_0(n) ≤ 1  (j ≠ 0)                                        T (2.21)
F̂_j(n) = ∫ dU [f(U, n−1)]^ζ (1/d_j) χ_j(U)                                    T (2.22)
```

Parameters of the map: the scale factor b, the exponent ζ (equivalently ζ_0), and r. After n steps the decimated partition function is `Z_Λ(β, n) = Π_{m=1}^{n} F_0(m)^(|Λ|/b^(md)) · Z_{Λ^(n)}({c_j(n)})`, T (2.27), which "is, of course, not equal to the original partition function" (p. 8). Integer ζ keeps `F_0(n) ≥ 1`, `1 ≥ c_j(n) ≥ 0`, T (2.28). The Migdal–Kadanoff (MK) choice is ζ_0 = b, ζ = b^(d−2), r = 1, T (2.30). Three maps are used:

| Map | Parameters | Output | Role |
|---|---|---|---|
| Upper | ζ = b^(d−2), 0 < r ≤ 1 | c^U_j(n, r) = c^U_j(n, 1)^r, F^U_0(n); T (3.1)–(3.3) | upper bound III.1 |
| Lower | none | c^L_j(n) = c_j(n−1)^6, F^L_0(n) = 1; T (3.5)–(3.6). Admissible weaker choices: c_j(n−1)^6 c^U_j(n, r), T (3.8), or 0, T (3.9). Stronger choice c_j(n−1)^(b²) (ζ = 1, r = 1), T (3.10), stated without proof | lower bound III.2 |
| Interpolating | α ∈ [0, 1], t ∈ [t_a, t_b], r | c̃_j(m, α, r), F̃_0(m, h, α, t); T (3.12), (3.16) | exact representation |

**Interpolation parameters (T §3.2, pp. 12–15).**

```text
c̃_j(m, α, r) = (1 − w(α)) c^L_j(m) + w(α) c^U_j(m, r),  w(0) = 0, w(1) = 1, w′ > 0     T (3.12)–(3.13)
F̃_0(m, h, α, t) = F^U_0(m)^(h_t(α)),  h_t(0) = 0, h_t(1) = 1                          T (3.16)–(3.17)
Z̃_{Λ^(m)}(β, h, α, t, r) = F̃_0(m, h, α, t)^(|Λ^(m)|) · Z_{Λ^(m)}({c̃_j(m, α, r)})      T (3.19)
```

- α interpolates between the lower-bound and the upper-bound model; example w(α) = (e^α − 1)/(e − 1), T (3.14).
- t labels a family h_t of interpolations of the bulk factor, increasing in α and, by assumption (p. 14), decreasing in t; examples in T (3.18), among them `h(α, t) = exp(−σ(t)(1−α)/α)`.
- r is kept in the range `1 ≥ r ≥ 1 − ε`, T (3.31), and finally set to 1 − ε (p. 15).
- A fourth parameter, λ ∈ [0, 1], appears only in the continuation argument of Appendix C, T (C.6); a fifth, ξ ∈ [0, 1], only in the proof of III.1, T (A.14).

**Inequalities claimed.**

| Name | Statement | Equation | Proof in T | Uses |
|---|---|---|---|---|
| II.1 | Z_{Λ^(n)}({c_j(n)}) is increasing in each c_j(n) ≥ 0, and is at least [1 + Σ d_j² c_j(n)^6] to the power of the volume; hence Z > 1 | (2.12), (2.13), (2.14) | App. A §1, (A.1)–(A.5) | reflection positivity, periodic boundary conditions, sides 2^(m_μ) |
| — | norm recursion for integer ζ ≥ 1, r = 1: ‖g(n+1)‖ ≤ [ζ‖g(n)‖]^(b²) [1 + ‖g(n)‖]^((ζ−1)b²) | (2.31) | App. D, (D.1)–(D.7) | SU(2) Clebsch–Gordan rule (2.29) |
| II.2 | if ‖g(n)‖ ≤ exp(−C_n) with C_n > b²k/(b²−1), k = ln ζ + (ζ − 1), then ‖g(n+m)‖ → 0 | (2.32)–(2.36) | from (2.31) | — |
| III.1 | Z_{Λ^(n−1)}({c_j(n−1)}) ≤ F^U_0(n)^(volume of Λ^(n)) · Z_{Λ^(n)}({c^U_j(n, r)}); right side decreasing in r | (3.4) | App. A §4, (A.14)–(A.19) | translation invariance along the direction of the move, ζ_0 = b (A.16), convexity (A.18) |
| III.2 | Z_{Λ^(n)}({c^L_j(n)}) ≤ Z_{Λ^(n−1)}({c_j(n−1)}) | (3.7) | App. A §3, (A.11)–(A.12) | II.1(ii) |
| III.3 | ln Z_{Λ^(m)}({c̃_j(m, α, r)}) and ln Z̃ are increasing in α | (3.21) | from II.1 and (3.15) | — |
| — | Z̃(α = 0) ≤ Z_{Λ^(m−1)} ≤ Z̃(α = 1) | (3.22) | III.1, III.2 | — |
| — | δ′ < α^(m)_{Λ,h}(t, r) < 1 − δ with δ, δ′ independent of the volume; ∂α/∂t ≥ η_1 > 0, −dh/dt ≥ η_2 > 0 | (3.30), (3.32) | App. B, (B.14)–(B.23) | r in the range (3.31) |
| — | c^L_j(n) < c̃_j(n, α^(n)_{Λ,h}(t)) < c^U_j(n) | (3.42) | from (3.15) | — |
| IV.1 | Z^(−) ≤ Z for c_j ≥ 0 | (4.5) | App. A §5, (A.23)–(A.25) | reflection positivity |
| IV.2–IV.5 | the analogs of II.1, III.1, III.2, III.3 for Z⁺ = (Z + Z^(−))/2 | (4.9)–(4.13), (4.16) | App. A §2–§4 | reflection positivity of the Z⁺ measure in all planes, (A.8) |
| — | the two tuned values differ by at most O(1/volume) | (5.6), (5.12) | from (5.3)–(5.5) | IV.1 |
| — | A ≥ A⁺, equivalently A ≥ A^(−) | (5.15), (5.16) | "a straightforward exercise" at strong coupling (p. 27); not written out | strong-coupling cluster expansion |
| V.2 | ρ(c^L(n)) ≥ R ≥ ρ(c^U(n)) on Λ^(n), n ≥ n_0 | (5.22), (5.23) | from V.1, (5.16), (5.21) | the existence step (5.14) |
| — | ⟨W[C]⟩ ≤ [exp(−F^el)]^(S/A) for a rectangular loop of area S in a [12]-plane | (6.4) | cited to T's refs. [15] | not opened here |

**Exact representation of Z (T §3.2–§3.3).** By T (3.22) and III.3 there is a unique `α = α^(m)_{Λ,h}(t, r)` in (0, 1), T (3.23), with

```text
Z̃_{Λ^(m)}(β, h, α^(m)_{Λ,h}(t, r), t, r) = Z_{Λ^(m−1)}                                  T (3.24)
∂α^(m)_{Λ,h}/∂t = v = −(∂h/∂t) / (∂h/∂α + A_{Λ^(m)}(α, r))                              T (3.25)–(3.26)
A_{Λ^(m)}(α, r) = [ln F^U_0(m) · |Λ^(m)|]^(−1) ∂/∂α ln Z_{Λ^(m)}({c̃_j(m, α, r)}) > 0    T (3.27)
```

Iteration gives the "exact integral representation" (p. 16)

```text
Z_Λ(β) = [ Π_{m=1}^{n} F̃_0(m, h, α^(m)_{Λ,h}(t_m), t_m)^(|Λ|/b^(md)) ] · Z_{Λ^(n)}({c̃_j(n, α^(n)_{Λ,h}(t_n))})     T (3.35)
```

T stresses its meaning (p. 18): the action on Λ^(n) "is constructed to reproduce this one physical quantity, i.e. the free energy ln Z_Λ(β), nothing more and nothing less." In the scheme T (3.38) the bounding coefficients c^U(m), c^L(m) are computed from c^U(m−1), c^L(m−1) and not from the interpolated ones, so that they do not depend on the tuned α. Flow (p. 19): "the MK decimations for SU(2) (and also SU(3)) are found by explicit evaluation to indeed flow to the strong coupling fixed point (3.43) for all starting β < ∞ and d ≤ 4"; the replacement of r = 1 by r = 1 − ε is called "irrelevant" for SU(2) because the MK point is "structurally stable", and footnote 8 adds that it is "very much relevant" for U(1). By T (3.42) the c̃_j then also tend to 0, T (3.43).

**Twisted partition function (T §4, pp. 19–24).** `Z^(−)_Λ(β)` is defined by `A_p(U_p) → A_p(−U_p)` for p in a coclosed set 𝒱 of [12]-plaquettes that winds through the periodic lattice in the d − 2 directions perpendicular to the directions 1 and 2, T (4.1)–(4.2); it depends only on the homology class of 𝒱. In the character expansion only half-integer j change sign on 𝒱, T (4.3)–(4.4). Decimation acts on it by the same rule, and "the flux is carried entirely in Z^(−)_{Λ^(n)}", T (4.6)–(4.7). Because the twisted measure is reflection positive only in some planes, T works with `Z⁺ = (Z + Z^(−))/2`, T (4.8). Everything of §3 is repeated for Z⁺: bounds IV.3, IV.4; interpolation `Z̃⁺`, T (4.14); tuned value `α^{+(m)}_{Λ,h}(t, r)` with `Z̃⁺(α^{+(m)}_{Λ,h}(t, r), t, r) = Z⁺_{Λ^(m−1)}`, T (4.18)–(4.19); `A⁺`, T (4.22); representation of Z⁺_Λ on Λ^(n), T (4.26); common scheme T (4.28).

**The ratio (T §5, pp. 24–28).** After one step `1 + R = 2 Z̃⁺(α^{+(1)}(t⁺), t⁺) / Z̃(α^(1)(t), t)`, T (5.1). Since 1 < 1 + R < 2, T (5.3), the two tuned values satisfy `|α^{+(1)}(t, r) − α^(1)(t, r)| ≤ O(1/|Λ^(1)|)`, T (5.6). T then states the difficulty itself (p. 25): "any discrepancy of the size (5.6) means that the first factor in (5.2) can contribute as much as the second factor in round brackets. Thus the expression for the ratio of the twisted to the untwisted partition function given by (5.2), though exact, is not immediately useful". The remedy has two parts.

1. Steps m = 1, …, n − 1: choose t_m and t⁺_m with `h(α^(m)(t_m), t_m) = h(α^{+(m)}(t⁺_m), t⁺_m)`, T (5.7), (5.9). The bulk factors cancel; the coefficient sets in numerator and denominator remain different.
2. Step n: T (5.10) is rewritten with T (4.19) as

```text
1 + R = [ Z⁺_{Λ^(n−1)} / Z̃⁺_{Λ^(n)}(β, h, α^(n)_{Λ,h}(t), t) ] · [ 1 + ρ_n(α^(n)_{Λ,h}(t)) ]        T (5.13)
```

and T asks for a value `t = t^(n)_{Λ,h}` with

```text
Z̃⁺_{Λ^(n)}(β, h, α^(n)_{Λ,h}(t), t) = Z⁺_{Λ^(n−1)}                                                  T (5.14)
```

"A unique solution to (5.14) indeed exists as shown in Appendix C provided" `A_{Λ^(n)}(α, r) ≥ A⁺_{Λ^(n)}(α, r)`, T (5.15), equivalently `A ≥ A^(−)`, T (5.16) (p. 26). Then (p. 27): "Assume now that under successive decimations the coefficients c^U_j(m) in (4.28) evolve within the convergence radius of the strong coupling cluster expansion. Taking then n in (5.10) sufficiently large, we need establish inequality (5.15) only at strong coupling. Within this expansion it is a straightforward exercise to establish the validity of (5.15), with strict inequality on any finite lattice." Footnote 10: "All such known methods fail in the non-Abelian case."

- **V.1** (p. 27). If there is n_0 such that the c^U_j(n) "become sufficiently small for n ≥ n_0", then for n ≥ n_0: `R = ρ_n(α∗)`, T (5.17), with `α∗ = α^(n)_{Λ,h}(t^(n)_{Λ,h})`, T (5.18).
- From V.1, T (5.16) and Cauchy's mean value theorem, T (5.21): `R ≥ ρ_n(1)`, the ratio with the upper-bound coefficients, T (5.22). **V.2** (p. 28): `ρ(c^L(n)) ≥ R ≥ ρ(c^U(n))`, T (5.23); and `dρ_n/dα < 0`, T (5.24).
- T notes (p. 28): "(5.23) was obtained as a corollary of (5.17). An alternative approach would be to proceed in the reverse direction, i.e. establish (5.23) directly, from which (5.17) would follow by interpolation". Footnote 11 says of T (5.22): "This result was first stated a long time ago in [12]" (T's ref. [12] is a 1983 letter by the same author; not opened).

**Confinement (T §6, pp. 28–34).** Vortex free energy `exp(−F^(−)_Λ(β)) = R`, T (6.1). Confining behavior is `F^(−)_Λ(β) ∼ L exp(−σ̂(β) A)` with `L = Π_{κ≠1,2} L_κ`, `A = L_1 L_2`, T (6.2). Electric free energy `exp(−F^el_Λ) = (1 − R)/2`, T (6.3), and the Wilson loop bound T (6.4). With V.1 the ratio is evaluated by the strong-coupling polymer expansion on Λ^(n), T (6.5)–(6.11); the leading clusters are the L^(n) planes of area A^(n) = L^(n)_1 L^(n)_2, with activity `Σ_{half-integer j} c̃_j(n, α∗)^(A^(n))`, T (6.11). Result: `F^(−)_Λ(β)/L = exp(−σ̂_Λ A)`, T (6.12), `σ̂_Λ = κ_Λ(n, α∗)/b^(2n)`, T (6.13), `κ = −ln c̃_{1/2} − 4 c̃_{1/2}^4 + 8 c̃_{1/2}^6 + …`, T (6.14), with corrections `O((c̃_{j+1/2}/c̃_{1/2})^(L^(n)_μ))` and `O(n/A^(n))`. §6.3 defines g(a) by holding the string tension fixed, T (6.19)–(6.22), and gives for the upper-bound flow `1/g²(a) = 1/g²(2a) + 2 b_0 ln 2 + O(g²)`, T (6.24), with `b_0 = (1 − 1/b²)/(24 ln b)`, which "underestimates the value 11/24π² obtained in a continuum perturbative calculation by only about 3%" (p. 33).

**GAPs in T as read** (the consolidated list is §3.8). GAP: the flow T (3.43) of c^U_j(n, 1 − ε) to strong coupling from every β is asserted "by explicit evaluation" and by "structural stability"; T contains no proof. GAP: T (5.15) on Λ^(n) at strong coupling is not proved in the text. GAP: "sufficiently small" in V.1 is not quantified.

### 3.4 The objection and the reply

**Which step.** The passage from the two separate exact representations, of Z and of Z⁺, to one representation of the ratio: T (5.14), the existence of a parameter value at which the tuned α of Z also reproduces Z⁺. In IS this is equation (3.2), `α(t∗) = α⁺(t∗)`, which "yields" IS (3.3), the equality of the ratios on Λ and Λ^(1); IS p. 7: "But this is not proved in the paper [3]."

**Which quantity.**

1. Not shown to exist: the value t∗ of IS (3.2) (T: `t^(n)_{Λ,h}` of T (5.14), (5.20), and with it α∗ of T (5.18)).
2. Not shown to have the required sign: `A(α) − A⁺(α)`, with A, A⁺ the normalized α-derivatives of ln Z_{Λ^(1)} and ln Z⁺_{Λ^(1)}, IS (3.4a,b), (3.5) (T (3.27), (4.22), (5.15)). IS p. 7: the existence "is reduced to inequality (3.5) which is, as far as we can see, not proven"; p. 8: "It is not clear where and how his claim is proven for large β where the high-temperature expansion never works!" and "Inequality (3.5) is not trivial at all since it involves derivatives of log's of presumably large functions. (This inequality is obvious when {c_j ≥ 0} are small and the formal expansion converges.)"
3. Not shown to be bounded: the integrand `F(s, t) = −Ψ_s/Ψ_t` of IS (3.7)–(3.8), which is T (C.8). IS reproduce the continuation argument of T Appendix C (their Ψ(λ, t), p. 8, is T (C.6)), compute `Ψ_t = [1 − (h_α + λA⁺)/(h_α + A)] h_t`, IS (3.9) (T (C.9)), and conclude (p. 9): "if A⁺(α) > A(α) (0 < α < 1), then Ψ_t(λ, t) = 0 for some 0 < λ < 1 and the integrand F(s, t) diverges at some s = s_0 < 1. Thus we cannot expect that the solution can be continued to yield t(1)."

**Further points of IS.**

- A reductio (pp. 5–6): by their Theorem 2.1, cited to their ref. [5] (not opened), the standard recursion gives c_j(n) → 0 for D ≤ 4 for SU(N) and for U(N); if Claim 2.1 held at every step, confinement at all couplings would follow for abelian groups as well, and "This cannot be correct, however, since there exists a deconfining Kosterlitz-Thouless (KT) type transition in 4D lattice gauge theory based on abelian gauge groups." §4: the t of IS (3.2) "does not exist in the case of G = U(1)".
- Remark 2.2(2) (p. 6): "The parameter r increases the dimension D from D = 4 to D ≥ 4 from the point of view of the renormalization groups. So we set r = 1 in this paper."
- IS agree that the inequality holds at strong coupling (p. 9): "as is easily proved, we can prove A > A⁺ if {c_j ≥ 0} are small and the high-temperature expansion converges."

**The Reply: what it concedes.**

- That T (5.15) has no proof at weak coupling, and may fail there (p. 5): "there was never any issue of proving the inequality at large β; the argument in [1] was devised so that the inequality need not be invoked at large β. It is, in fact, not a priori clear whether it holds at large β."
- That the existence of t∗ rests on that inequality (p. 4): "such a t∗_Λ exists provided the inequality (5.15) in [1] (restated as (3.5) in [3]) holds."

**The Reply: what it disputes.**

- That the inequality is needed at weak coupling (p. 1): "the inequality in question is invoked only at strong coupling. Indeed, the development leading up to the appearance of the inequality ... is specifically constructed so that, by first allowing for a sufficently large number of RG decimations, the RG flow enters the regime of the convergence of the strong coupling expansion." The matching of α and α⁺ is demanded only at the last step n, Reply (2.9); at the earlier steps only the bulk factors are matched, Reply (2.8).
- The restatement of V.1 as IS Claim 2.1 with n = 1 (p. 4: "incorrectly restated").
- IS Remark 2.2(2): r is "another decimation parameter" and its variation is "an integral part of the argument ... since such variation ensures that derivatives of the level-surfaces ... do not vanish ... Without this assurance, the argument cannot go through" (pp. 5–6). The Reply does not discuss the abelian reductio in other terms.
- The Reply gives no proof of T (5.15) at strong coupling either (p. 4: "It is an easy matter to demonstrate that indeed it holds within the strong coupling regime").

**State of the exchange as read** (my reading, not a statement of the papers). On the narrow point, which coupling T (5.15) is needed at, the texts support the Reply: in T the inequality is applied to the family c̃_j(n, α) on Λ^(n), whose coefficients lie below c^U_j(n), T (3.42). IS's item 3 above, boundedness of the continuation, is not answered by the Reply. §3.5 argues that the sign condition does not settle it.

### 3.5 An observation on the disputed step (derived here; label: conjectured)

This subsection is a consequence of T's own formulas. It is not a statement of any of the three papers and has not been reviewed.

**(i) T (5.14) is the equation ρ_n(α^(n)(t)) = R.** In T (5.13) the left side does not depend on t, so the first factor on the right equals `(1 + R)/(1 + ρ_n(α^(n)_{Λ,h}(t)))`. T (5.14) says that this factor is 1. Hence

```text
t solves T (5.14)   ⟺   ρ_n(α^(n)_{Λ,h}(t)) = R .
```

The same follows from the definitions: subtracting the logarithms of T (3.24) and T (4.19) at a common α gives `ln[Z⁺_{Λ^(n)}/Z_{Λ^(n)}](c̃(n, α)) = ln[Z⁺_{Λ^(n−1)}/Z_{Λ^(n−1)}]`, and the right side is ln[(1 + R)/2] because the bulk factors of steps 1 to n − 1 were matched, T (5.9). T states the corresponding inequalities itself (p. 26): if α^(n)_{Λ,h}(t) is larger (smaller) than α^{+(n)}_{Λ,h}(t), then "the second factor in round brackets on the r.h.s. of (5.13) overestimates (underestimates) the ratio". So α^(n)(t) > α^{+(n)}(t) ⟺ ρ_n(α^(n)(t)) > R, and equality of the two tuned values is equality of the two ratios.

**(ii) Consequence.** A solution exists if and only if R belongs to the set of values ρ_n(α^(n)_{Λ,h}(t)), t in the domain [t_a, t_b]. With the monotonicity T (5.24) this set is an interval inside [ρ_n(1), ρ_n(0)]. So the existence statement V.1 and the two-sided bound V.2 are the same statement up to the range of admissible α. In particular the lower bound T (5.22), R ≥ ρ(c^U(n)), which is what confinement needs, is not obtained from an independent existence result: it is equivalent to it.

**(iii) T (5.15) cannot decide it.** T (5.15) is a property of the family {c̃_j(n, α)} on Λ^(n). R is a property of the original model at coupling β on Λ. The family is built from β through c^U(n) and c^L(n) only (T p. 28 says the same of α∗). Monotonicity of ρ_n gives ρ_n(1) ≤ ρ_n(0); it does not place R between them.

**(iv) Where Appendix C of T leaves this open.** In the notation of T (C.5)–(C.6), Ψ is affine in λ: `Ψ(λ, t) = (1 − λ) Ψ(0, t) + λ Ψ(1, t)`, with `Ψ(0, t) = h(α_h(t), t) − h(α_h(t_0), t_0)`, which is negative for t > t_0, and, by (i),

```text
Ψ(1, t) = [ln F^U_0(n) · |Λ^(n)|]^(−1) · ln[ (1 + ρ_n(α_h(t))) / (1 + R) ] .
```

Appendix C §2 of T, (C.13)–(C.14), treats the case in which some t_I has α_h(t_I) < α⁺_h(t_I); by (i) this is the case R > ρ_n(α_h(t_I)), and the bound follows at once. The remaining case is α_h(t) > α⁺_h(t), that is R < ρ_n(α_h(t)), for every admissible t. Then Ψ(1, t) > 0 for every admissible t, so Ψ(λ, t) = 0 forces `(1 − λ)/λ = Ψ(1, t)/|Ψ(0, t)| > 0`: the branch t(λ) of T (C.7) never reaches λ = 1. In that case T (C.9) and T (C.10) hold along the whole branch (given T (5.15)), t(λ) increases, and the branch leaves the domain of t at some λ_max < 1. The text of Appendix C §1 ("extends to the solution t(1) > t_0", p. 45) contains no bound that keeps t(λ) in the domain. GAP: such a bound, or equivalently one admissible t_I with α^(n)_{Λ,h}(t_I) ≤ α^{+(n)}_{Λ,h}(t_I), is missing. T's last sentence of Appendix C names the same item as the way to complete the "alternative approach" (p. 46): "One way to complete it would be to show that, for some interpolation h, there is at least one value t_I such that α^(n)_{Λ,h}(t_I) < α^{+(n)}_{Λ,h}(t_I)."

**(v) Size of the quantities.** `A − A⁺ = −[ln F^U_0(n) · |Λ^(n)|]^(−1) ∂/∂α ln[(1 + ρ_n(α))/2]` is of order 1/|Λ^(n)|, as is α^(n) − α^{+(n)}, T (5.12). The derivative T (C.8) is, near λ = 1, a quotient of two quantities of that order, which is the reason why a statement on signs does not bound it.

Checks made by hand for this subsection: `A⁺ = (Z·A + Z^(−)·A^(−))/(Z + Z^(−))`, so T (5.15) ⟺ T (5.16) ⟺ T (5.24); T (C.9) from T (3.25)–(3.26); T (5.21) ⟹ T (5.22). No numerical test was made.

### 3.6 Does exact partition-function preservation help?

**The property.** `01-WHAT-OPENAI-PROVED.md` §4: the unit-scale density ρ_0 of the construction has total mass equal to the original Wilson partition function "exactly, at every level" (source-claims).

**T already has it.** T (3.24) and T (3.35) reproduce Z exactly at every step, and T (4.19) and T (4.26) reproduce Z⁺ exactly at every step, each by tuning one parameter. The disputed step begins after both are in hand: T p. 25 says that the resulting exact expression for the ratio "is not immediately useful", because the two tuned values differ by O(1/volume), T (5.6), (5.12), and a difference of that order in an exponent proportional to the volume is of order one in the ratio. Exact preservation of Z is therefore a hypothesis that the 2007 argument satisfies by construction and that leaves it open.

**What is missing is of a different kind.** By §3.5 the missing statement is a comparison between the exact ratio R and the ratios of an explicitly computable strong-coupling family, R ≥ ρ(c^U(n)). It concerns a difference of free energies of order one. An identity for the total mass does not constrain it, for two reasons. First, it is one scalar identity per step, and the step asks for a second, independent scalar (the twisted mass) to be matched inside a prescribed family. Second, the identity holds for every normalized block kernel applied to every lattice gauge theory, including, by the reductio of IS (pp. 5–6, source-claims), abelian theories in four dimensions for which the conclusion with the MK comparison model is false. A property shared by models in which the conclusion fails cannot supply the step.

**What the property gives if it extends to twisted boundary conditions.** If the block kernel is defined on the twisted torus and commutes with the center twist, every twisted partition function is preserved as well, and each ratio r_k is the same number at every level. GAP: `01-WHAT-OPENAI-PROVED.md` §4 states the identity for the total mass only; whether the construction covers twisted tori was not checked in the sources. This would be the analog of V.1 with the exact unit-scale density in place of c̃_j(n, α∗), with no interpolation and no existence question. But V.1 serves T only together with T (3.42), which bounds the effective action by coefficients that are computable and in the strong-coupling regime. The unit-scale density of the program is at a large fixed coupling β̄ ("The renormalization group stops at unit scale", same file §3), is not of one-plaquette form, and is not known to be dominated by a strong-coupling action. The comparison would still be missing; it would only be restated for the unit-scale system, where it is the infrared problem that the program already poses.

**Verdict: cannot supply it.**

### 3.7 Relation to the flux part of the seed

The seed and its flux part are taken from the packet addition and were not re-derived: on the periodic box with short side L and three sides 2L, at one fixed physical L and all fine lattice spacings, κ ≤ 1/45; with r_k = Z(k)/Z(0) for a center twist k in the planes (long axis, short direction), 1 − r_k ≤ 0.0222 for every k and (1 + 3r_1² + 3r_2² + r_3²)/8 ≥ exp(−1/45). Below, x = L√σ.

**(a) What T controls.**

- *Quantity.* `R = Z^(−)_Λ(β)/Z_Λ(β) = exp(−F^(−)_Λ(β))`, T (6.1), with one center twist in the plane (1, 2), T (4.1)–(4.2). When direction 1 is the short direction i and direction 2 a long direction j, the set 𝒱 is the set Σ of `notes/YM-R12-symmetry-sectors.md` §2 for the flip γ_j, so R is r_k for a twist k with one nonzero entry (r_1 in the formula above). By T (6.3), `1 − r_1 = 2 exp(−F^el_Λ)`, which is twice the weight of the electric-flux sectors that are odd in direction j, in agreement with statement (f) of the same note.
- *Not covered.* Twists in two or three planes at once (r_2, r_3): T fixes μ = 1, ν = 2 on p. 20 and treats no other case. GAP: none of the three papers concerns simultaneous twists in several planes, so the second flux condition cannot be addressed from them. The nonzero-momentum sectors and the invariant sector of R12 are outside the subject of T.
- *Model.* SU(2), plaquette weight `exp[(β/2) χ_{1/2}(U_p)]`, β = 4/g², T (2.1); d ≤ 4; periodic in all directions.
- *Lattices.* Sides L_μ need not be equal (T p. 4). V.1 and V.2 are statements for a finite Λ, for n ≥ n_0, so every L_μ must be a multiple of b^n with n ≥ n_0(β); the proofs of II.1 and IV.2 are written for L^(n)_μ = 2^(m_μ) (T p. 35). The seed box, (N, 2N, 2N, 2N) in lattice units, has an admissible shape.
- *Limit.* The inequality T (5.23) is claimed on each such finite lattice. The area law T (6.2), (6.12)–(6.14) is an asymptotic form as the lattice grows at fixed β, with n ≥ n_0(β) fixed: corrections `O((c̃_{j+1/2}/c̃_{1/2})^(L^(n)_μ))` and `O(n/A^(n))`, T (6.13), and "the large volume limit exists" (p. 31). No continuum limit at fixed physical volume is considered; §6.3 of T discusses only the function g(a) at fixed string tension.
- *Reading on the seed box.* A = L_1 L_2 = 2N² and L = L_3 L_4 = 4N², so T (6.2) reads `F^(−) ∼ (number of planes) · exp(−2x²)`, the number of planes being counted on the coarse lattice, L^(n) = L^(n)_3 L^(n)_4, T (6.10)–(6.12). The exponent is that of the single-flux estimate e^{−(2x² − π/6)} in the third addendum of `notes/YM-N08-winding-scaling.md`, without the π/6 term.

**(b) Would a complete version bound 1 − r_k on a box of fixed physical size, uniformly in the lattice spacing?** No; it would give something weaker and of a different kind.

What it would give:

1. For each β and each admissible Λ with n ≥ n_0(β), the inequality `1 − R ≤ 1 − ρ(c^U(n))` on Λ^(n), T (5.22), whose right side is computable by the algebraic recursion T (2.19)–(2.22) followed by a strong-coupling expansion on Λ^(n). For one lattice and one β this has the form of the first flux condition for r_1.
2. As the lattice grows at fixed β, the area law T (6.12) for the vortex free energy and, through T (6.4), for Wilson loops.

Why this is not uniform at fixed physical size:

1. *Quantifiers.* n_0 depends on β and tends to infinity with it (T p. 33: "for β → ∞, one necessarily has n → ∞"). T gives no estimate of the physical length b^(n_0(β)) a. GAP: a bound on b^(n_0(β(a))) a that is uniform in a along the line β(a) of constant string tension is not in T, and nothing in T implies one.
2. *An indication that no such bound holds* (derived here; conjectured). By T (3.42) the comparison coefficients c^U lie above the exact ones, so the comparison flow lags. T (6.24) gives for it the one-loop coefficient b_0 = (1 − 1/b²)/(24 ln b), which is 0.04508 for b = 2, against 11/(24π²) = 0.04644. If the exact coupling at fixed string tension runs with 11/(24π²), which T (p. 34) calls "RG lore" and places "outside the scope" of the paper, then after the n(a) = log_b(ξ/a) steps that reach a fixed physical length ξ the comparison coupling obeys `1/g_U² ≈ const + 2 (0.04644 − 0.04508) ln(ξ/a)`, an increase of 0.0019 for each halving of a. It grows without bound, so at every fixed physical scale the comparison model leaves the strong-coupling regime as a → 0, n_0(β(a)) − n(a) → ∞, and b^(n_0) a grows like (ξ/a)^0.030. The growth is slow, and it is unbounded.
3. *Size of the box at one lattice spacing* (derived here; conjectured). V.1 needs c^U(n) inside the convergence radius of the strong-coupling cluster expansion (T p. 27). GAP: T does not quantify "sufficiently small". T p. 10 says that the condition T (2.36) "is rather weaker than the commonly stated conditions for being inside the convergence radius". Taking T (2.36) as necessary: for b = 2, d = 4, ζ = 4, k = ln 4 + 3 = 4.386, it reads ‖g^U(n)‖ < exp(−5.848) = 2.9·10⁻³. Since ‖g‖ ≥ 4 c_{1/2} by T (2.11), and c̃_{1/2}(n, α∗) < c^U_{1/2}(n) by T (3.42), c̃_{1/2} < 7.2·10⁻⁴; to leading order in T (6.14) the string tension in units of Λ^(n) is κ > 7.2, so the coarse spacing is b^n a > 2.7 σ^(−1/2). The short side must contain at least one coarse spacing. Under this reading V.1 says nothing about a box with x below about 2.7, at any lattice spacing. The window of the packet addition (failure for x from 1.35 to 1.75, a possible threshold near 2.0) lies below it.

**(c) Is the step attacked by Ito and Seiler needed for such a bound?** Yes.

- In T the only statements on R that do not pass through T (5.14) are 0 < R ≤ 1 (IV.1, T (4.5), (5.3)) and the closeness of the two tuned parameters, T (5.6), (5.12), which T itself says does not determine the ratio (p. 25). V.1 and V.2 both rest on T (5.14).
- The seed needs a lower bound on r_1, which is the half T (5.22) of V.2; the upper half is IV.1.
- By §3.5 the dependence is an equivalence: on a given lattice the existence asked for in T (5.14), IS (3.2), is the statement that R lies in the range of the decimated family. The step is not an auxiliary lemma on the way to the bound; it is the bound.
- Two further inputs of the lower bound are also unproved in T: the flow T (3.43) for r = 1 − ε, and T (5.15) at strong coupling (§3.3, GAPs).

**Bearing on route R2.** On this reading a completed argument of T would not deliver the flux part of the seed: it concerns one of the three twist classes, at fixed bare coupling, on boxes that contain a strongly coupled coarse lattice, and its central step is open.

### 3.8 Consolidated GAP list

1. T: no bound keeping the continuation branch t(λ) of T (C.7) in the domain of t up to λ = 1; equivalently no admissible t_I with α^(n)(t_I) ≤ α^{+(n)}(t_I); equivalently no proof that R ≥ ρ_n(α) for some admissible α (§3.5; my reading, conjectured).
2. T, IS, Reply: no written proof of T (5.15) = IS (3.5) at strong coupling on a finite lattice.
3. T: the flow T (3.43) of c^U_j(n, 1 − ε) to strong coupling from every β, d ≤ 4, is asserted, not proved; IS cite their ref. [5] for r = 1 (not opened).
4. T: "sufficiently small" in V.1 is not quantified.
5. T: no estimate of b^(n_0(β)) a in physical units; no statement at fixed physical volume.
6. T, IS, Reply: nothing on twists in more than one plane (r_2, r_3).
7. Program: whether the block kernel preserves twisted partition functions is not stated in `01-WHAT-OPENAI-PROVED.md` §4 and was not checked.
8. Whether the abelian reductio of IS survives the restriction to r = 1 − ε that the Reply insists on was not decided here. Remark (conjectured): by §3.5(iv) the sign condition T (5.15), which T's footnote 10 says is available for abelian systems, does not by itself give existence; so for an abelian group the argument can fail at the existence step whatever the value of r.

### 3.9 Commands and files

Run on 2026-12-05 (UTC), from a directory outside the repository; `<id>` is one of 0707.2179, 0711.4930, 0712.2620.

```text
curl -sL -A "curl" https://arxiv.org/abs/<id>            # title, authors, date, submission history
curl -sL -A "curl" https://arxiv.org/pdf/<id>v1 -o <id>v1.pdf
pdftotext -layout <id>v1.pdf <id>v1.txt
sha256sum <id>v1.pdf
```

| File | Pages | SHA-256 |
|---|---|---|
| `tomboulis-0707.2179v1/0707.2179v1.pdf` | 48 | `279c86022a6d8e888abe0ec47e62b954328c7eb1f77dfcd284e593d6b575ba0f` |
| `ito-seiler-0711.4930v1/0711.4930v1.pdf` | 10 | `0e1e627c2c87f1444dcb0aed5b1c73ad68f18c9f7c79c353ba11299bc6276d46` |
| `tomboulis-reply-0712.2620v1/0712.2620v1.pdf` | 6 | `73e4f78da19d219b9470327c66b9a91f357f0b7733aa4cc9ce6a006da62d8889` |

The files are under `Data/Public/papers/yang-mills/` outside the repository, each PDF with its text copy in its own folder; none is in git. The submission history of each abstract page showed the single entry [v1].

Arithmetic of §3.7(b), one line of `awk` (double precision): (1 − 1/4)/(24 ln 2) = 0.045084; 11/(24π²) = 0.046439; quotient 0.9708; 2·(0.046439 − 0.045084)·ln 2 = 0.001878; 0.046439/0.045084 − 1 = 0.0300; k = ln 4 + 3 = 4.3863; 4k/3 = 5.8484; exp(−5.8484) = 0.002885; 0.002885/4 = 0.000721; −ln 0.000721 = 7.235; √7.235 = 2.690. One method only; no other task should depend on these numbers without a second computation.

Plan files read: `06-AGENT-PROTOCOL.md`, `tasks/YM-R06.md`, `notes/YM-R01-n1-digest.md` (for the format: its first half and its list of sections), `01-WHAT-OPENAI-PROVED.md`, `notes/YM-R12-symmetry-sectors.md`, `README.md`, and the lines of `notes/YM-N08-winding-scaling.md` that state its result and its third addendum.

## 4. Not done / not checked

- No repair of the argument was attempted, as the packet requires.
- §3.5, §3.6 and the estimates of §3.7(b) are unreviewed derivations of this session. §3.5 was checked by hand only; no numerical test on a small lattice was made.
- The proofs in Appendices A, B and D of T were read and not verified line by line. In particular the reflection-positivity arguments (A.1)–(A.10), the convexity argument (A.14)–(A.18) and the norm bound (D.4) were not re-derived.
- References not opened: T's refs. [5], [6] (Migdal; Kadanoff), [7], [12] (the 1983 letter in which T (5.22) "was first stated"), [15] (source of T (6.4)), [16], [17] (strong-coupling and cluster expansions); the ref. [5] of IS (their Theorem 2.1); the ref. [2] of the Reply (a 2007 proceedings contribution, arXiv:0710.1894).
- No search was made for later literature on this dispute. Only the three abstract pages and the three PDFs were requested.
- The conversion between β = 4/g² of T (2.1) and the coupling convention of the program was not made.
- The seed constants of the packet addition (0.0222, the eight-sector formula, the measured window) were taken as given.
- T (6.4) with T (6.3) reads ⟨χ_{1/2}⟩ ≤ [(1 − R)/2]^(S/A). `notes/YM-R12-symmetry-sectors.md` §5 quotes a bound of the same family, from another paper, without the factor 1/2 inside the bracket. The two were not reconciled; the common source (T's ref. [15]) was not opened.
- Whether the construction of the program is defined on twisted tori was not checked (§3.6, GAP).
- The estimate of §3.7(b), item 3, uses the leading term of T (6.14) and one reading of "sufficiently small"; the estimate of item 2 assumes one-loop running of the exact coupling with the perturbative coefficient.

## 5. Questions for the strategist

1. By §3.5 the open step of T is the comparison inequality R ≥ ρ(c^U(n)), which T's footnote 11 dates to a 1983 letter. Should a packet open that letter and the later papers of the same author with Kovács, to record whether the inequality is stated as a theorem, a conjecture or a numerical observation?
2. The inequality can be tested at low cost: the recursion T (2.19)–(2.22) is algebraic, and the twist ratios r_1 of the seed boxes are being measured. Is a comparison of the measured r_1 with the decimated ratio on a small coarse lattice wanted, as a test of whether the missing inequality holds in the window near x = 2?
3. Does the block kernel of the construction commute with center twists, so that every r_k is the same at every level (§3.6)? If so, the flux part of the seed is a statement about the unit-scale density alone, and a pointer into the Lean sources would settle the GAP.
4. For route R2: on the reading of §3.7 the argument of T, even if completed, addresses one twist class at fixed bare coupling and on larger boxes than the seed. Is that sufficient to close R2, or is a second opinion on §3.5 wanted first?
