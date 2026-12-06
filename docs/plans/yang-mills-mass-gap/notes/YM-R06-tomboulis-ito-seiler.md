# YM-R06 — Tomboulis 2007 and the Ito–Seiler objection

- Author: Claude Fable 5.2 subagent (session claude-fable52-digest; revision by session claude-fable52-response)
- Date: 2026-12-05; revised 2026-12-06
- Sources: arXiv:0707.2179v1, arXiv:0711.4930v1, arXiv:0712.2620v1 (§3.1). The PDFs are kept outside the repository under `Data/Public/papers/yang-mills/`, as the packet prescribes.
- Packet: `tasks/YM-R06.md`, with one addition by the strategist of 2026-12-05 (the section "Relation to the flux part of the seed", §3.7 below).
- Status: reviewed by a different model family (Codex), `notes/YM-R04-R06-codex-review.md`, part B, findings 17–24, verdict "changes requested". This version answers every finding (§6). The revised text has not been reviewed again.

Shorthand of this note (not of the papers): **T** = arXiv:0707.2179v1, **IS** = arXiv:0711.4930v1, **Reply** = arXiv:0712.2620v1; "T (5.15)" is equation (5.15) of T. `R = Z^(−)_Λ(β) / Z_Λ(β)` is the exact ratio of the twisted to the untwisted partition function on the original lattice Λ. `ρ_n(α) = Z^(−)_{Λ^(n)}({c̃_j(n,α)}) / Z_{Λ^(n)}({c̃_j(n,α)})` is the same ratio for the interpolating one-plaquette model on the n times decimated lattice Λ^(n). At the last step n, `α_h(t) = α^(n)_{Λ,h}(t)` and `α⁺_h(t) = α^{+(n)}_{Λ,h}(t)` are the two tuned values (the shorthand of T, Appendix C), and a value of t is called admissible when it lies in the declared domain [t_a, t_b] of the interpolation family, T (3.16)–(3.18).

## 1. Result

1. Read in full: T (Tomboulis, "Confinement for all values of the coupling in four-dimensional SU(2) gauge theory", 48 pages), IS (Ito and Seiler, "On the recent paper on quark confinement by Tomboulis", 10 pages) and the Reply (Tomboulis, "Reply to arXiv:0711.4930[hep-th] by Ito and Seiler", 6 pages); arXiv lists only version 1 of each on 2026-12-05. **source-claims**
2. Claimed chain: decimations of Migdal–Kadanoff type with ζ = b^(d−2), 0 < r ≤ 1 bound Z and Z⁺ = (Z + Z^(−))/2 from above, T (3.4), (4.12); a second rule bounds them from below, T (3.7), (4.13); an interpolation parameter α tuned at each step reproduces Z, and separately Z⁺, exactly on Λ^(n), T (3.35), (4.26); if one value of α serves both, then R = ρ_n(α∗) with coefficients below the decimation coefficients c^U_j(n), T (5.17), (3.42), which are said to flow to strong coupling for every β when d ≤ 4; hence T (5.23) and the area law T (6.12). **source-claims**
3. Objection: IS (3.2) states the common-tuned-value problem of T (5.14) in a one-step form with r = 1: a t∗ with α(t∗) = α⁺(t∗), which "is not proved". IS find the sign condition IS (3.5) (T (5.15), strict in IS) unproved at large bare β while granting it at strong coupling, and they raise separately the continuation of the solution, IS (3.7)–(3.11): if A⁺ > A the denominator Ψ_t vanishes for some λ in (0, 1), a possible obstruction that they do not locate on the solution branch. **source-claims**
4. Reply: it says that the sign at weak coupling is unproved, "not a priori clear" and not needed, T (5.15) being invoked only on Λ^(n) with n ≥ n_0; it asserts the sign at strong coupling without writing the proof; it confirms that before the last step only bulk factors are matched, Reply (2.8)–(2.9), and rejects the one-step restatement and IS Remark 2.2(2) on r. It gives no argument that the continuation stays inside the domain of t and does not treat the abelian reductio for r < 1. **source-claims**
5. Derived here from T (5.13): at every admissible t, T (5.14) holds if and only if `ρ_n(α_h(t)) = R`, and α_h(t) − α⁺_h(t) has the sign of ρ_n(α_h(t)) − R. Hence V.1 holds if and only if R ∈ ρ_n(α_h([t_a, t_b])). This implies the bracket T (5.23) and is not implied by it, because the admissible curve stays away from α = 0 and α = 1, T (3.30). The lower bound T (5.22) follows already from one admissible t_I with α_h(t_I) ≤ α⁺_h(t_I), T (C.13)–(C.14). T establishes neither statement, and the sign condition T (5.15) decides neither. **conjectured**
6. Exact preservation of the partition function by the block kernel of the program (§3.6): verdict "cannot supply it". **conjectured**
7. Seed, (a), direct content of T: one twist, the single stack of [12]-plaquettes, which on the seed box is r_1; SU(2), Wilson action, one bare β, periodic lattices with all sides multiples of b^n, n ≥ n_0(β), and coarse sides powers of two in the proofs of Appendix A; the area law T (6.12), with prefactor L_3 L_4 in fine lattice units, is asserted at fixed β for lattices large relative to the coarse mesh. **source-claims**
8. Seed, (a), several planes: the papers contain nothing on simultaneous twists, but on the symmetric seed box a bound 1 − r_1 ≤ ε gives 1 − r_k ≤ mε for a twist in m planes (union bound from statement (f) of YM-R12) and an eight-sector purity of at least 1 − 3ε + 3ε² for ε ≤ 1/3; ε ≤ 0.00738 would meet both flux conditions of the packet. **conjectured**
9. Seed, (b): a complete V.1–V.2 gives, at each fixed bare β, the inequality T (5.22)–(5.23) on admissible finite lattices and an area law as the lattice grows. A bound 1 − r_k ≤ ε on a box of fixed physical size, uniform in the lattice spacing, does not follow without two inputs that the three papers do not contain: a bound on a·b^(n_0(β(a))), and a uniform bound on the comparison ratio on the coarse boxes then available (GAP). Whether these can be supplied is not decided here. **conjectured**
10. Seed, (c): the common tuned value attacked by IS is sufficient for the lower bound on R and is how T's main line obtains it, but it is not necessary: T (C.13)–(C.14) derive T (5.22) from a one-sided hypothesis, which T leaves unproved (p. 46); the sign condition T (5.16) is used in both routes; without either, T has only 0 < R ≤ 1. **conjectured**

## 2. Labels

| # | Statement | Label | Basis |
|---|---|---|---|
| 1 | Papers, versions, page counts | source-claims | arXiv abstract pages and PDFs, §3.1, §3.9 |
| 2 | The claimed chain of T | source-claims | T, read in full; §3.3 |
| 3 | The objection of IS | source-claims | IS pp. 5–9; §3.4 |
| 4 | Content and limits of the Reply | source-claims | Reply pp. 1, 3–6; §3.4 |
| 5 | The identity for T (5.14); V.1 as a range condition; the one-sided route to T (5.22) | conjectured | derived in §3.5 from T (5.13), (C.6), (C.13)–(C.14); part (i) confirmed by the review, finding 19; parts (ii)–(vi) restated after it and not reviewed again |
| 6 | Verdict of §3.6 | conjectured | argument of §3.6; the review concurs, finding 20 |
| 7 | Which ratio T treats, on which lattices, in which limit | source-claims | T (4.1), (5.17), (5.23), (6.1)–(6.2), (6.10)–(6.14), App. A §1; §3.7(a) |
| 8 | Indirect bound for twists in several planes | conjectured | `notes/YM-R12-symmetry-sectors.md` statement (f) and the algebra of §3.7(a); proposed by the review, finding 21, and rechecked here |
| 9 | No cutoff-uniform bound at fixed physical size follows without two further inputs | conjectured | reading of the quantifiers of V.1–V.2 and of T §6.3; §3.7(b); the review concurs, findings 23–24 |
| 10 | The common tuned value is sufficient, not necessary, for the lower bound | conjectured | §3.5(iii), §3.7(c) |

Nothing in this note is **kernel-checked**. The cross-family review labels the identity of item 5 and its own summary of items 6 and 9 as verified. The labels above are kept at **conjectured**, because the restated wording has not been reviewed and none of it has been accepted by a named human expert (`README.md`, "Truth standard"). Statements 2–4 and 7 report what the papers say and do not assert that it is true.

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
| — | norm recursion for integer ζ ≥ 1, r = 1: ‖g(n+1)‖ ≤ [ζ‖g(n)‖]^(b²) [1 + ‖g(n)‖]^((ζ−1)b²) | (2.31) | App. D, (D.1)–(D.7); for r ≠ 1 with b² replaced by b²r, provided b²r > 2 (p. 47) | SU(2) Clebsch–Gordan rule (2.29) |
| II.2 | if ‖g(n)‖ ≤ exp(−C_n) with C_n > b²k/(b²−1), k = ln ζ + (ζ − 1), then ‖g(n+m)‖ → 0 (a sufficient criterion) | (2.32)–(2.36) | from (2.31) | — |
| III.1 | Z_{Λ^(n−1)}({c_j(n−1)}) ≤ F^U_0(n)^(volume of Λ^(n)) · Z_{Λ^(n)}({c^U_j(n, r)}); right side decreasing in r | (3.4) | App. A §4, (A.14)–(A.19) | translation invariance along the direction of the move, ζ_0 = b (A.16), convexity (A.18) |
| III.2 | Z_{Λ^(n)}({c^L_j(n)}) ≤ Z_{Λ^(n−1)}({c_j(n−1)}) | (3.7) | App. A §3, (A.11)–(A.12) | II.1(ii) |
| III.3 | ln Z_{Λ^(m)}({c̃_j(m, α, r)}) and ln Z̃ are increasing in α | (3.21) | from II.1 and (3.15) | — |
| — | Z̃(α = 0) ≤ Z_{Λ^(m−1)} ≤ Z̃(α = 1) | (3.22) | III.1, III.2 | — |
| — | δ′ < α^(m)_{Λ,h}(t, r) < 1 − δ with δ, δ′ independent of the volume; ∂α/∂t ≥ η_1 > 0, −dh/dt ≥ η_2 > 0 | (3.30), (3.32) | App. B, (B.14)–(B.23) | r in the range (3.31) |
| — | c^L_j(n) < c̃_j(n, α^(n)_{Λ,h}(t)) < c^U_j(n) | (3.42) | from (3.15) | — |
| IV.1 | Z^(−) ≤ Z for c_j ≥ 0 | (4.5) | App. A §5, (A.23)–(A.25) | reflection positivity |
| IV.2–IV.5 | the analogs of II.1, III.1, III.2, III.3 for Z⁺ = (Z + Z^(−))/2 | (4.9)–(4.13), (4.16) | App. A §2–§4 | reflection positivity of the Z⁺ measure in all planes, (A.8) |
| — | the two tuned values differ by at most O(1/volume) | (5.6), (5.12) | from (5.3)–(5.5) | IV.1 |
| — | A ≥ A⁺, equivalently A ≥ A^(−) | (5.15), (5.16) | "a straightforward exercise" at strong coupling, "with strict inequality on any finite lattice" (p. 27); not written out | strong-coupling cluster expansion |
| — | dρ_n/dα < 0 | (5.24) | "by (5.16)" (p. 28) | the strict form of (5.15); the non-strict form as printed gives only that ρ_n does not increase |
| V.2 | ρ(c^L(n)) ≥ R ≥ ρ(c^U(n)) on Λ^(n), n ≥ n_0 | (5.22), (5.23) | main line: from V.1, (5.16), (5.21); alternative: (C.13)–(C.15) | main line: the common tuned value (5.14); alternative: one t_I with α_h(t_I) < α⁺_h(t_I), not shown in T |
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

**Twisted partition function (T §4, pp. 19–24).** `Z^(−)_Λ(β)` is defined by `A_p(U_p) → A_p(−U_p)` for p in a coclosed set 𝒱 of [12]-plaquettes that winds through the periodic lattice in the d − 2 directions perpendicular to the directions 1 and 2, T (4.1)–(4.2); it depends only on the homology class of 𝒱. In the character expansion only half-integer j change sign on 𝒱, T (4.3)–(4.4). Decimation acts on it by the same rule, and "the flux is carried entirely in Z^(−)_{Λ^(n)}", T (4.6)–(4.7). Because the twisted measure is reflection positive only in some planes, T works with `Z⁺ = (Z + Z^(−))/2`, T (4.8). Everything of §3 is repeated for Z⁺: bounds IV.3, IV.4; interpolation `Z̃⁺`, T (4.14); tuned value `α^{+(m)}_{Λ,h}(t, r)` with `Z̃⁺(α^{+(m)}_{Λ,h}(t, r), t, r) = Z⁺_{Λ^(m−1)}`, T (4.18)–(4.19); `A⁺`, T (4.22); representation of Z⁺_Λ on Λ^(n), T (4.26); common scheme T (4.28). IV.4 is stated with the lower coefficients T (3.5); by T (4.9) it holds also with the choices T (3.8) or T (3.9) (p. 22).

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
- From V.1, T (5.16) and Cauchy's mean value theorem, T (5.21): `R ≥ ρ_n(1)`, the ratio with the upper-bound coefficients, T (5.22). **V.2** (p. 28): `ρ(c^L(n)) ≥ R ≥ ρ(c^U(n))`, T (5.23); and `dρ_n/dα < 0`, T (5.24), "by (5.16)". The strict sign of T (5.24) rests on the strict inequality asserted on p. 27; the non-strict T (5.15) as printed gives only that ρ_n does not increase. From T (5.23) and T (5.24) T concludes (p. 28) that there is a unique α∗ at which ρ_n equals R and calls this "a restatement of (5.17)"; this α∗ is a point of [0, 1], not necessarily of the form α_h(t) (§3.5(ii)).
- T notes (p. 28): "(5.23) was obtained as a corollary of (5.17). An alternative approach would be to proceed in the reverse direction, i.e. establish (5.23) directly, from which (5.17) would follow by interpolation". Footnote 11 says of T (5.22): "This result was first stated a long time ago in [12]" (T's ref. [12] is a 1983 letter by the same author; not opened).
- Appendix C §2 (pp. 45–46) carries out part of that alternative: if some t_I has α_h(t_I) < α⁺_h(t_I), then `1 + R ≥ 1 + ρ_n(α_h(t_I)) ≥ 1 + ρ_n(1)`, T (C.13)–(C.14), "by IV.5 and (5.24)"; with the zero lower coefficients T (3.9) and IV.1 this is T (5.23) again, T (C.15). The appendix ends: "One way to complete it would be to show that, for some interpolation h, there is at least one value t_I such that α^(n)_{Λ,h}(t_I) < α^{+(n)}_{Λ,h}(t_I)."

**Confinement (T §6, pp. 28–34).** Vortex free energy `exp(−F^(−)_Λ(β)) = R`, T (6.1). Confining behavior is `F^(−)_Λ(β) ∼ L exp(−σ̂(β) A)` with `L = Π_{κ≠1,2} L_κ`, `A = L_1 L_2`, T (6.2); L and A are lengths of the original lattice Λ, in units of a. Electric free energy `exp(−F^el_Λ) = (1 − R)/2`, T (6.3), and the Wilson loop bound T (6.4). With V.1 the ratio is evaluated by the strong-coupling polymer expansion on Λ^(n), T (6.5)–(6.11); the leading clusters are the `L^(n) = Π_{κ≠1,2} L^(n)_κ` planes of area A^(n) = L^(n)_1 L^(n)_2 on the coarse lattice, with activity `Σ_{half-integer j} c̃_j(n, α∗)^(A^(n))`, T (6.10)–(6.11). Result: `F^(−)_Λ(β)/L = exp(−σ̂_Λ A)`, T (6.12), with L and A again those of Λ; `σ̂_Λ = κ_Λ(n, α∗)/b^(2n)`, T (6.13); `κ = −ln c̃_{1/2} − 4 c̃_{1/2}^4 + 8 c̃_{1/2}^6 + …`, T (6.14); corrections `O((c̃_{j+1/2}/c̃_{1/2})^(L^(n)_μ))` and `O(n/A^(n))`, the second of which absorbs the passage from the coarse count L^(n) to the prefactor L. T adds (p. 31) that "the large volume limit exists", with α∗ replaced by "the lattice independent part of" α∗_Λ, "(cf. (3.40))". §6.3 defines g(a) by holding the string tension fixed, T (6.19)–(6.22), and gives, for the flow of the upper-bound coefficients, which T introduces as "g(a) as given by MK decimations" (p. 33), `1/g²(a) = 1/g²(2a) + 2 b_0 ln 2 + O(g²)`, T (6.24), with `b_0 = (1 − 1/b²)/(24 ln b)`, which "underestimates the value 11/24π² obtained in a continuum perturbative calculation by only about 3%" (p. 33). The constant contains no r.

**GAPs in T as read** (the consolidated list is §3.8). GAP: the flow T (3.43) of c^U_j(n, 1 − ε) to strong coupling from every β is asserted "by explicit evaluation" and by "structural stability"; T contains no proof. GAP: T (5.15) on Λ^(n) at strong coupling is not proved in the text. GAP: "sufficiently small" in V.1 is not quantified. GAP: T (3.40) concerns the tuned value at a fixed t, while α∗_Λ is defined by ρ_n(α∗_Λ) = R, an equation that involves both Λ and Λ^(n); T gives no control of the dependence of α∗_Λ on the volume.

### 3.4 The objection and the reply

**Which step.** In T: the passage from the two separate exact representations, of Z and of Z⁺, to one representation of the ratio, T (5.14), at the last step n and after the bulk factors of steps 1 to n − 1 have been matched. IS state the problem in a simplified form: one decimation step, r = 1, `c̃_j(α) = α c_j(1)` (IS (2.6), Claim 2.1). Their equation (3.2), `α(t∗) = α⁺(t∗)`, is the common tuned value at that single step. It "yields" IS (3.3), which is the equality of Z⁺/Z on Λ and on Λ^(1), that is of (1 + R)/2 and (1 + ρ_1)/2. IS p. 7: "But this is not proved in the paper [3]."

**Which quantity.**

1. Not shown to exist: the value t∗ of IS (3.2); in T's own setting, `t^(n)_{Λ,h}` of T (5.14), (5.20), and with it α∗ of T (5.18).
2. Not shown to have the required sign at large bare β: `A(α) − A⁺(α)`, with A, A⁺ the normalized α-derivatives of ln Z_{Λ^(1)} and ln Z⁺_{Λ^(1)}, IS (3.4a,b), and the strict inequality IS (3.5) (T (3.27), (4.22), (5.15)). IS p. 7: the existence "is reduced to inequality (3.5) which is, as far as we can see, not proven"; p. 8: "It is not clear where and how his claim is proven for large β where the high-temperature expansion never works!" and "Inequality (3.5) is not trivial at all since it involves derivatives of log's of presumably large functions. (This inequality is obvious when {c_j ≥ 0} are small and the formal expansion converges.)" IS grant the sign at strong coupling (p. 9): "as is easily proved, we can prove A > A⁺ if {c_j ≥ 0} are small and the high-temperature expansion converges."
3. The continuation of the solution, a separate point. IS reproduce the argument of T Appendix C (their Ψ(λ, t), p. 8, is T (C.6)) and write the branch as `t(λ) = t_0 + ∫_0^λ F(s, t(s)) ds`, `F = −Ψ_s/Ψ_t`, IS (3.7)–(3.8), "which can be analytically solved by iteration if F(s, t) is bounded in the region". With `Ψ_t = [1 − (h_α + λA⁺)/(h_α + A)] h_t`, IS (3.9) (T (C.9)), they observe (p. 9): "if A⁺(α) > A(α) (0 < α < 1), then Ψ_t(λ, t) = 0 for some 0 < λ < 1 and the integrand F(s, t) diverges at some s = s_0 < 1. Thus we cannot expect that the solution can be continued to yield t(1)." This exhibits a possible obstruction in the (λ, t) region under the opposite sign. IS do not show that the zero of Ψ_t lies on the solution branch, and they make no statement about the continuation when the sign is the required one.

**Further points of IS.**

- A reductio (pp. 5–6), for the simplified recursion with r = 1: by their Theorem 2.1, cited to their ref. [5] (not opened), the standard recursion gives c_j(n) → 0 for D ≤ 4 for SU(N) and for U(N); if Claim 2.1 held at every step, confinement at all couplings would follow for abelian groups as well, and "This cannot be correct, however, since there exists a deconfining Kosterlitz-Thouless (KT) type transition in 4D lattice gauge theory based on abelian gauge groups." §4: the t of IS (3.2) "does not exist in the case of G = U(1)".
- Remark 2.2(2) (p. 6): "The parameter r increases the dimension D from D = 4 to D ≥ 4 from the point of view of the renormalization groups. So we set r = 1 in this paper."

**The Reply: what it grants.**

- That the sign is unproved at weak coupling and may fail there. P. 1, in its summary of IS's point: "However, there is no proof of it in the weak coupling regime." P. 5: "there was never any issue of proving the inequality at large β; the argument in [1] was devised so that the inequality need not be invoked at large β. It is, in fact, not a priori clear whether it holds at large β."
- That the existence of t∗ rests on that inequality (p. 4): "such a t∗_Λ exists provided the inequality (5.15) in [1] (restated as (3.5) in [3]) holds."

**The Reply: what it disputes.**

- That the inequality is needed at weak coupling (p. 1): "the inequality in question is invoked only at strong coupling. Indeed, the development leading up to the appearance of the inequality ... is specifically constructed so that, by first allowing for a sufficently large number of RG decimations, the RG flow enters the regime of the convergence of the strong coupling expansion." The matching of α and α⁺ is demanded only at the last step n, after Reply (2.9); at the earlier steps only the bulk factors are matched, Reply (2.8).
- The restatement of V.1 as IS Claim 2.1 with n = 1 (p. 4: "incorrectly restated").
- IS Remark 2.2(2): r is "another decimation parameter" and its variation is "an integral part of the argument ... since such variation ensures that derivatives of the level-surfaces ... do not vanish ... Without this assurance, the argument cannot go through" (pp. 5–6).

**What the Reply does not contain.**

- A proof of T (5.15) at strong coupling (p. 4: "It is an easy matter to demonstrate that indeed it holds within the strong coupling regime").
- An argument that the continuation of Appendix C stays inside the domain of t.
- A treatment of the abelian reductio for the modified map with r < 1; its remarks on r are the only bearing on it.

**State of the exchange as read** (my reading, not a statement of the papers). On the narrow point, which coupling T (5.15) is needed at, the texts support the Reply: in T the inequality is applied to the family c̃_j(n, α) on Λ^(n), whose coefficients lie below c^U_j(n), T (3.42). IS's point 3, the continuation, is not answered by the Reply. §3.5 argues that the sign condition does not settle the existence of a solution on the admissible curve.

### 3.5 An observation on the disputed step (derived here; label: conjectured)

This subsection is a consequence of T's own formulas; it is not a statement of any of the three papers. Part (i) was confirmed by the cross-family review (finding 19: two independent eliminations of the common bulk factor). The same finding showed that the existence claims drawn from it in the first version of this note were too broad; parts (ii)–(vi) are the restatement and have not been reviewed again. Notation: I = [t_a, t_b] is the admissible interval and `N_n = |Λ^(n)| ln F^U_0(n)`, which is positive by T (D.6).

**(i) The identity.** In T (5.13) the left side does not depend on t, so the first factor on the right equals `(1 + R)/(1 + ρ_n(α_h(t)))`; T (5.14) says that this factor is 1. Independently: at one and the same point (α_h(t), t) the two interpolating functions T (3.19) and T (4.14) carry the same bulk factor, so there Z̃⁺/Z̃ = (1 + ρ_n(α_h(t)))/2; Z̃ equals Z_{Λ^(n−1)} at that point by T (3.24); and Z⁺_{Λ^(n−1)}/Z_{Λ^(n−1)} = (1 + R)/2, because the bulk factors of steps 1 to n − 1 were matched, T (5.9). So T (5.14) at t reads (1 + ρ_n(α_h(t)))/2 = (1 + R)/2. Since Z̃⁺ is strictly increasing in α (IV.5) and equals Z⁺_{Λ^(n−1)} exactly at α = α⁺_h(t), T (4.19),

```text
t solves T (5.14)   ⟺   ρ_n(α_h(t)) = R   ⟺   α_h(t) = α⁺_h(t)
sign( α_h(t) − α⁺_h(t) ) = sign( ρ_n(α_h(t)) − R )      for every admissible t.
```

T states the inequalities itself (p. 26): if α_h(t) is larger (smaller) than α⁺_h(t), then "the second factor in round brackets on the r.h.s. of (5.13) overestimates (underestimates) the ratio". The identity presupposes the matching T (5.9), which needs room in the t-intervals of the earlier steps for the shifts; T asserts this from T (3.32), (4.25) and (5.6).

**(ii) Two existence statements that must be kept apart.**

- (A) There is α∗ in [0, 1] with ρ_n(α∗) = R. This is T (5.17) in the form T gives it on p. 28 and at the end of Appendix C. Since ρ_n is continuous on [0, 1], (A) follows from the bracket T (5.23), ρ_n(0) ≥ R ≥ ρ_n(1); if ρ_n is monotone the two are equivalent; uniqueness of α∗ needs the strict T (5.24).
- (B) There is an admissible t with T (5.14). This is V.1 as stated, with α∗ = α_h(t), T (5.18). By (i) and the continuity of t ↦ ρ_n(α_h(t)),

```text
(B)   ⟺   R ∈ ρ_n( α_h(I) ) .
```

(B) implies (A), and with T (5.24) it implies T (5.23). (A) does not imply (B): T keeps the tuned value inside (δ′, 1 − δ), T (3.30), so α_h(I) is in general a proper subinterval of [0, 1], and its image a proper subinterval of [ρ_n(1), ρ_n(0)]. A scalar illustration, taken from the review and rechecked: ρ(α) = 0.9 − 0.4α, α(t) = 0.25 + 0.5t for 0 ≤ t ≤ 1, R = 0.85; then ρ(1) = 0.5 ≤ R ≤ 0.9 = ρ(0), while ρ(α(t)) runs over [0.6, 0.8] and stays below R. The first version of this note called V.1 and V.2 "the same statement" and the lower bound "equivalent" to the existence; that was wrong in the direction from T (5.23) to V.1. T's application in §6 uses only (A), and for confinement only the lower half T (5.22).

**(iii) Three cases on the admissible interval.** Put `Ψ(1, t) = N_n^(−1) ln[ (1 + ρ_n(α_h(t))) / (1 + R) ]`; by (i) this is T (C.6) at λ = 1. Exactly one of the following holds.

1. Ψ(1, ·) vanishes somewhere on I (in particular if it takes both signs). Then (B) holds, and with T (5.24) so does T (5.23).
2. Ψ(1, t) < 0 for every t in I: α_h < α⁺_h and R > ρ_n(α_h(t)) throughout. (B) fails. The lower bound T (5.22) holds nevertheless, by T (C.13)–(C.14): R ≥ ρ_n(α_h(t_I)) ≥ ρ_n(1), using IV.5 and T (5.24). With the zero lower coefficients T (3.9), IV.1 gives the upper half, T (C.15), hence (A).
3. Ψ(1, t) > 0 for every t in I: α_h > α⁺_h and R < ρ_n(α_h(t)) throughout. (B) fails, and nothing in T gives T (5.22): R may lie in [ρ_n(1), ρ_n(α_h(t_b))) or below ρ_n(1).

So V.1 holds exactly in case 1. The lower bound T (5.22), which is what confinement and the flux part of the seed would use, holds in cases 1 and 2 and is undetermined in case 3. To obtain T (5.22) by T's method it suffices to exclude case 3, that is to exhibit one admissible t_I with α_h(t_I) ≤ α⁺_h(t_I). This is weaker than V.1, and it is the item that the last sentence of T's Appendix C leaves to be shown (quoted in §3.3).

**(iv) What T (5.15) gives.** T (5.15), equivalently T (5.16), says that ρ_n does not increase with α. It is a property of the family {c̃_j(n, α)} on Λ^(n), which is built from β through c^U(n) and c^L(n) only (T p. 28 says the same of α∗). R is a property of the original model on Λ. T (5.15) orders ρ_n(1) ≤ ρ_n(α_h(t)) ≤ ρ_n(0); it does not say which of the three cases occurs.

**(v) Appendix C §1 of T.** The continuation starts from a t_I with α_h(t_I) > α⁺_h(t_I) and first needs a t_0 in I with T (C.3); this requires room between t_I and the endpoint t_b. Granting it, Ψ of T (C.6) is affine in λ, `Ψ(λ, t) = (1 − λ) Ψ(0, t) + λ Ψ(1, t)`, with `Ψ(0, t) = h(α_h(t), t) − h(α_h(t_0), t_0)`, negative for t > t_0 by T (3.32). `Ψ_t = h_t (A − λA⁺)/(h_α + A)`, T (C.9), is negative for 0 ≤ λ < 1 under T (5.15). At λ = 1 it is nonpositive, and strict negativity uses the strict inequality asserted on p. 27. On the forward branch `Ψ_λ > 0`, T (C.10), and t(λ) increases. If Ψ(1, ·) has a zero in (t_0, t_b], the branch reaches it at λ = 1. If Ψ(1, t) > 0 on all of [t_0, t_b], then Ψ(λ, t) = 0 forces `(1 − λ)/λ = Ψ(1, t)/|Ψ(0, t)| > 0`, and the branch arrives at the endpoint t_b with λ < 1, although T (C.9) and T (C.10) hold all along it. The backward continuation of T (C.11)–(C.12), from a t_I with α_h(t_I) < α⁺_h(t_I), ends in the same way at t_a in case 2, where the bound holds anyway. The text ("extends to the solution t(1) > t_0", p. 45) contains no bracketing of Ψ(1, ·) at the endpoints of I. GAP: T has no statement that Ψ(1, ·) vanishes or changes sign on the admissible interval (needed for V.1), and no statement that excludes case 3 (needed for T (5.22)).

**(vi) Size.** Exactly, `A − A⁺ = −N_n^(−1) ∂/∂α ln[(1 + ρ_n(α))/2]`. Since 0 < ρ_n ≤ 1, its integral over α in [0, 1] equals N_n^(−1) ln[(1 + ρ_n(0))/(1 + ρ_n(1))], which lies between 0 and N_n^(−1) ln 2 when T (5.15) holds. The first version stated a pointwise order 1/|Λ^(n)| for A − A⁺ and for the quotient T (C.8); the pointwise estimate for A − A⁺ would require a volume-uniform bound on ∂_α ln(1 + ρ_n). A bound on ∂_α ln ρ_n would suffice. The quotient T (C.8) also requires control of its denominator (review, finding 19). What stands is that the sign condition does not bound T (C.8).

Checks made by hand for this subsection: `A⁺ = (Z·A + Z^(−)·A^(−))/(Z + Z^(−))`, so T (5.15) ⟺ T (5.16), and the strict forms ⟺ T (5.24); T (C.9) from T (3.25)–(3.26); T (5.21) ⟹ T (5.22); the two eliminations of (i); the arithmetic of the scalar illustration. No numerical test on a lattice was made.

### 3.6 Does exact partition-function preservation help?

**The property.** `01-WHAT-OPENAI-PROVED.md` §4: the unit-scale density ρ_0 of the construction has total mass equal to the original Wilson partition function "exactly, at every level" (source-claims). `notes/YM-R05-unit-scale-class.md` (section "Quantified constraints on the class") quotes the Lean statement `partition_eq` and describes it as preserving "a *single box's* partition function", for one periodic hypercube and the bare coupling of that row (source-claims; the Lean file was not opened for this note).

**T already has it.** T (3.24) and T (3.35) reproduce Z exactly at every step, and T (4.19) and T (4.26) reproduce Z⁺ exactly at every step, each by tuning one parameter. The disputed step begins after both are in hand: T p. 25 says that the resulting exact expression for the ratio "is not immediately useful", because the two tuned values differ by O(1/volume), T (5.6), (5.12), and a difference of that order in an exponent proportional to the volume is of order one in the ratio. Exact preservation of Z is therefore a hypothesis that the 2007 argument satisfies by construction and that leaves it open.

**What is missing is of a different kind.** By §3.5 the missing statement compares the exact ratio R with the ratios of the decimated family: R ∈ ρ_n(α_h(I)) for V.1, or R ≥ ρ_n(1) for the lower bound. One admissible t_I with R ≥ ρ_n(α_h(t_I)) is sufficient for the latter. It concerns a difference of free energies of order one. An identity for the untwisted mass does not constrain it. In T's own construction T (3.24) holds for every admissible t, while the ratio ρ_n(α_h(t)) of the corresponding coarse model changes with t (α_h increases with t, T (3.32), and ρ_n decreases, T (5.24)). Exact preservation of Z is thus compatible with a whole interval of coarse twist ratios; it cannot select the one equal to R, nor order R against any of them. (The first version added a second reason taken from the abelian reductio of IS. It is dropped: the reductio is stated for the simplified recursion with r = 1, and the argument above does not need it.)

**What mass preservation gives for a twisted input.** A normalized kernel preserves the mass of every measure to which it is applied. Applied to the twisted fine measure of T (4.1), which lives on the same link variables, it would preserve Z^(−) as well, and each r_k would be the same number at every level, whether or not the kernel commutes with the twist. What this does not give is the identification of the pushed twisted measure with the twist of the coarse untwisted density; that needs a construction compatible with the flux sectors on the fine and on the coarse lattice, with their backgrounds and normalizations (review, finding 20). GAP: the program's identity is stated for one untwisted periodic hypercube (YM-R05, as above); no twisted version is stated in the files read for this note. Even with such an identification a ratio would only be transported. V.1 serves T only together with T (3.42), which bounds the effective action by coefficients that are computable and in the strong-coupling regime. The unit-scale density of the program is at a large fixed coupling β̄ ("The renormalization group stops at unit scale", `01-WHAT-OPENAI-PROVED.md` §3), is not of one-plaquette form, and is not known to be dominated by a strong-coupling action. The comparison would still be missing; it would only be restated for the unit-scale system, where it is the infrared problem that the program already poses.

**Verdict: cannot supply it.**

### 3.7 Relation to the flux part of the seed

The seed and its flux part are taken from the packet addition and were not re-derived: on the periodic box with short side L and three sides 2L, at one fixed physical L and all fine lattice spacings, κ ≤ 1/45; with r_k = Z(k)/Z(0) for a center twist k in the planes (long axis, short direction), 1 − r_k ≤ 0.0222 for every k and (1 + 3r_1² + 3r_2² + r_3²)/8 ≥ exp(−1/45). The figure 0.0222 is rounded: the purity is at most the sum of the squared weights of the two parity blocks of a twist k, (1 + r_k²)/2, so the seed requires 1 − r_k ≤ 1 − √(2e^(−1/45) − 1) = 0.02222408 (review, finding 21; the block inequality and the value were rechecked; see also `notes/YM-Q07-topology-double-check-codex.md`, "T. Flux" and the two-period lemma). Below, x = L√σ.

**(a) What T controls.**

- *Quantity, directly.* `R = Z^(−)_Λ(β)/Z_Λ(β) = exp(−F^(−)_Λ(β))`, T (6.1), with one center twist: the single coclosed stack of [12]-plaquettes winding in the directions 3, …, d, T (4.1)–(4.2). When direction 1 is the short direction i and direction 2 a long direction j, the set 𝒱 is the set Σ of `notes/YM-R12-symmetry-sectors.md` §2 for the flip γ_j, so R is r_k for a twist k with one nonzero entry (r_1 in the formula above). By T (6.3), `1 − r_1 = 2 exp(−F^el_Λ)`, which is twice the weight of the electric-flux sectors that are odd in direction j, in agreement with statement (f) of the same note.
- *Several planes, indirectly.* T fixes μ = 1, ν = 2 on p. 20 and treats no simultaneous twist; neither do IS or the Reply. On the seed box the three long axes are equivalent, so a bound on r_1 holds for each of the three one-plane twists. By statement (f) of YM-R12, 1 − r_k = 2 Σ w_e over the flux sectors e with k·e odd, with weights w_e ≥ 0; if k has m nonzero entries, k·e is odd only if e is odd along at least one of them, hence

  ```text
  1 − r_k ≤ Σ_{j : k_j = 1} (1 − r_{e_j}) ≤ m ε      when 1 − r_{e_j} ≤ ε for each long axis j.
  ```

  For ε ≤ 1/3 this gives r_k ≥ 1 − mε ≥ 0, and the eight-sector expression of the packet is at least (1 + 3(1 − ε)² + 3(1 − 2ε)² + (1 − 3ε)²)/8 = 1 − 3ε + 3ε². That is at least e^(−1/45) when ε ≤ (3 − √(12e^(−1/45) − 3))/6 ≈ 0.00738017617, and then 1 − r_k ≤ 3ε < 0.022141 for every k. So a one-plane bound of that strength, on the seed box, would meet both flux conditions of the packet. This was pointed out by the review (finding 21); the union bound and the algebra were rechecked here; they rest on YM-R12 (f), a program note without review by a person. The first version said that the second flux condition "cannot be addressed" from the papers; that was an overstatement.
- *Outside the subject of T.* The flux conditions are necessary for the seed only. They do not bound the purity inside a flux sector, the nonzero-momentum sectors or the invariant sector (YM-R12 §1).
- *Model.* SU(2), plaquette weight `exp[(β/2) χ_{1/2}(U_p)]`, β = 4/g², T (2.1); d ≤ 4; periodic in all directions.
- *Lattices.* Sides L_μ need not be equal (T p. 4). V.1 and V.2 are statements for a finite Λ at a depth n ≥ n_0(β) and a given bare coupling: every side must be a multiple of b^n, and the proofs of II.1 and IV.2 in Appendix A are written for coarse sides L^(n)_μ = 2^(m_μ) (T p. 35). The seed box (N, 2N, 2N, 2N) meets this only for N in a suitable sequence, for example N = 2^m·2^n for b = 2, and only if a depth n ≥ n_0(β) still leaves a coarse lattice. The shape alone gives no room: at a running cutoff the room depends on n_0(β(a)), which T does not estimate (item (b)).
- *Limit.* The inequality T (5.23) is claimed on each such finite lattice. The area law T (6.2), (6.12)–(6.14) is an asymptotic form at fixed β for tori that are large relative to the coarse mesh b^n a, with the corrections of T (6.13). T's sentence that "the large volume limit exists" (p. 31) replaces α∗_Λ by a lattice-independent part with reference to T (3.40). GAP: T (3.40) concerns the tuned value at a fixed t; the dependence of α∗_Λ on the volume, which a common thermodynamic coefficient in T (6.14) needs, is not controlled in T (review, finding 22; §3.3). No continuum limit at fixed physical volume is considered; §6.3 of T discusses only the function g(a) at fixed string tension.
- *Reading on the seed box.* In T (6.2) and T (6.12), L = L_3 L_4 and A = L_1 L_2 are lengths of the fine lattice: on the seed box L = 4N² and A = 2N², and σ̂A = 2x² when σ̂ = a²σ. The count of planes on the coarse lattice, L^(n)_3 L^(n)_4, belongs to the leading polymer term T (6.10)–(6.11); the passage between the two is the term O(n/A^(n)) of T (6.13). (The first version attributed the coarse count to T (6.12); corrected after finding 22.) Formally, T (6.12) on the seed box reads F^(−) = 4N² exp(−σ̂_Λ·2N²), with exponent 2x² up to the corrections of T (6.13), which is the exponent of the single-flux estimate e^(−(2x² − π/6)) in the third addendum of `notes/YM-N08-winding-scaling.md` without the π/6 term. This is a formal reading only: T (6.12) is an asymptotic statement at fixed β for large lattices, a different limit from fixed x with a → 0.

**(b) Would a complete version bound 1 − r_k on a box of fixed physical size, uniformly in the lattice spacing?** Not as it stands. A complete V.1–V.2 is a family of statements at fixed bare coupling. The uniform bound would need two further inputs that the three papers do not contain. Whether they can be supplied is not decided in this note.

What a complete version would give:

1. For each β and each admissible Λ with n ≥ n_0(β), the inequality `1 − R ≤ 1 − ρ(c^U(n))` on Λ^(n), T (5.22), whose right side is computable by the algebraic recursion T (2.19)–(2.22) followed by a strong-coupling expansion on Λ^(n). For one lattice and one β this has the form of the first flux condition for r_1.
2. As the lattice grows at fixed β, the area law T (6.12) for the vortex free energy and, through T (6.4), for Wilson loops.

What the uniform bound would need in addition:

1. *Room.* A bound on the length a·b^(n_0(β(a))) along the line β(a) of constant string tension, so that the box of fixed physical size contains a coarse lattice of depth n ≥ n_0 at every lattice spacing. T says that n_0 grows without bound with β for a prescribed coefficient target (p. 33: "for β → ∞, one necessarily has n → ∞ in order for, say, the leading upper bound coefficient c^U_{1/2}(n) to reach any prescribed value < 1") and gives no rate relative to log_b(1/a). GAP: such a bound is not in T, and nothing in T implies one.
2. *Uniform strength.* A bound on 1 − ρ(c^U(n)), uniform in a, on the coarse boxes then available, which at fixed physical size have a bounded number of coarse sites per side. T §6.3 calibrates g(a) by the string tension and illustrates the flow of the upper-bound coefficients; it does not estimate the twist ratio in a fixed physical volume along that trajectory. GAP.

A conditional heuristic, retained as such (it is not evidence for or against a uniform bound). T (6.24) gives the one-loop coefficient b_0 = (1 − 1/b²)/(24 ln b) = 0.04508 for b = 2, against 11/(24π²) = 0.04644. If (i) the exact coupling at fixed string tension runs with 11/(24π²), which T (p. 34) calls "RG lore" and places "outside the scope" of the paper, (ii) the comparison flow obeys T (6.24) over the whole range, and (iii) only leading logarithms are kept, then after the log_b(ξ/a) steps that reach a fixed physical length ξ the coupling 1/g² of the comparison model at that length exceeds a constant by `2 (0.04644 − 0.04508) ln(ξ/a)`, that is by 0.0019 more for each halving of a, and the length at which the comparison model reaches a given coupling drifts like (ξ/a)^0.030. None of (i)–(iii) is established. In particular T (6.24) is the MK illustration (the constant contains no r), whereas V.1 uses r = 1 − ε; by T (3.3), −ln c^U_j(n, r) = r·(−ln c^U_j(n, 1)) at the same input, so the modified flow differs from the MK flow at every step, and T gives no running or crossover estimate for it. T (3.42) orders the coefficients step by step and bounds no flow time (review, finding 23).

Withdrawn. The first version contained a third item, which read T (2.36) as a necessary condition for V.1 and concluded that V.1 "says nothing about a box with x below about 2.7". That inference was wrong (review, finding 24, checked against T pp. 9–10, 27 and 47): II.2 with T (2.36) is a sufficient criterion for the decay of the norm under further decimations with r = 1; T's remark on p. 10 compares it with "commonly stated conditions", which are themselves sufficient conditions and not the convergence radius required in V.1; Appendix D changes the power of the recursion for r ≠ 1; and the conversion to a length used only the leading term of T (6.14). No exclusion of the measured window follows. What remains is the GAP of §3.3: "sufficiently small" is not quantified, so T assigns no physical value to the smallest admissible box.

**(c) Is the step attacked by Ito and Seiler needed for such a bound?** It is the route of T's main line, but it is not logically necessary; a weaker one-sided statement would do, and T proves neither.

- The flux part of the seed needs a lower bound on r_1 = R, the half T (5.22) of V.2. The upper half is IV.1 with the zero lower coefficients.
- Main line of T: T (5.22) from V.1, that is from the common tuned value of T (5.14) (IS (3.2) in the one-step form), with T (5.16) and T (5.21).
- Alternative in T: T (C.13)–(C.14) give T (5.22) from one admissible t_I with α_h(t_I) < α⁺_h(t_I), with IV.5 and T (5.24), and without a common tuned value. By §3.5(iii) the common value exists only in case 1, while the bound holds in cases 1 and 2. The step is therefore sufficient and not necessary. (The first version said that the step "is the bound"; withdrawn after finding 19.)
- T proves neither: V.1 lacks the bracketing of §3.5(v), and the one-sided hypothesis is left open on T p. 46. Without either, T has only 0 < R ≤ 1, T (4.5), (5.3), and the closeness of the two tuned parameters, T (5.6), (5.12), which T itself says does not determine the ratio (p. 25).
- The other part of what IS attack, the sign condition T (5.15)–(5.16), is used in both routes (in T (5.21), and through T (5.24) in T (C.14)), on Λ^(n) only.
- Two further inputs of the lower bound are also unproved in T: the flow T (3.43) for r = 1 − ε, and T (5.15) at strong coupling (§3.3, GAPs).

**Bearing on route R2.** T, with V.1–V.2 granted, makes statements at fixed bare coupling. For the flux part of the seed three things beyond the papers would be needed: the exclusion of case 3 of §3.5 or a direct proof of T (5.22); room for a coarse lattice in the box of fixed physical size at every lattice spacing; and a uniform bound on the comparison ratio there, of strength 1 − r_1 ≤ 0.00738 if the several-plane conditions are to follow from the union bound. Nothing in this note shows that these are unobtainable, and nothing in the papers supplies them.

### 3.8 Consolidated GAP list

1. T: no bracketing of Ψ(1, ·) on the admissible interval. Missing for V.1: that it vanishes or changes sign there. Missing for the route of T (C.13)–(C.14) to the lower bound T (5.22): one admissible t_I with α_h(t_I) ≤ α⁺_h(t_I), that is the exclusion of case 3 (§3.5; conjectured).
2. T, IS, Reply: no written proof of T (5.15) = IS (3.5) at strong coupling on a finite lattice.
3. T: the flow T (3.43) of c^U_j(n, 1 − ε) to strong coupling from every β, d ≤ 4, is asserted, not proved; IS cite their ref. [5] for r = 1 (not opened).
4. T: "sufficiently small" in V.1 is not quantified.
5. T: no estimate of a·b^(n_0(β)) in physical units; no statement at fixed physical volume; no uniform bound on the comparison ratio on coarse boxes of bounded size.
6. T: no control of the volume dependence of α∗_Λ behind the "lattice independent part" of p. 31.
7. T, IS, Reply: no direct statement on twists in more than one plane; the indirect bound of §3.7(a) holds on the symmetric seed box and rests on YM-R12 (f).
8. Program: no statement, in the files read here, of the block identity for a twisted input or of a sector-compatible coarse twist.
9. Whether the abelian reductio of IS survives the restriction to r = 1 − ε that the Reply insists on was not decided here. Remark (conjectured): by §3.5(iii)–(v) the sign condition T (5.15), which T's footnote 10 says is available for abelian systems, gives neither V.1 nor the exclusion of case 3; so for an abelian group the argument can fail at that point whatever the value of r.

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

Revision of 2026-12-06: no network was used. The same local copies (same SHA-256) were reopened at the places named by the review: IS pp. 6–9; T pp. 9–10, 17–18, 22, 26–31, 33, 45–47; Reply p. 1. Page locations in the text copy were found with an `awk` count of form feeds.

Arithmetic, one line of `awk` in double precision (the review reports the same values from an independent computation with 50 digits, which was not rerun here): (1 − 1/4)/(24 ln 2) = 0.04508422; 11/(24π²) = 0.04643888; 2·(0.04643888 − 0.04508422)·ln 2 = 0.00187795; 0.04643888/0.04508422 − 1 = 0.03004723; e^(−1/45) = 0.97802287; 1 − √(2e^(−1/45) − 1) = 0.02222408; (3 − √(12e^(−1/45) − 3))/6 = 0.00738018, at which 1 − 3ε + 3ε² = 0.97802287; scalar illustration of §3.5(ii): ρ(0.25) = 0.8, ρ(0.75) = 0.6. The numbers of the withdrawn estimate (0.002885, 0.000721, 7.235, 2.690) evaluate T (2.36) for b = 2, d = 4, r = 1 and the leading term of T (6.14); they support no statement of this note.

Plan files read: `06-AGENT-PROTOCOL.md`, `tasks/YM-R06.md`, `notes/YM-R01-n1-digest.md` (for the format: its first half and its list of sections), `01-WHAT-OPENAI-PROVED.md`, `notes/YM-R12-symmetry-sectors.md`, `README.md`, and the lines of `notes/YM-N08-winding-scaling.md` that state its result and its third addendum. For the revision: `notes/YM-R04-R06-codex-review.md` (Result, Labels, part B, reproducibility), `notes/YM-R05-unit-scale-class.md` (to the end of the section on quantified constraints), and `notes/YM-Q07-topology-double-check-codex.md` (Result and the two-period lemma).

## 4. Not done / not checked

- No repair of the argument was attempted, as the packet requires.
- §3.5(ii)–(vi), §3.6 and §3.7 as restated on 2026-12-06 are unreviewed. They were checked by hand only; no numerical test on a small lattice was made.
- The Lean locator given by the review in finding 20 was not opened. The scope of the block identity is taken from YM-R05, which itself reports a Lean statement at another pin; the attribution of that identity to a particular submission was not checked.
- The union bound of §3.7(a) rests on statement (f) of YM-R12, and the rounded seed constant on the block inequality for the purity; YM-R12 (a)–(f) were not re-derived beyond the two-line arguments quoted, and that note has no review by a person.
- The proofs in Appendices A, B and D of T were read and not verified line by line. In particular the reflection-positivity arguments (A.1)–(A.10), the convexity argument (A.14)–(A.18) and the norm bound (D.4) were not re-derived.
- References not opened: T's refs. [5], [6] (Migdal; Kadanoff), [7], [12] (the 1983 letter in which T (5.22) "was first stated"), [15] (source of T (6.4)), [16], [17] (strong-coupling and cluster expansions); the ref. [5] of IS (their Theorem 2.1); the ref. [2] of the Reply (a 2007 proceedings contribution, arXiv:0710.1894).
- No search was made for later literature on this dispute. Only the three abstract pages and the three PDFs were requested.
- The conversion between β = 4/g² of T (2.1) and the coupling convention of the program was not made.
- The seed constants of the packet addition (the eight-sector formula, the measured window) were taken as given.
- T (6.4) with T (6.3) reads ⟨χ_{1/2}⟩ ≤ [(1 − R)/2]^(S/A). `notes/YM-R12-symmetry-sectors.md` §5 quotes a bound of the same family, from another paper, without the factor 1/2 inside the bracket, and YM-Q07 quotes it from memory with a prefactor 2 for a normalized loop. These were not reconciled; the common source (T's ref. [15]) was not opened.
- The conditional heuristic of §3.7(b) rests on three assumptions listed there, none of which was checked.

## 5. Questions for the strategist

1. By §3.5 the item open for the lower bound is the comparison R ≥ ρ(c^U(n)), T (5.22), or the exclusion of case 3. T's footnote 11 dates T (5.22) to a 1983 letter. Should a packet open that letter and the later papers of the same author with Kovács, to record whether the inequality is stated as a theorem, a conjecture or a numerical observation?
2. The inequality can be tested at low cost: the recursion T (2.19)–(2.22) is algebraic, and the twist ratios r_1 of the seed boxes are being measured. Is a comparison of the measured r_1 with the decimated ratio on a small coarse lattice wanted? It would also show whether the sufficient one-plane target 1 − r_1 ≤ 0.00738 (§3.7(a)) is within reach near x = 2.
3. Is a sector-compatible version of the block kernel wanted, that is a statement identifying the push of a twisted Wilson measure with a twist of the unit-scale density (§3.6)? Mass preservation alone transports each r_k; the identification is what would make the flux part of the seed a statement about the unit-scale density.
4. On GAP 3: by T (3.3) each step with r < 1 multiplies −ln c^U_j by r relative to the MK step at the same input. With the large-β form −ln c_j ≈ 2j(j+1)/β (from memory, unverified) this is β → β/r, a multiplicative increase that would outweigh the additive decrease 1/4 per MK step of T (6.24) (b = 2) once β exceeds about 1/(4ε). If that is right, ε must be taken smaller as β grows, which bears on the claim of structural stability and on any uniformity in a. It supports no statement of this note. Is a check wanted?
5. For route R2: on the reading of §3.7 the argument of T, even if completed, gives statements at fixed bare coupling, and three further inputs would be needed for the flux part of the seed. Is that sufficient to rank R2, or is a second review of the restated §3.5 wanted first?

## 6. Review by Codex and what was changed

The review is `notes/YM-R04-R06-codex-review.md`, part B. Every claim of findings 18, 19 and 21–24 was checked against the local copies of the three papers at the places the review cites; the arithmetic was recomputed. No finding is rejected.

| Finding | Kind | Decision | What changed |
|---|---|---|---|
| 17 | confirmed | accepted | The chain stands. Added the two scope remarks: IV.4 with the choices T (3.8), (3.9) through T (4.9) (§3.3); the strict sign of T (5.24) rests on the strict inequality asserted on T p. 27 (§3.3, table and V.2). Appendix C §2 is now digested in §3.3. |
| 18 | overstatement | accepted | Result 3–4 and §3.4 restated: IS (3.2) is the one-step, r = 1 form of the problem and IS (3.3) the equality of Z⁺/Z; IS's continuation remark is a possible obstruction under the opposite sign, not located on the branch, and is no longer rendered as "not shown to be bounded"; the reductio is marked as stated for r = 1; the Reply "grants" instead of "concedes", with its p. 1 sentence quoted; a list of what the Reply does not contain was added. |
| 19 | error | accepted | The identity is kept. Result 5, §3.5, §3.7(c) and GAP 1 restated: V.1 ⟺ R ∈ ρ_n(α_h(I)); the bracket T (5.23) gives only an α∗ in [0, 1]; three cases; T (5.22) from the one-sided hypothesis of T (C.13)–(C.14); room needed for T (C.3) and T (5.9); the pointwise order estimate replaced by an integrated identity. Withdrawn: "the same statement", "it is equivalent to it", "it is the bound". |
| 20 | confirmed | accepted | Verdict of §3.6 kept. The reason taken from the abelian reductio was dropped and replaced by an argument internal to T; the paragraph on twisted inputs now separates mass preservation, which holds for any normalized kernel, from the identification with a coarse twist; scope of the block identity cited from YM-R05. Not verified: the Lean locator of the review. |
| 21 | overstatement | accepted | §3.7(a), Result 8, GAP 7: the indirect bound 1 − r_k ≤ mε, the purity bound 1 − 3ε + 3ε², the thresholds 0.02222408 and 0.00738018. Withdrawn: that the second flux condition "cannot be addressed". |
| 22 | error | accepted | §3.3 (confinement) and §3.7(a): admissibility needs a suitable sequence of sizes and room for the depth, not the shape alone; the prefactor of T (6.12) is L_3 L_4 in fine lattice units and the coarse count belongs to T (6.10)–(6.11); the fixed-β limit is distinguished from fixed x; new GAP 6 on the volume dependence of α∗_Λ. |
| 23 | gap | accepted | §3.7(b) and Result 9: the second required input (uniform strength on the available coarse boxes) added; the one-loop numbers kept as a conditional heuristic with its three assumptions; T (6.24) identified as the MK illustration, with T (3.3) for r < 1; the answer to (b) no longer rests on the numbers. |
| 24 | error | accepted | The exclusion "x below about 2.7" is withdrawn in §3.7(b), in the paragraph on route R2, in §3.9, §4 and §5. Reason as in the finding: T (2.36) is a sufficient criterion for r = 1, not a necessary condition for V.1. One locator of the finding differs from what was found: Appendix D of T is on pp. 46–47 of version 1, not 47–48; its content is as the finding says. |

Not verified in this revision: the Lean locator of finding 20; the review's 50-digit computation (the values were recomputed in double precision and agree to the digits printed); the statements of YM-R12 and YM-Q07 beyond the lines used.
