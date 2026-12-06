# YM-G03 — The gauge fourth variation: is there a positive square? (second, independent derivation)

- Author: Claude Opus 5.5 (session claude-fable52), second derivation of the packet run twice by two model families.
- Date: 2026-12-06. Base: master 63b204f.
- Independence: this note, the code and the recorded output (commit 1 of this packet) were written without opening the first derivation or any of the files the brief lists as closed. One accidental exposure, of names only: a listing of `PLAN/ledger/evidence/` (taken to find the conventions for evidence folders) printed the directory name `YM-G03` among its siblings; nothing inside it was listed or read.
- Status: unreviewed.
- Code: `PLAN/ledger/evidence/YM-G03-second/` (Rust; exact rationals; `run.sh`; recorded output `output.txt`).

## Result

1. The O(3) case of N1 §2 is reproduced exactly by the same code: (2.10) at fourth order in all 16 multilinear coefficients, (2.11), (2.12), (2.14) and the identities of Lemma 2.1, on a path with two pinned and two integrated spins, order by order in b through b⁶.
2. A change of link variables U_ℓ ↦ U_ℓ e^{A_ℓ} produces the configuration-dependent plaquette twist B^U(A)_p = log(U_p(U)⁻¹ U_p(Ue^A)), whose linear part is the covariant coboundary d_U A. No configuration-independent substitution acts nonlinearly on plaquette twists: the only ones that map plaquette twists to plaquette twists act by M_p ↦ ±g⁻¹M_p g (Lemma A, §3).
3. The quadratic identity the packet assumes, ⟨H₂(dA,dA) + X(dA)²⟩ = 0, is false. On the one-cell torus T1, with d = d_U and A = (a on U, c on V), its left side is λ(b)(|a|² + |c|² − a·c) with λ(b) = −b/3 + b²/36 + b³/72 − 31b⁴/8640 + O(b⁵) (exact), and λ(1) = −0.2955462582 (error ≤ 8.1·10⁻⁹). The exact identity carries the extra term ⟨X(Σ_{i<j}[κ_i,κ_j])⟩. On the 2×1 torus T2 the untransported coboundary gives D²W(dA e₁, dA e₁) = −(b²/8)η² + O(b⁴) ≠ 0.
4. Fourth order, pattern (e₁,e₂,e₁,e₂): the mixed fourth-order coefficient does not cancel. Both the change-of-variables twist B^U and its exact analogue C^U of N1's B in (2.10) have nonzero mixed fourth derivative at a rational configuration of T1 (exact values in §5), and nonzero 13- and 24-coefficients; all three vanish only at U = 1. N1's half-turn argument degenerates into the identity 1 = 1. At order b the extra terms in the gauge form of (2.14) are E[τ(U_p C₁₂₃₄)] = 3.62962962962963 (98/27) and E[τ(U_p sym(C₁₃C₂₄))] = −0.13888888888889 (−5/36) for the test fields of §5.
5. Item 2: **absent (counterexample)**. On T1 (and T2) the direct analogue of (2.15) and of Proposition 2.2 asserts R(Q,Q̄) ≤ 0 for the commutator field Q of the link function f = (1 on U, i on V), all of whose costs vanish; in fact R(Q,Q̄) = 16 r₁(b) with r₁(b) = b/4 + 7b²/144 − b³/144 + … > 0 (r₁(1) = 0.2906055116).
6. Valid source families: the only configuration-independent ("rigid") deformations of the Wilson weight on which link substitutions act are corner twists (insertions at the four corners of each plaquette). For them N1's identities (2.10)–(2.14), Lemma 2.1 and the square (2.20) hold verbatim (checked exactly on T1), but every corner lies at one lattice vertex, so the commutator classes obey ‖[Q]‖² ≤ C_d‖T‖²_HS (Lemma B) and the N1 inequality cannot improve on the trivial bound (2.6). The mechanism of N1 does not transfer through any rigid source family.

## Labels

1. **reproduced** (known identities of N1 recomputed; exact; evidence `output.txt`, section `o3`).
2. Definition of B^U and its exactness: standard (Haar invariance). Lemma A: **conjectured** (natural-language proof in §3; new statement).
3. The T1 and T2 values: **conjectured** under the README taxonomy (exact computations by a named check, two independent methods agree, review by a second model family owed). The failure of the assumed identity rests on the exact b¹ coefficient −1/3, which I also derived by hand (§4).
4. Pointwise values: exact (rational arithmetic), **conjectured** pending review. The averaged values: quadrature exact up to rounding for polynomials of the integrand's degree, two rules agree to 3·10⁻¹⁵; **conjectured** pending review; the rational forms are identifications, not proofs.
5. **conjectured** (exact computation; the inequality reading in §6 is mine).
6. Corner identities on T1: **conjectured** (exact check, review owed). Proposition C and Lemma B: **conjectured** (natural-language proofs in §7).

## Evidence

Commands (from the repository root; the crate depends on `Rust/qft-symbolics` by relative path and builds offline):

    bash docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03-second/run.sh > docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03-second/output.txt

All computations are in Rust. One shell command invoked `python3` with an empty script by mistake while editing a source file; it computed nothing. The orientation and base-point convention is the one already recorded in `PLAN/notes/conventions.md` ("Plaquette variations in YM-G03"); I did not change that file.

Sections can be run separately: `run.sh o3 pointwise second rule second-quad finite-b chars corner fourth-real fourth`. The recorded output is `PLAN/ledger/evidence/YM-G03-second/output.txt`; every number in this note is printed there. Total time about seven minutes on twelve cores; the quadrature sections dominate.

What each section computes:

| Section | Method | Content |
|---|---|---|
| `o3` | exact rationals, sphere moments | N1 (2.10), (2.11), (2.12), (2.14), Lemma 2.1, gradient invariance |
| `pointwise` | exact rationals | B^U, C^U at rational configurations of T1 and T2; κ-factorization; joint equivariance |
| `second` | exact rationals, (W,V) variables | second-variation series on T1 through b⁴ |
| `rule` | f64 vs exact | exactness of the S³ quadrature on all monomials of degree ≤ 10 and ≤ 18 |
| `second-quad` | f64, (U,V) variables | second method for the `second` moments (difference ≤ 1.7·10⁻¹⁶) |
| `finite-b` | f64 with error bound | second-variation terms at b = 1/2, 1, 2 |
| `chars` | exact character expansion | ⟨τ⟩, responses r₁, r₂ on T1, T2; checked against quadrature |
| `corner` | exact rationals | corner twists on T1 |
| `fourth-real`, `fourth` | f64, exact-degree rules | fourth-order averages at order b |

Sources opened in this session:

- N1 at `openai/math@3344da5` (the files of N1 are identical at the program's recorded pin 4eaee87: `git diff --stat 4eaee87 3344da5 -- <N1 directory>` is empty). Paths below abbreviate `preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex` as `rotation.tex`.
  - (2.1): `openai/math@3344da5:rotation.tex:29-35`; (2.2), (2.3): `:48-63`; (2.4): `:65-71`; Lemma 2.1 with (2.5), (2.6): `:73-90`, proof and the unnumbered second-variation identity `:92-115`, display at `:98-100`.
  - Proposition 2.2, (2.7)–(2.9): `:119-152`; (2.10)–(2.12): `:161-201`; (2.13)–(2.15): `:203-241`; (2.16), (2.17): `:243-260`; (2.18)–(2.20): `:263-294`; (2.21), (2.22): `:296-310`.
- `PLAN/notes/YM-R01-n1-digest.md` §2 (mechanism and the label concordance); `PLAN/notes/conventions.md` (the plaquette convention used here); `PLAN/tasks/YM-G03.md`; `PLAN/03-MASS-GAP-STRATEGY.md` §5 R1.
- `Rust/qft-symbolics/src/sphere.rs:57-86` (`sphere_monomial_average`, the exact moments used for S² and S³).

## Not done / not checked

- Packet item 4 (power counting at dyadic frequencies in a container) is not done. The identity it would estimate does not exist in the direct analogue (§§5–6), and for the only rigid family Lemma B makes the counting moot. GAP: a power count for a configuration-dependent family would need a bound on the commutator corrections of §4 in terms of the local field strength; I have none.
- The averaged fourth-order values (§5) come from quadrature that is exact for polynomials of the degree I bound in §5; the bound is an argument, not a computation. The rational forms (−20/27, 98/27, −5/36, −257/24, 163/24, −23/54) are identifications of 15-digit values, not exact computations.
- Complex test families were not run; the summed form with f and f̄ is reduced to real multilinear components by hand (§6). The square (2.20) was not evaluated separately in the gauge case (it is algebraic, §6).
- No lattice with pinned boundary links, no single cube, nothing in three or four dimensions. The counterexample of item 5 uses link fields that are closed but not exact on the torus (§6); I did not decide whether the direct analogue fails with pinned boundaries.
- Lemma A is proved only for substitutions by left and right multiplication with fixed elements and termwise preservation of the plaquette terms; Proposition D (§7) uses a standard elliptic fact I quote from memory.
- Review by a different model family: owed.

## Questions for the strategist

1. Route R1 as stated in `03-MASS-GAP-STRATEGY.md` §5 assumes that plaquette twists dA "with parallel transport" give Ward identities of N1's type. This derivation finds that the only exact, configuration-independent identities are carried by corner twists and give no gain (Lemma B). Should R1 be demoted unless someone proposes a configuration-dependent family with an extra a priori estimate (for example from weak-coupling smallness of plaquette fluctuations)?
2. Is a pinned-boundary version of item 5 wanted (a lattice where all closed link fields vanishing on the boundary are exact)? The cost is a lattice with at least two interior links per plaquette direction.

---

## 1. Conventions and objects

As in `PLAN/notes/conventions.md`: SU(2) is the group of unit quaternions, e₁, e₂, e₃ = i, j, k (e_j = −iσ_j), e_a e_b = −δ_ab + ε_abc e_c, [e₁,e₂] = 2e₃; τ = ½ Re tr is the real part of a quaternion. The plaquette based at x in the plane μ<ν is U_p = U_{x,μ} U_{x+μ,ν} U_{x+ν,μ}⁻¹ U_{x,ν}⁻¹; a twist is inserted on the right, in the frame of x. The weight is exp(Σ_p b_p τ(U_p)) against Haar measure. For a plaquette field B = (B_p) in su(2),

H(B) = Σ_p b_p τ(U_p(e^{B_p} − 1)),  W(B) = ⟨e^{H(B)}⟩,

the direct analogue of N1 (2.1) (`rotation.tex:29-35`). Its derivatives at B = 0 are X(B) = Σ_p b_p τ(U_p B_p) and H_k(B₁,…,B_k) = Σ_p b_p τ(U_p · sym(B₁⋯B_k)), with |τ(U_p e_{g₁}⋯e_{g_k})| ≤ 1, so the local coefficients obey the bound of (2.2) with β. By gauge invariance at the base point, ⟨U_p⟩ is a scalar, so DW(0) = 0.

Lattices. T1: one vertex, links U (direction 1) and V (direction 2), U_p = UVU⁻¹V⁻¹. T2 (2×1 torus): vertices o, o′; links X: o→o′, Y: o′→o (direction 1), V₀, V₁ the direction-2 loops at o, o′; p₁ = XV₁X⁻¹V₀⁻¹ (base o), p₂ = YV₀Y⁻¹V₁⁻¹ (base o′). On T1 each link occurs once with each orientation in U_p, so the untransported coboundary of every link field is zero; this is why T2 is added.

Parameter ring. All mixed derivatives are computed as coefficients in R[t₁,…,t₄]/(t₁²,…,t₄²): the coefficient of t_S in f(Σ t_r A_r) is the mixed derivative D_S f. Elements without constant term are nilpotent of order five, so exp and log are exact finite sums; quaternions and 3×3 matrices are used as non-commutative coefficients.

## 2. The O(3) acceptance check

Graph: path p₀ – s₁ – s₂ – p₃ with pinned spins p₀ = (2,1,2)/3, p₃ = (2,3,6)/7, integrated s₁, s₂ ∈ S², edge weights (1, ½, 2)·b. Generators a, b, c (cross product with the coordinate vectors), checked [a,b] = c. Four vertex functions vanishing at the pinned ends, f₁ = (0,1,2,0), f₂ = (0,3,−1,0), f₃ = (0,−2,½,0), f₄ = (0,2,−3,0), with generators (a,b,a,b). The engine computes W for any edge twist as a b-series through b⁶ with exact sphere moments.

Results (section `o3`), all exact:

- (2.11): B_e = log(e^{F_x}e^{F_y−F_x}e^{−F_y}) has no linear term and D_{rs}B_e = S(f_r,f_s)_e [g_r,g_s] on every edge for all six pairs. **PASS**
- (2.12): D₁₂₃₄B_e = 0 on every edge. **PASS** The four third-order coefficients of B on the middle edge are nonzero, so B is not merely quadratic.
- (2.10) at fourth order: W(dF) and W(B) agree in all 16 multilinear coefficients through b⁶. **PASS**
- (2.14): D⁴W(u₁a,u₂b,u₃a,u₄b) = (77/216)b³ − (539/4320)b⁵ − (3124/127575)b⁶ + O(b⁷), equal to the sum of the pairings 12|34 = (35/108)b³ − … and 14|23 = (7/216)b³ − …. **PASS**
- Lemma 2.1 display (`rotation.tex:98-100`) for g = a and g = c, and gradient invariance R(h, df) = 0. **PASS**; D²W(hc,hc) = −b³/108 + … ≠ 0 shows the checks are not vacuous.

(2.14) is checked with real, independent f₁,…,f₄; the complex form in the paper follows by multilinearity.

## 3. The twist that is a change of variables

**Definition.** For a link field A = (A_ℓ) in su(2), the substitution U_ℓ ↦ U_ℓe^{A_ℓ} preserves Haar measure and turns the untwisted weight into exp(Σ_p b_p τ(U_p(Ue^A))). Writing U_p(Ue^A) = U_p(U)e^{B^U(A)_p},

B^U(A)_p = log(U_p(U)⁻¹U_p(Ue^A)),  ⟨e^{H(B^U(A))}⟩ = 1 for every A,

exactly (no smallness is needed if e^{B} is used instead of B). This is the object I take for the packet's "B = dA with the appropriate parallel transport". On T1, with a = A_U, c = A_V, the factorization U_p(Ue^A) = U_p e^{κ₁}e^{κ₂}e^{κ₃}e^{κ₄} holds with

κ₁ = Ad(VUV⁻¹)a, κ₂ = Ad(VU)c, κ₃ = −Ad(VU)a, κ₄ = −Ad(V)c,

(checked exactly at a rational configuration, all 16 coefficients, section `pointwise`). Hence B^U(A) = BCH(κ₁,…,κ₄) = L + Γ + O(A³), with linear part L = d_UA = Σκ_i (the covariant coboundary) and Γ = ½Σ_{i<j}[κ_i,κ_j]. At U = 1, L is the untransported coboundary, which is zero on T1, and B¹(A) = log(e^{a}e^{c}e^{−a}e^{−c}) = [a,c] + O(A³).

B^U depends on the configuration. It is not a twist in the sense of W(B) with B fixed; W(B^U(A)) means ⟨exp H(B^U(A))⟩ with B^U evaluated at the integrated configuration.

**Lemma A (no rigid nonlinear identity for plaquette twists).** Let every plaquette have four distinct links (all side lengths at least 2). Let fixed L_ℓ, R_ℓ ∈ SU(2) and plaquette twists M_p, M′_p satisfy τ(U_p(LUR⁻¹)M_p) = τ(U_p(U)M′_p) for all configurations U and all p. Then L_ℓ = ε_ℓ g_x, R_ℓ = ε′_ℓ g_y for ℓ = (x,y), with signs ε, ε′ and a vertex function g, and M′_p = ±g_{x_p}⁻¹M_p g_{x_p}.

*Proof.* Write the plaquette as U₁U₂U₃⁻¹U₄⁻¹. After substitution it reads U₁c₁U₂c₂U₃⁻¹c₃U₄⁻¹c₀ up to cyclic order, with c₁ = R₁⁻¹L₂, c₂ = R₂⁻¹R₃, c₃ = L₃⁻¹R₄, c₀ = L₄⁻¹M_pL₁. Since SU(2) spans ℍ, the map X ↦ (U ↦ τ(UX)) is injective. Setting U₂ = U₃ = U₄ = 1 gives c₁c₂c₃c₀ = M′_p. Setting U₃ = U₄ = 1 gives τ(U₁c₁U₂Y) = τ(U₁U₂c₁Y) with Y = c₂c₃c₀ invertible, so c₁U₂ = U₂c₁ for all U₂ and c₁ = ±1; likewise c₂, c₃ = ±1 by cyclic relabeling. So at every non-base corner the two link-end elements agree up to sign. At a vertex v, the non-base corners of the plaquettes based at v−μ, v−ν, v−μ−ν join the link ends (+μ,−ν,−μ,+ν) at v into one chain for every pair μ<ν, so all link-end elements at v agree up to sign; call the common value g_v. Then M′_p = ±g_{x_p}⁻¹M_pg_{x_p}. ∎

So the rigid symmetries of plaquette twists act on B by Ad(g) and central signs: linearly. There is no rigid analogue of (2.10), in which a linear twist dF is equivalent to a quadratic twist. Every Ward identity for plaquette twists from a change of link variables is of the configuration-dependent form above. (The central signs give the Z₂ 't Hooft twists; they are discrete.)

## 4. The second variation

Differentiating ⟨e^{H(B^U(tA))}⟩ = 1 twice at t = 0, with B^U(tA) = tL + t²Γ + O(t³):

**0 = ⟨H₂(L,L) + X(L)²⟩ + ⟨X(Σ_{i<j}[κ_i,κ_j])⟩.**  (4.1)

The packet's identity (the analogue of the display at `rotation.tex:98-100`) is (4.1) without the last term. In N1 that term is absent because all rotations share one axis; here a single color e₁ is transported by Ad(VUV⁻¹), Ad(VU), Ad(V) into different directions, so the commutators do not vanish. (4.1) also follows from integrating by parts with the left-invariant field generating U ↦ Ue^{tA}, and the identity ∂_A(d_UA) = 2Γ, which I checked pointwise in the form C₁₂ = −B₁₂ (§5).

**Exact computation on T1** (section `second`). Variables W = VUV⁻¹ and V; (U,V) ↦ (W,V) preserves Haar measure, and in these variables U_p = V⁻¹WVW⁻¹, κ₁ = Ad(W)a, κ₂ = Ad(WV)c, κ₃ = −Ad(WV)a, κ₄ = −Ad(V)c, each of degree at most two in each variable. Exact S³ × S³ moments, series in b through b⁴. For A = e₁ on U:

| quantity | series |
|---|---|
| ⟨H₂(L,L)⟩ | −b/3 − 19b²/36 + b³/12 + 151b⁴/8640 |
| ⟨X(L)²⟩ | 5b²/9 − 5b³/72 − 91b⁴/4320 |
| ⟨X(Σ_{i<j}[κ_i,κ_j])⟩ | b/3 − b²/36 − b³/72 + 31b⁴/8640 |
| assumed left side ⟨H₂ + X²⟩ | −b/3 + b²/36 + b³/72 − 31b⁴/8640 |

(4.1) holds exactly through b⁴. The four cases (e₁,0), (0,e₁), (e₁,e₁), (e₁,e₂) give the invariant quadratic form λ(b)(|a|² + |c|² − a·c), with λ as in Result 3 (the case a·c = 0 shows no cross term, as gauge invariance requires).

Hand check of the b¹ coefficient for A = αe₁ on U: then d_UA = α(Ad(VUV⁻¹) − Ad(VU))e₁ and |d_UA|² = 4α²(v₂² + v₃²), which depends on V only; E_U[τ(U_p)] = 1 − |v⃗|²; so E_Haar[τ(U_p)|d_UA|²] = 4α²E[v₀²(v₂² + v₃²)] = 8α²/24 = α²/3. Since H₂(L,L) = −bτ(U_p)|L|², the b¹ coefficient of ⟨H₂ + X²⟩ is −α²/3, as computed.

**Second method and finite b** (sections `second-quad`, `finite-b`). An independent implementation in the original variables (U,V), with κ_i from the (U,V) formulas, integrated by a product rule on S³ in Hopf coordinates that is exact for polynomials of degree ≤ d (m = d+1 equally spaced angles in each circle, ⌊d/4⌋+1 Gauss–Legendre nodes in s = |u₂|²+|u₃|²; exactness verified on every monomial of degree ≤ 10 and ≤ 18, maximum error 6·10⁻¹⁵). The nine moments E[gτⁿ], g ∈ {H₂, X², X(Σ[κ,κ])}, n ≤ 2, agree with the exact values to 1.7·10⁻¹⁶. At finite b the weight e^{bτ} is split into its Taylor polynomial of order N, integrated exactly, and a remainder bounded by b^{N+1}e^b/(N+1)!; with |H₂|, |X²|, |X(Σ[κ,κ])| ≤ 4 this gives a rigorous bound apart from rounding:

| b | ⟨H₂ + X²⟩ | error bound | second rule (degree +4) |
|---|---|---|---|
| 1/2 | −0.1582246335 | 1.9·10⁻¹⁰ | agrees to 1.1·10⁻¹⁶ |
| 1 | −0.2955462582 | 8.1·10⁻⁹ | agrees to 1.7·10⁻¹⁶ |
| 2 | −0.5031694185 | 5.2·10⁻⁶ | agrees to 1.1·10⁻¹⁵ |

and (4.1) holds to 6·10⁻¹⁶ at each b. The assumed identity therefore fails on T1 at every b computed, not only for small b.

**Untransported coboundary on T2** (section `chars`). For a fixed plaquette field h, the gauge transformation at a base point conjugates only the plaquettes based there, so cross terms between p₁ and p₂ vanish and D²W(he₁,he₁) = −Σ_p h_p² r_p(b), with r_p(b) = b⟨τ(U_p)⟩ − (b²/3)⟨1 − τ(U_p)²⟩ (the response to a twist of one plaquette along a fixed color). On T2 the untransported coboundary of A = (η e₁ on V₁) is h = (η, −η). The character expansion of two-dimensional lattice gauge theory on a closed surface (Euler characteristic 0), E[g₁(U_{p₁})g₂(U_{p₂})] = Σ_J ĝ₁(J)ĝ₂(J)/d_J², with E[cosⁿθ χ_J] = 2⁻ⁿ[C(n,(n−J)/2) − C(n,(n−J)/2−1)], gives r₂(b) = b²/16 − 31b⁴/6912 + b⁶/2048 − … and hence D²W(dA e₁, dA e₁) = −η²(b²/8 − 31b⁴/3456 + …) ≠ 0. These character formulas agree with direct quadrature on T1 (E[τⁿ], n ≤ 4) and on gauge-fixed T2 (six mixed moments) to 10⁻¹⁵. So W(t dA) = 1 fails for the untransported coboundary as well.

A closed form on T1, derived along the way: the class angle θ of the commutator UVU⁻¹V⁻¹ of two Haar elements has density (π − θ) sin θ/π on [0,π] (from Σ_J χ_J/d_J = (π−θ)/(2 sin θ)), so the T1 partition function is Z₁(b) = (e^b − I₀(b))/b. Its logarithmic derivative at b = 1 agrees with the character series to 10⁻⁸ (finite difference).

## 5. The fourth variation along (e₁, e₂, e₁, e₂)

Test fields on T1: A_r = f_r e_{g_r} with (g_r) = (1,2,1,2), link values f_U = (1, −1, 2, 1), f_V = (2, 3, −1, 1); A(t) = Σt_rA_r. Rational configuration U = (1,2,2,4)/5, V = (2,4,5,6)/9.

**The gauge form of (2.10).** N1's B in (2.10) is the twist into which the change of variables turns the linear twist. The exact gauge analogue: the substitution U_old = U_new e^{−F} turns the configuration-dependent linear twist L(F) = d_{U}F at the old configuration into the twist C^U(F) at the new one,

e^{C^U(F)} = e^{B^U(−F)} e^{L^{Ue^{−F}}(F)},  W[L(F)] = W[C(F)],

where W[·] is ⟨exp H(·)⟩ with configuration-dependent arguments. C has no linear term (checked), C = −Γ at second order (checked: C₁₂ = −Γ₁₂ = −B₁₂), and Faà di Bruno gives the analogue of (2.14):

D⁴W[L](A₁,…,A₄) = Σ_{pairings rs|tu} ⟨H₂(C_rs, C_tu) + X(C_rs)X(C_tu)⟩ + ⟨X(C₁₂₃₄)⟩.  (5.1)

N1's proof uses that C₁₃ = C₂₄ = 0 (same generator) and C₁₂₃₄ = 0 ((2.12)), and that the remaining pairings are values of the fixed response R. None of the three holds here.

**Pointwise, exact** (section `pointwise`):

- B^U₁₂₃₄ = (0, 3684410384, −1693748368, −349227712)/110716875 (quaternion components), nonzero.
- C^U₁₂₃₄ = (0, −7550800496, 2493800368, −2613035072)/110716875, nonzero.
- B^U₁₃ = (0, −207296/54675, −39784/10935, 176128/54675) and C₁₃ = −B₁₃, nonzero; likewise B₂₄, C₂₄.
- At U = V = 1: B₁₃ = B₂₄ = B₁₂₃₄ = 0 and C₁₃ = C₂₄ = C₁₂₃₄ = 0; the commutator field is B¹₁₂ = 2(f_{U,1}f_{V,2} − f_{U,2}f_{V,1})e₃ = 10e₃.
- On T2 at a rational configuration, B₁₂₃₄ ≠ 0 on both plaquettes and B₁₂₃₄ = 0 at U = 1.

**Why the half-turn argument fails.** B^U and C^U are equivariant only jointly in the field and the configuration: B^{θUθ⁻¹}(Ad θ A) = Ad θ B^U(A) (checked for θ = e₁). For the pattern, the signs (+)(−)(+)(−) give B^{θUθ⁻¹}(A)₁₂₃₄ = Ad θ B^U(A)₁₂₃₄ (checked): a relation between two configurations, not a vanishing statement. After averaging, the half-turn substitution maps ⟨X(B₁₂₃₄)⟩ to itself, which is the identity 1 = 1. At configurations fixed by both half-turns (U, V ∈ {±1}) the coefficient vanishes, which is the content of N1 (2.12) in this setting.

**Averages at order b** (section `fourth`). The coefficient of b in each term of (5.1) is a Haar integral of a polynomial. Degree bound in (U,V), as functions on S³ × S³: each κ_i is Ad(w) of a constant, with w a word containing at most one U and two V, so it has degree ≤ (2,4); a component of B^U(−F) of parameter weight m is a Lie polynomial in m such factors, of degree ≤ (2m,4m); every component of L^{Ue^{−F}}(F) is Ad(w) of a constant with w = V e^{±c}⋯U⋯ (the inserted exponentials are constants), of degree ≤ (2,4). A component C_S is a sum of products of such components with total weight |S|, so it has degree ≤ (2|S|, 4|S|), and τ(U_p ·) adds (2,2). Hence all integrands have degree ≤ (10,18), and the Hopf rule with degrees (10,18) is exact up to rounding. A second rule with degrees (14,22) agrees to ≤ 3.2·10⁻¹⁵.

| term at order b | value | rational form |
|---|---|---|
| E[τ(U_p C₁₂₃₄)] (zero in N1) | +3.629629629629628 | 98/27 |
| pairing 13\|24, E[τ(U_p sym(C₁₃C₂₄))] (zero in N1) | −0.138888888888888 | −5/36 |
| pairing 12\|34 | −10.708333333333334 | −257/24 |
| pairing 14\|23 | +6.791666666666667 | 163/24 |
| left side, E[τ(U_p(e^L)₁₂₃₄)] | −0.425925925925925 | −23/54 |
| E[τ(U_p B₁₂₃₄)] (change-of-variables twist) | −0.740740740740740 | −20/27 |

The order-b identity E[τ(U_p(e^L)_S)] = E[τ(U_p(e^C)_S)] holds for all 16 subsets S to 7.8·10⁻¹⁶, which checks (5.1) and the code. The extra terms 98/27 − 5/36 = 377/108 are not small next to the N1-type pairings.

**One real link function** (section `fourth-real`): A₁ = A₃ = fe₁, A₂ = A₄ = fe₂, f = (f_U, f_V) real. In N1 every term vanishes here (S(f,f) = 0 and (2.12)). On T1 at order b, for f ∈ {(1,0),(0,1),(1,1),(1,−1),(2,1),(1,−3)}, the left side of (5.1) is 2/9, 2/9, 2/9, 2, 2, 338/9. A binary quartic is fixed by five values; the fit through the first five predicts the sixth exactly and reads

D⁴W[L](fe₁,fe₂,fe₁,fe₂) = (2/9)(f_U² − f_Uf_V + f_V²)² · b + O(b²),

and the extra terms (C₁₂₃₄ plus 13|24) fit (1/18)(13(f_U⁴+f_V⁴) − 2f_Uf_V(f_U²+f_V²) − 9f_U²f_V²), positive at the six points. These fits are my observations from the printed values, not exact computations of the forms.

## 6. Item 2: candidate square plus remainder

**What survives.** For any family and any linear (possibly configuration-dependent) twist directions with real local coefficients, the expansion (2.19) (`rotation.tex:270-284`) holds pointwise, and the four terms (X₁X₂ + H₁₂)(X₃X₄ + H₃₄), summed over i, j with the pattern (f_i e₁, f̄_i e₂, f̄_j e₁, f_j e₂), equal the nonnegative square

⟨|Σ_i [X(L(f_ie₁))X(L(f̄_ie₂)) + H₂(L(f_ie₁), L(f̄_ie₂))]|²⟩ ≥ 0,

because X(L(f̄e_g)) is the complex conjugate of X(L(fe_g)) when L is real-linear. This is algebra; it is the only sign-definite object.

**What fails.** N1 uses the square through the identity (2.15), R(Q,Q̄) = Σ_{ij}R(S_ij,S̄_ij) − Σ_{ij}D⁴W, where R is the response to a fixed twist along c, and controls the cross terms by gradient invariance of R. In the gauge setting:

(a) *Fixed twists (the direct analogue).* With N1's dictionary taken literally: link functions f_i, untransported coboundaries u_i = df_i, T_pq = Σ_i u_i(p)ū_i(q), commutator field Q = Σ_i S(f_i,f̄_i) where S(f,g) is the e₃-coefficient of D₁₂B¹(fe₁, ge₂) (the configuration-independent commutator field), and R(h,k) = −D²W(he₃,ke₃) for fixed twists. On T1 take one function, f = (1 on U, i on V). Every untransported coboundary vanishes on T1, so T = 0, df = 0, and the right side of (2.8) is zero; S(f,f) = 0 so Σ R(S_ij,S̄_ij) = 0; and Σ D⁴W = 0 because the twist directions are zero. But Q = 2(f_U f̄_V − f̄_U f_V) = −4i ≠ 0 and

R(Q,Q̄) = |Q|² r₁(b) = 16 r₁(b),  r₁(b) = b/4 + 7b²/144 − b³/144 − 61b⁴/34560 + …,

with r₁ = 0.0654234937, 0.1361968842, 0.2906055116, 0.6307660021, 1.3480494708, 2.7798649038 at b = 0.25, 0.5, 1, 2, 4, 8 (character series to order 120, truncation below 10⁻⁸⁸). So the analogues of (2.15) and (2.8) are both false on T1. The same construction on T2 (f = 1 on the direction-1 links, i on the direction-2 links; all untransported coboundaries vanish, Q = −4i on both plaquettes, cross terms vanish by gauge invariance at distinct base points) gives R(Q,Q̄) = 32 r₂(b) > 0, with r₂(1) = 0.0584515582. The base-corner computation of §7 reproduces −r₁ exactly through b⁴, an independent check of the character expansion.

The mechanism of the failure is cohomological: on the torus a constant link field is closed and not exact, and the commutator of two such fields represents a nonzero class in H². N1 has no analogue, since commutators of 0-cochains are gradients up to |f||dg| by (2.16) (`rotation.tex:246-252`).

(b) *Configuration-dependent twists (the honest Ward identity).* With L = d_U and C as in §5, (5.1) replaces (2.14). C is real-multilinear, so C(f̄e₁, fe₂) is the complex conjugate of C(fe₁, f̄e₂), and the pairing 12|34 summed over i, j gives ⟨H₂(Q^U,Q̄^U) + |X(Q^U)|²⟩ = −R^U(Q^U,Q̄^U), with the configuration-dependent field Q^U = Σ_i C₁₂(f_ie₁, f̄_ie₂) and R^U(Y,Y′) := −⟨H₂(Y,Y′) + X(Y)X(Y′)⟩. This is not the response to a fixed twist, so it does not connect to the twist free energy that route R1 needs. The pairing 14|23 does not reduce to Σ_{ij}R(S_ij,S̄_ij) either: that step of N1 uses S(f̄_j,f̄_i) = −S(f_i,f_j)‾, i.e. antisymmetry of the commutator field under exchange of the two colors, and C is not antisymmetric away from U = 1 (for one real f, antisymmetry would force C₁₂ = 0, while the pairing 12|34 in §5 is −1/4 ≠ 0). In addition the 13|24 pairing and ⟨X(C₁₂₃₄)⟩ survive, nonzero (§5).

Summary of what is sign-definite: the square above, nothing else; R is not, and the extra terms in (b) have no sign argument (they are positive in the six real examples of §5, which says nothing about the complex summed form).

**Verdict for item 2: absent (counterexample)** — for the direct analogue, the one-cell torus with f = (1, i) and R(Q,Q̄) = 16 r₁(b) > 0 against a right side of zero, at every b computed (exact series; values above).

## 7. What a valid source family would have to be

**(i) Rigid families are corner families.** Call a source family rigid if the deformation inserts fixed group elements into the plaquette words and a group of substitutions U_ℓ ↦ L_ℓU_ℓR_ℓ⁻¹ with fixed L, R acts on the inserted elements, independently of the configuration. An insertion in the cyclic word U₁U₂U₃⁻¹U₄⁻¹ sits between two consecutive letters, at a corner of the plaquette. A substitution at link ℓ multiplies only the insertions adjacent to ℓ, at the corners at its two endpoints.

**Proposition C.** For the Wilson weight, the rigid families are the corner twists τ(U₁M₁U₂M₂U₃⁻¹M₃U₄⁻¹M₀) and their subfamilies. Label the link ends by (ℓ,−) (source) and (ℓ,+) (target), and let corner c lie between the link end where the path arrives (in) and the one where it leaves (out). The substitution U_ℓ^old = e^{−φ_{ℓ,−}}U_ℓ^new e^{φ_{ℓ,+}} maps M_c ↦ e^{φ_in}M_ce^{−φ_out}. This is exactly N1's edge rule s_x^T M s_y ↦ s_x^T e^{F_x}Me^{−F_y}s_y, with link ends in place of vertices and corners in place of edges. Consequently W(dφ) = W(B), B_c = log(e^{φ_in}e^{φ_out−φ_in}e^{−φ_out}), and (2.10)–(2.14), Lemma 2.1 and the square (2.20) hold verbatim for corner twists. Plaquette twists are the subfamily with insertions at the base corner only (Lemma A); at the linearized level, base-corner fields together with link-end coboundaries span all corner fields (in two dimensions: 3·4|P| corner parameters; the coboundaries of the 3·4|P| link-end parameters span a space of dimension 9|P|, the kernel being the 3|V| = 3|P| vertex gauge directions; the 3|P| base-corner directions meet it only in zero, since a single corner of a vertex star is not a coboundary).

*Check on T1* (section `corner`, exact through b⁴): corners c₀ (in V−, out U−), c₁ (U+, V−), c₂ (V+, U+), c₃ (U−, V+); four link-end functions with pattern (e₁,e₂,e₁,e₂). (2.11) and (2.12) hold at every corner; W(dφ) = W(B) in all 16 coefficients; D⁴W(dφ) = −b − 7b²/36 + b³/36 + 61b⁴/8640, equal to the pairings 12|34 = −99b/8 − … and 14|23 = 91b/8 + …; the abelian identity D²W((dφ)e₁,(dφ)e₁) = 0 and gradient invariance hold; the base-corner response D²W(e₃,e₃) = −b/4 − 7b²/144 + b³/144 + 61b⁴/34560 equals −r₁(b) from the character expansion, and a twist moved to corner c₂ has the same response and full cross-correlation with it (one class).

So the square structure is present for corner twists, with the formula (2.20) read on corners.

**(ii) The obstruction: corners do not see space.** Every corner lies at one lattice vertex, and a link-end rotation acts only on corners at that end's vertex. The source graph (link ends as vertices, corners as edges) is therefore a disjoint union of vertex stars: a 4-cycle at each vertex in two dimensions, the graph of the cross-polytope on the 2d link ends at a vertex in d dimensions.

**Lemma B.** Let (φ_i) be any finite family of complex link-end functions, u_i = dφ_i, T_cc′ = Σ_i u_i(c)ū_i(c′), Q = Σ_i S(φ_i,φ̄_i) with S(φ,ψ)_c = ½(φ_in ψ_out − ψ_in φ_out). For every cycle γ of length ℓ in the source graph, |Σ_{c∈γ} ±Q_c| ≤ (ℓ/2π) Σ_{c∈γ} T_cc. Consequently Σ_v‖[Q]_v‖² ≤ C_d‖T‖²_HS, with [Q]_v the class of Q in H¹ of the star at v and C_d depending only on the dimension.

*Proof.* For one function, let z₀,…,z_{ℓ−1} be its values at the link ends along γ. Then Σ_{c∈γ}±S(φ,φ̄)_c = iΣ_k Im(z_k z̄_{k+1}), which is −2i times the signed area of the closed polygon (z_k) in ℂ. The isoperimetric inequality gives |area| ≤ P²/(4π), and P² ≤ ℓΣ_k|z_{k+1} − z_k|² = ℓΣ_{c∈γ}|u(c)|². (For a self-intersecting polygon this holds for the algebraic area, by the Fourier-series proof.) Sum over i. Each star has diameter 2 (it is a 4-cycle for d = 2 and the complete multipartite graph K_{2,…,2} for d ≥ 3, since the four corners at v of the plaquettes in the plane μν join each of ±μ to each of ±ν), so the fundamental cycles of a breadth-first spanning tree have length ≤ 5 and form a basis of H¹ of the star; by translation invariance the norm of the minimal representative of a class is bounded by a fixed multiple of its sums over these cycles. Then Σ_v‖[Q]_v‖² ≤ C Σ_c T_cc² ≤ C‖T‖²_HS. ∎

Since the corner response R is gradient-invariant and obeys the corner form of (2.6), R(h,h̄) ≤ 4β‖h‖², the family inequality can at best prove R(h,h̄) ≲ cost/λ² for Q ≡ λh, while Lemma B gives cost ≥ λ²‖[h]‖²/C_d. So it cannot improve on the trivial bound by more than a constant, uniformly in the lattice and the family. In N1 the same computation along a relative cycle of length ℓ ~ N across the annulus leaves the factor ℓ/2π, and this is where the gain of N1 comes from: smooth vertex functions trace long polygons of large area at small Dirichlet cost. A rigid gauge family has only cycles of bounded length.

**(iii) Deformations on the gauge quotient.** A gauge-invariant deformation with an exact Ward identity induced by a change of variables has the form S∘Φ − S + log J_Φ with Φ gauge-covariant, or infinitesimally Y(S) + div Y for a gauge-covariant vector field Y. **Proposition D** (conjectured; it rests on the solvability of the weighted Poisson equation e^{−S}div(e^S∇ψ) = g on a compact connected manifold for g of mean zero, which I quote from memory, unverified): every smooth gauge-invariant function of Gibbs mean zero is of this form with Y = ∇ψ, ψ gauge-invariant. So first-order Ward identities on the quotient carry no structure by themselves; structure needs a finite-dimensional source space with a group action, which is (i). The gauge-invariant rigid sources are the central ones, M_c ∈ {±1}: their classes form H²(Λ;Z₂), the 't Hooft fluxes, and they admit no derivatives.

**(iv) Conjecture.** Any source family for which an analogue of N1's family inequality improves on (2.6) by a factor tending to zero with the container size must be configuration-dependent, and the extra terms of §5 (the 13|24 pairing and ⟨X(C₁₂₃₄)⟩, and the difference between configuration-dependent and fixed responses) must then be controlled by an independent estimate, for instance smallness of U_p − 1 at weak coupling. I have no such estimate; the computations above show that at order b these terms are of the same size as the N1-type pairings.

## 8. Comparison with the first derivation

Written after commit 1 (the derivation above, with its code and recorded output). I then read `PLAN/notes/YM-G03-gauge-fourth-variation-codex.md` (the first derivation), its recorded output `PLAN/ledger/evidence/YM-G03/exact.txt`, and the G03b note `PLAN/notes/YM-G03b-source-families-codex.md` on its own branch. Sections 1–7 are unchanged; reading these notes revealed no error in them. The run script was changed in a separate commit (it now stops on a failed build); the recorded output was regenerated with it and differs from commit 1's only in timings and one removed compiler warning.

Their checkable numbers were recomputed with this crate in a separate section, `run.sh compare`, recorded in `PLAN/ledger/evidence/YM-G03-second/compare_output.txt`. Values marked "recomputed" come from there; "by hand" means I rederived them on paper from definitions.

### 8.1 The first derivation, item by item

| Item (first derivation) | Their value or claim | Mine | Status |
|---|---|---|---|
| O(3): (2.10)–(2.12) and the second-variation identity | proved; checked through β⁵ on their path | proved and checked through b⁶ on a different path (§2) | agree |
| Single free bond: ⟨X²⟩ = −⟨H₂⟩ = (2/3)β(coth β − 1/β), coefficients 2/9, −2/135 | as stated | by hand: X = β e₁·(s_y × s_x), so ⟨X²⟩ = (β²/3)(1 − ⟨z²⟩) with z = s_x·s_y and ⟨z²⟩ = 1 − 2(coth β − 1/β)/β, giving their formula | agree |
| Three-bond path pinned to e₁: cross-color D²B = c/2, D₁₂₃₄B = 0 | as stated | recomputed: D₁₂B = c/2, D₁₂₃₄B = 0 | agree |
| same path: D₁₂₃₄(exp B)₁₁ | −1/2 | recomputed: −1/2 | agree |
| same path: D₁₂₃₄W(dF) = sum of the two commutator Hessians | −β³/18 + β⁵/90 + O(β⁶) | recomputed: −b³/18 + b⁵/90 + 8b⁶/2025, equal to the sum of the pairings through b⁶ | agree (one more order) |
| Local SU(2) derivatives H₂, H₃, H₄ | formulas via A² = −\|A\|² | same H₂ (= −bτ(U_p)\|L\|², used in §4) | agree |
| Trace control at P = (1,1,1,1)/2: D₁H, D₁₃H, D₁₂₃H, D₁₂₃₄H | −1/2, −1/2, 1/6, 1/6 | recomputed: −1/2, −1/2, 1/6, 1/6 | agree |
| Ward identity with acceleration, their (1)–(2): 0 = ⟨X(C′)² + H₂(C′,C′) + X(C″)⟩, C″ = Σ_{j<k}[Y_j,Y_k] | proved | (4.1), with C″ = Σ_{i<j}[κ_i,κ_j]; checked exactly through b⁴ (§4) | agree (left versus right insertions; same structure) |
| T1: second variation along the linear covariant coboundary is strictly negative | for their direction E = Im V/\|Im V\| (left multiplication of U, V fixed), for every β > 0; series begins −β/3; Haar moment 1/3 | for the constant direction a = e₁ on U (right multiplication): exact series −b/3 + b²/36 + b³/72 − 31b⁴/8640, values at b = ½, 1, 2 negative with error bounds; their moment 1/3 checked by hand: (8/3)E[v₀²(1−v₀²)] = (8/3)(1/4 − 1/8) = 1/3 | agree on the conclusion and on the leading coefficient −1/3 for a unit direction; the two directions differ, so higher coefficients are not comparable |
| Mixed fourth coefficient of the induced log at U = 1, V = (3+4e₃)/5, L on U | −448/625 e₃ | recomputed: (0, 0, 0, −448/625) | agree |
| Half-turns rotate the background and give no cancellation | stated | joint equivariance checked exactly (§5) | agree |
| Item-2 verdict | undecided (the linear covariant coboundary violates the required second-variation Ward identity) | absent (counterexample) | **differ** |

Two differences of method, neither a contradiction. (i) Their second-variation direction is gauge-equivariant: it descends to the gauge quotient and leaves the Wilson action invariant (P(t) = e^{tE}Pe^{−tE}, so X(C′) = 0 pointwise). Mine is a fixed-color right multiplication: an identity upstairs, not a change of variables on the quotient. The packet's W(B) and its assumed identity are defined upstairs, so both are legitimate tests, and theirs shows that the failure is not an artifact of a non-equivariant direction. (ii) They prove strict negativity for every β > 0; I have the exact series and values at three couplings, with the quadratic form λ(b)(|a|² + |c|² − a·c) for all constant directions.

On the verdict. The first derivation stops when the second-variation identity fails and does not write the family decomposition. I go one step further and test the direct analogue of (2.15) and of Proposition 2.2 for fixed plaquette twists: on T1 every untransported cost vanishes while R(Q,Q̄) = 16 r₁(b) > 0 (§6(a)), and similarly on T2. That decides the direct analogue negatively, hence "absent (counterexample)". For the configuration-dependent reading I agree that nothing is decided by a sign: the extra terms of (5.1) are nonzero, but I have no sign counterexample for them (they were positive in my six real examples). I therefore keep my verdict, with the scope stated in §6. The G03b note (below) proves r_p(b) > 0 on every finite two-dimensional torus and every b > 0, which extends my counterexample to all couplings.

### 8.2 The G03b note, item by item

| Item (G03b) | Their value or claim | Mine | Status |
|---|---|---|---|
| 1. Link-induced sources factor into transported increments; Ward identities include the Haar Jacobian; their (2) is the counterpart of N1 (2.10) | proved | §3: κ-factorization of e^{B^U} checked exactly; §5: C^U is the special case of their (2) with right multiplication by e^{−F} and zero Jacobian; Proposition D is the infinitesimal form | agree |
| 2. Commutator score square 2σ_C², cancelled in mean by the remainder 2Cσ_C; table of coefficients; pointwise values (0, 4) and (6272/15625, −2556/625) | proved, exact | not recomputed (different construction: configuration-dependent flows with vanishing nested bracket). The leading entries 1 and 2 follow from their stated div B = 2h, div C = −2k and E[h²] = E[k²] = 1/4, so that check is not independent | not independently checked; consistent with my finding (§6) that the square exists but the identity it would feed carries no information |
| 3. External plaquette Hessian strictly negative definite on every finite 2D torus, (8a) | proved | my r₁, r₂ (moment series, §4 and `chars`) agree with their (8a) to twelve digits at b = 0.25, 1, 4 (recomputed) | agree; their result is for all tori and all b > 0 |
| 3. T2 zero-flux coboundary: curvature −β²/8, diagonal entry −1/16 at degree two | as stated | D²W(dA e₁, dA e₁) = −(1/8)η²b² + (31/3456)η²b⁴ + …, r₂ = b²/16 + … (§4) | agree exactly |
| 3. One cell: Z(1) > Z(−1); linear part β cos θ/4 | proved | ⟨τ⟩ = 1/4 + …; Z₁(b) − Z₁(−b) = 2(cosh b − I₀(b))/b > 0, since (2k)! < 4^k (k!)² for k ≥ 1 (by hand, from my closed form) | agree |
| 4. One cell: density p(u) = ½ + arcsin(u)/π of u = τ(UVU⁻¹V⁻¹) | proved | equivalent to my class-angle density (π − θ) sin θ/π with u = cos θ | agree |
| 4. Moments (1/4, 1/3, 5/32, 1/5) | exact | recomputed: 1/4, 1/3, 5/32, 1/5 | agree |
| 4. r = x/4 − x³/64 + O(x⁵), Δ = x/2 − x³/48 + O(x⁵) | exact | recomputed from Z₁: r = (cosh x − I₀(x))/sinh x = x/4 − x³/64 + 17x⁵/11520 + …; Δ = 2 artanh r = x/2 − x³/48 by hand | agree |
| 4. Positivity of sector coefficients and the differential inequality (9)–(10) | proved | not checked | outside this packet |
| 5. R1 obstructed in its direct link-Ward formulation; 5% probability | proved (obstruction); speculation (probability) | §6 and §7: direct analogue fails; rigid families give no gain (Lemma B) | agree on the obstruction; I give no probability |

Where my derivation adds to the two notes: the exact second-variation series and quadratic form on T1 (§4); the order-b values of all terms of the gauge form (5.1) of (2.14), including the non-vanishing 13|24 pairing and ⟨X(C₁₂₃₄)⟩ (§5); the explicit counterexample to the direct analogue of (2.15) and (2.8) (§6); and the corner-twist family with Lemmas A and B (§§3, 7), which neither note considers. G03b's remark that treating the four occurrences of a link as independent unknowns loses the lift constraint does not apply to corner twists: there each link end carries one increment, common to all corners at that end, and the sources are corner insertions, not plaquette insertions.

Where they add to mine: strict negativity for all couplings (first derivation, for an equivariant direction; G03b (8a), for every fixed face direction on every two-dimensional torus), the flow-commutator square and its exact cancellation, and the sector analysis of the stack coupling.

Labels after the comparison: the items marked "agree" with "recomputed" were now computed independently by two model families with named checks; under the README definition they qualify as **verified** once the review of this packet confirms the comparison. I have not changed the labels in §§1–7.
