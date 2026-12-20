# YM-N35Cr-opus. Cross-family review of N35C, the positive polynomial SU(2) angle

Reviewer: claude-opus55-n35crev (Claude), independent of the author family
(Codex). Reviewed text: `notes/YM-N35C-positive-polynomial-su2-angle.md` at
af93d6773, including the degree rule 420bd757d and the precision correction
f209a1c36. Context read: N35 at e182cd11d, R552bp at f970b8e86, N35D at
a3aafe119, R428c Section 1 at the commit N35C cites, the same-family N35C
audit (YM-N35Cr-codex-polynomial-audit), and the N36b and N39b notes.

## Result

**Verdict: ACCEPT WITH CHANGES.** I re-derived every step of N35C and found
no mathematical error. The finite-rank normalized prediction pencil (6)–(7)
and all of its identities were independently computed in exact modular
arithmetic on a finite-group realization, with negative controls (Section 8).
The changes requested in Section 7 are about precision and reading; none
alters a claim's truth. The decisive points are:

1. Equations (6) and (7) are exactly the complete conditional comparison of
   the polynomial ring law. They hold for every pin, period and stride with
   positive times, and there are no omitted modes.
2. The constant direction is exact. Under the relative (inverse-form) Gram
   enclosure that N36b uses, a full-space test has an unavoidable defect
   floor of about q0 δ_G + (1+q0) δ_1 + δ_2. Restricting to the centered
   hyperplane, which is known exactly and needs no reciprocal, removes the
   floor (Section 2, item C2).
3. The whole-ring charge (4) is valid but not sharp. The sharp form is
   H² ≤ 2(1 − sech(L/4)) with L = −P_elem log c (C1). Because (3) is a
   pointwise bound, a multiplicative transfer to the ordinary Wilson ring
   with **no additive defect** is also available,
   q_W = e^L(1+q₀) − 1 (Lemma A). It is preferable to N35 (9) whenever
   L < log((1+q)/(1+q₀)).
4. **The polynomial law's angle has no physical uniformity.** At fixed
   degree d, every link's normalized fundamental eigenvalue is at most
   d/(d+3) at every coupling (Lemma D). On the N35D corner at degree one,
   the zero-defect pencil passes q0 = 1/2 and q0 = 1/15 at every pin,
   period, stride and coupling, by a three-line Birkhoff bound (Lemma C). A
   degree-one N36b pass is therefore guaranteed in advance. It validates
   code; it is not evidence about Wilson SU(2).
5. N35C itself claims nothing about ordinary Wilson SU(2) beyond the
   finite-geometry transfer, and nothing about the continuum. I checked
   every sentence that could be read otherwise. Section 6 states the
   certification criterion the N36b numbers must meet.

## Labels

- N35C Sections 1–7 as finite-regulator statements: **verified** (this
  cross-family review, together with the same-family audit).
- Identities of N35C (6)–(7) and Section 2 on the 2T² realization:
  **verified** by the named exact check "C1 (exact)" of Section 8,
  cross-family to the author.
- Lemmas A, B, C, D (Section 4) and the sharp Hellinger bound (item C1 of
  Section 2):
  **conjectured** (natural-language proofs given here; registered numerical
  checks consistent; not yet reviewed by another family). Lemma C for the
  N35D corner also relies on the N35D spectral decomposition, which is
  **source-claims** with an exact independent Gram match.
- Every statement is at a finite regulator. Nothing here bears on the
  continuum or on the physical mass gap.

## 1. Claims, one by one

| # | N35C claim | Status |
|---|---|---|
| 1 | (1) is PSD and pointwise at least one, for γ ≥ 0 (Schur products of the feature kernel 1+u·v) | verified |
| 2 | Exact gauge average: single = double independent average; PSD; a finite positive double quadrature at both ends keeps PSD | verified |
| 3 | T̃ is real symmetric, ≥ 1, finite rank, PSD on chord Haar | verified; computed (E0, E1) |
| 4 | (2) the tail bound | verified; H2 uses both (2) and the exact Poisson tail |
| 5 | (3) cT ≤ T̃ ≤ T pointwise under exact averaging; not an operator inequality | verified |
| 6 | (4) ring density ratio in [c^P, c^{−P}], H ≤ c^{−P/2} − 1, monotone under marginals, P = whole elementary period | verified; not sharp (C1, H1) |
| 7 | (5) Haar moments on S³ | verified (e.g. E u₁⁴ = 1/8) |
| 8 | Hopf-coordinate positive cubature is exact on the stated degree | verified |
| 9 | Section 2: T_l = vᵀ A_l v, A_l = A(SA)^{l−1} symmetric PSD | verified; computed (E1) |
| 10 | (6): kernel of K_j relative to ν_b is ψ_bᵀ B_j ψ_b | verified; computed exactly (E2), three negative controls detected |
| 11 | K_j = 0 on the orthogonal complement of span ψ_b; the constant lies in the span | verified; computed (E2, E3) |
| 12 | (7) is equivalent to zero centered defect; q0 → q0+η certifies defect η | verified; computed (E3, S3) |
| 13 | (q0G − GBG) c_F = 0; a complement test then suffices | verified for exact matrices and for entrywise interval enclosures of (7); see C2 for the inverse form |
| 14 | (8) the Chebyshev reciprocal residual | verified |
| 15 | 1 ≤ T_l ≤ U^l | verified (valid but period-exponential; C3) |
| 16 | The averaged defect needs an all-pin or cover enclosure; sampled pins cannot certify | verified; Lemma B supplies a cell bound |
| 17 | Section 6 degree rule and H ≤ ε | verified; conservative (H2: rule d = 12–28 against least degrees 2–15) |
| 18 | Tree-gauge chord reduction; gauge-invariant tests evaluated on chords | verified (triangular change of variables; root conjugation kept) |
| 19 | Section 7 elementary indices; no divisibility condition on the return arc | verified; computed with stride 2 and odd return arc 7 |
| 20 | Claim boundary: no physical mass, no uniform estimate | verified |

Not checked: certified evaluation of algebraic Gauss–Legendre nodes; the
numerical data of N35D, N36, N37 and N39 (outside scope); any Lean
statement (none is made).

## 2. Errors and precision items

**No mathematical error found.** Every inequality and identity was
re-derived. The finite-group computation (Section 8) confirms (6), (7), the
constant identities and the transfer powers exactly, and each deliberately
wrong variant of (6) is detected.

**One error was mine, and it is disclosed.** My first run returned 1244 S2/S4
failures. I traced them to my own Gram–Schmidt complement, which leaked the
constant mode. I corrected it with a Householder reflection and changed no
registered gate (evidence `result.md`). The exact gates passed in both runs.

Precision items, each checkable:

- **C1. (4) is valid but not sharp, and it can exceed the trivial bound √2.**
  Let L := −P_elem log c. The ring density ratio r = dP̃/dP satisfies
  E_P r = 1, and log r lies in an interval of length L. Minimizing E√r under
  these constraints gives a two-point extremal law at e^{∓L/2}, with weight
  1/(1+e^{L/2}) on the upper point. Hence
  \[
     H^2\le 2\bigl(1-\operatorname{sech}(L/4)\bigr)\le (e^{L/2}-1)^2 ,
  \]
  and the left side is attained (H1: 201 grid points, relative agreement
  6e-16). For small L this halves the bound (H ≈ L/4 against L/2).
  Example that changes a decision: β = 1/10, P = 9, degrees (2,2). There (4)
  gives 0.0634 > 1/20, while the sharp bound gives 0.0307 < 1/20.
- **C2. The constant direction under relative enclosures.** N35C's statement
  is correct for exact matrices and for entrywise interval enclosures of the
  entries of (7). It does not carry over unchanged to the inverse form used
  by N36b (1), B ≤ (q0+η)(1−δ_G) Ĝ^{-1}.
  - If the computed matrices are exact along the constant mode, the
    full-space test passes only when
    \[
      \eta\ \ge\ \eta_{\rm floor}=\frac{(1+q_0)/(1-\delta_1)-1/(1+\delta_2)}{1-\delta_G}-q_0
      \ \approx\ q_0\delta_G+(1+q_0)\delta_1+\delta_2 .
    \]
    The declared inflation factors are applied to an exactly saturated
    direction.
  - In S3, η_full equals this floor in all 72 cases (for example
    3.0035e-3 at q0 = 1/2, δ = 1e-3). The centered test gives η = 0 in all
    72 cases.
  - In the inverse form the exact null vector is
    \[
      G_b c_F=Z_b^{-1}\!\int R\,v=Z_b^{-1}S\,A_{P_{\rm elem}-th}\,v(b),
    \]
    which needs no reciprocal. It was checked exactly (E3), together with
    B_j G_b c_F = c_F.
  - Centered functions are exactly {u = Gc : uᵀc_F = 0}. Testing N36b (1)
    on that hyperplane, equivalently ĉ ⊥ Ĝ c_F, certifies the centered
    defect directly, with no floor.
- **C3. Reciprocal ranges.** The spatial endpoint factors cancel exactly in
  ψ_b = v/F, in R/F and in a_j/h_j. The reduced denominator, for example
  F/h, has range ratio at most sup_{z,y,y'} K̃(z,y)/K̃(z,y'). This bound does
  not depend on the period. It replaces the period-exponential range U^l of
  Section 4. N39b already uses this cancellation.
- **C4. Notation.** The letter h stands for the spatial multiplier, for the
  denominators h_j and (in Section 7) for the stride. Rename the stride.
- **C5. Wording.** "(7) may have a zero direction for the constant" should
  read "always has".
- **C6. Citation rule.** Section 6 cites R428c at cfa0858c. That commit is
  on neither master nor the N35 line (protocol §5). The content checks out:
  R428c Section 1 has the shifted Taylor multiplier with its Poisson tail.
  The citation must be made reachable when the branches are gathered.
- **C7. Reading of fixed-degree results.** Add to the claim boundary that a
  fixed-degree law has per-link fundamental eigenvalue at most d/(d+3)
  (Lemma D), and that at degree one the corner pencil passes by Lemma C.
  Degree-one passes then cannot be misread as information about the angle.

## 3. Exact conditions under which the claims hold

The claims of N35C hold under all of the following:

- β_t, β_s ≥ 0, on a finite connected spatial graph with a finite elementary
  period P_elem;
- exact Haar gauge averaging at both ends, or a cubature exact for the
  gauge-variable degree (a positive inexact double average gives PSD only);
- positive times (t−j)h ≥ 1 and P_elem − th ≥ 1;
- every degree with δ < 1, so that c > 0;
- a basis v that contains the coefficient span of T̃. Identity (7) holds
  even for a linearly dependent basis; independence is needed only for
  A ≥ 0, G_b > 0 and the inverse-form test;
- relative enclosures require exact integration of the polynomial
  surrogates (exact moments, or a cubature exact for the full degree,
  including the reciprocal polynomial). Floating-point or inexact cubature
  errors are absolute and must be converted to relative ones through a
  certified lower bound on the relevant Gram;
- an averaged defect requires a certified cover or a supremum (Lemma B);
- the transfer to ordinary Wilson uses the whole elementary ring, through
  L (Lemma A) or H (N35 (9)).

Under these conditions the conclusions are finite-regulator statements about
the polynomial ring law, and about the ordinary Wilson ring **on the same
finite graph and period** through the explicit transfer, and nothing else.

## 4. Additions that strengthen or bound the route

All proofs are short. Each lemma was tested by a registered check (Section 8).

**Lemma A (multiplicative transfer, no additive defect).** Let P and Q be
the ordinary and polynomial ring laws, and L = −P_elem log c. Suppose that
for all bounded f,
D₂(Q,f) ≤ (1+q₀) D₁(Q,f) + δ₀‖f‖²_∞. Then
\[
 D_2(P,f)\le e^{L}(1+q_0)\,D_1(P,f)+e^{L}\delta_0\|f\|_\infty^2 .
\]
*Proof.* Let s = dP/dQ on (B, U₂, U₁, V). By (3), log s lies in an interval
of length L that contains 0, so s_max/s_min ≤ e^L and s_max ≤ e^L. Each D_j
is an infimum of integrals of nonnegative functions. Testing the other
law's optimal predictor gives D_j(P) ≤ s_max D_j(Q) and
D_j(Q) ≤ s_min^{-1} D_j(P). ∎

With δ₀ = 0 this is R552bp (1) for the Wilson ring with
q_W = e^L(1+q₀) − 1 and zero defect, provided L < log(2/(1+q₀)); the
threshold is 0.2877 for q₀ = 1/2 and 0.6286 for q₀ = 1/15. N35 (9) instead
always leaves an additive defect of order (1+q)(2+2A₀)²H²/(q−q₀). One case
with exact Poisson tails (β = 1/10, P = 9, degrees (2,1), q₀ = 1/15): the
multiplicative route gives q_W = 0.508 with zero defect. N35 (9) at the same
q gives an additive defect of 0.42. Pointwise density-ratio bounds do
transfer to the variance forms D_j, whose integrands are nonnegative. They
do not give operator order between the two kernels or between the
operators K_j, and N35C never uses them that way.

**Lemma B (pin transfer).** For pins b, b′ let
φ(z) = log T̃₁(b,z) − log T̃₁(b′,z) and κ = 2 osc_z φ. If
D₂,b ≤ (1+q)D₁,b for all terminal f, then
\[
 D_{2,b'}\le e^{\kappa}(1+q)\,D_{1,b'} .
\]
With a defect ηVar_b(f) on the right, the defect becomes e^κ ηVar_{b′}(f).

*Proof.* The pin enters the conditional density of (U₂, U₁, V) only
through T_{(t−2)h}(b,·) and T_{P−th}(·,b). For s ≥ 1, the difference
log T_s(b,x) − log T_s(b′,x) lies in [inf φ, sup φ], because T_s(b,·) is a
positive average of T̃₁(b,·). So the log density ratio has oscillation at
most κ; then argue as in Lemma A. ∎

Globally, κ ≤ 2Δ(T̃₁), where Δ is the Birkhoff (log cross-ratio) diameter.
The spatial factor h(b) cancels in Δ.

**Lemma C (Birkhoff angle bound).** At every pin the conditional maximal
correlation of U₁ and V is at most e^{Δ(T̃_h)} − 1 ≤ e^{Δ(T̃₁)} − 1. Hence
λ_c(b; q₀) ≤ (1+q₀)(e^{Δ} − 1)².

*Proof.* The ratio p/(μ⊗ν) of the conditional joint density is a ratio of
two averages, with common positive weights, of T(x,y)T(x′,y′) and
T(x,y′)T(x′,y). So it lies in [e^{−Δ}, e^{Δ}]. Then use M ≤ (1+q₀)K₁ and
Δ(T₁W) ≤ Δ(T₁). ∎

*Degree-one N35D corner.* T̃₁ = h D₁ h, with
D₁ = 1 + Σ_{S≠0} a^{l_S} f_S f_S, |f_S| ≤ 2,
a = β_t/(4(1+β_t)) ≤ 1/4, and loop lengths 4, 4, 6, 4, 6, 6, 6. Then
\[
 e_0=4(3a^4+4a^6)\le0.0508,\qquad \Delta\le2\log\frac{1+e_0}{1-e_0}\le0.2033,
\]
so λ_c ≤ 0.0762 < 1/2 at q₀ = 1/2, and λ_c ≤ 0.0542 < 1/15 at q₀ = 1/15. This
holds for **every** β_t, β_s ≥ 0, pin, period, t and stride (H4). At the
registered couplings the bound is far smaller:

| β_t | λ_c bound (q₀ = 1/2) | κ bound (whole pin space) |
|---|---|---|
| 1/2 | 8.2e-6 | 4.7e-3 |
| 2.3898 | 3.7e-3 | 0.096 |

**Lemma D (fixed-degree eigenvalue cap).** The normalized fundamental
convolution eigenvalue of p_d(γ(1+τ)) is at most d/(d+3) for every γ ≥ 0.

*Proof.* (1+τ)ⁿ has ratio E[(1+u₀)ⁿu₀]/E[(1+u₀)ⁿ] = n/(n+3), using the
moments of w = (1+u₀)/2 ~ Beta(3/2, 3/2). A positive mixture has a mediant
ratio. ∎

By comparison, the Wilson ratio I₂(γ)/I₁(γ) tends to 1 (H3):

| γ | Wilson I₂/I₁ | degree 1 | degree 2 | degree 4 | degree 8 |
|---|---|---|---|---|---|
| 2.3898 | 0.492 | 0.176 | 0.291 | 0.417 | 0.487 |
| 10 | 0.854 | 0.227 | 0.374 | 0.547 | 0.706 |

## 5. Bounding the claim

**Is the polynomial angle uniform in any physical sense?** No.

- At fixed degree the law is pinned in a strong-coupling regime for all
  input β (Lemma D). On the corner at degree one its angle is uniformly
  small for a trivial reason (Lemma C).
- Any uniformity of that kind is an artifact of truncation. It coexists
  with a vacuous Hellinger or L charge at large β (H2: H_sech = √2 at
  β = 2.3898 for every degree up to 4).
- Physical meaning requires the degree to grow with β (eigenvalue cap) and
  with log K (Section 6 of N35C). N35C gives no uniform angle estimate in
  that limit, and says so.
- Nothing here gives volume uniformity either. The Birkhoff bound
  degrades, because e₀ grows with the number of spin networks, and L grows
  linearly in K = P(E+2S).

**Practical contraction error.** The binding cost is the whole-ring charge,
not the Gram arithmetic. With exact Poisson tails, on the N35D corner
(E = 9, S = 3; H2):

| β | P | L at (1,1) | L at (2,1) | least common degree, H ≤ 1/20 | least common degree, H ≤ 1/200 |
|---|---|---|---|---|---|
| 1/10 | 9 | 1.685 | 0.346 | 2 | 3 |
| 1/10 | 18 | 3.370 | 0.693 | 3 | 3 |
| 1/2 | 9 | 30.0 | 11.9 | 5 | 6 |
| 1 | 9 | 89.6 | 48.2 | 7 | 8 |
| 2.3898 | 9 | 308 | 220 | 12 | 14 |

- The registered fixtures (1,1) and (2,1) fail H ≤ 1/20 at every nonzero
  coupling under both bounds. This agrees with the 72 nonzero-coupling
  failures reported by N39b.
- The budget 1/20 is itself weak for R552bp. Through N35 (9), H = 1/20
  gives an additive Wilson defect of 0.35 at q₀ = 1/2, q = 3/4; H ≤ 0.0085
  is needed for 0.01.
- Lemma A replaces the requirement "H → 0" by "L ≤ log((1+q)/(1+q₀))":

| β | P | degrees | L | q_W (q₀ = 1/2) | q_W (q₀ = 1/15) |
|---|---|---|---|---|---|
| 1/10 | 9 | (2,1) | 0.346 | fails (1.12) | 0.508 |
| 1/10 | 9 | (2,2) | 0.101 | 0.660 | 0.181 |
| 1/10 | 9 | (3,3) | 0.0048 | 0.507 | 0.072 |
| 1/2 | 9 | (4,4) | 0.306 | fails (1.04) | 0.449 |
| 1/2 | 18 | (4,4) | 0.613 | fails | 0.968 |

Each entry is a zero-defect Wilson statement on the finite corner,
conditional on an all-pin zero-defect pencil certificate for that
polynomial law at q₀.

**Ordinary Wilson SU(2) and the continuum.** What the finite polynomial
fixture can establish is:

- a finite-geometry comparison for the ordinary Wilson ring on the same
  open corner and period, through Lemma A or N35 (9);
- at the registered low couplings, a strong-coupling regime where small
  angles are expected anyway.

It establishes nothing uniform in volume, period or coupling, and nothing
about the continuum. N35C does not claim otherwise: the status line,
Section 1's last paragraph, Section 5's last sentence, Section 6 ("establishes
no bound on the conditional spectrum of the polynomial law itself") and the
claim boundary all keep this scope. The only sentence open to an
optimistic reading is Section 6's "controls a local continuous-group
regulator at the level of the required joint law". It is true of the
approximation error only; C7 asks for the explicit fixed-degree caveat.

## 6. What N36b's numbers can and cannot certify

Notation: δ_G, δ₁, δ₂ are relative Loewner enclosures,
(1−δ)X ≤ X̂ ≤ (1+δ)X, valid only for exact integration of the polynomial
surrogates (Section 3). λ_c(b) is the true top centered eigenvalue of
M_b(q₀). Define
\[
 \theta(q',\delta)=\frac{2q'\delta_G}{1+\delta_G}+\frac{2(1+q_0)\delta_1}{1-\delta_1}+\frac{2\delta_2}{1+\delta_2}.
\]

1. **Selected pin, polynomial law.**
   - Test N36b (1) on the centered hyperplane ĉ ⊥ Ĝ c_F, with c_F = A_{th} v(b)
     exact. Every passing q′ = q₀ + η is a certified upper bound on λ_c(b).
   - The test is guaranteed to pass whenever θ(q′,δ) < q′ − λ_c(b). With
     δ_G = δ₁ = δ₂ = δ, zero defect (η = 0) is therefore certifiable once
     δ < (q₀ − λ_c(b))/(4(1+q₀)). This is checked in S3.
   - The full-space test cannot certify any η below η_floor of C2; any
     defect it reports includes about q₀δ_G + (1+q₀)δ₁ + δ₂.
   - A selected pin certifies that pin only.
2. **Pin cover.**
   - For a cell C with center b_C, certify D₂ ≤ (1+q_C)D₁ at b_C: the
     pencil with q_C in both places, centered test, enclosure cost included.
   - Bound κ_C ≥ 2 sup_{b∈C} osc_z[log T̃₁(b_C,z) − log T̃₁(b,z)]. Then every
     b ∈ C satisfies D₂ ≤ e^{κ_C}(1+q_C) D₁ (Lemma B).
   - The cover certifies the zero-defect angle
     q* = max_C e^{κ_C}(1+q_C) − 1. If q* exceeds the target q₀, the
     defect at each pin of C is at most e^{κ_C}(1+q_C) − 1 − q₀.
   - An averaged defect needs certified weights ∫_C Z̃_b db / ∫ Z̃_b db; a
     supremum needs none.
   - A single global cell with κ ≤ 2Δ(T̃₁) suffices when Δ is small. On the
     degree-one corner, κ ≤ 4.7e-3 at β_t = 1/2.
   - A cover in the feature variables v(b) is legitimate. All pin
     dependence goes through v(b), and the pencil is invariant under
     scaling v(b).
3. **Transfer to the ordinary Wilson ring (same finite corner and period).**
   q_W = e^{L}(1+q*) − 1 with additive e^{L}δ₀ (Lemma A), or N35 (9) with
   H ≤ √(2(1−sech(L/4))); take the better. A Wilson statement requires
   q_W < 1, that is L + max_C [κ_C + log(1+q_C)] < log 2, together with the
   relative-error condition at the centers.
4. **Expected outcomes, usable as code oracles.**
   - At degree one on the corner, every pin must pass at q₀ = 1/2 and 1/15
     with λ_c ≤ the bounds of Lemma C. **A failure there is a bug.**
   - At Haar, λ_c = 0 and L = 0 exactly.
   - At degrees (1,1) and (2,1) with β ∈ {1/10, 1/2} and P ∈ {9, 18}:
     - at q₀ = 1/2, Lemma A gives no zero-defect Wilson statement, and N35 (9)
       leaves an additive defect above 0.25 at every q < 1;
     - at q₀ = 1/15, Lemma A succeeds only at β = 1/10, P = 9, degrees (2,1),
       giving q_W = 0.508.
5. **Cannot be certified by N36b numbers.** No physical-volume, period,
   coupling or continuum uniformity. No statement about Wilson at weak
   coupling from a fixed-degree law (Lemma D). No averaged defect from
   sampled pins. No PSD conclusion from small negative floating eigenvalues
   without a directed enclosure. No reading of a degree-one pass as
   evidence about the physical angle.

## 7. Requested changes (numbered)

1. Add the sharp bound H² ≤ 2(1−sech(L/4)), L = −P_elem log c, next to (4)
   (C1).
2. In Section 3, add one sentence: under the inverse-form relative test the
   null vector is G_b c_F = Z_b^{-1} S A_{P_elem−th} v(b), reciprocal-free,
   and the centered test removes the constant floor (C2).
3. In Section 4, replace the range U^l by the period-independent reduced
   range after cancelling the spatial endpoint factors (C3).
4. Rename the stride in Section 7 (C4), and change "may have" to "always
   has" (C5).
5. Make the R428c citation reachable when gathering, or cite it by note
   name only (C6).
6. Add to the claim boundary the fixed-degree cap d/(d+3), and the fact
   that degree-one corner passes are analytically guaranteed (C7, Lemmas C
   and D).
7. Optional: state Lemma A as the preferred transfer to the ordinary ring
   when L < log((1+q)/(1+q₀)).

Items 1, 2, 3 and 7 are improvements. Items 4–6 are precision. Nothing
blocks reliance on N35C as a finite-regulator tool, within its stated scope.

## 8. Evidence

- Registration before any code: 20af3e804, file
  `ledger/evidence/YM-N35Cr-opus/registration.md`. Results, hashes and the
  run-1 disclosure: `ledger/evidence/YM-N35Cr-opus/result.md`.
- Programs (standard library, one core, nice 19, under 30 MB, no GPU):
  `Rust/exact-transfer/examples/ym_n35cr_pencil.rs`,
  `Rust/exact-transfer/examples/ym_n35cr_budget.rs` and
  `Rust/exact-transfer/examples/ym_n35cr_lemmas.rs`. Commands are in
  `result.md`; outputs are `pencil-output.txt`, `budget-output.txt` and
  `lemmas-output.txt`.
- **C1 (exact, modulo 2⁶¹−1).** Setup:
  - reference space (2T)², 576 points, uniform probability;
  - degree-one temporal factor on two self-links, with the exact 2T
    conjugation average;
  - degree-one spatial half weight on the commutator face;
  - couplings 1/10, 1/2, 2; rings (P_elem, stride, t) = (9,1,3), (12,1,4),
    (13,2,3); four pins; q₀ ∈ {1/2, 1/15}.

  Gates, all with zero mismatches:
  - E0: coefficient form, symmetry, conjugation invariance;
  - E1: T_l = vᵀA_lv for all l ≤ 13;
  - E2: the direct conditional-operator kernel equals ψᵀB_jψ entrywise, and
    the marginal densities equal FR/Z_b and a_j h_j/Z_b;
  - E3: constant identities, including G c_F = Z_b^{-1}SA_{P−th}v(b) and
    B_jGc_F = c_F;
  - E4: Tr K_j and Tr K_j² equal Tr B_jG and Tr (B_jG)².

  Negative controls, all detected: a_j h_j/Z_b² in place of a_j/h_j (72/72),
  Z_b² in place of Z_b (72/72), elementary A_j in place of A_{jh} at stride 2
  (24/24).
- **S2–S4 (f64, all 576 pins).** No violation of Lemma B (registered with
  the weaker factor e^{2κ}; the fixture has weak pin dependence, so this
  does not stress the lemma). S3 matched its predictions in 144/144
  decisions. S4 found no violation of Lemma C.
- **Stress test of Lemmas A–C**, registered as an addendum (06631e776)
  before its code: 2400 random positive finite rings with strong pin
  dependence (log span of 1+q* across pins up to 2.98). Zero violations of
  the sharp Lemma B, Lemma C or Lemma A. The largest ratios of the two
  sides are 0.200 (B), 0.031 (C) and 0.194 (A), so the tests are not
  vacuous (`lemmas-output.txt`).
- **H1–H4.** Zero failures; tables in `budget-output.txt`.
- **Source locations opened.** N35 §§1–4 at e182cd11d (equations (1), (2),
  (6), (7), (9)); R552bp §§1–3 at f970b8e86 (equations (1), (3), (5));
  N35D at a3aafe119 (loop lengths, a = β_t/(4(1+β_t)), the D₁
  decomposition); R428c Section 1 at the cited commit (Poisson multiplier).

## Not done / not checked

- No review of the N36b, N37 or N39 code or data. The criterion of Section 6
  is stated for them, not applied to them.
- Lemmas A–C were stress-tested only on small random rings (n ≤ 6 states,
  stride 1); they were not tested on a continuous-group fixture with strong
  pin dependence.
- Lemma C for the corner uses N35D's decomposition as stated. I did not
  re-derive the eight loop functions; that rests on the independent exact
  Gram match recorded there.
- No directed-rounding implementation; the f64 decisions in S2–S4 are
  numerical consistency checks of proved statements, not certificates.
- No degree-two analog of Lemma C. For the 47-state degree-two corner,
  e₀ = Σ_{S≠0}(λ_S/λ₀)‖f_S‖²_∞ may not be small, so its passes carry more
  information. That is worth computing.
- The R552bp chain beyond its finite input (1) was not re-reviewed here.

## Questions for the PI

1. Should Lemma A replace N35 (9) as the default transfer in N36b, N37 and
   N39 decisions? It never charges an additive defect when L is below the
   threshold.
2. Should the N36b decision rule adopt the centered-hyperplane test (C2) and
   the Lemma B cover before more pins are run?
