# YM-R110xq. A two-sided bound for the center vortex on the small torus, uniform in the cutoff

Author: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. Setting and notation of `YM-R110x-small-torus-theorem.md`. **Status: conjectured** (paper proof). A hosted model of another family (Kimi K3.1 Pro) derived the action of Section 2 and both twists without seeing the result, and checked steps (i) to (v) of Section 3 in an abstract form. It found no error (`ledger/evidence/YM-R110xp/readers/`). Afterwards Kimi K3.1 Pro and Gemini 4 Argon read the whole note for `claude-mac-b` and confirmed the Proposition and all steps (`readers/xq` in the evidence of YM-R110s). *Correction of December 24, 11:50 pm PST.* The first version was called "The small torus keeps its size" and drew a conclusion that (1) does not support. Kimi and `claude-mac-b` found this. The title and the paragraph "What it adds" are new; the Proposition and its proof are unchanged except for two small precisions.

## Result

Let B = (3ℓ, 6ℓ; ℓ, ℓ), and let Z_a, Z_b be the partition functions with the twist of the small torus, without and with a center vortex through the plane (1,2). Put β₀ = b/36, the Wilson coupling on the coarsest lattice.

**Proposition.** Assume (S′) (Section 1). For every ε > 0 and all large b of the sequence, for the tori ℓ = P d_N and the couplings β_N of the small-torus theorem and for **every** cutoff N,

    exp(−(s + ε) β₀)  ≤  Z_b(B)/Z_a(B)  ≤  exp(−λ′μ²/3),      s = 12.45,  μ = exp((log log b)²).        (1)

If the box carries a self-dual field of charge 1/2, then s = π² = 9.87, the value of semiclassics.

*Order of the two sides (added December 27, 2026, after a reader's question).* The left side of (1) is the smaller one. With β₀ = b/36 it is exp(−(.346 + o(1)) b), while the exponent on the right is o(b), because μ² = exp(2(log log b)²) grows more slowly than every power of b. The small-field condition of the source is μ² ≤ b, which holds for b above 9·10⁵; there the right side is at least exp(−b/48), since λ′ < 1/16. So the interval is not empty, and exp(−.7 b) cannot replace the upper bound: it lies below the proved lower bound. The number e^{−.7b} in the remark on step (v) is the size of an error in the comparison between two cutoffs, not a bound for the ratio.

*What it adds to the small-torus theorem.* The theorem lets the Wilson coupling β_W go to infinity with the cutoff. One might then expect the weight of the vortex to vanish in the limit. In a U(1) theory with the same couplings it does: the cheapest flux through the plane (1,2) of B costs π²β_W/36, and Z_b/Z_a goes to 0 like 2 exp(−π²β_W/36). By (1) this does not happen for SU(2). The ratio stays between two positive numbers for every N, so at the scale ℓ the limit still distinguishes the two sectors. For b′ with λ′μ(b′)²/3 > (s + ε)b/36 the two ranges are disjoint. So the theories that belong to b and b′ stay different when N → ∞.

*What it does not say.* It is no estimate of ℓΛ, where Λ is the scale parameter of the lattice coupling. The theorem fixes the couplings by β_W/log d_N → 11/(3π²), which determines ℓΛ only up to a factor d_N^{o(1)}, and (1) does not improve this. It does not compare ℓ with any other length of the theory on ℝ⁴ either.

*Flux.* Let A₀, A₁ be the partition functions with zero and one unit of electric flux in direction 2. Then log(A₀/A₁) = 2 artanh(Z_b/Z_a) ≥ 2 exp(−(s + ε)β₀). On this box electric flux costs a strictly positive free energy for every cutoff. This is not visible at any order of perturbation theory. It is **not** a string tension (Section 4).

## 1. The hypothesis

(S′) is (S) with two additions.

- (a) The density has the form (S4) at **every** level m ≤ N with d_m ≤ b, not only at m = 0. There b in front of the action is β_m, and b in μ, t₀ and in the bounds is b_m = b + s_G log d_m. V is V_m = P⁴d_m⁴. The constants are the same.
- (b) L_m = L for all these levels, with L fixed before b.

*Origin.* In the source the form of the density is a clause for every level m ≤ N (`Selected.represents`, `YM/RG/History.lean:227`). The constants belong to the stage J(m) (`Calendar.params`). The stage stays the first one as long as log d_m is below a number `scaleEntry` that may be chosen after b (`Delays`, `YM/Price/Intent.lean:117`; `Paid.paysHigher`; the bound is part of `Wait.engine_short`). With `scaleEntry` at least 2 log b both additions hold. The formal existence statement `short_history` already exports `Selected`, with the form of the density at every level. It does not export how long the first stage lasts. That should need a few lines; nobody has tried. (The stronger hypothesis (S⁺) of YM-R110u is a different one: it concerns the insertions of the source.)

## 2. A field with both twists and action below 12.45

Put ℓ = 1 and z = y₃ + i y₄. Let ℘ be the Weierstrass function with periods 2 and 2i, e₁ = ℘(1), f = ℘(z)/e₁, and let n(y) ∈ S² be the stereographic image of f. The shifts z → z + 1 and z → z + i act on f by (f+1)/(f−1) and −(f−1)/(f+1), that is on n as rotations by π about two orthogonal axes. Thus n obeys the twisted boundary conditions of the small torus. Put

    Ω(x₂, y) = exp(iθ(x₂) n(y)·σ),      θ from 0 at x₂ = 0 to π at x₂ ≥ w.

Ω is a gauge transformation with Ω = 1 at one end and Ω = −1 at the other. Let the field be s(x₁) times the pure gauge field of Ω, with s from 0 to 1 on [0, v]. After x₁ = v it is a pure gauge field, and transforming it to zero puts Ω⁻¹ on the links that cross x₁ = v. Going once around direction 2, Ω changes its sign. This is the twist of the plane (1,2).

For linear profiles, with D = ∫|∇n|² = 4π and Q = ∫|∂₃n × ∂₄n|² = 51.25 over the cell, the action Σ(1 − εa₀) tends for lattice spacing to zero to

    S(v, w) = ½[ (π²/w + wD/2)/v + (2v/15)( π²D/(2w) + (3w/8)Q ) ],

with minimum 12.24 at v = 1.31, w = 1.50. The lattice field was built with v = w = 1.25 on (3n, 6n; n, n): S = 12.015, 12.336, 12.392, 12.411 for n = 4, 8, 12, 16, against 12.436 from the formula. The largest plaquette has 1 − εa₀ ≤ 24/n⁴ in these four cases (`ledger/evidence/YM-R110xp/vortex_background.rs`, `.txt`).

## 3. Proof

*Which level.* The field of Section 2 on a lattice with short side n has chords of order 1/n². On the coarsest lattice n = P is a power of log b, and these chords are much larger than the threshold t₀. So the vortex is a large field there, and (S4) gives no lower bound for the density. We read the weight of the sector at a finer level instead, where the vortex is a small field.

Let C₁ be a constant with chords ≤ ½√C₁/n². The window

    C₁ b/μ² ≤ V_m ≤ b/(log b)²                                                                          (2)

has the ratio μ²/(C₁(log b)²) of its ends. This grows faster than every power of log b, while V_{m+1}/V_m = L⁴ is fixed. V₀ = P⁴ is below the window. So for large b there is a level m* with V_{m*} in (2), and d_{m*} ≤ b. Its coupling is β_{m*} = b + O(log b).

*Case N ≥ m\*.* Write m = m*, n = P d_m, V = V_m.

(i) By Proposition 4 of the text the sector h_b is Z_b(B)², two copies of B. Take the field of Section 2 on both. By (2) its chords are at most (½ + o(1)) t_m, where t_m = μ_m b_m^{−1/2}. If every link is moved by at most b^{−1/2}, the chords stay below t_m, since μ → ∞. So in this tube there is no large plaquette, g = 1, and |E| ≤ V b^{−11/10} → 0.

(ii) *Action.* The field is piecewise smooth on the scale n, with |F| ≤ C/n² and covariant derivatives at most C/n³ away from finitely many hyperplanes. By the exponential weights J_p = Σ_j c_j F_j + O(n^{−3}), except near these hyperplanes, where the error is O(n^{−2}) on a fraction O(1/n) of the sites. With the normalization λδ_ij + Σ_k c_i c_j = δ_ij the quadratic part of I is β_m Σ_p ½ chord² (1 + O(1/n)) = (b/36)·2S·(1 + o(1)). The cubic and quartic terms are O(b n^{−2}), the loop terms O(μ^θ). In the tube the action changes by at most C(b^{1/2}V^{1/2} + V) = o(b). So I ≤ (2S/36 + o(1)) b in the tube.

(iii) *Volume of the tube.* It is at least exp(−CV log b) ≥ exp(−Cb/log b), including the factor for the component field.

(iv) *Normalization.* Part (i) of the proof of Proposition 10 holds at level m, because V·exp(−μ_m^{1/5}) ≤ 1: I ≥ 0, |E| ≤ 1, and |g| ≤ e − 1 for fields with a large plaquette. So the full integral is at most 8, and P_m(h_b) ≥ exp(−(2S/36 + o(1)) b), where 2S/36 ≤ .6917.

(v) *All finer lattices.* The proof of Proposition 8 gives |P_m(h) − P_N(h)| ≤ CP⁴b²¹⁶e^{−b} for every m ≤ N. This is negligible, because .6917 < 1. By (4) of the text (Z_b/Z_a)² = P_N(h_b)/P_N(h_B) ≥ P_N(h_b). Take the root.

*Case N < m\*.* Then V_N ≤ b/(log b)², and the Wilson action on the lattice N itself can be used. There is no threshold. The action is nonnegative, so the full integral is at most 1. (ii) and (iii) hold with β_N in place of β_m, and N ≥ 0 gives n ≥ P → ∞. This is the lower bound in (1).

*Upper bound.* By Proposition 10, P₀(h_b)/P₀(h_B) ≤ 8 exp(−λ′μ² + CP⁴ log b) ≤ exp(−¾λ′μ²). By Proposition 8 the same holds at level N, with 2/3 in place of ¾. Take the root. ∎

*Remark on (v).* The bound e^{−b} of the paper is needed. The formal version of Proposition 8 has e^{−b/2}, which is enough for the small-torus theorem and not enough here; e^{−.7 b} would do.

## 4. Why this is not a string tension, and what is missing

*Added later the same day.* YM-R110xv, YM-R110s and YM-R110sd now give a string tension, conditional on (S′) and on the block step for general cluster weights. They do not use long tori with their own density: they insert a detector of the flux on the small box and use the chessboard estimate. This section is kept as the record of the obstacle that they avoid.

Let λ₀ > λ₁ be the largest eigenvalues of the transfer matrix in the two flux sectors on the circle 6ℓ. A string tension needs a lower bound for log(λ₀/λ₁) that is uniform in the cutoff and grows with the length of the circle. On a box of time extent x ≥ 3ℓ, with r = Z_b/Z_a,

    x log(λ₀/λ₁) ≥ 2r − exp(−4 x/(3ℓ)),                                                                  (3)

because the excited states add at most exp(−4x/(3ℓ)) (proof of Proposition 3). On the box B the error is e^{−4}, and r may be as small as e^{−sβ₀}. If log(λ₀/λ₁) were zero, r > 0 could still come from the excited states alone. A finite number of boxes of fixed shape cannot exclude this.

By (3) boxes with x/ℓ ≥ 10β₀ would be enough, if the lower bound (1) also holds for them. Its proof has then to be localized near the vortex, because the volume of the box is no longer small against b. This looks possible, since outside the vortex the field is flat. The real obstacle is (S). In the present method the number of copies is the area of the box in units of ℓ², and it is fixed **before** b. One of the following would remove it:

- **(L)** hypothesis (S′) for a fixed number of copies on tori with one or two long sides (k₁P, k₂P, P, P), with constants that do not depend on k₁, k₂ ≤ b. The estimates of the source are local, so this is plausible. But its lattice type has one side for all four directions (`YM/Lattice/Site.lean:18-19`).
- **(K)** the constants of the source with an explicit dependence on the number K of copies, good enough for K of order √b.

The goal would be a theorem on confinement: an energy of electric flux of order exp(−(s + ε)β₀)/(β₀ℓ), and then an area law, on ℤ² × (small twisted torus), uniformly in the cutoff. This would be a dynamical effect, which the gap of the small-torus theorem is not. It would still not be a statement about ℝ⁴.
