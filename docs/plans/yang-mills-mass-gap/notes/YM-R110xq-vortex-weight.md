# YM-R110xq. The free energy of a center vortex stays finite in the continuum limit

Author: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. Setting and notation of `YM-R110x-small-torus-theorem.md`. **Status: conjectured** (paper proof, no second reader).

## Result

Let B = (3l, 6l; l, l), and let Z_a, Z_b be the partition functions with the twist of the small torus, without and with a center vortex through the plane (1,2). The small-torus theorem uses that Z_b/Z_a is small. Here is a bound from the other side.

**Proposition.** Assume (S′): hypothesis (S) holds for every period P that is a multiple of 4 with P ≥ P₀, where P₀ ≤ C_S (log b)^q. For every ε > 0 and all large b of the sequence, for every P with

    b/μ ≤ P⁴ ≤ b/(log b)²,      μ = exp((log log b)²),                                   (1)

and for **every** cutoff N, with β₀ = b/36 the Wilson coupling on the coarsest lattice,

    Z_b(B)/Z_a(B) ≥ exp(−(s + ε) β₀),      s = 12.45.                                     (2)

So the free energy of the vortex is at most (s + ε)β₀, uniformly in the cutoff. The same holds for every fixed box (k₁l, k₂l; l, l) with k₁ ≥ 3, k₂ ≥ 6, under (S′) for the matching number of copies. If the box carries a self-dual field of charge 1/2, then s = π² = 9.87, which is the value of semiclassics.

*Consequence.* Let A₀, A₁ be the partition functions with zero and one unit of electric flux in direction 2. Then −log(A₁/A₀) = 2 artanh(Z_b/Z_a) ≥ 2 exp(−(s + ε)β₀). On this box electric flux costs a strictly positive free energy, and the cost does not vanish when the cutoff is removed. It is not of any order in perturbation theory. It is **not** yet a string tension (Section 3).

(S′) is what the construction of the source provides according to its proof: the periods are P₀ + 4k, k = 0, 1, 2, … (`Wait.engine_short`). The formal statement `sheet_history` exports only P₀. The window (1) is not empty, since μ grows faster than every power of log b.

## 1. A field with both twists and action below 12.45

Put l = 1 and z = y₃ + i y₄. Let ℘ be the Weierstrass function with periods 2 and 2i, e₁ = ℘(1), and let n(y) ∈ S² be the stereographic image of ℘(z)/e₁. Then ℘(z+1)/e₁ = (f+1)/(f−1) and ℘(z+i)/e₁ = −(f−1)/(f+1) with f = ℘(z)/e₁, so the two shifts act on n as rotations by π about two orthogonal axes. Thus n obeys the twisted boundary conditions of the small torus. Put

    Ω(x₂, y) = exp(iθ(x₂) n(y)·σ),      θ from 0 at x₂ = 0 to π at x₂ ≥ w.

Ω is a gauge transformation with Ω = 1 at one end and Ω = −1 at the other. Let the field be s(x₁) times the pure gauge field of Ω, with s from 0 to 1 on [0, v]. After x₁ = v it is a pure gauge field, and transforming it to zero puts Ω⁻¹ on the links that cross x₁ = v. Going once around direction 2, Ω changes sign. This is the twist of the plane (1,2).

For linear profiles, with D = ∫|∇n|² = 4π and Q = ∫|∂₃n × ∂₄n|² = 51.25 over the cell, the action Σ(1 − εa₀) tends for lattice spacing to zero to

    S(v, w) = ½[ (π²/w + wD/2)/v + (2v/15)( π²D/(2w) + (3w/8)Q ) ],

with minimum 12.24 at v = 1.31, w = 1.50. The lattice field was built with v = w = 1.25 on (3n, 6n; n, n): S = 12.015, 12.336, 12.392, 12.411 for n = 4, 8, 12, 16, against 12.436 from the formula. The largest plaquette has 1 − εa₀ ≤ 24/n⁴ for all four n (`ledger/evidence/YM-R110xp/vortex_background.rs`, `.txt`).

## 2. Proof of the proposition

Let V = P⁴. By Proposition 4 of the text the sector h_b is Z_b(B)², two copies of B. Take the field of Section 1 with n = P on both.

(i) *It is a small field.* The normalized chord of every plaquette is at most C/P² (C = 7 in the four computed cases). This is at most t₀/2 for large b, because t₀ = μ b^(−1/2) and P⁴ ≥ b/μ. If every link is moved by at most b^(−1/2), the chords stay below t₀, since μ → ∞. So there is no large plaquette in the tube, g = 1, and |E| ≤ V b^(−11/10) → 0.

(ii) *Its action.* The field is piecewise smooth on the scale P, with |F| ≤ C/P² and covariant derivatives at most C/P³ away from finitely many hyperplanes. By the exponential weights J_p = Σ_j c_j F_j + O(P^(−3)), except near these hyperplanes, where the error is O(P^(−2)) on a fraction O(1/P) of the sites. With the normalization λδ_ij + Σ_k c_i c_j = δ_ij the quadratic part of I is bΣ_p ½ chord² (1 + O(1/P)) = (b/36)·2S·(1 + O(1/P)). The cubic and quartic terms are O(bP^(−2)), the loop terms O(μ^θ). In the tube the action changes by at most C(b^(1/2) V^(1/2) + V) = o(b). So I ≤ (2S/36 + o(1)) b in the tube.

(iii) *Volume of the tube.* It is at least exp(−CV log b) ≥ exp(−Cb/log b), including the factor for the component field.

(iv) *Normalization.* Z_tot ≤ 8 by part (i) of the proof of Proposition 10. That part uses Vw ≤ 1, which holds for V ≤ b. Hence P₀(h_b) ≥ exp(−(2S/36 + o(1)) b), and 2S/36 ≤ .6917.

(v) *All cutoffs.* By Proposition 8, |P₀(h_b) − P_N(h_b)| ≤ CP⁴ b²¹⁶ e^(−b), which is negligible because .6917 < 1. By (4) of the text (Z_b/Z_a)² = P_N(h_b)/P_N(h_B) ≥ P_N(h_b). Take the root. ∎

*Two remarks on (v).* The paper bound e^(−b) is needed here. The formal version of Proposition 8 has e^(−b/2), which is enough for the small-torus theorem and not enough for this. For the limit N → ∞ alone only the noise term e^(−3b) remains.

## 3. Why this is not a string tension, and what is missing

Let λ₀ > λ₁ be the largest eigenvalues of the transfer matrix in the two flux sectors on the circle 6l. A string tension needs log(λ₀/λ₁) > 0 uniformly in the cutoff, growing with the length of the circle. On a box of time extent x,

    −log(A₁/A₀) = x log(λ₀/λ₁) + O(e^(−1.3 x/l)),

and (2) makes the left side only as large as e^(−sβ₀). To read off λ₀/λ₁ the excited states must be smaller than that, which needs x/l of order β₀.

A second way counts sign changes of the Polyakov loop along the time direction. The probability of two changes must be small against the probability of one. Both are exponentially small in b, so the least actions of such fields must be known up to O(1/b). The finite length of the box changes them by a relative amount of order e^(−πx/l), through the periodic images of a vortex or through an antivortex. So x/l must be of order log b.

In both cases the box must become longer when b grows. In the present method the number of copies is the area of the box, and it is fixed **before** b, since the constants of (S) depend on the group. So the method cannot reach this as it stands. One of the following would do:

- **(L)** hypothesis (S) for SU(2) or for a fixed number of copies on tori with two long sides (k₁P, k₂P, P, P), with constants that do not depend on k₁, k₂ ≤ (log b)². The estimates of the source are local, so this is plausible; but its lattice type has one side for all four directions (`YM/Lattice/Site.lean:18-19`).
- **(K)** the source's constants with an explicit dependence on the number K of copies that is good enough for K of order (log b)².

With (L) or (K) the goal would be a theorem on confinement: an area law and an energy gap between the flux sectors on ℤ² × (small twisted torus), of order exp(−π²β₀) in units of 1/l², uniformly in the cutoff. This would be a dynamical effect, which the gap of the small-torus theorem is not. It would still not be a statement about ℝ⁴.
