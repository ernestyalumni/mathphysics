# YM-DS2 registration: hereditary SU(2) plaquette response

## Question and predictions

Use the Wilson specification at conventional coupling β≥0 in four dimensions, a fixed-link set F (values I), and arbitrary additional frozen links P. For every lattice plaquette p let B be its free links before P is frozen; use all such block translates with unit weight. The Dobrushin–Shlosman hereditary sufficient condition is the blockwise maximum over Q⊆B\P of the weighted Wasserstein coefficients in YM-DS1, Proposition 1. No Wilson-spectrum or continuum claim follows from this computation.

Derive a bound for m=|Q|≤4 by integrating one unperturbed site j. Put t=β/4; let g(c)=log ∫ exp(⟨c,y⟩)dy; use the source Hexagon v7 sharp-quarter, von Mises–Fisher Poincaré, Bessel derivative, tilt and one-site lemmas at radius 6β. With τ=1/4, λ lower for Hess g, M upper for D³g, A upper for |∇g| at radius 5β, define
w=β²(τ−λ)/2, e=1+w+w²≥exp(w), s=1/4+(e−1)e·289/1000, C=β sA+(5/3)β³ M e.
For m≥2 and (m−2)C<1, define d=C/(1−(m−2)C) and T_h=w_h+t w_j for h≠j (using w_h as link weights, unrelated to tilt scalar w). For perturbing external field i∈Q let
K_{i,j}=s/(1+C) · (T_i + d Σ_{h≠j} T_h).
Choose the minimum over j∈Q\{i}. For m=1 K_i=w_i/4. The upper bound for a unit boundary link difference at k outside B is β/w_k times the sum of K_i over its partners i in Q. The maximum over all Q⊆B gives a hereditary row bound. Each free k is in six block plaquettes; the total row is divided by six. Confirm this derivation in the note before relying on it.

Analytic universal check: each k has 18 partners and each partner belongs to five other block plaquettes not containing k: at most 90 incidences. At β=6/25, use λ≥19/100, M≤1/10, A≤57/200. Predict the universal unweighted bound 15 β s(1+t)/(1−2C)<1. This is above 2/9; a strict sufficient contraction is the criterion, even with arbitrary frozen patterns.

Periodic arithmetic check: independently enumerate each class of free k on the side-four stencil; enumerate all B not containing k with at least one partner, and all Q⊆B; check the W4F histogram and 2604 incidences of the previous exact Z2 calculation, and count G116. Evaluate rational upper bounds at β=.24, .25 for G116 and β=.30, .31, .315, .3162, .32 for W4F using (i) unit weights and/or (ii) positive integer rounded Perron weights of the ordinary free-partner matrix (50 iterations, max scale 10000). The rounded weights are valid arbitrary positive weights regardless of generation accuracy. Use rational square-root enclosures at 10^-6, upper e and s as given, and exact Fraction arithmetic or integer outward rounding. Record all upper rows or their exact maximum, weight list and complete incidence counts. Predict G116 passes .24 and maybe .25 with weights; W4F passes .30 and likely .31, .3162 uncertain. A failure means only that this sufficient bound misses the point; no claims about the true coefficient. The number 49/155 is the prescribed worst-case single-link class ceiling of W4.

One desktop core at nice 19, <30 MB, no GPU, initial hard limit 30 seconds. If a later search is needed it will be registered separately and coordinated with the PI.
