# YM-R79r. Independent review of the cubic electric-mark radius bound (YM-R79)

Request R-31 of the PI (2026-12-07 03:41 UTC), kind: independent technical review. Reviewer: claude-r79r (Claude Opus 5.5). The author of YM-R79 is a Codex session, so this is a cross-family review. Reviewed revision: `8b890ac`, the note `notes/YM-R79-magnetic-reference.md` (cited as "R79, line n" by its line numbers at that revision) and `ledger/evidence/YM-R79/`. Context read: `notes/YM-R78a-leading-cycle.md`, protocol §§3–8, and the YM-R73r review `notes/YM-R73r-zero-audit.md` (another branch, read with `git show`; revision on the tracker). The companion note `YM-R79-square-endpoint.md` is under a separate review and was not read.

Notation. H_m=2 log Z_m−log Z_{2m} as in R79; ν is the three-dimensional Wilson law at coupling β on (Z/LZ)³; P=E₀=3L³; ℓ=log(eβ)/L³. To avoid a clash with the slice constant ∫W of R79, the electric scalar of the request is written c and the slice constant is written ∫W.

## Result

1. **Verdict on YM-R79 at `8b890ac`: `accept` with wording changes.** Every step of the radius bound was re-derived independently; no error affects it. Both committed controls replay byte for byte. (**conjectured**: paper re-derivation; replays **reproduced**)
2. The coefficient [z^{4m}]H_m=2 Tr G^m, the count k=2L³−2 of independent Haar faces against M=2L³+1 free links, the angle bound E_ν θ_p²≤C₁(1+ℓ)/β, the density bound C₃β^{3/2}, the packet slope D^{7/2}, the Rayleigh bound β^{3/2}(1+ℓ)^{−9/2} and the Newton bound are correct with absolute constants. The quantifiers ∃C,β₀ ∀β≥β₀ ∀L≥5 ∀m≥2 hold; the proof also covers L=4 and m=1. (**conjectured**)
3. Strongest surviving statement, constant-free: R≤2^{−1/(4m)}Λ₁^{−1/4} for every β>0, L≥4, m≥1, where Λ₁ is the largest eigenvalue of the one-face block ρ_d²ρ_e²Cov_ν(χ_d(U_p),χ_e(U_p)). Thus R<1 as soon as Λ₁>2^{−1/m}; R79 shows Λ₁≥c₇β^{3/2}(1+ℓ)^{−9/2} for β≥β₀. (**conjectured**)
4. Replacing K by K/c on every temporal edge gives exactly H_{m,c}(z)=H_m(w) with w=z/(c−(c−1)z), that is 1/z−1=(1/w−1)/c; the per-slice factors (1−(1−1/c)z)^{E₀} cancel. Hence R_c≤c·2^{−1/(4m)}Λ₁^{−1/4}: the obstruction persists for every c≤c₀β^{3/8}(1+ℓ)^{−9/8}, uniformly in L and m. A singularity of H_m in the closed disc |w−1/2|≤1/2 (w≠1) obstructs every c>0; on one isolated square the z⁴ symmetry supplies such a singularity once R<1/√2. (**conjectured**)
5. First unresolved regime: c≳β^{3/8}. It contains the normalization that removes the drift of the top eigenvalue, c_P=Λ_top(A(1))^{1/E₀}, for which e^{−C}β^{1−5/(2L³)}≤c_P≤e^{C}β^{1+1/(2L³)} on the cubic box. The first coefficient alone cannot decide this regime. So the cubic obstruction is established for normalizations c≪β^{3/8}, including R79's c=1, and is open at the drift-free normalization. (**conjectured**)
6. Against YM-R73r: R73r's scalar acts on the magnetic slice weight, which R79 does not mark, so that effect is absent here; R79's only scalar freedom is a Möbius map fixing 0 and 1. The drift phenomenon of R73r reappears in the form c_P≍β. On one square, unlike R73r's Z₂ square at c=λ₀, the obstruction is uniform in c. (**conjectured**)

## Labels

- Result 1: the re-derivation is a natural-language proof by one reviewer of a different model family, hence **conjectured** under README §"Truth standard"; the replays of `face_order.py` and `cube_mark.py` are **reproduced** (identical output, §E1).
- Results 2–6: **conjectured** (paper derivations in §§E3–E5).
- Numerical controls of §E6: see the labels given there.

## Evidence

### E1. Replay of the committed controls

From `ledger/evidence/YM-R79`, each under the shared CPU lock at `nice -n 19`:

```
python3 -B face_order.py   # identical to face-order.txt: L=5: 248 ..., L=6: 430 ..., L=7: 684 ... ; M-k=3
python3 -B cube_mark.py    # identical to cube-mark.txt: 28567323/1142440000 (direct = covariance)
```

### E2. Line-specific verdict on R79 at `8b890ac`

| R79 line | Content | Verdict |
|---|---|---|
| 5 | Statement, L≥5, m≥2 | Correct. The proof also gives L=4 (straight winding 4-cycles add degree-4 states, which only enlarge G; the plaquette packets and Tr G^m≥PΛ^m are unchanged) and m=1. L=3 fails (girth 3). |
| 7 | Same constants for all L≥5, m≥2 | Correct: c₀, C, C₁–C₄, c₅–c₇ and A are absolute; β₀ is fixed by R₀≤1/8, which is uniform because ℓ≤log(eβ)/125. |
| 9 | Consequences | Correct. "β tending to infinity at most logarithmically in m" is stronger than needed: R=O(β^{−3/8}) whenever log β=O(L³). "Approaching zero along any sequence with β→∞" is correct uniformly in L, m. Change requested: add that the obstruction concerns the marking J+z(K−J) and its rescalings K/c with c≪β^{3/8}, and is open at the drift-free normalization (§E4.5). |
| 13 | Labels | Appropriate. |
| 17 | Transfer, cancellation of ∫W, positivity on [0,1] | Correct; the edge kernel (1−z)+z p is pointwise positive on [0,1]. |
| 19 | Peter–Weyl eigenvalues, trace class, minimal support | Correct; "form a square" uses L≥5. |
| 21–25 | Expansion of A(z), ∧², Gram matrix | Correct (§E3.1). |
| 27–29 | Formula (1) | Correct. |
| 31 | Haar case gives R78a | Correct. |
| 35–39 | f, concavity, upper pressure bound | Correct (§E3.2). |
| 41–47 | Selection of k=2L³−2 faces, product law, lower bound | Correct; f(β/2) bound uses β≥2. The count is maximal (§E3.2). |
| 49–51 | E_ν θ_p², R₀, probability 3/4 | Correct. |
| 53 | Density bound | Correct. Notation: M denotes both 2L³+1 (line 37) and the density bound; rename one. |
| 57–63 | Packet, ρ_d≥1/2, slope | Correct (§E3.4). |
| 65–67 | Variance lemma, bound (2) | Correct; 1/(32B²) is valid (the sharp constant is 1/12). |
| 69 | Rayleigh, Jensen, trace | Correct. |
| 73–77 | Newton bound after cancellation | Correct (§E3.5). Suggest adding the constant-free form of Result 3. |
| 81 | Evidence | Replays (§E1). |
| 85 | Not done | Correct; add the dependence on the scalar normalization (Results 4–5). |

### E3. Re-derivations

**E3.1 Coefficient.** Put a∧b=(a⊗b−b⊗a)/√2, so ⟨a∧b,c∧d⟩=⟨a,c⟩⟨b,d⟩−⟨a,d⟩⟨b,c⟩. Since P_A(a⊗b)=2^{−1/2}a∧b=−P_A(b⊗a), the cross term of (|a⟩⟨a|+|b⟩⟨b|)^{⊗2} restricted to ∧² is |a∧b⟩⟨a∧b|, and ∧² of a rank-one operator vanishes. A(z) has no terms of degree 1, 2 or 3: a nonconstant gauge-invariant Peter–Weyl state is supported on a subgraph of minimum degree two, and the girth is four for L≥4. Hence ∧²A(z)=z⁴S+O(z⁵) in trace norm with S=Σ_iρ_{d(i)}⁴|h∧hχ_i⟩⟨h∧hχ_i| and, because ⟨h,h⟩=1, ⟨h∧hχ_i,h∧hχ_j⟩=E_ν[χ_iχ_j]−E_νχ_i E_νχ_j. With Ve_i=ρ_i²h∧hχ_i one has S=VV* and G=V*V, so Tr S^m=Tr G^m. Functoriality ∧²(A^m)=(∧²A)^m and (Tr B)²−Tr B²=2Tr∧²B give Z_m²−Z_{2m}=2z^{4m}Tr G^m+O(z^{4m+1}), and Z_{2m}(0)=1 gives (1). At L=5 the 3L² straight winding 5-cycles enter A only at degree five and do not touch the coefficient at degree 4m.

**E3.2 Pressure bounds and the leftover logarithm.** f is concave with f(0)=0, so βf′(β)≤f(β) and f′(β)≤2[f(β)−f(β/2)]/β. Upper bound: fixing a spanning tree (L³−1 edges) leaves M=2L³+1 independent Haar links; on the event that all lie in the ball of radius ε=β^{−1/2} every face has θ_p≤4ε, hence βS≤8P, and f(β)≤(3/2)M log β+(8+log(1/c₀))P. Lower bound: under the product law the k selected holonomies are independent Haar by the fresh-edge order (replayed, §E1), and the one-face integral is ≤C(1+t)^{−3/2}; thus f(β/2)≥(3/2)k log β−C′P for β≥2. Since M−k=3, f′(β)≤(2/β)[(9/2)log β+C″P]. The symmetry group of the cubic torus acts transitively on plaquettes and τ is inversion invariant, so E_ν(1−cos θ_p)=f′/P≤(3 log β/L³+2C″)/β, and θ²≤(π²/2)(1−cos θ) gives R79's line 49. The count k=2L³−2 equals the rank of the face-to-edge boundary map of the cubic torus (F₂ and Q rank, control in §E6), so no larger family of faces has independent boundaries, and M−k=(E₀−L³+1)−rank ∂₂=b₁(T³)=3. The leftover (9/2)log β is the price of the three noncontractible cycles; it is harmless because it is divided by L³. (Equipartition suggests the true value βE_ν(1−cos θ_p)→1 with no logarithm, so the term is an artifact of the method, not of the measure.)

**E3.3 Uniform angle concentration and the conditional density.** Markov's inequality with A≥4C₁ gives ν(θ_p≤R₀)≥3/4, uniformly in L≥5. Conditionally on all links except one edge e of p, the density of U_e relative to Haar is exp(tτ(Uq))/∫exp(tτ(Vq))dV with Σ_{p'∋e}V_{p'}=t′q, |q|=1, t=βt′≤4β (four incident spatial plaquettes, real linearity of the half-trace). Restricting the normalizer to the ball of radius r=(1+t)^{−1/2} about q^{−1} bounds the density by e^{tr²/2}/(c₀r³)≤e^{1/2}c₀^{−1}(1+t)^{3/2}. Conditionally U_p=aU_e^{±1}b, a Haar-preserving map; averaging gives the unconditional bound C₃β^{3/2} relative to Haar. In s=θ_p² the density is at most C₃β^{3/2}sin²θ/(πθ)≤C₃β^{3/2}R₀/π on [0,R₀²].

**E3.4 Character packet and Rayleigh quotient.** For d≤D≤1/R₀ one has d²≤β/A. Under the probability ∝exp(β cos u) on [−π,π], E u²≤C/β, and cos(du)≥1−d²u²/2 gives I_d/I₀≥1−Cd²/(2β); with I₁≤I₀ this yields ρ_d≥1/2 for A large. χ_d(θ)=Σ_k cos kθ (k=1−d,3−d,…,d−1), d/ds cos(k√s)=−(k²/2)sinc(k√s), Σk²=d(d²−1)/3, and |k|√s<1 on [0,R₀²], where sinc≥sin 1. So |F′|≥(sin 1/8)N^{−1/2}Σ_d d(d²−1)/3≥c₅D^{7/2} once D≥8. The density of F on the conditioning event is ≤(C₃β^{3/2}R₀/π)/(p₀c₅D^{7/2}); a variable with density ≤B has variance ≥1/(32B²); Var F≥p₀Var(F|θ_p≤R₀); and D≥1/(2R₀) gives Var_ν F≥c R₀^{−9}β^{−3}=c₇β^{3/2}(1+ℓ)^{−9/2}. The upper bound Var≤C₃β^{3/2}Σ|a_d|² is consistent with it.

**E3.5 Newton bound after cancellation.** E(z) has degree E₀ in trace norm, so Z_n has degree ≤nE₀ and Z_n(0)=1. After removing common factors the numerator and denominator of Z_m²/Z_{2m}, normalized at 0, have total degree ≤4mE₀; with N such factors (1−z/a)^{±1} at distance ≥R, |[z^k]H_m|≤(N/k)R^{−k}. Spectral Jensen gives ⟨v,G^mv⟩≥⟨v,Gv⟩^m for unit v, and G^m≥0 gives Tr G^m≥Σ_p⟨v_p,G^mv_p⟩ for the P orthonormal packets. At k=4m, 2PΛ^m≤E₀R^{−4m} with P=E₀, so the volume cancels. Using the top eigenvector of each one-face block instead of the explicit packet gives Result 3.

**E3.6 Quantifiers, L=5, small period.** β₀ enters only through β≥1 (ε≤1 and the density bound), β≥2 (f(β/2)), R₀≤1/8 and D≥8; none depends on L or m, and 2^{−1/(4m)}≤1. The conclusion R<1 needs the further absolute threshold C(1+log(eβ)/125)^{9/8}β^{−3/8}<1, which R79 does not compute (its line 85 says so). At L=5 the extra winding states are of degree five and the selection of §E3.2 is verified (E₀=P=375, k=248). For m=1 and m=2 the same proof applies; small m only improves the factor 2^{−1/(4m)}.

### E4. Scalar normalization of the electric marks

**E4.1 Exact reparameterization.** For c>0 let E_c(z)=⊗_e[J+z(K/c−J)]. On the trivial representation of an edge the factor is α(z)=1−(1−1/c)z; on dimension d≥2 it is zρ_d/c=α(z)w(z)ρ_d with

    w(z) = z/(cα(z)) = z/(c−(c−1)z),        z = cw/(1+(c−1)w).

Every Peter–Weyl eigenvalue z^k∏ρ_d of E becomes α^{E₀−k}(z/c)^k∏ρ_d=α^{E₀}w^k∏ρ_d, so E_c(z)=α(z)^{E₀}E(w(z)), A_c(z)=α(z)^{E₀}A(w(z)) and Z_{n,c}(z)=α(z)^{nE₀}Z_n(w(z)). In Z_{m,c}²/Z_{2m,c} the factors α^{2mE₀} cancel, so H_{m,c}(z)=H_m(w(z)) as germs and as reduced rational functions. The map fixes 0 and 1 and has w′(0)=1/c. In the coordinates q=1/z−1 and Q=1/w−1 it is the dilation q=Q/c; the physical point is q=Q=0 and the expansion point z=0 is q=∞. The magnetic weight carries no mark, so a scalar on W cancels per slice and has no effect at all.

**E4.2 The obstruction persists up to c of order β^{3/8}.** Z_{n,c} has degree ≤nE₀ and value 1 at 0, and [z^{4m}]H_{m,c}=2c^{−4m}Tr G^m with all lower coefficients zero (w=z/c+O(z²)). The Newton argument applies verbatim:

    R_c ≤ c · 2^{−1/(4m)} Λ₁^{−1/4} ≤ C c β^{−3/8} (1+ℓ)^{9/8}.

Hence R_c≤1/2 for every c≤c₀β^{3/8}(1+ℓ)^{−9/8} with c₀=1/(2C), uniformly in L≥5 and m≥2. (Transporting the c=1 singularity |w₀|≤R through the Möbius map gives only the smaller range c<(1+R)/(2R).)

**E4.3 What any scalar can and cannot do.** A singularity Q of H_m (c=1 coordinates) becomes z with |z|=1/|1+Q/c|. If Re Q≥0 (and Q≠0), then |1+Q/c|²≥1+|Q|²/c²>1, so |z|<1 for every c>0; and Re Q≥0 is equivalent to |w−1/2|≤1/2. If Re Q<0, then |z|>1 exactly when c>|Q|²/(2|Re Q|), and the best value over c is |z|=1/|sin arg Q|, at c=|Q|²/|Re Q|. Consequently: (i) the set of c>0 for which the Taylor series of H_{m,c} at 0 has radius >1 is empty or an interval (c_min,∞); (ii) it is empty as soon as one singularity of H_m lies in the closed disc with diameter [0,1], w≠1 (w=1 is excluded by Z_n(1)>0); (iii) as c→∞ every singularity tends to z=1, so a successful large c leaves a radius 1+O(1/c), and the series at z=1 converges slowly.

**E4.4 One isolated square: an obstruction uniform in c.** On a single open square E(z)=|1⟩⟨1|+z⁴Σ_dρ_d⁴|χ_d⟩⟨χ_d| exactly, so H_m is a function of z⁴ and its singularities come in orbits {i^kw₀}. One member has |arg w|≤π/4, hence Re w≥|w|/√2>|w|² when |w|<1/√2, and by E4.3(ii) no c>0 restores convergence. The same Newton argument with E₀=4, P=1 gives R≤(2/Λ₁^m)^{1/(4m)}→0 as β→∞ on the square, so for large β the series of H_{m,c} diverges at z=1 for every c>0. This geometry is under separate review; it is used here as an exactly symmetric control.

**E4.5 The drift-free normalization on the cubic box.** Let Λ_top be the top eigenvalue of A(1)=hKh on the invariant space. A_c(0)=|h⟩⟨h| has top eigenvalue 1 and A_c(1) has Λ_top c^{−E₀}, so c_P=Λ_top^{1/E₀} is the analog of R73r's Perron normalization c=λ₀.

- Upper bound: ‖hKh‖≤‖h‖_∞²‖K‖≤sup W/∫W=e^{f(β)}≤β^{(3/2)M}e^{CP}, hence c_P≤e^Cβ^{1+1/(2L³)}.
- Lower bound: Λ_top≥⟨h,A(1)h⟩=(∫W)^{−2}∬W(x)K(x,y)W(y)dxdy. The integrand is invariant under simultaneous gauge transformations, so the tree gauge may be fixed on x alone (y↦g·y preserves Haar). Restrict the M free links of x and all E₀ links of y to the ball of radius ε=β^{−1/2}. There W≥e^{βP−8P} for both copies, each edge factor p(x_ey_e^{−1})≥e^{β−2}/a₀≥cβ^{3/2} (a₀=2I₁(β)/β), and the volume is ≥(c₀β^{−3/2})^{M+E₀}. With (∫W)^{−2}=e^{−2βP+2f(β)}≥e^{−2βP}β^{3k}e^{−2C′P}, the powers of β add to 3k−(3/2)M=3L³−15/2. Hence Λ_top≥β^{3L³−15/2}e^{−C″P} and c_P≥e^{−C″}β^{1−5/(2L³)}.

So c_P≍β up to factors β^{O(L^{−3})}, far beyond β^{3/8}. At c=c_P the leading coefficient 2Tr G^m c_P^{−4m} is small and the Newton estimate is vacuous. On one square the same counting gives Λ_top≍β^{3/2} and c_P≍β^{3/8}, at the threshold scale; E4.4 covers it anyway.

**E4.6 The first coefficient cannot decide the regime c≳β^{3/8}.** Write v_j=1/w_j for the zeros (ε_j=+1) and poles (ε_j=−1) of the reduced Z_m²/Z_{2m}. Everything R79 uses is Σ_jε_jv_j^k=0 for 1≤k<4m, Σ_jε_jv_j^{4m}=−8m Tr G^m and Σ_j1≤4mE₀. These constraints are met by configurations with every Re v_j<1, which by E4.3 are all removable by a large c. Example: a zero of even multiplicity 2r at v=−a (zeros of Z_m² have even multiplicity) and poles at the 2r roots of (x+a)^{2r}−δx^{2r−4m}, with 2m≤r≤mE₀. The elementary symmetric functions agree below degree 4m, so by Newton's identities the power sums agree below 4m, and the difference at 4m is ±4mδ; choose the sign of δ and |δ|=2Tr G^m. If (a/2)^{2r}>|δ|(3a/2)^{2r−4m}, Rouché's theorem on |x+a|=a/2 puts all 2r poles in |v+a|<a/2, hence in Re v<0. A uniform-in-c obstruction on the cubic box therefore needs information on the arguments of the singularities, not only on |w|.

**E4.7 A heuristic for the cubic box.** If the singularities of H_m nearest to the origin were, up to a small perturbation, those of a function of w⁴ (as on one square), E4.4 would give a singularity in the disc with diameter [0,1] and no scalar normalization would help. Products of single-plaquette characters do depend on w⁴ alone. GAP: connected supports of six or more edges (1×2 rectangles, bent hexagons, theta graphs) also contribute at |w|≍β^{−3/8}, and nothing here controls them. (**conjectured**)

### E5. Comparison with YM-R73r

1. R73r divides the magnetic slice weight of the R71 split by c; the electric marks are not rescaled, so the zeros move by a map that is not a reparameterization of z. In R79 the magnetic weight is the unmarked reference and the per-slice constant ∫W cancels; that scalar is inert. R79's only scalar freedom, K/c, transports the singularities by the Möbius map of E4.1. The R79 radius is therefore not a scalar artifact of R73r's kind for c≪β^{3/8}.
2. R73r's drift s=(λ₀/c)^w has an R79 analog: the top eigenvalue of the marked transfer rises from 1 at z=0 to Λ_top≍β^{E₀} at z=1 (E4.5). The R73r remedy, the Perron normalization, corresponds here to c_P≍β, which lies outside the range of E4.2. Whether the cubic obstruction is "a property of c=1" in R73r's sense is open.
3. On one square the answer differs from R73r's Z₂ square. There c=λ₀ gave radius 2.25328 at every width. Here the z⁴ symmetry makes the obstruction uniform in c at large β (E4.4). The difference is structural: R71's magnetic marks are linear in z and break the four-fold symmetry, while R79 marks only the four electric edges of the square.
4. R73r's overlap parameter σ²≤1 is bounded. R79's one-face Gram eigenvalue Λ₁ grows like β^{3/2}, because characters of dimension d≍β^{1/2} fluctuate strongly under ν. No finite gauge group has this mechanism: there Λ₁≤Σ_π(dim π)²=|G| for every β.

### E6. Controls

GAP (checkpoint): the independent controls (rank of the face boundary map for L=4–8; exact single-square spectra, radius, c_P and the transported radii; a Monte Carlo estimate of Λ₁ on the L=5 torus) are being prepared. Resume here.

## Not done / not checked

- No Lean formalization; no interval enclosure of any constant; the absolute constants C, β₀ of R79 remain unspecified, as R79 states.
- The companion note on the single square was not read; E4.4 uses only the exact z⁴ structure of that geometry.
- E4.7 is a heuristic; the cubic box at the drift-free normalization is open.

## Questions for the strategist

1. Since H_{m,c}(z)=H_m(z/(c−(c−1)z)) exactly, would it help to state future radius results in the coordinate q=1/z−1, where the scalar acts by dilation and the obstruction sets are half-planes?
2. Is a bound on the arguments of the small singularities on the cubic box (E4.7) worth a packet? It would decide whether any scalar normalization, including c_P≍β, can restore convergence at z=1.
