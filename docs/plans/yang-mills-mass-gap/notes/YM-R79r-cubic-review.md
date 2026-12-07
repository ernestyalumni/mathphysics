# YM-R79r. Independent review of the cubic electric-mark radius bound (YM-R79)

Request R-31 of the PI (2026-12-07 03:41 UTC), kind: independent technical review. Reviewer: claude-r79r (Claude Opus 5.5). The author of YM-R79 is a Codex session, so this is a cross-family review. Reviewed revision: `8b890ac`, the note `notes/YM-R79-magnetic-reference.md` (cited as "R79, line n" by its line numbers at that revision) and `ledger/evidence/YM-R79/`. Context read: `notes/YM-R78a-leading-cycle.md`, protocol §§3–8, and the YM-R73r review `notes/YM-R73r-zero-audit.md` (another branch, read with `git show`; revision on the tracker). The companion note `YM-R79-square-endpoint.md` is under a separate review. I did not read it; after my single-square numbers were fixed I opened only its committed output `ledger/evidence/YM-R79/square-spectrum.txt` and its paragraph at line 70, to compare enclosures (§E6.2).

Notation. H_m=2 log Z_m−log Z_{2m} as in R79; ν is the three-dimensional Wilson law at coupling β on (Z/LZ)³; P=E₀=3L³; ℓ=log(eβ)/L³. To avoid a clash with the slice constant ∫W of R79, the electric scalar of the request is written c and the slice constant is written ∫W.

## Result

1. **Verdict on YM-R79 at `8b890ac`: `accept` with wording changes.** Every step of the radius bound was re-derived independently; no error affects it. Both committed controls replay byte for byte. (**conjectured**: paper re-derivation; replays **reproduced**)
2. The coefficient [z^{4m}]H_m=2 Tr G^m, the count k=2L³−2 of independent Haar faces against M=2L³+1 free links, the angle bound E_ν θ_p²≤C₁(1+ℓ)/β, the density bound C₃β^{3/2}, the packet slope D^{7/2}, the Rayleigh bound β^{3/2}(1+ℓ)^{−9/2} and the Newton bound are correct with absolute constants. The quantifiers ∃C,β₀ ∀β≥β₀ ∀L≥5 ∀m≥2 hold; the proof also covers L=4 and m=1. (**conjectured**)
3. Strongest surviving statement, constant-free: R≤2^{−1/(4m)}Λ₁^{−1/4} for every β>0, L≥4, m≥1, where Λ₁ is the largest eigenvalue of the one-face block ρ_d²ρ_e²Cov_ν(χ_d(U_p),χ_e(U_p)). Thus R<1 as soon as Λ₁>2^{−1/m}; R79 shows Λ₁≥c₇β^{3/2}(1+ℓ)^{−9/2} for β≥β₀. (**conjectured**) A Monte Carlo estimate on L=5 and L=8 gives Λ₁≈0.0041β^{3/2} at weak coupling, Λ₁=0.032 at β=2.5, and Λ₁>2^{−1/2} only from β≈30: the mechanism proves R<1 (m=2) on the cubic box only for β≳30, and says nothing in the scaling window β≈2–3. (**inconclusive** as a bound)
4. Replacing K by K/c on every temporal edge gives exactly H_{m,c}(z)=H_m(w) with w=z/(c−(c−1)z), that is 1/z−1=(1/w−1)/c; the per-slice factors (1−(1−1/c)z)^{E₀} cancel. Hence R_c≤c·2^{−1/(4m)}Λ₁^{−1/4}: the obstruction persists for every c≤c₀β^{3/8}(1+ℓ)^{−9/8}, uniformly in L and m. A singularity of H_m in the closed disc |w−1/2|≤1/2 (w≠1) obstructs every c>0; on one isolated square the z⁴ symmetry supplies such a singularity once R<1/√2. (**conjectured**)
5. First unresolved regime: c≳β^{3/8}. It contains the normalization that removes the drift of the top eigenvalue, c_P=Λ_top(A(1))^{1/E₀}, for which e^{−C}β^{1−5/(2L³)}≤c_P≤e^{C}β^{1+1/(2L³)} on the cubic box. The first coefficient alone cannot decide this regime. So the cubic obstruction is established for normalizations c≪β^{3/8}, including R79's c=1, and is open at the drift-free normalization. (**conjectured**)
6. Against YM-R73r: R73r's scalar acts on the magnetic slice weight, which R79 does not mark, so that effect is absent here; R79's only scalar freedom is a Möbius map fixing 0 and 1. The drift phenomenon of R73r reappears in the form c_P≍β. On one square, unlike R73r's Z₂ square at c=λ₀, the obstruction is uniform in c at large β. (**conjectured**)
7. Independent controls: the face-boundary rank is 2L³−2 for L=4,…,8 and an independent breadth-first selection reaches it (**reproduced**). On one SU(2) square, formula (1) holds to 2·10⁻¹⁰, H₂(1) lies in all five rational enclosures of the companion note, R≈1.82β^{−3/8} at weak coupling (the exponent 3/8 is attained), R<1 from β=6, and from β=11 on singularities lie in the disc with diameter [0,1], so that no scalar c restores convergence; for 6≤β≤10 a scalar does (radius 1.009 at β=8, c≈5.2). (floating point: **conjectured**; the enclosure comparison **reproduced**)

## Labels

- Result 1: the re-derivation is a natural-language proof by one reviewer of a different model family, hence **conjectured** under README §"Truth standard"; the replays of `face_order.py` and `cube_mark.py` are **reproduced** (identical output, §E1).
- Results 2–6 and the first sentence of Result 3: **conjectured** (paper derivations in §§E3–E5).
- The Monte Carlo part of Result 3: **inconclusive** as a bound; these are statistical estimates with batch errors, not enclosures (§E6.3).
- Result 7: the rank computation is exact integer arithmetic and confirms R79's count by another construction, **reproduced**. The single-square spectra, radii and thresholds are floating-point computations without enclosure of the roots (relative residuals ≤2·10⁻¹⁶), **conjectured**. The agreement of H₂(1) with the companion's rational enclosures is a **reproduced** cross-check by an independent method (§E6.2).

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
| 85 | Not done | Correct; add the dependence on the scalar normalization (Results 4–5). A Monte Carlo estimate of where the mechanism gives R<1 is in §E6.3 (β≈30 for m=2). |

### E3. Re-derivations

**E3.1 Coefficient.** Put a∧b=(a⊗b−b⊗a)/√2, so ⟨a∧b,c∧d⟩=⟨a,c⟩⟨b,d⟩−⟨a,d⟩⟨b,c⟩. Since P_A(a⊗b)=2^{−1/2}a∧b=−P_A(b⊗a), the cross term of (|a⟩⟨a|+|b⟩⟨b|)^{⊗2} restricted to ∧² is |a∧b⟩⟨a∧b|, and ∧² of a rank-one operator vanishes. A(z) has no terms of degree 1, 2 or 3: a nonconstant gauge-invariant Peter–Weyl state is supported on a subgraph of minimum degree two, and the girth is four for L≥4. Hence ∧²A(z)=z⁴S+O(z⁵) in trace norm with S=Σ_iρ_{d(i)}⁴|h∧hχ_i⟩⟨h∧hχ_i| and, because ⟨h,h⟩=1, ⟨h∧hχ_i,h∧hχ_j⟩=E_ν[χ_iχ_j]−E_νχ_i E_νχ_j. With Ve_i=ρ_i²h∧hχ_i one has S=VV* and G=V*V, so Tr S^m=Tr G^m. Functoriality ∧²(A^m)=(∧²A)^m and (Tr B)²−Tr B²=2Tr∧²B give Z_m²−Z_{2m}=2z^{4m}Tr G^m+O(z^{4m+1}), and Z_{2m}(0)=1 gives (1). At L=5 the 3L² straight winding 5-cycles enter A only at degree five and do not touch the coefficient at degree 4m.

**E3.2 Pressure bounds and the leftover logarithm.** f is concave with f(0)=0, so βf′(β)≤f(β) and f′(β)≤2[f(β)−f(β/2)]/β. Upper bound: fixing a spanning tree (L³−1 edges) leaves M=2L³+1 independent Haar links; on the event that all lie in the ball of radius ε=β^{−1/2} every face has θ_p≤4ε, hence βS≤8P, and f(β)≤(3/2)M log β+(8+log(1/c₀))P. Lower bound: under the product law the k selected holonomies are independent Haar by the fresh-edge order (replayed, §E1), and the one-face integral is ≤C(1+t)^{−3/2}; thus f(β/2)≥(3/2)k log β−C′P for β≥2. Since M−k=3, f′(β)≤(2/β)[(9/2)log β+C″P]. The symmetry group of the cubic torus acts transitively on plaquettes and τ is inversion invariant, so E_ν(1−cos θ_p)=f′/P≤(3 log β/L³+2C″)/β, and θ²≤(π²/2)(1−cos θ) gives R79's line 49. The count k=2L³−2 equals the rank of the face-to-edge boundary map of the cubic torus (computed over F₂ and F_p in §E6.1; over Q it follows from H₂(T³;Q)=Q³ and rank ∂₃=L³−1), so no larger family of faces has independent boundaries, and M−k=(E₀−L³+1)−rank ∂₂=b₁(T³)=3. The leftover (9/2)log β is the price of the three noncontractible cycles; it is harmless because it is divided by L³. (Equipartition suggests the true value βE_ν(1−cos θ_p)→1 with no logarithm, so the term is an artifact of the method, not of the measure.)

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

Hence, for β≥β₀, R_c≤1/2 for every c≤c₀β^{3/8}(1+ℓ)^{−9/8} with c₀=1/(2C), uniformly in L≥5 and m≥2. (Transporting the c=1 singularity |w₀|≤R through the Möbius map gives only the smaller range c<(1+R)/(2R).)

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
3. On one square the answer differs from R73r's Z₂ square. There c=λ₀ gave radius 2.25328 at every width. Here the z⁴ symmetry makes the obstruction uniform in c at large β (E4.4), numerically from β=11 on (E6.2); between β≈6 and β≈10 a scalar does restore convergence, as in R73r. The difference is structural: R71's magnetic marks are linear in z and break the four-fold symmetry, while R79 marks only the four electric edges of the square.
4. R73r's overlap parameter σ²≤1 is bounded. R79's one-face Gram eigenvalue Λ₁ grows like β^{3/2}, because characters of dimension d≍β^{1/2} fluctuate strongly under ν. No finite gauge group has this mechanism: there Λ₁≤Σ_π(dim π)²=|G| for every β.

### E6. Controls

Program `ledger/evidence/YM-R79r/r79r_controls.rs` (standard library only, one thread), compiled with rustc 1.97.1 into a private folder; every run under the shared CPU lock at `nice -n 19`:

```
rustc -O --edition 2021 -C codegen-units=1 r79r_controls.rs -o <private>/r79r_controls
B=<private>/r79r_controls
$B rank                                                         > rank.txt            # < 5 s
$B square 2                                                     > square-m2.txt       # < 30 s
$B square 2 5 6 7 9 10 11 12 13 14 15 20 24 28 40 48            > square-m2-fine.txt
$B square 3 1 2 4 6 8 10 11 12 16 32 64 256 1024                > square-m3.txt
$B mc 5 2000 40000 20261207 2 2.5 3 4 6 8 12 16 24 32 48 64 128 256 > mc-L5.txt       # about 1 min
$B mc 8 2000 16000 20261207 2.5 4 16 32 64                      > mc-L8.txt
```

**E6.1 Rank and an independent selection (`rank.txt`).** For L=4,…,8 the face-to-edge boundary map ∂₂ of (Z/LZ)³ has rank 2L³−2 over F₂ (and over F_p, p=2³¹−1, for L≤6), ∂₁ has rank L³−1, and b₁=(E₀−rank ∂₁)−rank ∂₂=3. A selection built with breadth-first dual and site trees, different from the left/below trees of `face_order.py`, reaches 2L³−2 faces (L=5: 24+200+24=248). At its turn each face has exactly one unrevealed edge, the designated fresh edge; every edge is revealed at the end; the selected boundaries have full rank. With M=2L³+1 this gives M−k=3 for every L. (**reproduced**, exact)

**E6.2 One isolated SU(2) square (`square-m2.txt`, `square-m2-fine.txt`, `square-m3.txt`).** In the basis h, ρ_d²hχ_d (d≥2) of the range of A, the Gram matrix has entries E_νχ_d=dρ_d and E_ν[χ_dχ_e]=Σ_{f=|d−e|+1, step 2}^{d+e−1}fρ_f (Clebsch–Gordan rule; every term positive). Bessel values come from the trapezoidal rule with 2¹⁷ panels (e^{−1}I₀(1) and e^{−1}I₁(1) agree with tables to 2.5·10⁻¹⁵), with truncation where ρ_d<10⁻⁵. Z_n(y), y=z⁴, is computed as an exact polynomial trace Tr(D_yΓ)^n, and its roots by Durand–Kerner iteration (relative residuals ≤2·10⁻¹⁶).

- Formula (1): [y^m]H/(2Tr G^m)=1 within 2·10⁻¹⁰ and the lower coefficients vanish to 10⁻¹¹ relative, for m=2,3 and β from 0.5 to 2048.
- Endpoint cross-check: H₂(1)=0.0000173816, 0.0022331876, 0.0018321737, 0.0017810101 and 0.0017566707 at β=1, 8, 32, 64, 128 lie in the companion's rational enclosures ([0.000017381,0.000017382], …, [0.001756668,0.001756672]). The two computations use different representations and arithmetic.
- Scaling: Λ₁/β^{3/2}→0.00636, c_P/β^{3/8}→0.5465 and R·β^{3/8}→1.82 (β=1024, 2048). The exponent 3/8 of R79 is attained on this geometry.
- Thresholds (m=2; m=3 gives the same): R(c=1)=1.095 at β=5 and 0.993 at β=6. The Newton estimate falls below one only near β=40 and exceeds the true radius by a factor 1.3 (β=2) rising to 2.12 (β≥64). For 6≤β≤10 no singularity lies in |w−1/2|≤1/2, and a scalar normalization restores a radius above one: 1.0091 at c≈5.2 for β=8, 1.00007 at c≈66 for β=10. From β=11 on, singularities lie in that disc (4 of 24 at β=11, 12 of 24 from β=20), and the supremum of R_c over c∈[10⁻³,10⁹] is below one, approaching one only as c→∞ (E4.3). The sufficient symmetry criterion R<1/√2 of E4.4 holds from β=13. At c=c_P the transported radius is 0.97 (β=7), 0.79 (β=16) and 0.57 (β=1024).

On this square, then, the c=1 obstruction appears at β≈6. Between β≈6 and β≈10 it is a normalization artifact in the sense of R73r. From β≈11 on it is uniform in c. (**conjectured**: floating point without enclosure of the roots)

**E6.3 Monte Carlo on the cubic torus (`mc-L5.txt`, `mc-L8.txt`).** Heat bath (Kennedy–Pendleton) for ν on (Z/5Z)³ and (Z/8Z)³, cold start, all 3L³ plaquette angles recorded every sweep in a histogram with 2¹⁶ bins, eight batches. Λ₁ is computed from the histogram with ρ_d at the same β.

| β | βE(1−cos θ_p) | βE θ_p² | Λ₁ (L=5) | Λ₁ (L=8) | square law at 3β/2 | 2^{−1/8}Λ₁^{−1/4} |
|---|---|---|---|---|---|---|
| 2.5 | 1.132 | 2.651 | 0.03227 | 0.03229 | 0.02273 | 2.163 |
| 4 | 1.088 | 2.373 | 0.04940 | 0.04956 | 0.04076 | 1.945 |
| 16 | 1.012 | 2.061 | 0.2818 | 0.2828 | 0.2752 | 1.259 |
| 24 | 1.007 | 2.038 | 0.5054 | | 0.4988 | 1.088 |
| 32 | 1.004 | 2.026 | 0.7696 | 0.7724 | 0.7629 | 0.979 |
| 64 | 1.001 | 2.010 | 2.143 | 2.148 | 2.137 | 0.758 |
| 256 | 0.998 | 1.999 | 16.94 | | 16.97 | 0.452 |

Batch standard errors are below 7·10⁻⁴ relative, and L=5 and L=8 differ by at most 0.4%. βE(1−cos θ_p)→1 and βEθ_p²→2 agree with the Gaussian count (six physical modes and three plaquettes per site). The isolated-square law at 3β/2, which has the same Eθ², reproduces Λ₁ within 1% for β≥16. Λ₁/β^{3/2}≈0.0041 for β=64–256, consistent with the power 3/2 and no visible logarithm. By Result 3, the R79 mechanism gives R<1 for m=2 only where Λ₁>2^{−1/2}, near β≈30 by interpolation, and for every m where Λ₁>1, near β≈38. At β=2.5 it gives only R≤2.16. On the square the Newton estimate exceeds the true radius by a factor 1.3–2.1 (E6.2), so the true cubic radius near β≈2–3 is not determined by these data. (**inconclusive** as a bound)

## Not done / not checked

- No Lean formalization and no interval enclosure of any constant; the absolute constants C, β₀ of R79 remain unspecified, as R79 states.
- The single-square roots and thresholds are floating-point values without enclosure; they rest on one program. The Monte Carlo values are statistical estimates, not bounds; autocorrelations were handled only by batching.
- The true radius on the cubic box was not computed at any β; only the Newton-type sufficient condition was evaluated (E6.3).
- The companion note on the single square was not read beyond its evidence output and line 70; E4.4 uses only the exact z⁴ structure of that geometry.
- E4.7 is a heuristic. Whether some scalar normalization, in particular c_P≍β, restores convergence at z=1 on the cubic box is open.
- Normalizations other than one scalar on all electric edges (edge-dependent constants, a split of W between the two ends of a slice) were not analyzed. A split of W is a similarity transformation of A(1) and leaves Z_n unchanged; edge-dependent constants do not give a one-variable reparameterization.

## Questions for the strategist

1. Since H_{m,c}(z)=H_m(z/(c−(c−1)z)) exactly, should future radius results be stated in the coordinate q=1/z−1? There the scalar acts by dilation and the set of singularities that no scalar can remove is the half-plane Re q≥0.
2. Is a bound on the arguments of the small singularities on the cubic box (E4.7) worth a packet? An exact computation on a geometry with connected supports of six edges (two squares sharing an edge, or one open cube) at large β would show whether the four-fold structure of one square survives. It would decide whether any scalar normalization, including c_P≍β, can restore convergence at z=1.
3. The R79 mechanism gives R<1 on the cubic box only for β≳30 (E6.3). Should the program treat the cubic obstruction as a weak-coupling statement only, and look for a separate argument in the window β≈2–3?
