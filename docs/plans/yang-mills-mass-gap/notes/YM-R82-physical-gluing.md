# YM-R82. Gluing two spatial blocks along a common face in the physical ratio

Request R-36 of the PI (2026-12-07 03:57 UTC), kind: constructive derivation. Base `b5936b3`. Author: claude-r82 (Claude Opus 5.5). Program: `Rust/exact-transfer/examples/ym_r82_gluing.rs`. Outputs: `ledger/evidence/YM-R82/`. Read before writing: `notes/YM-R13-boundary-information.md`, `notes/YM-R80a-physical-two-square-strip.md`, `notes/YM-R80a-open-cube.md`, `notes/YM-R81-periodic-weak-coupling.md` (all in this tree), YM-R72 at `70b31fd` and the YM-R68 repair at `d497f87` (result items and E9), and the result of YM-R74mr at `087b82d`, all read with `git show`. A parallel derivation of the same request exists on another branch; I have not read it.

## Result

1. **Gluing identity.** Let a spatial block be the union of two blocks whose intersection is a face F. At every coupling and every m≥1, with the shared Wilson terms counted once,
   Δ_m := H_m(Λ) + H_m(F) − H_m(Λ₁) − H_m(Λ₂) = 2 log G_m − log G_{2m},  G_n = ∫ f₁⁽ⁿ⁾ f₂⁽ⁿ⁾ dμ_n^F,
   where μ_n^F is the normalized law of the complete face spacetime field of the face block alone and f_i⁽ⁿ⁾ is the density of the face marginal of Λ_i with respect to it. Every block partition function cancels identically. Gauge classes of the face field, including all Polyakov-loop and face-winding sectors, are summed. (§2)
2. **m and 2m on one space.** The face fields at period 2m and at two periods m are the same configurations under the same Haar measure. Their laws differ by the normalized face cut twist X, and the side densities differ by normalized conditional purities Y_i, which gives the positive form exp(−Δ_m) = E_ν[X Y₁ Y₂] with three separate normalizations and an exact four-term signed expansion. (§3)
3. **Two exact inequalities.** Reflection across F gives G_n(Λ)² ≤ G_n(D₁)G_n(D₂) and G_n(D_i) ≥ 1 for the mirror doubles D_i, hence H_m(Λ) = ½[H_m(D₁)+H_m(D₂)] + J_{2m} − 2J_m with J ≥ 0. Positivity of the transfer gives H_{2m} ≤ 2(e^{H_m}−1)². With seven gluings per dyadic step this propagates the seed on open cubes upward when every gluing obeys H(glued) ≤ 1.39 (H₁+H₂). (§4)
4. **Δ_m has no fixed sign.** The proposed sign Δ_m ≤ 0 is false. For two Z₂ squares glued along one rung at w=1/2, m=2, exp(−Δ₂) < 1 exactly, with Δ₂ = 1.40366·10⁻⁵, and Δ_m>0 in all 130 Z₂ strip rows; the SU(2) Gaussian strip limit gives Δ₂ = 0.003089. The reverse sign is also false. For two Z₂ cubes glued along a square at w=1/4, Δ₃ = −3.397·10⁻⁴ and Δ₄ = −3.418·10⁻⁵ exactly. (§5)
5. **The falsifiable estimate H_m(Λ) ≤ 2[H_m(Λ₁)+H_m(Λ₂)] is false at fixed blocks.** It is relative gluing constant one; for the strips it is the same as Δ_m ≤ H₁+H₂, since H_m(F)=0 there. For the two Z₂ squares the exact comparison fails at w=1/4 for every m from 7 to 10, with ratio 1.170 at m=7, and at w=1/10 for m=9,10. In the SU(2) Gaussian strip limit it fails from m=3 on, with ratio 1.363. It holds in all asymmetric-strip and all cube rows computed. Whenever gluing lowers the first gap the ratio grows geometrically in m, so no constant independent of m exists. (§5, §6)
6. **The boundary fluctuation.** The gluing correction enters only through the dependence of the side densities on the face field. In SU(2) the shared face color frame, the Polyakov-loop sector, creates color-singlet pairs with one quantum on each side; they carry 60% of Δ₂ in the Gaussian strip limit. In Z₂ and in SU(2) the shared face also lowers mode energies, and in Z₂ electric loops crossing the face become cheap. A configuration-wise comparison of the m and 2m face laws cannot control any of this, because E[X²] grows like (2w²)⁻¹ per face edge. (§3, §6)
7. **Missing estimate.** On open cubes at the seed aspect, the period-doubling defect of the cross-face generating functional must satisfy log G_{2ℓ} − 2 log G_ℓ ≥ −H_ℓ(F) − 0.39(H₁+H₂) at all dyadic scales from a first scale with a physical seed up to L. It cannot start in the Gaussian regime, and together with that seed it implies a gap above that scale. So gluing transports the seed along β of order log L but does not create it. (§7)

## Labels

- Items 1, 2 and the identities and inequalities of item 3: **conjectured** under the program convention (elementary paper proofs, not kernel-checked). The identity of item 1 and the inequalities of item 3 are **reproduced** exactly in Z₂ on two squares, the asymmetric strip family and two cubes.
- The Z₂ statements of items 4 and 5: **reproduced**. They use exact rational arithmetic, and signs and comparisons are decided exactly. For the two squares three independent contractions agree on every partition function; the strips and cubes use the character contraction, which agrees with the raw link-basis contraction where both were run.
- SU(2) Gaussian-limit numbers in items 4, 5 and 6: **conjectured**. They are evaluated in floating point from the limiting formulas of YM-R80a, which are themselves conjectured paper derivations.
- The growth statement of item 5: **conjectured**. The paper argument is in §6; the hypothesis that gluing lowers the first gap is checked only in the examples.
- The bound on E[X²] in item 6: **reproduced** exactly for one face edge at m=1,2; its extension to larger faces is **conjectured**.
- Item 6 as a description of the mechanisms, and item 7: **conjectured**.

## Evidence

### 1. Setting

Let G be a compact group with normalized Haar measure and φ a strictly positive continuous class function, the plaquette weight. For SU(2) Wilson φ(U)=exp[−β(1−τ(U))], τ=tr/2; for Z₂, φ(+1)=1 and φ(−1)=w=e^{−2β}. A spatial block X is a finite cell complex with vertices, oriented edges and plaquettes. For a period n≥1, Z_n(X) integrates all spatial links x_t(e) and temporal links g_t(v), t∈Z_n, against product Haar measure, with one factor φ(U_p) for every plaquette of X×Z_n: each spatial plaquette of X at each time and each temporal plaquette e×[t,t+1]. Put H_m(X)=log(Z_m(X)²/Z_{2m}(X)) and P_m(X)=e^{−H_m(X)}.

If the one-link electric kernel has nonnegative Fourier coefficients, then Z_n(X)=Tr T_X^n for a positive trace-class transfer T_X on the gauge-invariant space. This holds for SU(2) Wilson (coefficients I_d(β)/I_1(β)>0, see YM-R80a) and for Z₂ (coefficients (1±w)/2≥0). Then P_m(X)=Σ_j p_j² ≤ 1 for the normalized weights p_j=λ_j^m/Σλ^m, so H_m(X)≥0.

**Gluing.** Λ=Λ₁∪Λ₂ as cell complexes with Λ₁∩Λ₂=F: every cell of Λ lies in Λ₁ or Λ₂, and the cells lying in both are exactly those of F. F may be disconnected, for example two opposite faces when a slab is cut out of a periodic box, and it may contain spatial cycles. The separate blocks Λ₁, Λ₂ and F are physical blocks: each carries all of its own plaquettes at the same coupling. In Λ every plaquette is counted once.

### 2. Conditional factorization and the identity

Let σ be the face spacetime field: x_t(e) for edges e of F and g_t(v) for vertices v of F, t∈Z_n, with configuration space Ω_n and product Haar measure dσ. Split the plaquettes of Λ×Z_n into three disjoint classes: Π_F, the plaquettes of F×Z_n (spatial plaquettes of F and temporal plaquettes over edges of F), and Π_i, the plaquettes of Λ_i×Z_n not in Π_F. A plaquette of Π_i has all its links in Λ_i×Z_n. Its links are therefore face links or interior links of side i: spatial links over edges of Λ_i not in F and temporal links at vertices of Λ_i not in F. Put W_n(σ)=∏_{Π_F}φ and let Z_n^{(i)}(σ) be the integral of ∏_{Π_i}φ over the interior links of side i. Fubini's theorem gives

    Z_n(Λ) = ∫ W_n Z_n^{(1)} Z_n^{(2)} dσ,   Z_n(Λ_i) = ∫ W_n Z_n^{(i)} dσ,   Z_n(F) = ∫ W_n dσ.      (2.1)

The face plaquettes appear once, in W_n. All integrands are continuous and strictly positive. Define the normalized face law μ_n^F=W_n dσ/Z_n(F), the face marginal of Λ_i, μ_n^{(i)}=W_n Z_n^{(i)} dσ/Z_n(Λ_i), and its density f_i^{(n)}=dμ_n^{(i)}/dμ_n^F=Z_n(F)Z_n^{(i)}/Z_n(Λ_i), with ∫f_i^{(n)}dμ_n^F=1. Then

    G_n := Z_n(Λ)Z_n(F) / (Z_n(Λ₁)Z_n(Λ₂)) = ∫ f₁^{(n)} f₂^{(n)} dμ_n^F = E_{μ_n^{(1)}}[f₂^{(n)}] > 0,      (2.2)

    Δ_m := H_m(Λ) + H_m(F) − H_m(Λ₁) − H_m(Λ₂) = 2 log G_m − log G_{2m}.      (2.3)

(2.3) follows by substituting the definitions; each of the four partition functions appears with total exponent zero. A positive constant per time slice in any normalization convention multiplies G_n by a geometric factor in n and cancels in (2.3). Thus H_m(Λ)=H_m(Λ₁)+H_m(Λ₂)−H_m(F)+Δ_m, and H_m(Λ)≤H_m(Λ₁)+H_m(Λ₂)+Δ_m because H_m(F)≥0. If the face plaquettes are assigned to side 1 only, the same derivation applies with W_n replaced by one, μ_n^F by Haar measure and H_m(F) by zero. Side 2 is then the block Λ₂ with its face plaquettes removed, which is not a physical block; we keep the symmetric convention.

**Boundary sectors.** The face gauge group G^{V(F)×Z_n} acts on σ and leaves W_n and Z_n^{(i)} invariant, because the interior integrals are Haar invariant. Hence (2.2) is an integral over gauge classes of fields on F×S¹. These include the temporal holonomy (Polyakov-loop) class of each component of F, and the spatial holonomies of F when F has cycles. No sector is selected; the identity sums over all of them with the full periodic trace. In transfer language, fixing the face temporal links inserts static sources at the face vertices in every representation, and integrating them restores the Gauss law of the glued block. For Z₂ and open blocks the side densities do not depend on the face Polyakov loop: summing over the interior temporal links makes the side integral independent of it (exact table in §5). For SU(2) they depend on it. In the Gaussian limit this is the shared color frame of §6.

### 3. The face laws at m and 2m on one configuration space

Identify Ω_{2m} with Ω_m×Ω_m by sending σ̃_t to σ_t for t<m and to σ'_{t−m} for t≥m. Temporal links on the bonds m−1→m and 2m−1→0 become the wrap bonds of the two period-m copies. Product Haar measure is preserved. In any block X the period-2m integrand and the product of two period-m integrands differ only on the temporal plaquettes of these two cut bonds. On the bond after m−1 the period-2m system pairs x_{m−1}(e) with x'_0(e), and the doubled system pairs it with x_0(e); the last bond is symmetric. Let R_X be the ratio of the two products of these 2|E(X)| plaquette weights, the swap. Then P_m(X)=E[R_X] for two independent period-m copies of X, and R_Λ=R_F R₁° R₂° splits over face edges and interior edges of each side. Consequently, with π=μ_m^F⊗μ_m^F,

    X := dμ_{2m}^F / dπ = R_F / P_m(F),       f_i^{(2m)} = Y_i · (f_i^{(m)}⊗f_i^{(m)}),
    Y_i := r_i P_m(F)/P_m(Λ_i),               r_i := Z_{2m}^{(i)}(σ,σ') / (Z_m^{(i)}(σ) Z_m^{(i)}(σ')).

Here r_i is the conditional purity of side i given the whole face field. Write F_i=f_i^{(m)}⊗f_i^{(m)}, ν_i=F_iπ for the doubled face law of Λ_i alone, and ν=F₁F₂π/E_π[F₁F₂] for the doubled face law of the glued block at period m. Then G_{2m}=E_π[XY₁Y₂F₁F₂] and G_m²=E_π[F₁F₂], so

    exp(−Δ_m) = E_ν[X Y₁ Y₂],     E_π[X] = 1,     E_{ν₁}[X Y₁] = E_{ν₂}[X Y₂] = 1.      (3.1)

This is the positive form: three positive twist factors, each normalized in its own ensemble (face alone, face with side 1, face with side 2), averaged in the glued ensemble. With a=X−1, b_i=Y_i−1 and these three normalizations, expanding the product gives the exact signed form

    exp(−Δ_m) − 1 = I_F + I₁ + I₂ + I₁₂,      (3.2)
    I_F = (E_ν − E_{ν₁} − E_{ν₂} + E_π)[X] = [κ(a,φ₁,φ₂) − c(κ(a,φ₁)+κ(a,φ₂))]/(1+c),
    I_i = (E_ν − E_{ν_i})[X b_i] = Cov_{ν_i}(X b_i, F_j)/E_{ν_i}[F_j]   (j≠i),
    I₁₂ = E_ν[X b₁ b₂],

with φ_i=F_i−1, c=E_π[φ₁φ₂]=G_m²−1, κ joint cumulants under π, and dν/dν_i=F_j/E_{ν_i}[F_j]. Each term vanishes when the side densities do not depend on the face field at m and 2m. In that case F_i≡1 and Y_i≡1, so Δ_m=0. The terms I_i are covariances between the twist response of one side and the boundary density of the other side.

**The two face laws are nearly singular.** For one Z₂ face edge, the cut-bond temporal plaquettes are biased under μ_{2m}^F but are uniform under π, since a_0a'_0 is a uniform sign independent of the gauge-invariant data. The cut plaquettes π_{m−1},π'_{m−1} are independent with P(−1)=w/(1+w), and

    E_π[X²] = 1/2 + ((w²−w+1)/w)²/2   (one face edge, every m≥1; reproduced exactly at m=1,2).

This grows like 1/(2w²)=e^{4β}/2. For a face with several edges the twist is a product of such factors over the face edges, so Cauchy–Schwarz or oscillation bounds on the terms of (3.2) lose a factor exponential in β times the face size. For example |Δ_m| ≤ osc log X + osc log(XY₁) + osc log(XY₂) is exact, because each of X, XY₁ and XY₂ has mean one under a positive law. But osc log X=8β already for one Z₂ face edge. The small values of Δ_m in §5 arise from cancellations that appear only after time evolution, at the level of the transfer spectra. Configuration-wise estimates of the boundary fluctuation are therefore ineffective at weak coupling. This is the face analog of the sup-norm obstruction of YM-R72 §4.

### 4. Reflection across the face and time doubling

**(a) Doubles.** Let D_i=Λ_i∪_FΛ_i' be two copies of Λ_i glued along F, the mirror double. Its conditional interior integrals are both Z_n^{(i)}, so Z_n(D_i)=∫W_n(Z_n^{(i)})²dσ and G_n(D_i)=E_{μ_n^F}[(f_i^{(n)})²]=1+χ²(μ_n^{(i)}‖μ_n^F) ≥ 1. The Cauchy–Schwarz inequality in L²(μ_n^F) gives G_n(Λ)² ≤ G_n(D₁)G_n(D₂). With J_n=−log[G_n(Λ)/√(G_n(D₁)G_n(D₂))] ≥ 0, (2.3) applied to Λ, D₁ and D₂ yields

    H_m(Λ) = ½[H_m(D₁) + H_m(D₂)] + J_{2m} − 2J_m.      (4.1)

For a symmetric gluing J≡0. The inequality G_n(D)≥1, that is Z_n(D)Z_n(F)≥Z_n(Λ₁)², is reflection positivity through the face, which contains sites; no reflection map is needed, only the two identical conditional integrals. The sign of J_{2m}−2J_m is not fixed by this argument; see §5.

**(b) Time doubling.** Let s_n=Σ_{j≥1}r_j^n with r_j=λ_j/λ_0∈[0,1] for a positive transfer. Then H_m=log[(1+s_m)²/(1+s_{2m})] ≥ log(1+s_m), because s_{2m}≤s_m. Also s_{2m}≤s_m², because all terms are nonnegative. Hence

    H_{2m} ≤ 2 log(1+s_{2m}) ≤ 2 s_m² ≤ 2 (e^{H_m} − 1)².      (4.2)

**(c) Propagation.** Let Λ_ℓ be the open cube of side ℓ (all boundary links integrated) and y(ℓ)=H_{ℓ/2}(Λ_ℓ), which has the aspect of the seed (side 2t, period t). Assemble Λ_{2ℓ} from eight copies of Λ_ℓ by seven gluings in three rounds, along each axis in turn, at period ℓ. Suppose every one of these gluings satisfies H_ℓ(glued) ≤ (1+c)(H_ℓ(first)+H_ℓ(second)), that is Δ'_ℓ := Δ_ℓ − H_ℓ(F) ≤ c(H₁+H₂). Since H(F)≥0, this follows from Δ_ℓ ≤ c(H₁+H₂). Each round then multiplies the bound by 2(1+c), so H_ℓ(Λ_{2ℓ}) ≤ 8(1+c)³H_ℓ(Λ_ℓ). By (4.2), H_ℓ(Λ_ℓ) ≤ 2(e^{y(ℓ)}−1)². Hence

    y(2ℓ) ≤ 16 (1+c)³ (e^{y(ℓ)} − 1)².      (4.3)

If y(ℓ)≤1/45 then (e^y−1)² ≤ e^{2/45}y², and y(2ℓ) ≤ y(ℓ) whenever (1+c)³ ≤ 45e^{−2/45}/16 = 2.690, that is c ≤ 0.390. Under that uniform hypothesis the seed at one scale ℓ₀ propagates to every dyadic scale above it, with doubly exponential decay. The step from the open cube to the periodic torus of the seed, a gluing of the cube to itself along three pairs of opposite faces, is not treated here.

### 5. Exact tests

All Z₂ numbers are exact rationals until printed. For every printed row the program asserts identity (2.3) as an equality of rationals, exp(−Δ_m)=G_{2m}/G_m²=P_m(Λ)P_m(F)/(P_m(Λ₁)P_m(Λ₂)). It then compares exp(−Δ_m) with one and with P_m(Λ₁)P_m(Λ₂) exactly, so every sign and every verdict on Δ_m ≤ H₁+H₂ below is exact. Floating values are printed only for reading.

**Two squares glued along a rung** (`strip.txt`). Λ is the open 1×2 strip: seven links and two plaquettes. Λ₁ and Λ₂ are unit squares, and F is the shared rung: one edge, two vertices and no plaquette, so H_m(F)=0 exactly. Three contractions agree exactly. The first is the transfer on all 2⁷ link configurations with the temporal links summed explicitly; it agrees with the second for n≤6 in mode `selftest`, also for the square, the edge and the unit square at w=1/2, 1/4, 2/3. The second is the character transfer on the cycle space. The third is the face sum (2.1) over the 2^{n+1} face gauge-orbit representatives with the two conditional interior traces, for n=1,…,8 at all five couplings. Explicit boundary weights at w=1/4, n=2 follow. Invariants are the two face temporal plaquettes π_t and the Polyakov loop P (0 means +1); W is the face weight, Z^{(1)}=Z^{(2)} the conditional interior integral, and f the density with respect to μ₂^F:

| π₀ π₁ | P | W | Z^{(1)} | f |
|---|---|---|---|---|
| + + | ± | 1 | 14675/524288 | 117400/108409 = 1.08294 |
| − + or + − | ± | 1/4 | 23275/1048576 | 13300/15487 = 0.85878 |
| − − | ± | 1/16 | 87025/4194304 | 87025/108409 = 0.80275 |

Each orbit has 2^{2n−1}=8 elements. The weights do not depend on P, and G₂=E_{μ^F}[f²]=11897535625/11752511281=1.012340.

| w | m | H_m(Λ) | H_m(square) | Δ_m | Δ_m/(H₁+H₂) | Δ_m ≤ H₁+H₂ |
|---|---|---|---|---|---|---|
| 1/2 | 2 | 4.9303e−4 | 2.3949e−4 | 1.4037e−5 | 0.0293 | true |
| 1/2 | 10 | 1.1201e−19 | 4.9274e−20 | 1.3466e−20 | 0.137 | true |
| 1/4 | 2 | 0.027218 | 0.011228 | 0.0047622 | 0.212 | true |
| 1/4 | 6 | 1.3701e−6 | 3.5993e−7 | 6.5024e−7 | 0.903 | true |
| 1/4 | 7 | 1.1737e−7 | 2.7045e−8 | 6.3278e−8 | 1.170 | **false** |
| 1/4 | 10 | 7.6101e−11 | 1.1473e−11 | 5.3154e−11 | 2.317 | **false** |
| 1/10 | 9 | 1.5425e−9 | 3.6700e−10 | 8.0851e−10 | 1.102 | **false** |
| 9/10 | 10 | 2.7536e−51 | 1.3767e−51 | 2.1129e−55 | 7.7e−5 | true |
| 1/100 | 10 | 3.9805e−20 | 1.9676e−20 | 4.5254e−22 | 0.0115 | true |

Δ_m>0 in all 50 rows (w ∈ {9/10, 1/2, 1/4, 1/10, 1/100}, m=1,…,10). At each coupling the ratio Δ_m/(H₁+H₂) increases with m from m=2 on. It crosses one at the two intermediate couplings and stays below 0.012 at the strongest and the weakest coupling up to m=10. At w=9/10, Δ₁=4.239·10⁻⁸ is within 0.3% of 2u⁶ with u=(1−w)/(1+w). Here u⁶ is the leading weight of the electric loop around both squares, which avoids the shared rung; the product of the two square loops costs u⁸.

**Asymmetric strips** (`strips.txt`). The gluings are 1×3=1×1∪1×2 and 1×4=1×2∪1×2 along a rung, at the same five couplings, m=1,…,8. Δ_m>0 in all 80 rows and Δ_m ≤ H₁+H₂ in all of them; the largest ratio is 0.943, at w=1/4, m=8, for 1×3. The inequalities G_n(1,2)² ≤ G_n(D₁)G_n(D₂) and G_n(D_i) ≥ 1 of §4(a), with D₁=1×2 and D₂=1×4, hold exactly in all 40 cases at both n=m and n=2m. Identity (4.1) holds to floating resolution. The angle term J_{2m}−2J_m has no fixed sign. It is negative at w=1/2 and 1/4 for all m, positive at w=1/100 for all m, and at w=1/10 positive for m=1 and negative for m≥2. At w=9/10 it is at floating resolution.

**Two cubes glued along a square** (`cubes.txt`). Λ is the open 2×1×1 box: 20 links, 11 plaquettes, 2⁹ gauge-invariant characters. Λ₁ and Λ₂ are unit cubes with 2⁵ characters, and F is the unit square, so H_m(F)>0. The computation is exact, by the character transfer, at five couplings and m=1,…,4. Here Δ'_m=Δ_m−H_m(F)=H_m(Λ)−H_m(Λ₁)−H_m(Λ₂).

| w | m | H_m(Λ) | H_m(F) | H_m(cube) | Δ_m | Δ'_m/(H₁+H₂) |
|---|---|---|---|---|---|---|
| 9/10 | 4 | 7.5442e−20 | 6.8573e−21 | 4.1149e−20 | +1.6843e−24 | −0.0833 |
| 1/2 | 1 | 0.33669 | 0.021648 | 0.16749 | +0.023356 | +0.0051 |
| 1/2 | 4 | 4.3780e−7 | 2.8686e−8 | 2.2267e−7 | +2.1156e−8 | −0.0169 |
| 1/4 | 2 | 0.14941 | 0.011228 | 0.080306 | +2.7190e−5 | −0.0697 |
| 1/4 | 3 | 0.015888 | 8.4809e−4 | 0.0085380 | **−3.3974e−4** | −0.0696 |
| 1/4 | 4 | 0.0021370 | 6.3749e−5 | 0.0011175 | **−3.4180e−5** | −0.0438 |
| 1/10 | 4 | 5.5644e−7 | 9.4131e−5 | 5.0084e−7 | +9.3686e−5 | −0.4445 |
| 1/100 | 4 | 4.0106e−15 | 1.9870e−8 | 3.0111e−15 | +1.9870e−8 | −0.3340 |

At w=1/4, m=3 and 4, exp(−Δ_m)>1 exactly, so Δ_m<0: **the reverse sign Δ_m ≥ 0 is false as well**. Δ'_m<0 in 19 of the 20 rows; the exception is w=1/2, m=1. H_m(Λ) ≤ 2(H₁+H₂) holds exactly in all 20. G_n(double) ≥ 1 holds exactly for n=1,…,8 at every coupling. At w=1/10 and 1/100 the face alone has a larger H_m than a cube, and Δ_m is dominated by H_m(F) (Δ_m/(H₁+H₂) up to 3.3·10⁶). This is why the estimate for propagation must be stated for Δ'_m, not for Δ_m (§4(c), §7). At w=1/2 the ratio Δ'_m/(H₁+H₂) increases from m=2 to m=4, as §6 predicts once the glued gap is lower.

**SU(2), Gaussian limit of the two-square strip** (`gauss.txt`, floating point). The YM-R80a limits are H_m(square)=ℓ(r^{2m}) with r+1/r=6, and H_m(strip)=ℓ(a^{2m})+ℓ((ab)^m)+ℓ(b^{2m}) with a+1/a=5, b+1/b=7, where ℓ(x)=log((1+x)/(1−x)). Here r² is the one-square ratio exp(−2 arccosh 3) of YM-R72 §5, and H_m(F)=0.

| m | H_m(strip) | 2H_m(square) | Δ_m | Δ_m/(H₁+H₂) |
|---|---|---|---|---|
| 1 | 0.19068 | 0.11778 | 0.072893 | 0.619 |
| 2 | 0.0065558 | 0.0034662 | 0.0030896 | 0.891 |
| 3 | 2.4108e−4 | 1.0204e−4 | 1.3904e−4 | 1.363 |
| 4 | 9.3315e−6 | 3.0036e−6 | 6.3278e−6 | 2.107 |
| 8 | 2.7492e−11 | 2.2555e−12 | 2.5237e−11 | 11.19 |

The ratio grows like (a²/r²)^m/2, with a²/r²=1.4798.

### 6. The boundary fluctuation

**No constant independent of m at fixed blocks.** Let r(X)=λ₁(X)/λ₀(X) and s_n(X)=Σ_{j≥1}(λ_j/λ₀)^n for a positive transfer. Then log(1+r(X)^m) ≤ H_m(X) ≤ 2s_m(X) ≤ 2r(X)^{m−1}s₁(X). Since H_m(F)≥0, Δ_m ≥ H_m(Λ)−H_m(Λ₁)−H_m(Λ₂), and

    Δ_m / (H_m(Λ₁)+H_m(Λ₂)) ≥ log(1+r(Λ)^m) / (2 Σ_i r(Λ_i)^{m−1} s₁(Λ_i)) − 1.

The right side tends to infinity geometrically whenever r(Λ) > max_i r(Λ_i), that is whenever gluing lowers the first gap. So an estimate Δ_m ≤ C(H₁+H₂) can hold only with C depending on m, or at a fixed aspect ratio of period to block size. In the Gaussian strip r(Λ)/r(square)=a²/r²=1.480. In the Z₂ strips the growth of the ratio in §5 has the same origin.

**What the side densities carry.** By (2.2) and (3.2), Δ_m sees the face field only through the dependence of f₁ and f₂ on it. Two mechanisms are visible.

(i) *The shared color frame (SU(2)).* In the Gaussian limit of YM-R80a an open block has one color rotation g, the temporal holonomy at the root after tree gauge, and integrating g projects onto global color singlets. Each square has its own g. In the glued strip both sides see the same g, which belongs to the face field of (2.2). The joint projection admits the singlet with one quantum in each normal mode, the term ℓ((ab)^m), which has no counterpart in the product of the two squares. At m=2 it equals 1.8545·10⁻³, that is 60.0% of Δ₂. Its share is 84% at m=1 and falls to 6% at m=8, where the lowered mode a² dominates. The remainder, ℓ(a^{2m})+ℓ(b^{2m})−2ℓ(r^{2m}), comes from the splitting of the two face-coupled modes μ=4,4 into μ=3,5 (the matrix BBᵀ of YM-R80a). In the transfer language of §2, the side densities depend on the class of the face Polyakov loop through its nontrivial representation sectors, that is through static color charges at the face. This is the boundary sector that couples the two sides.

(ii) *Shared flux (Z₂).* For Z₂ and open blocks the side densities do not depend on the Polyakov loop. They depend on the face temporal plaquettes (table in §5), and the new low states of the glued block are electric loops that cross the face, as in the u⁶ term above.

(iii) *Not controllable configuration-wise.* §3 shows that the two face laws to be compared are nearly singular at weak coupling, so the cancellation in Δ_m cannot be obtained from pointwise or L² bounds on the twists.

**The quantity that repeated gluing must control.** By (2.2), G_n=E_{μ_n^{(1)}}[f₂^{(n)}] is the exponential moment of the log-density of side 2 under the face law of side 1. It is the generating functional of a process on the face spacetime F×Z_n, with no bulk normalization left in it. Its logarithm has a part linear in n, n log g_∞ with g_∞=λ₀(Λ)λ₀(F)/(λ₀(Λ₁)λ₀(Λ₂)), and a finite-period remainder. The gluing correction

    Δ_m = −(log G_{2m} − 2 log G_m)      (6.1)

is exactly the period-doubling defect of this generating functional. The linear part cancels identically, and what remains is the face-supported part of the thermal excitation weight: the shared-frame singlets and the split modes above. The same structure holds for the min-entropy S_m(X)=log(Z_m(X)/λ₀(X)^m)=log(1+s_m(X)). Exactly, S_m(Λ)+S_m(F)−S_m(Λ₁)−S_m(Λ₂)=log G_m−m log g_∞=:E_m, and S_m ≤ H_m ≤ 2S_m. Hence H_m(Λ) ≤ 2[H_m(Λ₁)+H_m(Λ₂)+E_m], a one-period form, but it requires the ground-state ratio g_∞.

### 7. The missing estimate along β of order log L

The quantity that propagation needs is not Δ_m but Δ'_m := Δ_m − H_m(F) = H_m(Λ) − H_m(Λ₁) − H_m(Λ₂). In the cubes of §5 the face term can dominate Δ_m (w=1/10), while Δ'_m is negative. In the variables of (2.2) the estimate reads as follows.

**(M)** Let β be of order log L, and let ℓ₀ ≤ ℓ ≤ L/2 be dyadic. For each of the seven gluings that assemble Λ_{2ℓ} from eight copies of Λ_ℓ at period ℓ,

    log G_{2ℓ} − 2 log G_ℓ ≥ −H_ℓ(F) − 0.39 [H_ℓ(first) + H_ℓ(second)],

that is H_ℓ(glued) ≤ 1.39 [H_ℓ(first) + H_ℓ(second)]. In addition y(ℓ₀) ≤ 1/45.

By (4.3), (M) gives y(ℓ) ≤ 1/45 at every dyadic scale from ℓ₀ to L on open cubes. What is known about it:

1. It concerns only the face generating functionals G_n: the period-doubling defect of a process on the (2+1)-dimensional face spacetime, with all bulk normalizations removed. Its right side is a thermal quantity of the blocks, not a sum over face plaquettes. A bound per face plaquette would grow like ℓ² and could not suffice.
2. It must be used at the fixed seed aspect. At fixed blocks it fails once m is large (§6), and its relative constant 1.39 is exceeded by the two Z₂ squares and by the Gaussian strip at moderate periods (§5).
3. It cannot start in the perturbative regime. At fixed ℓ=2m and β→∞ the open cube has lim H_m ≥ log(1+6e^{−√2π}) > 1/45 (YM-R80a open cube), and the Gaussian theory tends to a scale-invariant limit as ℓ grows. So y(ℓ₀) ≤ 1/45 requires ℓ₀ beyond the scale where the compact theory leaves its Gaussian regime. Along β of order log L this is a nonperturbative input at some scale ℓ₀ ≤ L. (Argued, **conjectured**.)
4. A seed propagated to all dyadic scales by (4.3) decays doubly exponentially, which by Lemma B of YM-R72 certifies a gap at that β. So (M) together with a seed at one scale is not weaker than a gap above ℓ₀. Gluing transports a seed; it does not create one.
5. The step from the open cube to the periodic torus of the seed is a self-gluing along three pairs of opposite faces and is still missing (§4(c)).

Thus the exact missing estimate on this line is (M) in its face form, at the scales between the first scale where the physical seed holds and L. The fixed-box low-temperature asymptotics of YM-R81 are not used anywhere here and do not bear on (M).

### 8. Relation to earlier work

- *YM-R13 (boundary information).* R13 conditions on the two opposite time slices of one block and bounds κ=H_m by twice their mutual information. The Hellinger affinity step there is the time-direction analog of the face Cauchy–Schwarz in §4(a). The present identity conditions on a spatial face at all times and compares different blocks; it is not a bound on one block. R13's Z₂ observation that single bare links carry no information across slices has a counterpart here: Z₂ side densities do not depend on the face Polyakov loop (§2, §5).
- *YM-R72 (shared link).* R72 measured the ground-state non-product residual carried by the shared link of two squares, with best product floor 0.0561 in the Gaussian limit. Δ_m measures instead the thermal (second Rényi) gluing correction of the same geometry. In the Gaussian limit §6 decomposes it into the shared-frame cross singlet and the splitting of the face-coupled modes. YM-R80a already lists the mixed color singlet in the strip spectrum.
- *YM-R68 and its repair.* These concern lift identities for blocked kernels under temporal covers, in time rather than across a spatial face, and do not overlap with §2–§4.
- *YM-R73r, YM-R74m, YM-R74mr.* Scalar changes of marks leave the purity unchanged (YM-R74mr item 1). Nothing here uses marks; all statements concern the physical ratio itself.
- The identity is the inclusion–exclusion form of the Markov property of the lattice gauge field across a codimension-one face. §4(a) is reflection positivity through a plane of sites, and §3 is the replica (swap) representation of the second Rényi entropy. All three are standard (from memory, unverified as citations). As far as the program notes listed above go, their combination into (2.3) and (3.1) for H_m, the m/2m face twist, the propagation threshold (4.3) and the counterexamples of §5 are new.

### 9. Commands

From `Rust/exact-transfer`. Build output goes to a private folder; everything runs single-threaded, at low priority, behind the shared lock.

    cargo build --offline -j 1 --release --example ym_r82_gluing --target-dir <private>
    <private>/release/examples/ym_r82_gluing selftest > selftest.txt   # seconds
    <private>/release/examples/ym_r82_gluing strip    > strip.txt      # about 2 min
    <private>/release/examples/ym_r82_gluing strips   > strips.txt     # seconds
    <private>/release/examples/ym_r82_gluing cubes    > cubes.txt      # about 3 min
    <private>/release/examples/ym_r82_gluing gauss    > gauss.txt      # instant

The outputs are in `ledger/evidence/YM-R82/`. Every Z₂ row asserts identity (2.3) in exact arithmetic. The program stops with an assertion if any two contractions disagree, if G_n(double) < 1 in `cubes`, or if a face-twist moment differs from its formula.

## Not done / not checked

- No SU(2) computation at finite β. The SU(2) numbers are Gaussian-limit evaluations of the YM-R80a formulas in floating point. The spin-network code of YM-R72 for two squares could give the finite-β Δ_m.
- No finite nonabelian group (S₃, Q₈) was tested; the shared-color-frame mechanism is seen only in the Gaussian limit.
- (M) was not tested at the seed aspect on growing blocks. The largest block is the 2×1×1 box, at m ≤ 4.
- The open-to-periodic self-gluing, and faces with spatial cycles (periodic sectors with windings), are described but not computed.
- The growth of E[X²] for faces with plaquettes was not computed. The extension beyond one face edge is a product argument that ignores the face plaquette couplings.
- No kernel check of the identity or of the inequalities.
- The statement that gluing lowers the first gap is checked only through the growth of the ratios in the examples, not proved in general.

## Questions for the strategist

1. Is a finite-β SU(2) test of Δ_m on two squares wanted, reusing the YM-R72 spin-network basis? It would show whether the 60% cross-singlet share of the Gaussian limit survives at β of 4 to 16.
2. Since (M) with a seed at one scale is at least a gap statement above that scale, should the gluing route be kept only as a propagation tool after a seed is obtained elsewhere?

## Resume here

Done: identity (§2), the m/2m form and signed expansion (§3), reflection and time-doubling inequalities with the propagation threshold (§4), exact Z₂ tests on strips and cubes and the Gaussian SU(2) strip (§5), the mechanisms (§6), and the missing estimate (§7). The comparison addendum (R-37) follows. Next, if wanted: (a) finite-β SU(2) two squares from the YM-R72 code, to get Δ_m and its cross-singlet share; (b) the self-gluing identity for the torus; (c) Δ'_m for the 2×2×1 box built from two 2×1×1 boxes, which needs 2¹⁶ states and therefore a symmetry reduction.

## Addendum, 2026-12-07: comparison with YM-R82a (request R-37)

Request R-37 of the PI (04:02 UTC). The Codex note `notes/YM-R82a-physical-spatial-gluing.md` was read with `git show` at `d44c64b` and `6db3abe` on its branch, only after the independent R-36 result above was committed (`345f165` and `028a33c`). The second pin adds only the section on two SU(2) squares. The premises were read in their reviews: YM-R79s (R-32, `0396fc6`; square) and YM-R80ar (R-35, `e68e0a2`; strip and open cube). Both are on other branches; their hashes will change when gathered.

### Result

1. **Verdict on YM-R82a at `6db3abe`: accept with minor changes.** Its identity H_glued − 2H_half + H_Σ = 2D_m − D_{2m}, with D_n = log(E_ν F_n²/(E_ν F_n)²), is identity (2.3) of this note for reflected halves. Its D_n is log G_n(D) of §4(a): ν_n is μ_n^F and F_n/E F_n is f^{(n)}. The boundary normalization is complete and the same in both. The full face spacetime field, including the temporal links at face vertices and all Polyakov-loop sectors, is integrated with unquotiented Haar measure; the shared plaquettes are counted once; and every block constant and every constant factor of F_n cancels before any estimate.
2. **The triangular integral is correct, and it extends to unequal halves.** With K_n(s)=log E exp(s log F_n), D_n=K_n(2)−2K_n(1)+K_n(0)=∫₀²(1−|s−1|)K_n''(s)ds and K_n''=Var_{ν_{n,s}}(log F_n). For unequal halves, (2.2) gives log G_n = ∫₀¹∫₀¹ Cov_{ν_{n;s,t}}(log F_n^{(1)}, log F_n^{(2)}) ds dt, where ν_{n;s,t} ∝ (F^{(1)})^s(F^{(2)})^t ν_n. Hence Δ_m=∫₀¹∫₀¹[2Cov_{m;s,t} − Cov_{2m;s,t}] ds dt, a square kernel in place of the triangle; the triangle is recovered for equal halves by convolving two uniform laws. The propagation step (4.3) uses only doublings, so the symmetric form suffices there.
3. **Strict positive excess for two physical SU(2) squares at all periods at sufficiently large β: confirmed, conditional on the premises.** Every step was re-derived. H_Σ=0, since a gauge-invariant function of one edge with both endpoint gauges imposed is constant. a²>ab>q² follows from strict concavity of ω(μ)=arccosh(1+μ/2). The tail inequality is log(1+0.042^m)≥0.042^m/2>4(0.03)^m for m≥7. Each of m=2,…,6 has a positive fixed-period limit, and taking the maximum of the finitely many thresholds gives one β₀. The threshold is qualitative. R-32 certifies the square bound B<0.03 only from β=64 on (it fails at β=4, 8, 32), and R-35 states that the strip onset is not explicit.
4. **Changes requested.** (i) "The mixed singlet in the rectangle is essential to this comparison" is not correct as stated. The mode splitting alone gives a strictly positive limit at every m: t ↦ f_m(e^{−t}) is decreasing and convex and 2ω(4) > ω(3)+ω(5), so f_m(a²)+f_m(b²) > 2f_m(q²). The mixed singlet adds 84% of the excess at m=1, 60% at m=2 and 6% at m=8 (`gauss.txt`). (ii) Name the two premises with their review status and say that β₀ is not explicit. (iii) Optional: with limits a²=0.043561 and q²=0.029437, the constants 0.043 and 0.0295 (valid for large β) and log(1+x) ≥ x−x²/2 give a tail from m≥4, since (0.043/0.0295)⁴(1−0.043⁴/2)=4.51>4; only m=2,3 then need fixed-period limits. (iv) The "rank-one interface" gives H_Σ=0 but not a trivial interface law. ν_n still carries the shared color frame, which is the source of the mixed singlet (§6(i)); one sentence would prevent misreading.
5. **Bearing of the Z₂ counterexamples on the SU(2) sign claim.** On the same two-square geometry Z₂ gives Δ_m>0 in all 50 rows, from w=9/10 to w=1/100, so the positive excess there is not special to SU(2) or to weak coupling. The failure of H_glued ≤ 2H_half at w=1/4, m≥7 agrees with the Codex conclusion that no error-free subadditivity holds even for these two blocks. Two Z₂ cubes glued along a square give Δ₃, Δ₄<0 at w=1/4. That is a reflected Wilson gauge theory with the opposite sign, which strengthens the Codex two-state examples (positive transfers, not gauge theories) and limits the SU(2) claim to its stated geometry. It does not contradict that claim: the group, the face (which carries a plaquette, so H_Σ>0) and the coupling all differ.
6. **First scale-dependent estimate (Gaussian SU(2) limit, open cubes).** For the doubling L³ ∪ L³ → (2L)×L×L at period m=L, c(L)=Δ'_m/(2H_m(L³)) = 0.666, 0.875, 1.120, 1.320, 1.677, 1.924 for L=1, 2, 3, 4, 6, 8. At m=2L it is 0.697, 1.337, 2.387, 3.538, 5.398, 6.725. Δ_m and Δ'_m are positive in all twelve cases, and c exceeds the propagation threshold 0.39 of (4.3) at every size computed and grows with L. So in the Gaussian regime the positive excess of the two squares persists on cubes, and hypothesis (M) of §7 fails at every computed scale by a factor that increases with L. Any useful bound on the excess in larger boxes must therefore use the departure from the Gaussian regime, through the time decorrelation of the tilted face process below, and cannot come from positivity or reflection.
7. **What could make the excess small.** In the variance form, 2Var_{ν_{m,s}}(f_m) and Var_{ν_{2m,s}}(f_{2m}) are variances of the same kind of functional on one space, Ω_{2m}=Ω_m×Ω_m, under two laws that differ by the tilted cut twist of §3. These laws are nearly singular at weak coupling, so the difference cannot be taken law-by-law. If the tilted face process decorrelates in time with correlation time τ, each variance is n·σ_s² up to terms of order e^{−n/τ}, and the integrand is of order e^{−m/τ}. The face Polyakov-loop class is a time-global variable of that process. In the Gaussian limit it gives a non-decaying contribution: the shared frame, about twice the squared one-side sum of color-vector mode weights at leading order. A useful estimate in larger boxes is therefore a bound on the time decorrelation of the tilted face process uniformly in s∈[0,2], including its Polyakov-loop sector, at the seed aspect. This is (M) of §7 in variance form.

### Labels

- Items 1, 2 and 4(i): **conjectured** (paper derivations; elementary).
- Item 3: **conjectured**. The argument is checked here; its premises are the R80a strip and R79 square limits, conjectured paper proofs accepted or with minor changes in R-35 and R-32.
- Item 5: the Z₂ facts are **reproduced** (§5).
- Item 6: **conjectured**. These are floating-point quadratures of the Gaussian-limit formulas of YM-R80a. The program reproduces the strip and square closed forms to about 10⁻¹² and the YM-R80ar open-cube values 20.12 (L=4, m=2) and 2.79 (L=16, m=8); 2048 and 4096 nodes agree to the printed digits.
- Item 7: **conjectured** (heuristic, not proved).

### Evidence

    <private>/release/examples/ym_r82_gluing gauss-boxes > gauss-boxes.txt   # under one second

`ledger/evidence/YM-R82/gauss-boxes.txt` (checks first, then the doubling table). The mode computes H_m=2 log W_m − log W_{2m} with W_n=∫(2/π)sin²φ ∏[(1−q)(1−2q cos 2φ+q²)]^{−mult}dφ over the color-vector modes μ=Σ4 sin²(πk_i/(2(L_i+1))), multiplicity p−1, q=r(μ)^n (YM-R80a open cube). The Codex program `gluing_sign.py` was not rerun; its two stored fractions were read.

### Not done

No finite-β SU(2) computation of the two-square excess. No explicit β₀ for item 3. The Gaussian tables are not certified and do not include the four-block and eight-block stages of (4.3). The Codex toy program was not rerun.
