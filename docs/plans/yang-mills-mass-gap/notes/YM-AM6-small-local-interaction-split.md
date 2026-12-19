# YM-AM6 — One-step projected-average split for small exponentially local interactions

## Statement

Fix a positive exponential weight exponent gamma. On a fitting periodic fine lattice of side 2L, let
```
mu(dU) ∝ exp[-sum_A Φ_A(U)] lambda(dU)
```
with bounded continuous individually gauge-invariant potentials depending on links with both endpoints in finite vertex boxes A (allow a periodized exponentially summable family of such boxes). Assume the small interaction norm
```
p = sup_x sum_{A: x in A} exp(gamma diam(A)) osc Φ_A
```
is sufficiently small depending only on gamma. Diameters are fine lattice max-norm box widths, with unwrapped sizes in a periodization; the torus distance is no larger. Sum multiplicities when sites or boxes are identified. With the projected average (source Prop 444), on every sufficiently large fitting fine cube of side N we obtain a split inequality with uniformly bounded C_A and
```
C_B=(N/(2n))^4 [1+O(log N/N)],    n<=floor((N-1)/2).
```
Constants uniform in p in a sufficiently small interval, torus size and coarse field. The proof needs an exponential interaction norm, not a global density comparison on the whole lattice. It extends AM3 (faa5024b2), replacing its finite-range (D) by a direct bound on the summed cross term. This is a candidate paper theorem awaiting independent review. It is the split ingredient that could be combined with a genuine contraction of induced interaction norms, which is a separate task (AM5). It does not establish such contraction or physical weak-coupling tuning.

## 1. Chart perturbation norm

Use the tree-gauge chart X_{y,mu}=(u_{y,mu},z_{y,mu},c_{y,mu}) of AM3 Section 1. Every fine link with both endpoints in a vertex box A, in tree gauge, is either an identity, an active inside/private crossing coordinate at its base block, or a reconstructed root crossing with dependence on its two endpoint blocks. Since Φ_A is individually gauge invariant, evaluating it in this gauge gives a chart potential with support within the projected block box A^# of blocks that meet A. Its oscillation is unchanged or smaller. Its coarse diameter is at most diam(A)/2+1. For a fixed coarse base y, every A^# containing y contains at least one of the sixteen fine vertices of B(y) in the unwrapped description. Hence for any gamma_0<=2gamma the induced chart perturbation satisfies
```
p_0 = sup_y sum_{A^#: y in A^#} exp(gamma_0 diam(A^#)) osc Ψ_A
    <= 16 exp(gamma_0) p
```
with the same bound for periodization by summing over the sixteen fine site classes and their translates (overcounting images is harmless). Gauge variables remain independent of the entire chart, by gauge invariance of the input law. The unperturbed chart is the product over one-dimensional lines with pair factors J^-1 in [512/3375,512], as in AM3. This proof also works if one is directly given the stated fine and chart interaction norm bounds without identifying the precise projection of each box.

All conditional chart laws allow arbitrary partial fixed coarse coordinates and arbitrary additional fully fixed cells. Their reference is a product of Haar and point masses. The unperturbed pair factors retain their uniform bounds for every such specification.

## 2. Weighted hereditary cube comparison with exponentially local perturbations

Let theta=1/3375 and C=(1-theta)/theta, and fix ell=4C+4 as in AM3. Every cell is in ell^4 translated cubes of side ell; each cube has at most D_ell=4ell^4 cells. For a frozen pattern P write C^P(B,j) for the worst expected Hamming mismatch in the active part of the block B when a single exterior free cell j changes (all frozen coordinates common). Define d(j,B) as periodic max-distance from the base of j to the cube B. For j not in B (in base positions) the unperturbed response C_0^P is at most C and nonzero only in the 2ell^3 cube translates adjoining j in its own line direction.

Let eta>0 satisfy eta<gamma_0 and exp(eta(ell+1))<=4/3. We bound the weighted column ratio
```
alpha_eta = sup_{P,j free} ell^{-4}
 sum_{B not containing j} exp(eta max_{i in B} dist(i,j)) C^P(B,j).
```
The unperturbed part is below 2C exp(eta(ell+1))/ell <2/3. The following two estimates control the perturbation.

For d(j,B)<=1 compare each of the two conditional block laws to its unperturbed law with the identical boundary. Only perturbation terms touching B enter. Their total oscillation is at most ell^4 p_0, by the unweighted norm summed over base sites in the cube. Thus
```
C^P(B,j) <= C_0^P(B,j)+2D_ell (exp(ell^4 p_0)-1).
```
At most (ell+2)^4 blocks meet the near condition, and their exponential factor is at most exp(eta(ell+1)).

For d=d(j,B)>1 the base pair potential has no dependence on j. The only terms in the log-density difference of the two conditional laws are perturbation factors meeting B and containing j in their support. The oscillation of their difference is bounded by 2p_0 exp(-gamma_0 d). The two density ratios are bounded by the exponent of this oscillation after normalization, so
```
C^P(B,j) <= D_ell [exp(2p_0 exp(-gamma_0 d))-1].
```
This covers all frozen patterns and boundary values. If p_0<=1/2 it is <=4D_ell p_0 exp(-gamma_0 d), using exp(t)-1<=2t for t<=1. The number of block origins at fixed d is bounded by C_4 (ell+2d+2)^3; periodic shells cannot exceed the corresponding infinite-lattice count (one may instead bound the number by C_4(ell+2d+2)^4, still giving a convergent sum). For i in B, dist(i,j)<=ell+d by the triangle inequality. The weighted far ratio is therefore at most a finite constant depending on ell,eta,gamma_0 times p_0, because eta<gamma_0.

Combining both errors, choose p_0 sufficiently small that alpha_eta<=5/6. This choice exists for every fixed gamma_0,ell,eta and is independent of L. The same upper holds after replacing the exponential weights by one. For the comparison involving a fully frozen discrepant cell j, blocks containing j (necessarily truncated at j) have response at most D_ell, and weighted injection ratio at most D_ell exp(eta ell). Blocks not containing j obey the same near/far estimates after unfreezing just j in the row condition, since truncation of those blocks has not changed. The injection ratio is thus uniformly bounded.

Apply the weighted minimal-coupling sum argument of AM3 Section 4 with cell weights exp(-eta dist(i,T)). Ratios across a particular cube-to-boundary influence are bounded by exp(eta max_{i in B} dist(i,j)), already paid in alpha_eta. There is no finite-range assumption. Therefore changing one fully frozen cell j gives an expected unweighted Hamming discrepancy of the target T bounded by
```
K exp[-eta dist(j,T)]
```
with a constant K uniform in all partial coarse fields, added fully frozen cells, and torus size. This implies conditional all-function maximal correlation between separated cell sets A,C bounded by min(1,K exp(-eta d(A,C))), by the alternating conditional projection spectral proof of AM3. Both comparisons freeze entire chart-cell sets in addition to any initially fixed coordinates. Measurable couplings exist by finite compact positive conditional densities and lower semicontinuous Hamming cost, or by continuous-in-TV kernels with finite representative approximations. Continuous potentials give continuous positive conditional kernels in the finite chart; this is the version asserted here. No probabilistic small-field event is discarded.

## 3. Uniform fiber inequality and collar/layer estimates

For any larger chart cube of side u, under a fixed frozen pattern, use the comparison in Section 2 with all other cells frozen. The response to a cell j outside the cube is at most K exp[-eta dist(j,B)]. The sum over such cube origins is <=C' u^3: the number at distance d>=1 is O((u+2d+2)^3), and exponential summation is finite uniformly in u. For a discrepancy at a free cell j, uniform random-scan cube resampling removes it in u^4 translates and adds the stated summed mismatch in the others. The Lipschitz contraction is at most 1-(u^4-C'u^3)/L^4. Positivity and self-adjointness of the random-scan conditional expectation and density of bounded functions imply the chart block Poincare inequality with factor 1-C'/u. This is exactly AM3 Section 5 with a different constant. In the fully coarse-conditioned fiber use the subcube of size u=m-1 inside the m-block aligned fine cube, excluding its first layer in every direction. Resampling these cells changes only fine link bases inside V, including reconstructed root crossings; independent tree gauges may be held fixed. Hence
```
(F)  E_mu Var(f|c) <= C_F Phi_al(f), C_F=1+O(1/m).
```
No global density ratio is used.

For screening, coarse exterior conditioning fixes a subset of c coordinates, and original fine exterior links are generated by chart cells based outside V or within one layer of its boundary, plus independent tree coordinates. Inner touched coarse cells are separated from these by at least j-2 when j block layers are removed. Thus (S) holds with exponentially decaying constant via Section 2. For end layers of a rectangular block box, the sets of coarse marks lost by deleting either layer are disjoint and separated by at least s-3 in base position. Conditional on coarse exterior of the touched set, apply the same correlation comparison. The four-projection recursion of YM-AXP/W2 then has rho_s bounded by min(1,C exp(-eta(s-3))). Its Gamma_s>=s-C_1 by summability of s rho_s. Removing 2j layers in each direction loses at most 8j/(m-2j+1-C_1) for large m. Choose j proportional to log m and Lemma 7 yields the aligned averaged rho_bar²=O(log m/m).

This uses the identical touched sets T of declared two-block domains for S,L and the split. Their complements are fine-exterior measurable. It works for arbitrary square-integrable invariant coarse functions, by the all-function conditional correlation argument.

## 4. Approximate summed exterior residual for nonlocal fine laws

For each aligned cube V_y and real invariant g_y centered given coarse exterior of T_y, let phi_y=E_mu[g_y(c)|F_y], w_y=(I-Q_c)phi_y, with Q_c the projection onto all coarse data. In AM3 the fine Wilson specification gave a local support for phi_y in chart variables at fixed c. Here the fine law need not be finite-range. Truncate the fine conditional density, keeping only interaction terms that touch a link variable of V_y and whose vertex supports are contained in the enlargement by r blocks in all directions. Terms not depending on a variable in V_y are irrelevant. Discarded terms that touch V_y but extend beyond this enlargement have fine diameter at least 2r-O(1). Their total oscillation is bounded by
```
M(m,r) <= C_5 p m^4 exp(-2 gamma r)
```
by summing the input weighted norm over the O(m^4) fine vertices of the cube and its one-link boundary. This also holds for periodicized interactions, using unwrapped diameters and overcounting translates. For the pairwise comparison below r is much smaller than the fitting torus radius, so the enlarged cube is an unambiguous local region. Let phi_{y,r} be the conditional integral with this truncated density at the same exterior. The conditional density ratio relative to the actual fine specification is in [exp(-M),exp(M)]. For every exterior,
```
|phi_{y,r}-phi_y| <= (exp(M)-1) [E_mu(|g_y(c)|²|F_y)]^(1/2).
```
Integration over the actual fine exterior gives the L² estimate with norm ||g_y||. Centering by Q_c is a contraction, so w_{y,r}=(I-Q_c)phi_{y,r} has
```
||w_{y,r}-w_y|| <= (exp(M)-1)||g_y||.
```
Each retained term is individually gauge invariant and truncated resampling remains covariant. Thus invariant versions can be evaluated on the tree-gauge representative as in AM3. Given c, phi_{y,r} depends only on chart cells based within y+[-r-C_6,m+r+C_6)^4: the outside fine variables determining the touched coarse data lie in their local two-block domains, and the retained specification adds exterior variables only in this larger cube; root reconstruction adds at most one block. Centering leaves this support at fixed c. The actual fiber conditional law still uses the full interactions, so its uniform correlation bound from Section 2 applies to the truncated residuals.

For origins at distance s>m+B log(m+1), choose r=floor((s-m-2C_6-2)/4), for m large so r>=0. The two enlarged support regions have distance at least (s-m)/2-O(1). Then
```
|<w_y,w_z>| <= [C_7 exp(-eta (s-m)/2)
                + C_8 p m^4 exp(-gamma (s-m)/2)] ||g_y|| ||g_z||.
```
To obtain this, compare each w to w_r by the L² estimate, choose B large so M<=1 at all far s, and bound ||w_r||<=||w||+error<=(1+error)||g||. Apply uniform conditional correlation to the two centered truncated residuals given c and integrate over c. Constants absorb the fixed shifts and rounding r. For s<=m+B log(m+1) use Cauchy–Schwarz on the actual w's. The near row count is O(m^4). For far s use the four-dimensional shell count <=80s³ and s<= (m+1)(1+s-m); polynomial d^3 can be absorbed by half of the decaying exponent. Taking B sufficiently large relative to eta,gamma makes the far row sum O(m²) (indeed one can choose any fixed inverse polynomial). Symmetry and 2ab<=a²+b² now prove
```
||sum_y w_y||² <= C_9 m^4 sum_y ||w_y||² + C_10 m² sum_y ||g_y||².
```
This is weaker than an exact D bound proportional only to the first sum, but the extra charge is small enough for the split. It avoids claiming exact locality of exterior conditional expectations in an effective nonlocal law.

## 5. Split and scope

For f real invariant take F=E[f|c] as a coarse function and g_y=F-P_{T_y}F. Put Sigma=sum_y ||g_y||² and k=f-Q_c f. As in Thm 114,
```
m^4 E_al(f) >= (1-rho_bar²) Sigma + m^4 Phi_al(f)
                 -2<sum_y w_y,k>.
```
By Section 4 and the averaged inequality, ||sum w||² <= C m^4 (rho_bar² + m^-2) Sigma. By (F), ||k||²<=C_F Phi_al(f). Use Young with fixed fiber charge one-half to bound the cross term by (1/2)m^4 Phi_al + 2C C_F(rho_bar²+m^-2) Sigma. Both rho_bar² and the extra coarse charge are O(log m/m). As in AM3, Sigma>=n^4 E^c_n(F) when n<=m, and an arbitrary fine cube of side N contains an aligned m=floor((N-1)/2) block cube with sixteen preimages. Therefore C_A bounded and C_B=(N/(2n))^4(1+O(log N/N)) uniformly for the small local input norm. This is the desired split.

In particular a future theorem that the nonlinear averaged induced laws have a sufficiently small exponentially local interaction norm (or can be compared by an exponentially summable global density tilt) uniformly at all levels would supply H2 via this argument. Section 6 also supplies top-law BP upon decreasing the interaction radius. The existence of such a local neighborhood at a *fixed input* is the conclusion here; its preservation or contraction under the blocking map is deliberately left to AM5 and subsequent independent review. The theorem applies arbitrarily near Haar, not to the physical rising coupling. 

## 6. Top-law Poincare estimate in the same interaction neighborhood

Reduce the allowed input norm further if necessary. Work directly on the original link coordinates, with positive continuous conditional densities relative to product Haar. For two different boundary configurations differing only at link j, the oscillation in the single-link conditional log-density difference at i is at most

```
2 sum_{A: i,j in E(A)} osc Φ_A ,
```

where E(A) consists of the links with both endpoints in A. Set C(i,j) to the supremum of their total variation distance, with C(j,j)=0. If p<=1/2, the normalized density ratio estimate used in Section 2 gives

```
C(i,j) <= 4 sum_{A: i,j in E(A)} osc Φ_A .
```

Let h>0 with h<gamma. A box of diameter d has at most 4(d+1)^4 positively oriented links even after projecting periodically, and if i,j are in E(A) their base distance is at most d. Consequently the weighted column ratio is bounded by

```
sup_j sum_i exp(h dist(i,j)) C(i,j)
 <= 16 p sup_{d>=0} [(d+1)^4 exp(-(gamma-h)d)] = alpha .
```

The supremum is finite. Take p small enough that alpha<=1/2. These estimates continue to hold under any common pinning, since pinning changes neither the contributing supports nor the density-ratio upper bounds.

Perform the weighted minimal-coupling comparison of Section 2 using single-link updates. Freeze the exterior of any link-base cube B, and change one exterior link j. In the weighted Hamming cost with weights exp(-h dist(i,B)), each refreshed free link removes its own cost, and the weighted column inequality absorbs at most alpha of the total free-link mismatch. The injection is bounded by alpha exp(-h dist(j,B)). Thus the conditional expected Hamming discrepancy in B is at most alpha/(1-alpha) exp(-h dist(j,B)). Here no cells are partly pinned: an unfrozen original link is a single coordinate. This result holds even when some additional links in B are frozen.

On a fitting torus of side L let each translated cube of side n update all links whose bases are in the cube. The Hamming coupling between two single-link-discrepant configurations removes the discrepancy in exactly n^4 cube translates. Summing the exterior response estimate over other cube origins gives at most C_h n^3, uniformly in the fitting torus and n. Indeed the number of origins at distance d>=1 from that boundary link is at most (n+2d)^4-(n+2d-2)^4 on the infinite lattice, and the periodic count is bounded by the corresponding unwrapped count. The exponential summation gives the stated bound. The random-scan conditional expectation operator therefore contracts Hamming Lipschitz seminorms by at most 1-(n^4-C_h n^3)/L^4. Its positivity, self-adjointness and iteration on bounded centered functions, followed by L² density, give

```
E_n(f) >= (1-C_h/n) Var_mu(f).
```

In particular n>=2 C_h gives BP with constant at least one-half, on the full link law and hence also on invariant functions. All constants depend only on the fixed interaction neighborhood and gamma. If the fine-cube convention permits extra links to be resampled, nested conditioning only increases its Dirichlet form.

Together with Section 5, this supplies both inputs of the upward tower estimate whenever the induced laws stay in the same sufficiently small interaction neighborhood, with the fine and coarse cube schedule of AM4. Taking n_j=2n_{j-1}+3 makes the product of C_B bounded, since the logarithmic errors are summable. The missing step is the nonlinear invariance of that neighborhood under repeated projected averaging.

