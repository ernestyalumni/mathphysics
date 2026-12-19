# YM-DS2b — From hereditary block response to the averaged Wilson split

## Result and scope

Conditional on the source estimates and the hereditary SU(2) plaquette bound in YM-DS2 at e55f7c0c2, the whole (F), (D), collar-screening and layer-loss argument extends to:

- all 0≤β_W≤6/25 for the ordinary fine SU(2) Wilson measure with a straight-path block map of **any** integer block size b≥2, uniformly in all customary fitting tori and in b;
- all 0≤β_W≤1/4 for the same fine measure and the factor-two straight-path map (b=2), using the fixed last-link marking G116 and periodic positive weights of the DS2 calculation.

For sufficiently large fitting fine cube side n', the averaged Theorem 114 split condition holds in both ranges. The constants have the asymptotic forms
```
C_F = 1+O(1/n'),   R=O(n'^4),
rho_bar=O(sqrt(log(n')/n')),   eta=O(sqrt(log(n')/n')).
```
For the universal .24 range the constants depend only on that coupling bound, not on b or the choice of marking, so the adjusted straight-path tower product of YM-L1r extends to this range. No W4F identification with the block variables is used. This is not a statement at couplings increasing with the cutoff. The mathematical reduction received a cross-family review (YM-DS2br, acceptance with citation and size changes; review pin on the tracker).

Sources: Hexagon v7 Lemma 116 (main.tex:9110–9183), Lemma 117 (9187–9246), Theorem 118 (9254–9282), Theorems 114/120 and geometry (8940–9019, 9397–9489), Lemma 71 (6320–6347), plus notes YM-W2 and YM-W2r, YM-AXP, YM-DS1r at edbb5727c, and YM-L1r (the other note pins are recorded on the tracker). This note supplies the missing fiber and cross-cube estimates separately from the hereditary coefficient.

## 1. Truncated Wilson comparison

Let A be the free-link set after fixing a pattern F, P⊂A an arbitrary further frozen subset, and V=A\P. The plaquette family B consists of all sets of free links of each original plaquette, before freezing P. For each B its update set is Q=B\P. Every i∈V belongs to six B. Take either the universal DS2 weights w_i=1, hereditary α=.995, or the G116 period-two integer weights at .25, hereditary α=.989. In either case use the bound
```
Σ_{B:k∉B} C^{w,P}(B,k) ≤ 6α   for k∈V.                  (1)
```
Here C is weighted W_1 response to the boundary link k divided by w_k times its chordal displacement. The family P is unrestricted, so both P and any P∪S for S⊂V satisfy (1). The weighted .25 assertion extends to smaller β with the same weights: hold the derivative constants λ_*, A, M at the upper endpoint, increase ω,s,C,t monotonically in β as in DS2, and use the positive matrix-inverse series in its equation (1). Minima in the eliminated site and maxima over truncations preserve that monotonicity.

The separate boundary injection constant must include a frozen j in a plaquette B as well as frozen j outside B. Put ζ=(max_i w_i)/(min_i w_i). For j∈P and j∉Q, the exponent change D between the two conditional block densities is bounded in modulus by 6β δ_j (at most six changed plaquettes, each a product of unit quaternions whose real-part difference is ≤δ_j per changed link). Interpolating the exponents gives the derivative of the expectation of a 1-Lipschitz test f as a covariance with D. The test oscillation is at most 2Σ_{i∈Q}w_i ≤8w_max. Cauchy–Schwarz and the range bound for variance then give |Cov(f,D)|≤24β w_max δ_j. This proves for the original frozen j,
```
C^{w,P}(B,j) ≤24β ζ.
```
Only blocks containing a partner of j may respond. There are at most 18·6=108 such B; this includes the case j∈B before truncation. Thus
```
κ_* := sup_{P,j∈P} (1/6) Σ_B C^{w,P}(B,j) ≤432β ζ.       (2)
```
One may use any larger finite uniform constant, including the value at the endpoint β=.24 or .25. This boundary bound is deliberately crude.

Distance hereafter is the torus max distance between link midpoints. If an external link k influences a block update Q, it shares a plaquette with some link in Q; all links in Q lie on one plaquette. Every i∈Q has midpoint distance ≤2 from k. Use r=2.

For two specifications on V with boundary configurations differing only at j∈P, and a target set T⊂V, minimize the cost
```
Σ_{i∈V} u_i d_i,   u_i=w_i exp(-λ dist(i,T)),
d_i=E δ(σ_i,σ_i').
```
Finite compact product ensures a minimizing coupling exists. Resample the pair on Q using an optimal coupling in the metric Σ_{i∈Q}w_i δ_i, conditional on the two boundary states. Marginals are preserved by Gibbs consistency. Telescope boundary differences in all exterior variables. Minimality and the bound on midpoint distances imply
```
Σ_{i∈Q} u_i d_i ≤ exp(2λ) [
  Σ_{k∈V\B} C^{w,P}(B,k) u_k d_k
  + C^{w,P}(B,j) w_j exp(-λ dist(j,T)) δ_j ].
```
In the comparison each k∈V\Q is outside B because Q=B∩V. This identity of sets is the reason the denominator in (1) is still six after truncation. Measurable approximate couplings with errors tending to zero suffice, as in the source comparison proof.

Sum over all B, use (1) and (2), and divide by six. With θ=α exp(2λ)<1 we obtain
```
Σ_{i∈V} u_i d_i ≤ D_λ w_j exp(-λ dist(j,T)) δ_j,
D_λ = κ_* exp(2λ)/(1−θ).                                (3)
```
Consequently on T the weighted W_1 distance is at most D_λ w_j exp(-λ dist(j,T))δ_j, and in the unweighted sum metric it is at most K_λ exp(-λ dist(j,T))δ_j for K_λ=ζ D_λ. At λ=0 the weighted full-region response constant is D_0=κ_*/(1−α). It is zero exactly when j has no partner in V by direct locality of the density. Constants are independent of torus, P, boundary fields and T. For example λ=1/1000 works at either stated α, since α exp(.002)<1. No use of an untruncated coefficient in place of a truncated one was made.

## 2. Conditional all-function decay

For every conditional specification γ on V and disjoint subsets A_1,A_2 of V, let d=dist(A_1,A_2) and
```
ε(d)=min(1,K_λ exp(-λd)).
```
The proof of the source Lemma 117(ii) now applies with estimate (3). In detail, conditional expectation onto A_2 maps a function h of A_1 with Lipschitz constant L for the unweighted sum metric to a function of A_2 with Lipschitz constant ≤L K_λ exp(-λd): change one coordinate j of A_2 at a time and use (3) for the specification with P∪A_2 frozen. Conversely use P∪A_1. Both added subsets are allowed. For ε(d)<1, the operator Π_{A_1}Π_{A_2}Π_{A_1} on A_1-measurable functions is positive and self-adjoint, preserves constants and contracts the Lipschitz seminorm by ε(d)^2. The oscillation of its kth iterate on centered Lipschitz functions is at most a finite diameter factor times ε(d)^{2k}. The spectral theorem implies their spectral measures have support in [0,ε(d)^2], and Lipschitz functions are dense in the finite compact product L² space. Thus the operator norm on the centered space is ≤ε(d)^2. Taking its square root bounds the maximal correlation of the two algebras by ε(d). For ε(d)=1 use Cauchy–Schwarz directly. The proof is uniform in the frozen values, including a coarse frame. It bounds all L² functions without a Lipschitz assumption on those tested in the split.

## 3. Fiber coercivity (F)

Use the last-link marking for the straight paths. Lemma 116 provides the independent Haar path gauge variables and the fiber law varsigma_V for the off-path links E'_0 once all path values are frozen, for every coarse configuration V. Fine gauge-invariant f has representation f=tilde f_V(M) (source Lemma 116(iii)). Let J(x')=E'_0∩V'_{x'} be the off-path links in a cube of n' fine sites per side. The source Theorem 118 first conditions on all original links outside J(x'). This sigma field contains the fine exterior and all coarse variables, and determines c, the independent path gauges and the gauge-coordinate off-path exterior. Therefore the same inequality of integrated conditional variances from the first half of that theorem holds:
```
Φ(f) ≥ (1/n'^4) ∫ μ^c(dV) Σ_x' varsigma_V Var(tilde f_V | M_{E'_0\J(x')}).
```
This uses no single-link condition.

For any fixed V let N=(bL)^4 be the number of cube base points. Consider the self-adjoint positive Markov operator
```
K = N^-1 Σ_x' Π^V_{J(x')},
```
where Π^V_J resamples J conditional on the off-path exterior under varsigma_V. Use the distance d_w on E'_0. Compare two starting configurations m,m' differing only at i∈E'_0; choose the same x' in the two updates.

- In the n'^4 cubes containing the base of i, i is in J and the updated laws coincide. The full initial distance w_i δ_i disappears.
- If i is outside the cube and has no partner in J, the resampling laws coincide and only the original discrepancy remains.
- Otherwise use (3) at λ=0 on J, with all links outside J frozen. The new mismatch inside J is at most D_0 w_i δ_i.

The number of outside cubes of the third kind is at most 18n'^3−3n'^2 by the source Lemma 71(i) counting *incidences* of partners entering cubes, even if some partners are path links or already frozen; replacing by cube count only decreases it. Thus
```
W_1^{d_w}(K(m,.),K(m',.)) ≤ (1−κ_n) w_i δ_i,
κ_n = (1−a_n)n'^4/N,
a_n = D_0 (18/n'−3/n'^2).                               (4)
```
For sufficiently large n', a_n<1. Telescope along the individual coordinates of arbitrary m,m' to obtain a Lipschitz contraction for K. The same spectral iteration argument as in Section 2 (positivity and self-adjointness are exact here) implies
```
Σ_x' varsigma_V Var(h | M_{E'_0\J(x')})
 ≥ (1−a_n)n'^4 Var_{varsigma_V}(h)
```
for all square-integrable real h. The weights are held fixed when comparing m,m' in a fiber and are bounded periodic weights or all one, so the finite compact-product Lipschitz density argument is valid. In particular the fiber inequality averages over V without omitting any positive-probability fields.

Integrating this estimate proves (F):
```
μ'(Var(f | c)) ≤ C_F Φ(f),   C_F = 1/(1−a_n) = 1+O(1/n').
```
The weighted proof uses D_0, not the unweighted K_0, in (4); the initial coordinate cost is w_i δ_i. No bound on the Poincaré form of the pushed-forward law was assumed.

## 4. Cross-cube bound (D)

For every x' consider a real gauge-invariant coarse test g_{x'} centered conditionally on the coarse exterior of touched paths, and the exterior residual w_{x'}=(I-Q_c)Π_{F_{x'}}(g_{x'}∘c), where Q_c is the conditional expectation onto all coarse variables and F_{x'} the actual fine exterior. Use the source Theorem 120 proof (main.tex:9423–9451) with the last-link marking: given V=c, each residual w_{x'} is a function of the gauge-coordinate off-path boundary links B(x')=E'_0∩∂V'_{x'}, centered under varsigma_V. This representation follows by gauge covariance of fine resampling and the fact that all path links of Θ(V,m) depend only on V. The exterior Wilson interaction enters the resampling only through links at ∂V'_{x'}. It applies to each test separately, so covers arbitrary families as (D) requires. It is independent of β.

For s=|x'-x''|_∞ in the torus, the base points of the two off-path boundary sets belong to x'+[-1,n']^4 and x''+[-1,n']^4, respectively, as in source Theorem 120. The fitting assumption bL≥2n'+4 ensures midpoint torus max distance at least s−n'−3/2 when s≥n'+2: choose a coordinate realizing the base-point torus distance; differences of offsets are ≤n'+1 and a midpoint adds at most one-half to their difference. Apply Section 2 to varsigma_V, uniformly V, and integrate by Cauchy–Schwarz. For near cubes use Cauchy–Schwarz directly. We obtain
```
|<w_x',w_x''>| ≤ r(s)||w_x'|| ||w_x''||,
r(s)=1 for s≤n'+1,   r(s)≤min(1,K_λ e^[-λ(s−n'−3/2)]) for s≥n'+2.
```
One may take r symmetric with the displayed upper bound. There are at most (2n'+3)^4 near cube centers and at most 80s^3 centers at distance s≥1. Since s=n'+1+t≤(n'+2)(1+t), sum the row bound
```
R=(2n'+3)^4+80 K_λ exp(λ/2)(n'+2)^3 Σ_{t≥1}(1+t)^3 exp(-λ t).
```
The sum converges and R=O(n'^4). Symmetry and 2ab≤a²+b² give
```
||Σ_x' w_x'||² ≤ R Σ_x' ||w_x'||² .
```
This is (D) with all its centered families on the original Wilson law. It pays the cross term in the split, which earlier DS1 had left open.

## 5. Screening and layer loss

By Lemma 116, after choosing any marking, the joint law of (c,M^l) is the normalized density D(Θ^l(c,m)) in Haar coordinates, as reviewed in W2r Section 1. Conditionally on a subset of coarse marks outside S, the remaining marked and off-path links have exactly the fine Wilson specification with those outside marks and unmarked path links frozen. Section 2 applies to these specifications with arbitrary additional frozen subsets. For the universal .24 bound the choice of marking may vary with each geometric comparison.

**End layers.** For a fitting fine rectangular box of s≥2 layers in a selected direction, denote by R its touched coarse paths, I,I' the touched sets after removing either end layer. L=R\I and L'=R\I' are disjoint since their paths touch only one respective end layer. If nonempty, choose marks for their paths within the corresponding end layers. Under the common coarse exterior of R, the residuals in the ranges of E_I−E_R and E_{I'}−E_R are functions of the two sets of marks, with conditional mean zero (as in W2 Prop. 1). Their base-coordinate distance is at least s−1, hence midpoint distance at least s−3/2. For the fixed G116 last-link marking in the .25 factor-two case, each mark is at most one fine base-coordinate unit away from a fine path link in the specified layer; s−7/2 is a safe midpoint-distance undercount from those two shifts. In fact the first-end lost paths have their last link based in the first layer, while a last-end mark can only shift outward by one step, so their base separation is at least s−1 and s−3/2 also suffices. We retain the conservative s−7/2 bound. The coarse conditional correlation bound is therefore at most
```
r_s=min(1,K_λ exp[-λ(s−7/2)])
```
valid as a common upper bound in both ranges (for small s with nonpositive lower distance use the trivial bound 1). If either end set is empty the correlation between nonzero residuals is zero. Integrate the conditional estimates over the exterior by Cauchy–Schwarz, obtaining the projection norm bound in W2 Proposition 1, with this r_s. No marking-dependent alteration of a coarse sigma field is made.

Use W2 Theorem 2 and the four-projection layer recursion of AXP (as reviewed in W2r Section 2). Touched sets are monotone in the fine boxes, and the sums over all fine translations agree for the two end removals. Set Γ_1=1 and Γ_s=1+(1−r_s)^2 Γ_{s−1}. Then 1≤Γ_s≤s and
```
s−Γ_s ≤ (s−1−Γ_{s−1})+2(s−1)r_s.
```
For S_λ=2K_λ exp(3λ/2)/(1−exp(-λ))², the infinite sum gives Γ_s≥s−S_λ. Removing 2j fine layers in each of the four directions one at a time, the retained averaged residual variance fraction is at least the four directional products of 1−1/Γ_{n'-k}, 0≤k<2j. For n'−2j+1>S_λ,
```
δ(j) ≤ 8j/(n'−2j+1−S_λ).
```
This is (L) for the complete coherent family of exterior projections, all functions.

**Illustrative cube sizes from the conservative constants.** At the universal endpoint β=.24, unit weights, α=.995, λ=.001, the bound κ_*≤103.68 gives D_0=20736 and n'>18D_0=373248 as a sufficient scale for (F). Formula (3) gives K_λ approximately 3.5×10^4, and S_λ is approximately 6.9×10^10, so the displayed layer estimate needs a side exceeding that number plus the removed collar widths. The coefficient of the O(n'^3) term in R is approximately 1.7×10^19, using the exponentially weighted cubic sum, so R/n'^4 only becomes close to its limiting value 16 at sides much larger than that scale. These are rough illustrations from the explicit bounds, not optimized thresholds. Any positive λ with α exp(2λ)<1 is admissible, and its choice trades the comparison denominator against the powers of λ in the sums. See the size check in YM-DS2br.

**Collar.** For an inner cube V'' of side n'−2j, j≥1, choose one path mark in V'' for each touched path in the universal case. In the fixed last-link b=2 case every such mark is at most one fine coordinate step from a link in that inner cube, hence lies in the outer cube. Write the original configuration as h^{-1}Θ^l(c,M); fine exterior path links are either unmarked (determined by h), or marks of paths not touched by V''. Outside off-path links are reconstructed from h and M_{B}, where B consists of the off-path links outside the outer cube. The sigma field generated by the actual exterior and inner coarse exterior is contained in the larger record (c outside inner touched set, h, M_B). The independent Haar h can be dropped for prediction of a coarse function. Given the common coarse exterior, the centered inner coarse residual is a function of the touched marks. Its separation from B is at least j+1/2 in midpoint max distance for the adaptable marks, or j−1/2 for the fixed last-link factor-two marks. Section 2 gives the common upper screening norm
```
ε_c(j) ≤ min(1,K_λ exp[-λ(j−1/2)]).
```
This is the same conditional argument as W2 Proposition 3. It uses a fixed marking in the .25 case while retaining a valid positive collar distance.

**Coherent average.** For a single coarse F, its residual at each outer cube is the sum of its residual centered on the inner exterior and the difference of inner and outer conditional means. The direct-sum triangle inequality, the last screening estimate and (L) imply the averaged norm bound
```
rho_bar ≤ ε_c(j)+√δ(j).
```
Choose j=ceil(log(n')/(2λ)); for large n', j≥1, n'>2j and n'−2j+1>S_λ. Hence ε_c(j)^2≤K_λ²exp(λ)/n' and δ(j)=O(log(n')/n'), uniformly in admissible coupling, blocking scale (universal case), and torus. This gives the asserted averaged (X) bound. Essential use of one coarse F here is compatible with the averaged reading of Theorem 114; no uncontrolled transfer of different centered spaces occurs.

## 6. Split and fixed-coupling tower

Use exactly the source Theorem 114 proof with the coherent averaged (X), as in the reviewed AX1/W2 argument: the individual residual norms enter solely as sums after the Pythagorean identity; the averaged bound charges Σ_0=Σ_x'||F-P_{T(x')}F||². Its other use is to bound ||Σ_x'w_x'||²≤R rho_bar² Σ_0 by (D). With (F),
```
n'^4 E'_{n'}(f) ≥ (1−rho_bar²) Σ_0 + n'^4 Φ(f)
                       −2 rho_bar √(R C_F Σ_0 Φ(f)).
```
Set eta=rho_bar √(R C_F)/n'^2. Young's inequality and the factor b^4 coarse-cube multiplicity of the printed proof give the split constants
```
C_A = C_F/(1−eta),
C_B = (n'/(bn))^4/(1−rho_bar²−eta).
```
Here n≥2, n'≥bn, L≥2n+4 and bL≥2n'+4 even as in the source. The criterion rho_bar²+eta<1 holds for all sufficiently large n' by Sections 3–5. The constants may be enormous near the new endpoint, and no small-cube numerical threshold is inferred.

At β≤.24 the estimates have no b dependence. Therefore L1r Section 2's composite straight-path map argument, with n_j=2n_{j−1}+3 and the corresponding fitting tori, applies. Concretely in a depth-K tower of straight factor-two maps, B=2^(K-j), N_j=2B n_{j−1}, the source Theorem 94(i) on the composite map from finest level to j gives the factor κ_j=(n_j/(2n_{j−1}))^4 relating its fine N_j form to the j-level cube form. Tower conditional expectations agree on lifted functions. The direct split using composite block size 2B just proved transfers to the j-level split with
```
C_{A,j}=κ_j C_F(N_j)/(1−eta(N_j)),
C_{B,j}=κ_j/(1−rho_bar(N_j)^2−eta(N_j)).
```
The geometric factors telescope to a uniformly bounded product ≤((n_0+3)/n_0)^4. Every N_j is at least 2^K n_0. The remaining logarithms are O(√(log(2^K n_0)/(2^K n_0))) per level with uniform constant, hence K times that is bounded independently of K. Choose n_0 large enough for all split conditions. C_A,j are uniformly bounded and C_B,j have uniformly bounded suffix products. This proves the adjusted split-product part of the fixed-coupling tower. It does not assert the same result at .25 for growing composite factors (the weighted G116 proof is factor two only).

A top-law Poincaré inequality in this fixed strong-coupling setting can also be obtained separately: repeat the cube-coupling proof (4) without any fixed path links, for the entire ordinary Wilson measure on the finest torus using the universal .24 constant, to get its cube BP inequality at sufficiently large cubes. Apply the source Theorem 94(ii) to its composite block-spin map to the coarse level, with fine cube side B(n_0−3) for B=2^K and n_0 chosen uniformly large, giving the positive factor ((n_0−3)/n_0)^4 times the fine constant. This is an ordinary fixed-coupling estimate, not a weak-coupling H1 conclusion.

## Boundaries

Every Wilson law in this proof is at the actual finest fixed strong coupling β≤.24, or the single factor-two step at β≤.25. The accompanying code certifies the hereditary response bound only. The proof of the split is analytic on top of that bound and the stated source results. No arbitrary induced law has been assigned the Wilson specification, no estimate on a single coarse exterior has been descended by projection nesting, and no continuum tuning, nontrivial OS limit or physical mass-gap proof follows.
