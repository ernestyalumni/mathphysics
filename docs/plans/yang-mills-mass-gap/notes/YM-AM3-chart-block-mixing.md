# YM-AM3 — Uniform mixing and split for the projected average near Haar

## Proposed result

For the ordinary four-dimensional SU(2) Wilson measure and the projected block average of Hexagon v7 (Definition 438), there is an explicit positive constant `beta_*` such that every conventional Wilson coupling `0 <= beta_W <= beta_*` has the following one-step estimates, on all sufficiently large fitting tori and fine cubes. The constants are uniform in the coarse field and torus size.

1. The cube Poincare inequality (F) on the fibers holds with a constant tending to one as the cube grows.
2. The summed cross-cube inequality (D) holds with R bounded by a constant times the fourth power of the cube side.
3. Screening (S) across a collar and layer loss (L), for all invariant coarse functions, give an averaged squared exterior norm O(log m/m) on cubes made of m blocks in each coordinate.
4. The split inequality follows with C_A uniformly bounded and C_B=(N/(2n))^4(1+O(log N/N)) for fine side N and fitting coarse side n<=floor((N-1)/2), using unequal Young charges. In particular the projected Haar base case of AM1/AM2 has a route to completion, with a uniform positive-coupling extension at a single scale.

The radius below is very conservative. The displayed original constants require u>K_0 C_4, about 3.5e21 coarse blocks per axis for the fiber estimate, and a separation of about 4e6 coarse blocks for the comparison constant to become less than one. These are existence estimates with no practical numerical threshold. No running-coupling, induced-law multiscale, or weak-coupling claim is made. These are new paper arguments, **conjectured pending independent source review**. Inputs: Hexagon Thm 441, Prop 444, reviewed algebra of Thm 114 (YM-HEX7/AX1), conditional layer recursion of YM-AXP and YM-W2, and AM2's line factorization (a06fdea1). The boundary conditional independence claim of AM2 is not used.

## 1. Local chart and Haar line structure

Take side 2L fine periodic lattice with factor-two blocks indexed by y in the coarse torus. Use the source's block tree gauge (main.tex:25091–25108), with the tree rooted at the even site of each block. The tree variables h at inner vertices and gauge-fixed active link variables are independent Haar under fine Haar measure, by successive left/right translations along the tree. Weighting by the gauge-invariant Wilson density keeps h independent of all gauge-fixed variables.

In the notation of source Thm 441 (33059–33090) and Prop 444 (33354–33372), each pair (y,mu) has eight crossings, of which g is the root crossing; seven remaining crossings z enter the free chart. The paths in this gauge use only inside links of direction mu in the two blocks and crossings of this pair (32948–32956). Write u_{y,mu} for the active inside links in direction mu in block y. The cell
```
X_{y,mu}=(u_{y,mu},z_{y,mu},c_{y,mu})
```
has base position y, where c is the projected coarse link. Cells with distinct (y,mu) have disjoint coordinates. Inside tree links are fixed identities. The remaining root crossing g_{y,mu}=G(c_{y,mu};z_{y,mu},u_{y,mu},u_{y+e_mu,mu}) is uniquely reconstructed.

After this change of variables, at beta_W=0 the density is a product over the periodic lines in each fixed direction:
```
prod_{y,mu} J_{y,mu}(X_{y,mu},X_{y+e_mu,mu})^{-1}.
```
The variable c_{y+e_mu,mu} and crossing z of the next cell need not actually enter that factor. In direction 3 every inside link is tree-fixed, so u_{y,3} is empty and the corresponding cells are independent at beta_W=0. Uniformly,
```
a=512/3375 <= J^{-1} <= b=512 .
```
There is a product Haar reference on the individual chart coordinates. At positive beta_W the density additionally has factors exp(-beta_W S_p), one per fine plaquette, with 0<=S_p<=2 in conventional Wilson normalization. Each plaquette factor depends on cells whose base block is at max-distance at most two from its plaquette base block (Prop 444(ii)). In particular any two cells sharing a factor have base distance at most four. All these statements hold at arbitrary c, not only when c is small.

We allow a conditional chart law with **any subset of individual coarse coordinates frozen** and any subset of entire cells frozen, with arbitrary fixed values. More generally we may freeze any individual coordinates with the same fixed values in two comparisons. Each nonempty remaining cell has a compact product reference, with Haar for unfrozen coordinates and point masses for frozen ones. Fully frozen cells are boundary data. The pair factors at beta_W=0 still obey the same a,b bounds on every line. All statements about conditioning below use these continuous positive density versions. We compare a varying *fully frozen* cell only when specifying a boundary discrepancy; partial frozen components are common in such comparisons.

## 2. The one-dimensional bridge coupling

Set theta=a/b=1/3375 and C=(1-theta)/theta=3374. Give each nonempty chart cell the discrete metric 1 when any unfrozen coordinate changes, and the product the Hamming sum. For a contiguous interval of unconditioned sites on a line with a fixed right boundary, reveal its cells from left to right. Its conditional transition from x to y has density proportional to J(x,y)^{-1} H(y) relative to the reference cell measure, where the positive H is the remaining future partition function, including the right boundary and all intervening pair factors. Thus the transition dominates theta times the probability proportional to H(y). This minorization is independent of x and of c or any other fixed coordinate. Couple two versions with the same right boundary by a common draw of this probability at each step and couple identically after they meet. If the left boundary changes, the probability of a mismatch at a site r steps inside is at most (1-theta)^r. Expected Hamming discrepancy in the entire interval is at most C. The same argument backwards handles a changed right boundary. A fully frozen cell cuts the line into intervals. If one frozen cell bounds both sides of an interval, the triangle inequality applied to the two endpoint specifications gives the sum of the two bounds.

This argument is elementary and uses positive bounded nearest-neighbor pair factors, not small differences in the Jacobians. It works for inhomogeneous weights and for all frozen patterns.

## 3. A hereditary cube condition at small positive beta_W

Let ell=4C+4=13500 be an integer chart cube side. Use all coarse cube translates as update blocks, resampling all nonempty chart cells based in the cube and leaving all frozen coordinates fixed. Assume L>=2ell+16. For any frozen pattern P, free chart cell j, and block B not containing it, define C_beta^P(B,j) to be the supremum (over boundary configurations differing at j) of the Hamming Kantorovich distance of the two conditional block laws. A cube containing free j removes its discrepancy if all other values agree.

At beta_W=0 changing one free cell outside B can affect only its own line, and only if j is immediately next to the interval cut out by B. Additional fully frozen cells inside B can cut the interval earlier. Each j lies in ell^4 cubes, and exactly 2ell^3 translates have j as an outside neighbor in its own direction. Thus
```
sum_{B not containing j} C_0^P(B,j) <= 2 C ell^3 .
```
This is uniform over P. We now compare the positive-coupling block laws to their beta_W=0 versions, with exactly the same external values. Only plaquette factors depending on a free cell in B matter in their density ratio. By the range-two bound of Prop 444, at most 96(ell+4)^4 fine plaquettes can enter (each coarse block contains 16 fine sites with six plaquettes based per site). A conservative bound on oscillation of the conditional Wilson action is M=192(ell+8)^4. Hence each density relative to its beta_W=0 version lies in [exp(-beta_W M), exp(beta_W M)]. Its total variation distance is at most exp(beta_W M)-1. A maximal coupling bounds the Hamming transport distance by 4ell^4 times this number, since there are at most four chart cells per block site. The triangle inequality therefore gives
```
C_beta^P(B,j) <= C_0^P(B,j)+8ell^4 (exp(beta_W M)-1).
```
We apply this error only for blocks within max-distance four of j: otherwise no pair/plaquette factor couples j to B, and both responses vanish. At most (ell+8)^4 translates meet this range condition. Choose the explicit, positive radius
```
beta_* = 1 / [12288 (ell+8)^8] .
```
Indeed beta_* M<=1/[64(ell+8)^4], and exp(t)-1<=2t for 0<=t<=1. Thus for every free j and every frozen pattern,
```
ell^{-4} sum_{B not containing j} C_beta^P(B,j)
 <= 2 C/ell + 8(ell+8)^4 (exp(beta_W M)-1) < 3/4.
```
This is a hereditary Dobrushin–Shlosman condition, in the discrete Hamming cell metric. The large ell and very small beta_* are artifacts of a uniform total variation comparison for a fixed finite cube. They are enough to establish a nonempty nonlinear interval.

## 4. Exponential comparison, including arbitrary additional frozen cells

For each finite fitting torus and frozen pattern, let two chart laws differ at a single fully frozen cell j. Couple them minimizing the expected weighted Hamming cost with weights w_i=exp(-lambda dist(i,T)) for any target set T of free cells; dist is periodic max-distance of base blocks. This cost is bounded and lower semicontinuous on a compact product, so an optimal coupling exists. As in the comparison proof for DS1/Hexagon Lemma 668, replace the pair in each truncated cube by a coupled draw of its conditional laws, permissible by Gibbs consistency. Measurable approximate maximal/optimal couplings suffice (let their approximation vanish). The block densities are continuous in the boundary parameters in total variation on their compact domains. Approximate those parameters by a finite partition and choose optimal couplings at the representatives. Couple each representative law to the actual law by the measurable density-formula maximal coupling. Their additional expected Hamming costs vanish with the uniform total variation approximation. Changing the exterior cells one at a time bounds the updated distance.

Use r=ell+8; for any nonzero block influence, every active cell in the block is at base distance <=r from the changed exterior cell, so the ratio of exponential weights is <=exp(lambda r). Sum the inequalities over all cubes; each free site belongs to ell^4 cubes even after truncation by the frozen pattern. Using alpha=3/4, the internal sum has coefficient at most alpha exp(lambda r) times the weighted mismatch sum. For the external discrepancy j, the block response is at most 4ell^4 (diameter) and at most (ell+8)^4 blocks can respond, even if j belongs to the cube but is frozen. Thus its normalized source coefficient is at most K_*=4(ell+8)^4. Choose lambda=log(4/3)/(2r), so alpha exp(lambda r)<1.

The resulting bound on the expected Hamming discrepancy of the marginal on T is
```
epsilon(d) = K_* exp(lambda r) exp(-lambda d)
              / (1-alpha exp(lambda r)),   d=dist(j,T).
```
It holds for all frozen patterns including additional fully frozen cells inside an earlier domain. At lambda=0 it gives a uniform constant K_0=K_* /(1-alpha) for total expected mismatch. The argument is on finite tori, with no infinite-volume transport construction or change of measures.

Consequently two sets A,B of free cells at distance d have conditional maximal correlation bounded by min(1,epsilon(d)). To see this, condition on all cells of B, which is an allowed additional frozen pattern. Changing one of them and telescoping yields a Lipschitz constant at most epsilon(d) times that of a function of A, with Hamming metrics. The reverse conditional expectation has the same bound. The positive self-adjoint alternating conditional-expectation operator on A multiplies Lipschitz seminorms by epsilon(d)^2. When epsilon(d)<1, iteration and the bounded Hamming diameter imply that the centered spectral measure of each bounded function of A is supported in [0,epsilon(d)^2]; bounded functions are dense in L². The square root gives the maximal correlation. If epsilon(d)>=1 use Cauchy–Schwarz. Independence over lines at positive beta_W is not assumed. In applying this to partially observed coarse coordinates, enlarge the tested coordinate sets to their entire chart cells; the extra whole-cell conditioning used in the proof is allowed.

## 5. Fiber cube Poincare inequality (F)

First establish a chart block-resampling inequality for larger cubes of side u, u>=ell, and L>=2u+16. For a frozen pattern, the response to one free chart cell j outside a u-cube is <=K_0 by Section 4 applied with all cells outside the u-cube frozen. The response is zero when j is farther than four from its base cube. The number of cube origins for which j is outside but within that range is at most (u+8)^4-u^4, bounded by C_4 u^3 for all u>=1 (e.g. C_4=9^4-1). Therefore a one-cell discrepancy under a uniformly random cube update has expected Hamming distance at most
```
1 - [u^4-K_0 C_4 u^3]/L^4 .
```
Telescoping over changed cells proves the corresponding Lipschitz contraction for the random-scan Markov operator P. It is a positive self-adjoint average of orthogonal conditional expectations in the chart law. On centered bounded functions iteration bounds the spectral support by this contraction constant, and bounded functions are dense. For u>K_0 C_4 we obtain
```
(1-K_0 C_4/u) Var(h)
 <= u^{-4} sum_{z in coarse torus} E Var(h | cells outside z+[0,u)^4).
```
This holds uniformly under the fully coarse-conditioned fiber, and also other fixed patterns. The normalization follows by multiplying I-P by L^4/u^4.

Now let an aligned fine cube V_y consist of m blocks per axis, and let F_y be its fine exterior, H_y=F_y join sigma(c). Define aligned energy and fiber form with factor m^{-4} and summation over coarse origins y. A real invariant fine function depends only on the gauge-fixed active field, hence on c and unfrozen chart coordinates. Given c, vary the cells based on z+[0,m-1)^4 where z=y+(1,1,1,1). This is the chart cube of side u=m-1 obtained by removing the first layer of V_y in every coordinate. An inside link u_i then affects only root crossings based in its current and preceding blocks, both within V_y. A non-root crossing z_i affects its own root crossing, also inside V_y. All other active links, tree coordinates, and root crossings based outside V_y are fixed. In original coordinates the fine exterior is therefore measurable given c, all tree gauge coordinates and the chart cells outside the subcube. The tree gauge variables are independent and f does not depend on them. Nested conditioning gives
```
Phi_al(f) >= (u/m)^4 (1-K_0 C_4/u) E Var(f|c).
```
This proves (F) for all m sufficiently large, with C_F=(m/u)^4/(1-K_0 C_4/u)=1+O(1/m). No uniform lower density of the full fiber relative to a product of all its cells is required.

## 6. The summed (D) inequality for the aligned family

For each V_y, take T_y to be the coarse links whose declared two-block dependency domain meets V_y. It includes all coarse links based in the m-block cube and the incoming crossings. Its complement is measurable in F_y. Let g_y be a real invariant coarse function with P_{T_y}g_y=0, and define
```
phi_y=E[g_y(c)|F_y],   w_y=phi_y-E[phi_y|c].
```
The fine Wilson specification integrates the interior Haar coordinates at fixed exterior. Its density depends on exterior links only in plaquettes meeting V_y. The function g_y(c) depends on the exterior only via c_{outside T_y} and via original links outside V_y in the two-block domains of T_y. Thus phi_y depends on the full exterior only through these two kinds of information. The conditional kernel is equivariant under any fixed fine gauge transformation, so choose an invariant version of phi_y by averaging g_y over the coarse gauge action and using the explicit specification integral. This permits evaluating at the tree-gauge representative. Given c, all outside links used in that expression are either fixed tree identities, chart coordinates near V_y, or root crossings reconstructed using neighboring cells; At fixed full coarse field c, phi_y is a function of chart cells based in the expanded cube y+[-3,m+3)^4. Before that conditioning it also depends on the coarse exterior. The centered w_y then has conditional mean zero given c and the same support.

For two origins at periodic max-distance s, these supports are at distance at least s-(m+5) when s>=m+6. Section 4 with all c frozen gives
```
|E[w_y w_z | c]| <= r_{yz} ||w_y||_{L²(.|c)} ||w_z||_{L²(.|c)},
r_{yz}=1 for s<=m+5, else min(1,epsilon(s-m-5)).
```
Integrate and use Cauchy–Schwarz over c. Summing the symmetric majorant yields
```
||sum_y w_y||² <= R_m sum_y ||w_y||²,
R_m <= (2m+11)^4 + 80 sum_{d>=1} (m+5+d)^3 min(1,epsilon(d)).
```
This is O(m^4) with constants uniform in the torus and beta_W<=beta_*. The shell count is the usual four-dimensional max-norm count; torus shells are bounded by infinite-lattice shells. We did not identify the generally correlated fine exterior given c with independent variables.

## 7. All-function collar and layer estimates on the aligned cubes

Use an inner aligned cube of m-2j blocks, obtained by removing j block layers on each face. Define T'' by the same two-block dependency intersection. Given c outside T'', the coarse interior variables live in chart cells of base positions in that inner cube expanded by one block. Original fine exterior links are reconstructed from chart cells based outside V_y or in its first boundary layer, and the independent tree gauge variables (root-crossing reconstruction may use the adjacent block). Their chart cells are separated from the inner touched cells by at least j-2 blocks. Section 4 on the partially frozen chart law therefore supplies
```
||Pi_{F_y join G''}(g(c))|| <= min(1,epsilon(j-2)) ||g||
```
for any g centered given coarse complement G''. If j<=2 take the trivial bound. The independent gauge coordinates can be adjoined before conditioning without altering the covariance estimate. This proves (S) with exponential collar decay, including the essentially uniform coarse conditional law.

For the layer loss, take a fitting rectangular coarse box V of s layers in one coordinate, with touched R=T(V). Removing either end layer loses coarse links whose pair domain meets V in that layer only. The two sets of lost links are disjoint; their base cells are separated by s-1 steps or more in that coordinate, so the conservative s-3 undercount is sufficient (use the trivial bound for nonpositive distance). Given c outside R, apply Section 4 to the two mark sets, with other frozen coordinates as specified. The conditional all-function maximal correlation is bounded by rho_s=min(1,epsilon(s-3)) for s>3, and one otherwise. This is exactly the input of the four-projection layer recursion of YM-AXP (used in YM-W2); that recursion uses only nested conditional expectations, translation of the two end removals and the L² correlation bound. No Gaussian assumption. All aligned coarse origins are summed and the family of rectangular boxes remains fitting. Write
```
Gamma_1=1, Gamma_s=1+(1-rho_s)^2 Gamma_{s-1}.
```
Since Gamma_s<=s and exponential rho_s, Gamma_s>=s-C_1 with C_1=2 sum_{s>=2}(s-1)rho_s<infinity. The all-function retained fraction on removal of 2j layers along each of the four axes is at least the product of (1-1/Gamma_{m-k}), k=0,...,2j-1, in each direction. Thus the lost fraction is at most 8j/(m-2j+1-C_1) when the denominator is positive. This establishes (L) for all coarse functions. It concerns the touched sets of declared domains of the projected map, not an induced fine/coarse centered-space descent.

Choose j proportional to log m (large enough that epsilon(j-2)<=m^{-1}), for m large enough that the collar fits. The triangle form of Lemma 7 gives bar rho <= screening constant + sqrt(layer loss). Hence bar rho²=O(log m/m) uniformly for beta_W in the stated interval. This argument proves a bound by local chart mixing and does not use the exact AM2 Haar entry-count coefficient or the approximation of the coarse law by a Haar product.

## 8. Split inequality and physical scope

For aligned cubes use normalization m^{-4}; the averaged version of Thm 114 is purely conditional-expectation algebra. With f=Qf+k, Sigma=sum_y||F-P_{T_y}F||², it gives
```
m^4 E_al(f) >= (1-bar rho²) Sigma + m^4 Phi_al(f) - 2 <W,k>,
||W||² <= R_m bar rho² Sigma, ||k||² <= C_F Phi_al(f).
```
Apply Young with fixed fiber charge 1/2:
```
2|<W,k>| <= (1/2)m^4 Phi_al(f)
              + (2 R_m C_F bar rho²/m^4) Sigma .
```
Hence the remaining coarse charge is O(log m/m), while at least half the fiber form remains. For n<=m, the coarse cube based at y lies in T_y; hence Sigma>=n^4 E^c_n(F). For all large m the aligned split constants are
```
C_A=2 C_F, C_B=(m/n)^4/[1-(1+2R_m C_F/m^4)bar rho²].
```
The geometry involves exactly one aligned cube per coarse origin. For all fine cubes of side N, let m=floor((N-1)/2). Every such cube contains the aligned cube of m blocks beginning at the componentwise smallest even fine point in it. Each aligned origin has 16 fine preimages. Nested conditioning yields E'_N >=(2m/N)^4 E_al, so the same split inequality holds with both constants multiplied by (N/(2m))^4. In particular C_A is bounded and
```
C_B=(N/(2n))^4 (1+O(log N/N)).
```
This comparison is of the full fine energies, with no inference about centered residuals for different T sets. The fitting conditions require a large cube, L>=2m+16, and hence the bounded update cube of Section 3 also fits. All thresholds are constants independent of L.

The theorem is a one-step small-coupling result for the genuine projected map. It relies on the source's exact global path-link inverse and uses only finite-volume arguments. It does not assert that the induced law after blocking is again Wilson, or that its local chart potential remains in this neighborhood when further coarse maps are applied. That is a distinct multiscale input, as is the physical running coupling. The new point is a route through the Haar and a nonzero strong-coupling neighborhood without a product-fiber assumption or uniform pointwise small Jacobian influence.

## Audit requests

1. Verify the local chart factorization and range-two plaquette statement directly against source Prop 444. Check normalization of beta_W and pair bounds.
2. Stress-test the path coupling with arbitrary partial coarse frozen coordinates and full frozen cells, all torus fitting conditions, and both directions of the maximal-correlation argument.
3. Check the chart/exterior support in Sections 5–7, particularly changes of root crossings under a cell resampling and the two kinds of exterior information in the conditional specification.
4. Check the aligned layer recursion, charges, and all-origin energy comparison. The effective coupling bound is intentionally conservative. Any missing implication should be isolated rather than assumed.

## Cross-family review corrections

Claude Opus 5.5 reviewed the original pin e64926074 at abdf6241c, accepted the proof with wording changes, and sampled the chart inputs. The support at fixed c, size thresholds, safe layer-separation undercount, direction-3 factorization and measurable coupling detail have been clarified here. The proposed improved constants of AM5g/AM7 are separate work.
