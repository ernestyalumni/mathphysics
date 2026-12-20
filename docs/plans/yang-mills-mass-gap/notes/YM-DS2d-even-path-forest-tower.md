# YM-DS2d — Rooted forest augmentation for every even straight-path factor

## Result

The W4F dictionary of DS2c (09bee095d) extends to the straight-path map of any **even** factor b≥2 by contracting intermediate two-link coarse variables to identity along each long path. Crucially the coefficient estimate of DS2 is hereditary under every additional frozen set: augmenting the forest only removes variables from the W4F specification. Thus the strict weighted estimate at fixed conventional β≤.31 remains uniform in b, marking, and fitting tori. With DS2b this gives all (F),(D),(L), collar screening and the averaged split uniformly for even b. Every composite map in the adjusted straight factor-two tower has even factor, so its split products are bounded at this fixed strong-coupling range. The augmented-forest and tower arguments received a cross-family review (YM-DS2dr, accept; review pin on the tracker). The refined coefficient in YM-DS2f extends the endpoint to .3163 with the corresponding larger constants.

## 1. Construct the augmented forest

Fix any even integer b and fine torus side bL fitting the coarse geometry. First use the period-two W4F forest of DS2c Section 1, with one component rooted at each even site. Contract these components in the *graph* to their root vertices, which form the intermediate lattice of side bL/2. For every two-link straight path from an even site to its even nearest neighbor, its first link belongs to W4F; its last link connects the two W4F components of those root sites. This follows directly from the fixed first link and the second link's endpoint at the next root. These last links themselves are free in W4F.

The desired long coarse paths between b-grid sites are chains of b/2 of these two-link paths. On each chain choose and retain one of the last links as the single long-path mark. Add to the W4F forest all other last links on the long paths. In the contracted graph this amounts to adding each long chain's edges except one chosen cut edge. The intermediate chains of distinct long paths meet only at their b-grid endpoints. In particular, fine straight paths meet only at coarse endpoints and the same statement holds in the intermediate root grid. Each cut chain breaks into two disjoint segments, each attached to one endpoint (one segment may consist just of its endpoint), while intermediate root vertices not lying on any chain are isolated. The union of segments incident to a b-grid endpoint is a tree star with that endpoint as its only b-grid vertex. No cycle can use edges from two different stars because the cut chain disconnects the stars. This remains true on the periodic torus: the paths are well-defined by the fitting side, and the coarse graph may have cycles but each chain connecting different coarse sites is cut. Hence the augmented fixed graph is a forest with finite components and at most one b-grid coarse site per component. Re-expand the W4F trees: adding a forest of edges between disjoint tree components yields a forest.

Root each resulting component containing an actual b-grid site at that site. If there is no b-grid vertex choose any one of its intermediate root vertices as root. Standard Haar tree gauge as proved in DS2c applies with h=I at all chosen roots. Since every actual coarse site is a root, all long-path products are preserved by h. Every link of each long path except its retained mark is now a fixed forest edge set to I. The retained long-path mark therefore equals c_e, the prescribed long-path product.

Let F_b be this augmented fixed set, M_b the long-path marks, and A_{0,b} the links not in F_b or M_b. Under the Haar coordinate change on the augmented forest, h on nonroots has independent Haar variables, independent of (c,z) for the free coordinates on M_b and A_{0,b}. The Wilson density in these coordinates is exactly D(Θ_b(c,z)), independent of h, as in DS2c. This identifies the conditional measures on the unconstrained coordinates as the original Wilson specification with F_b fixed. The new independent h variables need not coincide with the original W4F h; the argument redoes the Haar-coordinate bijection on the augmented forest.

## 2. The coefficient estimate survives augmentation

Write F_2 for the original W4F fixed classes and A_2 for its free links. The additional finite forest edges F_b\F_2 are a subset of A_2. In every new conditional specification on A_b=E'\F_b, treating F_b\F_2 as frozen to identity is just one of the further frozen patterns P in the original W4F hereditary condition (DS2 equation (1)). Any further exterior or mark freezing adds to P. The DS2 proof allows arbitrary frozen patterns and values, not necessarily periodic. For each free boundary coordinate k not in P, it gives
```
Σ_{B:k∉B} C^{w,P}(B,k) ≤6α,
```
where B ranges over the original W4F free-link plaquette blocks, truncated by the full P in its conditional response. For a k remaining free in the new gauge, membership of truncated B is equivalent to membership before truncation (both because k∉P). Every such k still belongs to exactly six blocks. Empty truncated blocks have zero response and do not matter. The weights on remaining links are the same positive period-two weights restricted from A_2, regardless of F_b and no new rounding is required. The boundary injection bound (2) of DS2b likewise survives. Consequently comparison estimates (3) of DS2b and their all-function version apply with unchanged constants α=.990 at .31 and κ_*≤432βζ, uniformly in b and choice of retained long-path marks.

## 3. Geometry of the compared algebras

The fiber (F) and (D) arguments of DS2c Sections 2–3 apply to the augmented forest with A_{0,b} replacing A_0, using a fixed choice of retained mark on every long path, for example its last fine link (the last mark of the last two-link segment). The larger conditioning record in (F) contains all actual original exterior coordinates because Θ_b is I on F_b, c on M_b and z on A_{0,b}; h remains independent. In (D), original fine resampling has exterior dependence only on boundary plaquette partners and external path links of Θ_b; the latter are functions of c even though many additional edges are fixed. Thus the original exterior residual representation in (D) survives. The cube path-coupling and row sum arguments depend on the actual original link geometry, so their constants in DS2b have no b dependence.

For the two end-layer projection comparison, one may choose the retained mark separately for each path that is lost on removing a prescribed end layer. If such a path intersects that layer in a particular fine link, select as retained mark the last link of the two-link segment containing it. Its base point differs from the intersecting fine link by at most one fine step. Choices for opposite end paths are simultaneous since those path sets are disjoint; all other long paths may receive arbitrary marks. Construction of the augmented forest in Section 1 works for all these choices. The midpoint separation in DS2b Section 5 is at least s−7/2 for opposite end sets, independent of b. Crucially the conditional coarse record being projected is defined by the physical path products c, not by the choice of retained mark. We are choosing gauges to estimate its conditional correlation, rather than comparing different sigma fields after gauge fixing.

Similarly for the collar, if a long path touches the inner cube choose its retained mark from the two-link segment containing such a touching fine link. With collar thickness j≥1 this mark is inside the outer cube, since the base shift is at most one. The mark-to-exterior off-path midpoint distance is at least j−1/2. The actual exterior plus inner coarse exterior is contained in the larger record (coarse c outside inner touched paths, h, off-path z outside outer cube). Independence of h and the comparison in the remaining specification give the same screening norm of DS2b. The long-path length b does not enter the distance penalty, because the additional forest can be chosen independently on every long path.

The (L) recursion and averaged norm arguments of DS2b use all fine translations and remain uniform under these gauge choices. Thus for sufficiently large n',
```
C_F=1+O(1/n'),   R=O(n'^4),   rho_bar=O(sqrt(log(n')/n'))
```
with constants independent of even b. The averaged split in DS2b Section 6 therefore holds for every even b, β≤.31, and ordinary fitting geometry.

## 4. Adjusted fixed-coupling tower

In the depth-K factor-two tower with n_j=2n_{j−1}+3, the composite map from the finest level to j−1 has factor 2B=2^(K-j+1), always even. Apply the just-proved fine Wilson split to this composite map with N_j=2B n_{j−1}; then the exact descent of the fine cube form (source Thm 94(i), L1r) gives the split at level j on the actual induced law with geometric factor κ_j=(n_j/(2n_{j−1}))^4. As in DS2b, N_j≥2^K n_0 and geometric factors telescope. The products of the correction factors are bounded since K sqrt(log(2^K n_0)/(2^K n_0)) stays bounded. Fix n_0 sufficiently large depending only on the .31 endpoint. Uniform C_A and bounded suffix products of C_B follow. Every split is on the lifted finest-level Wilson law; no induced marginal was identified with another Wilson measure.

The top-law BP factor can also be obtained directly at fixed coupling. For the ordinary fine cube resampling on all original links one can use the forest gauge **only for gauge-invariant test functions**, not identify the ungauged specification with W4F. To see this, for a full cube take J=A∩V' where A=E'\F_2, and the larger conditioning record σ(h,z_{A\J}) containing the original exterior (with z all free links, no marks frozen). For gauge-invariant f, f=tilde f(z); independence of h yields the same integrated variance lower bound by the fiber-coordinate cube form. The fine law of z is the W4F Wilson specification with F_2 fixed. Weighted truncated comparison and the cube path-coupling argument prove its block BP inequality on all square-integrable functions of z (a gain (1−a_n)>0). Variance of the original gauge-invariant f is that of tilde f. Thus the fine cube form for invariant tests also bounds the variance with this constant. Apply source Thm 94(ii) to the composite map to top level using a fitting cube of side B(n_0−3), B=2^K, to obtain a uniform positive top-law BP constant at fixed β≤.31. This top-law argument does not require treating gauge-variant fine tests as tree-gauge functions.

All conclusions in this section concern fixed strong coupling, not a physical tuning in which β grows.

## 5. Registered weight optimization result

In the supplementary registered W4F weight-generation control, .3162 was not attained by the improved weights. The previous .31 point remains the certified sufficient point used above. Candidate weights were generated by 60 normalized damped iterations of the actual hereditary response upper function before applying the frozen exact coefficient calculator. All four registered targets completed:

| β | Exact-check upper ratio |
|---:|---:|
| .3162 | 1.004393085358 |
| .318 | 1.011156272138 |
| .32 | 1.018695285730 |
| .325 | 1.037644894559 |

The optimization lowers the prior .3162 upper ratio 1.013005050333 to 1.004393085358, but that is still insufficient. No obstruction for alternative analytic estimates or weights is claimed from failed upper bounds. The candidate generation is floating point, while the displayed row upper values are integer-rational enclosures for the frozen actual integer weights. All weights and exact fractions are recorded in ledger/evidence/YM-DS2/output-weights.txt. Registration d1fdd3d2f, frozen f5a5edf25. This separate control does not affect the .31 theorem.

## Scope

This proof requires only even blocking factors, sufficient for the composite factor-two tower. The original W4F period-two forest and arbitrary hereditary freezing are essential; a general non-hereditary weighted estimate would not justify adding the forest edges. No claim concerning the optimal coupling range, odd factors beyond .24, the nonlinear averaging map, continuum running coupling, or physical mass gap follows.
