# YM-LEM8k — A volume-local defective fiber estimate from compact good charts

## Proposed result

Extend the compact projected good-chart comparison of YM-LEM8j using a random set of frozen cells. The conditional law away from that set is exactly a restriction of a uniformly convex comparison law. A hereditary block comparison controls the conditional mean depending on the frozen information. This yields, for a single ordinary Wilson projected fiber step at sufficiently large beta, a candidate weak inequality (F) with a **local oscillation sum squared** defect, not the probability of a failure anywhere on the full torus.

For a fitting chart cube of side u, define a_T as the worst oscillation of the real invariant bounded f upon changing only chart coordinates of T at fixed c, uniformly in c and exterior, and

```
I_u(f)=u^(-4) sum_{T: translated u-cube} a_T .
```

Write p_beta for a uniform one-face fine plaquette-angle tail at the fixed sufficiently small threshold in LEM8j. There are constants independent of the torus, and choices ell(beta),K(beta) bounded by fixed powers of 1+log(1+beta), such that

```
E_mu Var(f|c) <= C_u E_mu E_{u,fiber}(f|c)
                  + C K(beta)(u+ell(beta))^4 p_beta I_u(f)^2,       (1)
C_u <= 1+C'/u.
```

The fiber form E_{u,fiber} varies all chart cells of a translated u-cube, holding c and all other chart variables fixed, with normalization u^-4. Section 5 explains the aligned fine cube comparison. This removes a global volume factor in the defect. In particular it gives a vanishing coefficient for u polynomial in beta if p_beta has exponential suppression. It does not show a vanishing coefficient at physical-size cubes under the bare tuning. It does not close a tower or give a uniform gap. Paper candidate pending independent review.

The new proof depends on the compact good-chart Hessian and locality of LEM8j, and on the all-function heat-bath estimate of LEM8g. We derive each required reference comparison below. The good and auxiliary comparison laws are mathematical tools; all variance charges in (1) are taken under the actual Wilson law.

## 1. Massive convex comparison with arbitrary pinning

Fix any coarse field c. Let nu_c be the comparison law of LEM8j, with all chart coordinates in their good logarithm balls, and with only the above-threshold type-two plaquette terms deleted. Its negative log density U satisfies lambda beta I<=U''<=Lambda beta I, finite range R, uniformly bounded local derivatives of order one by C beta, and a Hessian row bound by C beta (there are only finitely many coordinate components per cell and support locations in that range). The same holds for every conditional law with arbitrary entire cells frozen at values in their good domains.

We need an all-function covariance decay estimate for this convex product-domain law. Here are details of the weighted derivative argument, including its treatment of the boundary. For a smooth real centered f let h solve the Neumann Poisson equation Lh=f, L=-Delta+grad U·grad. The standard differentiated integration-by-parts form on vector fields is

```
a(v,w)= E[sum_i grad v_i·grad w_i + v^T U'' w] + boundary form.
```

The boundary form is the product-domain second fundamental form on each cell face, with normal vector components zero. It is nonnegative on the diagonal. For gradients of smooth Neumann functions the identity a(grad h,w)=E[grad f·w] follows by differentiating Lh=f and integrating by parts on each face; tangential derivatives of the Neumann condition give precisely the second fundamental form. The integration and density argument of LEM8g Section 3, or the closure of this coercive vector form, extends this to the weak Neumann solution. In particular a(grad h,grad h)=||f||² by the full Bochner identity. Equivalently the dual norm of df in the vector form is sqrt(Var f). If g is another such function, Cov(f,g)=E[grad g·grad h], again by the scalar equation. The estimates below extend from smooth local functions to L² by density. One may first use smooth domains and the finite tensor Neumann core of LEM8g to justify the identities.

Suppose f depends on cells T and g on cells V at distance d. Put w_i=exp[a min(dist(i,T),d)], where a>0 is small and fixed and all components in a cell have the same weight. Let W be the diagonal operator of these weights. Conjugating the vector form to a(W^-1 v,W w) leaves its gradient and boundary terms unchanged: weights are constant in the field coordinates and act by a scalar on the components of each boundary face. The Hessian difference is bounded in absolute operator norm by C beta (exp(aR)-1), using its finite range and absolute row/column sums. Choose a so this is <=lambda beta/2. It follows that a(W^-1 v,Wv)>=a(v,v)/2. Test the equation for grad h with W² grad h. Since W=1 on the support of df, Cauchy-Schwarz in the vector form gives

```
||W grad h||_a <= 2 sqrt(Var f).
```

On V the weight is the constant exp(ad), so the covariance identity and the dual norm for dg yield the all-function bound

```
|Cov(f,g)| <= 2 exp(-a d) sqrt(Var f Var g).         (2)
```

All constants are independent of beta>=beta_0, c, the finite free cell set and the frozen good values. This is a massive estimate in the convex fiber coordinates, not the massless coarse law.

For a conditional law on any free set, change a single prescribed boundary cell j from one good value to another along the line segment in its convex product domain. The derivative of the expectation of a bounded function g of free cells T is minus the covariance with the derivative of U along this path. The latter is supported within R of j in free coordinates and has supremum norm at most C beta times the speed of the path. Use (2) and integrate over the bounded path length. Taking the supremum over functions with oscillation at most one proves the total variation estimate

```
TV(law_T^before,law_T^after) <= min(1,C beta exp[-a dist(j,T)]).      (3)
```

Smooth approximations are valid for bounded tests against the continuous positive conditional densities; equivalently derive (2) in all L² first. The estimates include all common additional freezing.

## 2. A hereditary Hamming cube comparison for the good law

Use translated cubes B of fixed side ell. Cell mismatch costs one, even if a cell contains several independent group coordinates. Let a one-cell boundary discrepancy j change the conditional law in B. For a radius r, first maximally couple the entire collection of free cells of B at distance >r from j. By (3) its probability of a discrepancy is at most C beta exp(-a r). Then sample the remaining conditional variables with any coupling. The expected total Hamming mismatch is at most

```
C(1+r)^4 + 4 ell^4 C beta exp(-a r).
```

Choose r=ceil[a^-1 log(2+4 C beta ell^4)]. This bounds the block response C(B,j) by C'[1+log(beta ell)]^4, uniformly in frozen patterns. If j is outside B at distance >R, the block kernels agree exactly by finite range. Cells fully frozen inside B are excluded from its free resampling.

For j free, the number of cubes containing it is ell^4 when the cubes fit. The number of cubes not containing it but at distance <=R is at most (ell+2R)^4-ell^4=O_R(ell^3). Hence the normalized column sum of C(B,j) over the cubes outside j is <=C''[1+log(beta ell)]^4/ell. Choose ell(beta)=ceil[C_0(1+log(1+beta))^6], with fixed C_0 sufficiently large, so this ratio is <=1/4. This is possible uniformly for beta>=beta_0: as beta grows the ratio decreases to zero, and increasing C_0 gives uniform control on any remaining compact beta interval. Assume the torus fits these update cubes, for example L>=2ell+4R+4.

Choose eta=log(2)/(ell+2R+2); every nonzero influence from j to a cell in B has distance <=ell+2R+2, so the column ratio with weight factors exp(eta max_{i in B} dist(i,j)) is <=1/2. If j is a prescribed frozen discrepant cell, include cubes meeting it as well. At most (ell+2R)^4 cubes can respond; the same bound on C(B,j) applies, by (3) for the truncated free part. The normalized weighted injection is at most C(1+log(beta ell))^4. Let K(beta) be a bound on twice this injection plus one.

We now compare two conditional laws of nu_c with exactly the same frozen set S and possibly different specified values on S. For arbitrary positive weights w_i whose ratios obey w_i/w_j<=exp(eta dist(i,j)), couple their free variables minimizing weighted Hamming discrepancy. Such couplings exist on the compact product with lower semicontinuous cost; measurable approximate conditional couplings are obtained from continuous-in-TV conditional densities as in AM3. Replace the paired free part of each cube by conditional coupled draws. Exterior changes one at a time cost at most the sum of the individual block responses. By minimum expected cost, summing these comparisons over all translated cubes removes ell^4 copies of every free-cell discrepancy. The weighted column sum absorbs at most half of the removed cost, while the frozen injection is bounded as just described. Include the direct mismatches on the frozen cells themselves. The resulting bound for a coupling of the whole assignments is

```
E sum_i w_i 1_{mismatch_i} <= K(beta) sum_{j in S} w_j .           (4)
```

This estimate also compares a law with any specific frozen assignment to nu_c itself: draw the frozen values of the second law from their nu_c marginal, then use the conditional coupling. Alternatively compare expectations for each frozen assignment and average, which avoids a measurable choice issue in the mixture. Both ell and K have polynomial growth in 1+log(1+beta).

## 3. The actual Wilson fiber conditioned on failures

For a given c and actual fiber configuration, declare a cell bad if one of its chart link variables lies outside the good domain. Include every cell in the support of a type-two plaquette term deleted in the comparison measure for this c. Call the union B_0. Expand it by R (or increase the fixed range once so it includes every interaction support diameter). Let S be this expanded frozen set and let H be the information of S and all actual chart values in S. The remaining variables are good; the pattern is determined by the frozen values and c as soon as the remaining variables are required to be good. Indeed all bad cells are in S, and if all remaining coordinates lie in their balls the original bad set and its enlargement are exactly recoverable from the frozen values. Thus conditioning on H imposes on the nonfrozen variables precisely their product of good domains, with those exterior values fixed.

Every term involving a nonfrozen cell in the actual conditional density has all its chart arguments good: a term sharing a genuinely bad cell would have its free cell within the enlargement. Also no deleted type-two plaquette term can involve a nonfrozen coordinate, since its entire support was frozen. Replace frozen coordinates outside the good domain by their reference value zero. This changes no term involving free variables. Thus the actual conditional law of the free coordinates, given H at fixed c, equals the corresponding conditional law of nu_c with the frozen good values retained and the outside-good values replaced by zero. We evaluate f at the actual frozen variables for the actual law. These variables may of course differ from those of the comparison law; their mismatch is included in (4).

By LEM8g, on any such conditional convex free law (with the fixed chart geometry), the block Poincare constant for side u is C_u<=1+C'/u, since freezing preserves all curvature and first moment bounds. The form on that law averages all u-translates truncated at the frozen set. Integrate over H. For a given cube its conditional variance is computed by conditioning on both H and the original exterior of that cube, so nested conditioning gives its integrated conditional variance no larger than that under the original fiber exterior alone. Hence

```
E_mu_c Var(f|H) <= C_u E_{u,fiber,mu_c}(f).              (5)
```

There is no global good-event probability multiplied into (5). The variance of the conditional mean is the missing charge.

## 4. Bound the random frozen-information variance by a local oscillation sum

Cover the coarse torus by cubes T of side u; first use an exact partition if u divides L. Otherwise a cyclic product of covers by ceil(L/u) intervals per direction suffices, allowing the last interval to overlap while all intervals have length u. Let a_T be the uniform fixed-c oscillations of f defined above and A=sum_T a_T for the cover. Changing variables of these cubes one by one transforms any chart configuration to any other and hence osc(f|c)<=A. Define weights on all cells

```
w_i=sum_T a_T exp[-eta dist(i,T)].
```

They dominate a_T on T and have ratios at most exp(eta dist(i,j)) by the triangle inequality. If A=0 the function is constant at fixed c and needs no estimate.

In the coupling (4), augment the first assignment by its actual frozen values and the comparison law by its own frozen values. A mismatch in a frozen cell costs at most its weight, independently of whether its clipped value matched. For arbitrary assignments, telescoping over the cover gives pointwise |f(z)-f(z')|<=sum_T a_T 1_{some mismatch in T}<=sum_i w_i 1_{mismatch_i}. Consequently

```
|E_mu_c[f|H]-E_nu_c f| <= min(A,K(beta) sum_{j in S} w_j).
```

Use the constant E_nu_c f as a comparison for the conditional-mean variance at fixed c. The square of the right side is <=A K(beta) sum_{j in S} w_j. Average first the random H then c in the actual law. By LEM8j Section 4, each event j in S implies some fine plaquette with angle exceeding a fixed threshold alpha in a bounded neighborhood, including the deterministic coarse bad support and the fixed enlargement. Therefore its actual probability, averaged over c, is at most C p_beta, by a union bound over a fixed number of fine plaquettes. In particular

```
E_mu Var_mu_c(E[f|H]) <= C A K(beta) p_beta sum_i w_i
                        <= C K(beta) p_beta (u+ell(beta))^4 A² .   (6)
```

The last count uses sum_i exp[-eta dist(i,T)] <= C(u+eta^-1)^4 by periodic shell summation. No decorrelation of the frozen pattern is assumed. The uniform-in-c oscillations a_T permit this expectation even if the conditional failure probabilities depend strongly on c.

Use all translations of the initial cover. Each u-cube occurs equally often, and the number of cubes in the cover is at most ceil(L/u)^4<=16 (L/u)^4. Thus the average A over translations is at most 16 I_u(f). Choose one translate attaining that weak upper bound. The energy in (5) uses all translated update cubes independently of this choice. Combining the total variance identity, (5) and (6) now gives (1) with a changed universal constant.

## 5. Geometry, weakened Poincare target and scale

In an aligned fine cube of m blocks, take u=m-1 and the same chart subcube as AM3. Each variation of its free chart coordinates at fixed c changes only fine links inside that aligned cube. Therefore the conditional variance comparison for the actual Wilson fiber gives E_{u,fiber} <=(m/u)^4 Phi_al. This applies to both the unrestricted and frozen-coordinate forms above. The resulting defective (F) has uniformly bounded fiber constant (indeed 1+O(1/m)) and the local defect in (1).

A chart oscillation a_T is also bounded by the original fine-link oscillation upon changing links in the enlargement by one predecessor block. Indeed the exact gauge-fixed chart representatives before and after such a coordinate change are equal outside that enlargement by the projected inverse's support, and f is invariant under the tree gauge. This verifies physical localization of the charge. Cylinder functions with a fixed support have vanishing a_T for cubes whose enlarged chart support misses their link support.

The corresponding local weak Poincare charge can use an l1 oscillation sum squared in place of J_n of W5. In fact the same ancestry argument of W5 (5), using min(1,a_x(tau))<=a_x(tau), gives

```
[n^-4 sum_x osc_x(T_tau f)]² <= s_f² exp(2 q_n tau) osc(f)² .
```

Thus a weak Poincare inequality with a vanishing coefficient of this l1 charge would still give the direct bounded-observable returned decay argument, using 2q_n in its variance error. An appropriate tower estimate would have to propagate this local charge through the actual coarse conditional means. That is not proved here. Also the coefficient in (1) is small for cubes polynomial in beta under an exponential tail, and may grow for physical cubes of order the inverse mesh with beta of logarithmic size. No unproved interchange of these scales is made.

## Independent review targets

1. Check the product-domain weighted vector form in Section 1, including the vector Neumann boundary conditions and the use of the exact dual covariance norm.
2. Recheck the total variation-to-Hamming block coupling, hereditary weighted column comparison, and the cost of prescribed frozen cells.
3. Check the random information H disintegration and equality of the actual free conditional law to the retained comparison specification. In particular no retained term involving a free coordinate may see a truly outside-good frozen coordinate.
4. Verify the cover identity, the comparison of oscillations with fine observables, and every factor of u, ell, and the single-plaquette tail.
