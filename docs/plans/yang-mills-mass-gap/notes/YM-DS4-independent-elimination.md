# YM-DS4 — Hereditary Wilson comparison by eliminating an independent link set

Proposed analytic result, December 19, 2026. Depends on YM-DS2 (e55f7c0c2), the vMF constants and tangential bounds of YM-DS2e–f, and the hereditary conditional comparison and forest dictionaries of YM-DS2b–d. Independent review required. This packet derives a sufficient certificate to test; it does not yet report a coupling endpoint.

A periodic independent set of free links (no two belong to the same original plaquette) can be integrated out simultaneously in an SU(2) Wilson specification. The survivor marginal has explicit one-site response bounds, including arbitrary further frozen patterns in either link set. Optimizing the independent set and positive survivor weights gives a new sufficient hereditary comparison condition. If its upper coefficient is strictly below one, it yields the full-specification conditional decay needed by the reviewed DS2b–d fixed-strong-coupling split. It is a different sufficient condition from the single-plaquette block certificate.

## 1. Exact elimination in every frozen specification

Use a fitting four-dimensional torus of side at least four, the conventional Wilson coupling beta, chordal distance on unit quaternions and any prescribed fixed pattern F (for example the W4F classes). Write A for the original free links. A pair of distinct partners shares exactly one original plaquette. Choose J subset A with no two links belonging to the same plaquette, and let H=A minus J. J may be specified by periodic residue classes, provided the lifted link set is independent on the actual torus. For every additional arbitrary frozen set P, write J_V=J minus P and H_V=H minus P.

Conditioned on the survivor values and all frozen links, the variables j in J_V are mutually independent. Each is a von Mises–Fisher (vMF) quaternion with its field equal, up to fixed convention isometries, to beta times the sum of its six unit staples. Integrating them gives an exact survivor density with the original plaquette contributions containing no active eliminated j, plus one log-integral term per active j:

```
g(b_j)=log ∫ exp(<b_j,z>) dz_Haar,
b_j=beta sum_(p containing j) S_(j,p)(survivors,frozen values).
```

A plaquette contains at most one active eliminated link. A frozen eliminated link is simply a fixed variable in its original plaquette term, not part of this integration.

Consider a survivor h whose coordinate x is varied in its one-site conditional. Let J_h be its possible eliminated partners in the original J. Each active j in J_h shares a unique plaquette with h and contributes to the conditional log density a term of the form

```
g(c_j + beta O_j x),
|c_j|<=5 beta,
```

where O_j is a chordal orthogonal isometry made from left and right quaternion multiplication and, if required, inversion. Radiality of g permits application of O_j^(-1) to its entire argument, so write the term as g(c_j'+beta x) with the transformed c_j' of the same norm. The remaining direct plaquettes contribute a linear field in x. Each conditional thus has a vMF linear field plus at most r_h=|J_h|<=6 remainders from Taylor expansion of those log integrals. This is an exact identity for its log density, not an approximation.

## 2. Multi-tilt one-site response

Freeze the vMF derivative bounds from DS2 at the beta endpoint under consideration:

```
tau=1/4,   lambda_* I <= Hess g <= tau I on |c|<=6 beta,
|grad g(c)| <= A on |c|<=5 beta,     ||D³g(c)|| <= M on |c|<=6 beta,
omega=beta²(tau-lambda_*)/2 .
```

For one term g(c+beta x), expand its constant and linear pieces at c and call the remainder R_c(x). Its oscillation on |x|=1 is at most omega, by the curvature bounds (a common quadratic beta²|x|²/2 term is constant). Thus the total tilt relative to the combined vMF linear field has oscillation at most r_h omega, even under any interpolation between these remainders in a boundary comparison. Put

```
E_h=exp(r_h omega),
s_h=1/4+(E_h-1)E_h sqrt(tau/3).
```

For numerical controls beyond the source's quoted radius 2.088, the already derived Bessel inequalities of its Lemma q-lem:moments hold at every positive radius. With r=6 beta and u=1+sqrt(r²+9), the Riccati identity and A(r)<=r/u give Hessian eigenvalues at least (8-u)/u² whenever u<8, decreasing in the radius; the gradient upper bound at 5 beta is the analogous explicit ratio. The entire-function bounds of DS2e give phi''<=0 with |phi''|<=1/192 and 0<=phi'''<=1/1536. In the source's exact third-derivative cubic formula P=12 r phi'', Gamma=8 r³ phi''', the two terms have opposite signs. Hence |P+Gamma|<=max(r/16,r³/192) and (2/3)|P|<=r/24. For r²<=12 this supplies M<=r/16 on the whole ball, independent of the source's smaller numerical-radius lemma. At radii <=2.088 the sharper source bound of DS2 may still be used. These extensions will be audited together with the coefficient if a larger-radius endpoint is attained.

The source tilt/one-site argument used in DS2 applies to any such bounded total exponent remainder: response to a change of the combined linear field has W_1 coefficient s_h, and a remainder difference of spherical Lipschitz constant L contributes at most E_h L/3 to W_1 by the vMF Poincare comparison and Cauchy-Schwarz. Those bounds depend on the total remainder oscillation only; the linear field itself may be arbitrary. Replacing r_h by its original maximum rather than the number of still active eliminated partners is a conservative bound across all P.

Now change one surviving boundary coordinate k by chordal displacement delta. There are three possible contributions to the conditional h response.

1. **Direct shared plaquette with no active eliminated link.** Its linear field changes by at most beta delta, giving coefficient t_h=beta s_h. This includes a plaquette containing an originally chosen j which has now been frozen.
2. **Shared plaquette p of h,k and an active eliminated j.** The other five staples of j do not involve k since j,k share exactly one plaquette. Varying k changes O_j by one unit quaternion factor; in the radial representation this changes c_j' by at most |c_j'| delta, with its norm unchanged. The linear piece of the term changes by at most beta A delta, using radiality of grad g and the unchanged norm. The spherical remainder comparison of DS2f (its norm-equal tangential lemma) is at most beta² L_t |dc_j'|<=5 beta³ L_t delta, where
```
L_t = 11 beta/96 + (25/768+5/576+1/1536) beta³ .
```
Thus this contribution is at most C_h delta, with C_h=beta s_h A + (5/3) beta³ L_t E_h.
3. **A distinct plaquette of an active eliminated j containing k, with h in another plaquette of j.** Here O_j for the h plaquette is unchanged, and one of the other staples in c_j' changes by at most beta delta without an equal-norm constraint. Its linear field changes by at most beta tau |dc_j'|<=beta² tau delta. The spherical remainder difference has Lipschitz constant at most beta² M |dc_j'|: its gradient is the integral of the Hessian difference at c'+t beta x and c+t beta x against beta² x, projected on the sphere. The source third derivative bound controls that difference. Thus this contribution is at most D_h delta, with D_h=beta² s_h tau+beta³ M E_h/3.

There are no other dependencies on k. If several eliminated factors respond, replace them one at a time, retaining the bound r_h omega on the total remainder oscillation at each interpolation. Direct and integrated-factor contributions add via the W_1 triangle inequality. All coefficients are nonnegative, independent of the frozen field values, and can use the full 5-beta balls. This explicitly handles the different-plaquette perturbation of an eliminated j, which may change the norm of its field and cannot use the equal-radius improvement of DS2f.

## 3. Exact hereditary weighted column certificate on survivors

For survivors h,k in the original H use positive weights w_h, w_k, chosen periodically if desired. Let N(k) denote all original plaquette partners of link k. For each possible eliminated partner j in J intersect N(k), let p(j,k) be their unique shared plaquette. Define

```
base(k) = sum_(h in H intersect N(k)) w_h t_h,
Delta_j(k)
 = sum_(h in H intersect p(j,k), h!=k) w_h (C_h-t_h)
   + sum_(h in H intersect N(j), h not in p(j,k)) w_h D_h .
```

If j is not active, it contributes no difference relative to the direct baseline. If j is active, the h,k direct term in p(j,k) is replaced by C_h and its other mediated interactions contribute D_h. Independence of J ensures different active j cannot both replace the same direct plaquette. Multiple mediated contributions may reach the same h, and are counted separately as required by the triangle bound.

For any further frozen P not containing the chosen survivor k, the weighted response column sum over remaining free survivors h!=k is bounded by

```
B(k;w) = base(k)+sum_(j in J intersect N(k)) max(0,Delta_j(k)).
alpha = max_(k in H) B(k;w)/w_k .                            (1)
```

Indeed fix the active subset J_V. For each surviving h the row entry is bounded using the original r_h above. Adding back all originally surviving h that were frozen can only increase the sum: after the replacements the direct, integrated same-plaquette and mediated coefficients are all nonnegative. For that full survivor target set, maximizing over active eliminated j separates into the positive parts in (1). In particular dropping a frozen h cannot remove a negative saving and falsely enlarge the certificate, because the comparison to all surviving h is made after the active replacements. This ordering of the two maxima is important.

The coefficients depend only on the local plaquette graph. For a period-two pattern the column functions are computed by summing physical partner roles, then assigning their weights by class. An independent class set means that no actual plaquette in the torus has two eliminated links. For fitting even sides at least four, the involved direct and two-plaquette partner counts can be obtained from a fixed periodic stencil; a side-six check avoids any ambiguity of two-step wrap coincidences. Multiple occurrences of the same surviving residue class are counted with multiplicity.

The map w→B(k;w) is positive homogeneous and monotone on nonnegative weights: equivalently it is the maximum over active eliminated subsets of sums with nonnegative individual survivor coefficients. This allows nonlinear Perron iteration or linear constraints with an auxiliary variable for each max term to generate candidate weights. Only exact certification of the final positive weights in (1) matters.

If an endpoint beta has alpha<1, the same certificate works for all smaller beta by holding the derivative constants A,M,lambda_* at their endpoint bounds, with t_h,C_h,D_h increasing in beta. Although Delta_j may contain a negative subtraction, each active-subset expression before maximization is a sum of the nonnegative direct, replacement and mediated coefficients; hence the maximized bound is nondecreasing.

## 4. From survivor mixing to the full conditional specification

Assume (1) strictly below one, with survivor weights bounded above and below independently of the torus. Conditional comparison for the survivor marginal uses its one-site response matrix with the hereditary column bound. Its response range is at most two in link midpoint max distance, since a new mediated interaction connects two partners of an eliminated link.

For original boundary configurations that differ only at a frozen link j0, first compare the corresponding survivor marginals. If j0 belongs to H, its injection coefficients are bounded exactly as in Section 3 with j0 now a boundary source, since the active eliminated set is the same in the two boundary laws. If j0 belongs to J, it is frozen, and it cannot share a plaquette with an active eliminated link by independence. Its survivor conditional effects are only direct linear field changes, with coefficients at most beta max_h s_h and at most eighteen partners. These bounds give a constant weighted injection kappa, independent of all other frozen sets, torus and boundary values.

For a target subset T of the full free set (including possibly eliminated links) minimize the weighted survivor coupling cost
sum_(h in H_V) w_h exp(-ell dist(h,T)) d_h.
Replacing one coordinate at a time in this coupling and summing the one-site comparisons gives, for alpha exp(2ell)<1,

```
sum_(h in H_V) w_h exp(-ell dist(h,T)) d_h
 <= [kappa exp(2ell)/(1-alpha exp(2ell))]
             exp(-ell dist(j0,T)) delta_j0 .                (2)
```

Indeed the minimality comparison sums the response from each surviving boundary coordinate k over all responding h, absorbs their weighted column by alpha and the distance ratios by exp(2ell). This is the usual weighted one-site comparison; the conditional marginal can itself have multibody finite-range interactions, but its Gibbs resampling is consistent with the exact marginalized density. If H_V is empty this comparison is vacuous.

Given the paired survivor values, couple the eliminated variables conditionally, independently across active j. The sharp-quarter vMF bound gives

```
d_j <= (beta/4) [sum_(h in H_V intersect N(j)) d_h
                    + 1_(j0 in N(j)) delta_j0] .
```

Each survivor has at most six neighbors in J because its six plaquettes contain at most one such partner each. A frozen original source also has at most six active eliminated partners, or none if it itself belongs to the independent set. The distance to T changes by at most one between partners. Summing the last bound with unweighted factors exp(-ell dist(j,T)) and combining with (2), converting survivor weights by their minimum, yields a finite K_full such that

```
W_1 on T of the full conditional laws
            <= K_full exp(-ell dist(j0,T)) delta_j0 .
```

This is a genuinely hereditary full Wilson-specification comparison, even if additional frozen links intersect J. All coefficients and geometric factors are uniform. By telescoping coordinate boundary changes and the source spectral argument of DS2b Section 2, it gives an all-function conditional maximal correlation upper bound min(1,K_full exp(-ell d)) for separated observations under any frozen pattern.

Consequently a strictly passing certificate (1) can replace the DS2b comparison in its fiber (F), exterior summed (D), layer (L), and collar-screening arguments. For W4F, the reviewed DS2c/d rooted-forest and augmented-forest dictionaries preserve it because additional fixed links merely enlarge P, including when some of them belong to J. This yields the corresponding fixed-coupling even-path tower, conditional also on those source arguments. It does not require proving the originally DS2 plaquette block coefficient at that new beta. As before, the top-law BP at fixed strong coupling follows by the same ordinary-invariant fiber comparison and descent. No claim at running weak coupling or a physical mass-gap estimate follows.

## Review targets

Check the three contributions to the survivor one-site coefficient (particularly the norm-changing field difference for a distinct plaquette of an eliminated link), and verify the multi-remainder vMF tilt application. Check the order of maximizing over frozen survivors and active eliminated sites in (1), and the comparison (2) followed by conditional independent eliminated couplings. A numerical search of periodic J patterns and weights can test feasibility of this *sufficient* condition after registration. Failure of a candidate inequality is not an obstruction to the actual Wilson mixing.
