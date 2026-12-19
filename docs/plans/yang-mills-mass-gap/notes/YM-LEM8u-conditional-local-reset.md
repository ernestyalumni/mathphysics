# YM-LEM8u — Conditional local reset and bad-cell cluster bounds for the projected Wilson fiber

## Proposed result

The ordinary SU(2) Wilson fiber of the projected factor-two average admits an exponential interior tail for a fixed chart failure, uniformly over arbitrary exterior fine-chart pins, provided the corresponding coarse field has sufficiently small plaquette angles in a fixed neighborhood. The proof uses the exact compact projected chart, a global coercivity estimate from its type-zero and type-one plaquettes, and a finite-radius reset of high-energy chart coordinates. The tail extends to sparse sets of cells and connected clusters, conditional on the prescribed coarse field.

This addresses a probability input of LEM8k by deriving a conditional estimate on the actual fiber and controlling clusters of fine-chart failures. All constants depend on the fixed chart threshold and can be large. The remaining coarse-field exception, mixing of the full fiber including its random pattern of failures, and the physical-scale split in Theorem 114 require further estimates. Paper candidate pending independent review.

## 1. Global coercivity in the exact compact chart

Use the source's projected factor-two SU(2) map (Hexagon v7 Definition 328 for the block tree, Definition 438 for the projected average, Theorem 441, Proposition 444). Use the same variables and reference configuration R(c) as LEM8j. The 45 independent group links of a coarse cell i are its 17 active inside links and 28 non-root crossings. The four root crossings are reconstructed by the exact analytic inverse. For an inside chart variable use its quaternion angle from I. For a non-root crossing in pair (y,mu) use its bi-invariant angle distance from the fixed coarse link c_(y,mu). Define the cell energy coordinate

    w_i(z) = sum_{17 inside} theta(u)^2
             + sum_{28 nonroot} d(ell,c_(y,mu))^2.

Then 0<=w_i<=45 pi^2 and w_i=0 precisely at the reference coordinates of that cell. All the distances are global and well-defined, including the antipodal point.

There exist a finite integer range R and C0<infinity, uniform in volume and coarse values, such that

    w_i(z) <= C0 sum_{p in N_i, type(p)<=1} S_p(z),                 (1)

where S_p=1-cos(theta_p), and N_i is a fixed finite neighborhood of fine plaquettes whose base cells and full chart dependence are within distance R of i. Each plaquette appears in at most a fixed number of the N_i.

To prove this, an active inside link in tree gauge is the group holonomy of the loop obtained by adding its edge to the inside spanning tree. Each such loop is a product of a fixed bounded number of conjugated elementary plaquettes of the hypercube, by adjacent interchange and cancellation of coordinate steps. Thus its angle is bounded by the sum of the involved type-zero angles, with finite multiplicity. For any two adjacent crossings of a pair, the corresponding type-one plaquette expresses their relative holonomy using that plaquette and the transverse inside links at the two ends. The bi-invariant angle triangle inequality bounds their relative distance by the plaquette angle plus the two inside angles. Each crossing can be connected to the root crossing by a transverse path of length at most three. This bounds all distances from the root.

For the projected link c=g exp A, each term of A is the Lie-algebra projection of the product of a relative crossing and an inside link, in the ordering of source Definition 438. In quaternion angle units its norm is at most that product's angle, since the projection is the anti-Hermitian part and |sin theta|<=theta. Thus d(c,g)<=|A| is bounded by a fixed linear combination of the same local inside and type-one angles. Each d(ell,c) is at most d(ell,g)+d(g,c). Square the finite sums using Cauchy-Schwarz and use theta^2<=(pi^2/2)(1-cos theta) for 0<=theta<=pi. This proves (1) globally. The proof also works for arbitrarily curved coarse links, because the distances are conjugation invariant and the reference type-zero and type-one plaquettes are always flat.

After summing (1) over the torus one obtains global coercivity S(z)>=gamma sum_i w_i(z) for some gamma>0 independent of c. In the local proof below we need the stronger explicitly localized form (1).

## 2. Uniform upper cost of a local reset

Enlarge R if necessary to cover the chart supports of every plaquette and Jacobian factor and the distances to their reference coarse plaquettes. Proposition 444(ii) supplies a fixed range for these factors. The exact reconstructed fine plaquette map is smooth in all compact group chart variables, uniformly over the coarse parameter values. Its geodesic Lipschitz constant per participating coordinate is bounded on the finite product (using the global analytic inverse of each root). By successively changing its coordinates to their reference values, the angle distance from its reference holonomy is bounded by C times the sum of the participating chart distances.

The reference holonomy is I for type zero or one and a coarse plaquette holonomy for type two. Suppose all coarse plaquettes needed by the fine terms that touch a set B have angles <=delta. Then for any assignment z',

    sum_{p touching B} S_p(z')
      <= C1 [sum_{h in B^+} w_h(z') + delta^2 |B^+|],             (2)

where B^+ is the R-enlargement in the coarse cells, and "touching" means its chart support intersects B. Indeed the angle of each fine term is bounded by delta plus a constant times the sum of its chart distances. Use (1-cos theta)<=theta^2/2 and the uniform incidence. All plaquette terms independent of the coordinates in B cancel in a change of those coordinates. A type-zero or type-one term with empty chart dependence is identically zero and contributes nothing to (1).

Fix a cell i and a threshold b>0 with b^2<=45 pi^2. Consider configurations with w_i>=b^2. Write M_j=sum_{d(h,i)<=2jR} w_h and select eta>0 so that C1 eta<=gamma1/4, where gamma1 below is a constant for the local sum in (1). Choose J finite with

    b^2 (1+eta)^J >45 pi^2 (4 J R+1)^4.

Such J exists since the left grows geometrically. Assume a fitting torus with side greater than twice the final reset radius R_*+1, in particular greater than 4(J+1)R+1. If every j=0,...,J-1 had M_(j+1)-M_j>eta M_j, growth from M_0>=b^2 would contradict the volume bound on M_J. Therefore some j has

    M_(j+1)-M_j <= eta M_j.                                     (3)

Take B_j the radius (2j+1)R cube about i. All witnesses from (1) for cells within radius 2jR have chart supports contained in B_j. Summing (1) over those cells and using the bounded incidence gives

    sum_{p touching B_j} S_p(z) >= gamma1 M_j                    (4)

for a universal gamma1>0. As just observed, empty-support witnesses have zero action. The region B_j^+ is contained in the radius 2(j+1)R cube used in (3).

Let z' agree with z outside B_j and have each of its 45 group coordinates per cell inside B_j within angle zeta of its reference. Then sum inside B_j of w_h(z')<=45 zeta^2 |B_j|, and the contribution outside B_j to the sum in (2) is at most M_(j+1)-M_j. Assume all reference coarse plaquettes in the radius R_* neighborhood of i have angles <=delta, where R_* is a fixed enlargement of the radius 2JR cube covering every relevant reference face. Choose the two fixed positive constants zeta and delta so small that

    C1 [45 zeta^2 |B_j| + delta^2 |B_j^+|] <= gamma1 b^2/4

for every j<J. Combining (2)--(4) gives

    S(z)-S(z') >= (gamma1/2) M_j >= gamma1 b^2/2 = e_*.           (5)

The reset may use any value in that product Haar ball. Its radius in sites, its energy benefit, and its replacement Haar volume are independent of the coarse field, the torus, and beta. The coarse smallness is local to the reset neighborhood. All fine exterior values, even outside the good chart, are allowed.

## 3. The conditional exponential tail

Fix c and prescribe arbitrary values of the independent chart links outside a region W containing the full radius R_* cube about i. Use the exact positive conditional density version of Proposition 444(ii), given the exterior values. Its density relative to product probability Haar on the remaining links is proportional to

    exp(-beta_W S(Gamma(c,z))) prod_k J_k(c,z)^(-1).

Every Jacobian factor is globally uniformly positive and finite by Theorem 441(ii), with bounded local dependence. When z changes only inside B_j, the ratio of these products is bounded above and below by constants depending on J and R only. Conditional partition functions cancel in the ratios.

For each admissible j, let E_j be the event w_i>=b^2 and condition (3). It is a measurable event in the chart variables and E_j together cover the bad cell event. Condition further on every chart variable outside B_j. For each z in E_j and every replacement z' inside the product Haar ball G_j of radius zeta, (5) implies the unnormalized density at z is bounded by C_J exp(-beta_W e_*) times the density at z'. Integrate in z' over G_j and in z over E_j. Since probability Haar of E_j is at most one and Haar(G_j)>0, the conditional probability of E_j is bounded by

    C_J Haar(G_j)^(-1) exp(-beta_W e_*).

This comparison uses the whole conditional denominator, which is at least its integral over G_j. It applies at each fixed exterior of B_j, including those for which E_j is empty. Integrating over the newly conditioned variables and summing the finite family gives

    P_c(w_i>=b^2 | z_{W^c}) <= A_b exp(-beta_W e_*),               (6)

for every c with the stated local coarse smallness and every choice of the exterior. Here A_b is finite and uniform; for small beta replace the upper bound by one. The event w_i>=b^2 includes any individual independent link of cell i having angle at least b. The same bound holds for the weaker event of leaving the product chart used in LEM8j when b is its radius. A change of variables to logarithms is unnecessary in (6).

The constants are constructive in terms of the finite local geometry and the global inverse derivative bounds. The simple growth argument can give large radii. Their size matters for an implementation but their finiteness is sufficient for the asymptotic cluster estimates.

## 4. Separated cells and connected failure clusters

Call a center i eligible if its radius R_* coarse neighborhood satisfies the smallness condition of Section 2. At fixed c, eligibility is deterministic. For a finite set of eligible centers choose a subset of size at least k/K_b whose distinct radius R_* neighborhoods are disjoint, where k is the original size and K_b=(4 R_*+1)^4 suffices by greedy packing of centers separated by more than 2R_* in maximum distance.

For any such separated subset, condition on all chart links outside each center's neighborhood in turn. The remaining centers' bad-cell events are measurable with respect to that exterior. Thus (6) and successive conditioning imply for the original set of k centers

    P_c(all k are bad) <= p_b^(ceil(k/K_b)),
    p_b=min(1,A_b exp(-beta_W e_*)).                              (7)

No independence between the neighborhoods is used. The same estimate holds given common arbitrary exterior pins outside all chosen neighborhoods.

Use nearest-neighbor adjacency on coarse cells. At most Delta^(2(k-1)) connected k-cell sets contain a given root, where Delta=8 is the degree (encode a rooted spanning tree by a walk of length 2(k-1)). A connected component of eligible bad cells of size at least k contains one such subset of size k. Consequently, for each root i,

    P_c(i belongs to such a component of size >= k)
        <= Delta^(2(k-1)) p_b^(ceil(k/K_b)).                      (8)

For sufficiently large beta this is at most exp(-c_b beta k) with c_b>0 independent of c and volume (decrease c_b to absorb the fixed A_b and animal count). The proof works with any fixed-range adjacency, with its degree in place of Delta. The deterministic neighborhood of a noneligible cell remains outside this estimate.

For a box with O(a^-4) coarse cells along beta_W/log(1/a)->b_run>0, a union bound over roots in the box gives vanishing probability of any eligible connected failure set of size at least k for a sufficiently large fixed k >4/(c_b b_run), with neighborhoods fitting. This controls cluster size, even when the total number of bad cells need not vanish. When c has all coarse plaquette angles <=delta, every fine-chart failure component in the box is eligible. For arbitrary c it controls the components in the eligible region. Averaging over c preserves that statement.

## 5. Next use and audit targets

The local coercivity (1) and conditional tail (6) replace the need to obtain a fine-chart tail solely from an unconditional fine plaquette estimate, once the coarse patch is good. The original physical-size oscillation defect in LEM8k still charges the number of possible failures. To improve it using (8), one must compare the conditional laws of the random failure information across a good collar, or pay its contribution by actual larger-cube resampling. The small probability of a long connected failure cluster alone does not establish that comparison. The noneligible coarse regions also require a separate estimate. These are the remaining proof tasks.

Independent review should check the global tree-loop and adjacent-crossing estimates in (1), the exact reference coarse plaquette support and Jacobian locality used in (2), the expanding-cube choice and cancellation in (3)--(5), and conditional density normalization and product Haar volume in (6). Then check the selected-center conditioning and connected-set count in (7)--(8). The source is the same Hexagon v7 projected chart as LEM8j, main.tex lines 25091--25124, 32939--32978, and 33354--33403. This argument concerns the ordinary one-step projected Wilson fiber and establishes no mixing or continuum claim without the additional estimates above.
