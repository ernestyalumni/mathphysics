# YM-LEM8yr3 — Exact dilute-defect representation in a good observed native patch

## Proposed result

For the actual November tagged posterior of an ordinary Wilson input, assume the coercive reset and smooth chart of LEM8y, with the support condition in LEM8yr. Fix L,J and the stated positive kernel parameters. Suppose the observed coarse field is good throughout a fitting torus, in the fixed small-angle sense needed for the reset and convex chart. The proved geometry below is a full fitting torus. A finite-region version needs all candidate reset neighborhoods and affected tags free, or a separate boundary-compatible supergood-pin version of the reset; no such version for arbitrary good augmented exterior pins is claimed. It is a paper candidate requiring independent review.

There is an exact two-stage representation of the actual posterior. First sample a reference configuration in the good chart with a weak bounded interaction perturbation of the uniformly convex reference measure, together with a locally dependent compatible collection of defect polymers. Then reconstruct the actual fine-and-tag variables on the polymer neighborhoods by independent conditional draws. The polymer activities are nonnegative and at most exp(-a beta times the number of bad cells of the polymer), for fixed a>0 and sufficiently large beta. The reference perturbation has a uniformly exponentially summable interaction norm at most C exp(-a' beta). No approximation to the posterior is made in this representation.

The globally good observed field is a conditional hypothesis here. Applying this result to the actual law with sparse bad observed patches or to partially observed histories requires an additional argument. The interaction described below is a perturbation of a latent convex reference, not the induced coarse action.

## 1. Augmented variables and collective local reset

Use the augmented fine-and-tag variables Z_i of LEM8yr2 Section 1, grouped by coarse cell, with finite interaction support radius R. A cell is bad when one of its independent fine relative log coordinates is outside the fixed small good ball. Thus w_i>=b^2 for some fixed b>0 in every bad cell. The condition of being bad depends only on the fine variables. The all-good augmented posterior mu_0 has a convex fine-coordinate action and independent uniform tags, by the smooth branch and support margin of LEM8y and LEM8yr.

For a nonempty finite set S of prescribed bad cells define

    M_j = sum_{i in S^{+2jR}} w_i,

where +r is the periodic coordinate-distance enlargement, and increase R to cover every reset term, affected tag and required support. On the event all S bad,

    M_0 >= b^2 |S|,
    M_j <= C_L |S| (4jR+1)^4.

The second bound follows by covering the enlarged set by one radius-2jR ball per cell of S. Choose eta>0 small as in LEM8y, then J_* fixed so that b^2(1+eta)^{J_*}>C_L(4J_*R+1)^4. Some j<J_* has M_(j+1)-M_j<=eta M_j. Put B_j=S^{+(2j+1)R}. All witnesses for the inner cells are in the included local action and all affected frames, predictors and their dependence supports are inside S^{+2(j+1)R}. The lower action bound for every original tag is gamma M_j. Reset every fine coordinate in B_j into the radius-zeta good ball around the reference, leaving outside coordinates unchanged. The upper action bound for every reset tag is

    C [eta M_j + C_L' zeta^2 |B_j| + delta^2 |B_j^{+R}|].

All needed reference observed plaquettes are in the good-angle range delta. The counts of the enlarged sets are bounded by constants times |S|, so choosing zeta,delta small after eta,J_* bounds this by gamma M_j/2. All constants and the order of choices are uniform in S and the fitting volume. The decrease of included normalized action is at least gamma b^2 |S|/2, for every original and reset tag.

Set B_S=S^{+2J_*R}. At fixed augmented exterior of B_S with good fine coordinates, compare the following two conditional *unnormalized* integrals over B_S:

- every cell of S bad and every cell of B_S minus S good;
- every cell of B_S good.

In the first integral disintegrate over the finite candidate j, and fix all fine exterior coordinates of B_j and all tags outside its included A,E choices. Every affected tag lies inside B_S and is free to sum. The local normalization from LEM8y Section 4 compares the integrated densities jointly for all included tags. The energy margin just proved gives the factor exp(-gamma beta b^2 |S|/2) for the original event compared to every reset assignment. The product Haar ball for the reset has volume at least exp(-C |B_j|)>=exp(-C'|S|) since there are a fixed number of independent links per cell. Integrate the reset ball and then the common exterior variables. Every such reset lies in the all-good B_S event, because all of S was reset and every unreset cell of B_S was already good in the numerator. Summing at most J_* candidates proves that the conditional ratio a_S of these two integrals obeys

    0 <= a_S <= J_* exp(-gamma beta b^2 |S|/2+C' |S|)
             <= exp(-a beta |S|)                                (1)

at sufficiently large beta. Denominator positivity follows from the all-good branch and positive noise on good exteriors; more generally the reset comparison would give numerator zero whenever this denominator were zero. This proof is a simultaneous reset of a prescribed pattern, rather than applying the singleton probability bound independently. In particular the denominator is the full all-good integral on B_S, with no lower probability estimate for globally good fields.

The same reset permits pre-pinned *smaller* good fine coordinates in B_j if all affected tags remain free: leave them fixed, add C zeta_pin^2 |B_j| to the upper bound, and choose zeta_pin sufficiently small relative to b,eta,J_*. The reset Haar volume over free coordinates is at least the previous full-coordinate lower bound. This last observation is separate from the polymer representation, which takes full free polymer neighborhoods.

## 2. Exact factorization by connected bad components

Choose a fixed r_f large enough that D_S=S^{+r_f} contains B_S and the complete dependence of all factors meeting B_S, with an additional interaction margin. Define the defect graph on cells by adjacency at periodic max-distance at most 2r_f. A polymer is a nonempty connected set S in this graph. Two polymers are compatible when their distance exceeds 2r_f; equivalently their footprints D_S are disjoint. The exact bad-cell set of any configuration decomposes uniquely into such compatible connected components. Their neighborhoods B_S do not meet each other or share any factor support.

At fixed good augmented variables outside the union of the B_S of a compatible collection P, integrate the actual posterior density on the B_S with exactly the specified bad set S in each B_S. All factors meeting a B_S involve variables from no other B_T. The integrations thus factor, for the exact augmented source likelihood as well as the ordinary Wilson weights. Integrating those same factors with every B_S good instead also factorizes, with product of the denominators defining the activities a_S. Hence the ratio for the pattern is the product of a_S(z_{D_S minus B_S}). Tags are included in these conditional integrals. On a good reference exterior all affected frame/predictor tags whose supports cannot read any bad fine coordinate have uniform masses and deterministic predictions, but the independence between distinct B_S already follows by the factor supports. No independent-reference assumption is used for the exterior variables.

Let Z_all be the normalizer of the original augmented posterior and Z_0 its integral on all-good fine configurations. The preceding ratio, integrated over the exterior in the all-good reference mu_0=all-good density/Z_0 and summed over the bad patterns, gives exactly

    Z_all/Z_0 = E_mu0 Z_poly(z),
    Z_poly(z) = sum_{P compatible} product_{S in P} a_S(z).      (2)

The empty collection has weight one. All activities are bounded nonnegative functions of good reference coordinates in D_S minus B_S, possibly also of their finite tags. They do not depend on reference coordinates inside B_S. The tag variables are part of the augmented good reference. On globally good observed fields, all-good reference tags have uniform independent masses. Activities may equivalently be expressed without exterior tags when the deterministic support margin is used; this is unnecessary for (2).

More precisely sample the joint probability of (z,P) proportional to mu_0(dz) times product_{S in P} a_S(z). Given this pair, retain z outside the union of B_S. Replace its variables in each B_S independently by the actual conditional distribution with that precise bad pattern there and the retained exterior. The latter kernel only reads D_S minus B_S and is defined whenever its activity is positive. A zero activity polymer has zero joint weight; define its reconstruction kernel arbitrarily there. By the same factorization, integrating out the original z inside the B_S yields exactly the original augmented posterior on every pattern. This proves the sampling representation, including bounded marked observables that may see fallback tags. Large polymers are not deleted.

## 3. Uniform exponential interaction norm for the good reference marginal

We prove directly the small interaction norm of the latent reference marginal

    mu_tilde(dz) = const mu_0(dz) Z_poly(z).

Because the defect graph has fixed maximal degree Delta, the number of connected k-cell sets containing a prescribed cell is at most Delta^(2k-2) (increase Delta to at least two). For example assign each connected set a deterministic rooted spanning tree and its depth-first walk of length 2k-2. The walk determines the visited set and hence bounds the number of sets. A footprint containing a cell i has some member of S within r_f of i, a fixed finite number of choices. Also |D_S|<=C_f |S| and diam(D_S)<=C_f |S| because S is connected by steps of bounded length; all diameters here use periodic lattice distance. Thus for any fixed u,m>=0,

    sup_i sum_{S: i in D_S} |S|^m exp(u |S|) sup a_S
                       <= C_(u,m) exp(-a' beta)                 (3)

for sufficiently large beta, with a'>0. This follows by summing the resulting geometric series in k using (1).

For completeness the hard-core logarithmic expansion can be justified by the tree argument also used in AM5j. Put z_S^*=sup a_S times exp(v|S|) for any fixed v. Treat a polymer incompatible with itself. By (3),

    sum_{T incompatible S} z_T^* exp(|T|) <= |S|

at sufficiently large beta, by summing over cells in D_S and using |D_S|<=C_f |S|. The connected coefficient of a labeled list of n polymers in log Z_poly is the alternating sum over connected graphs on the list whose edges are incompatible pairs, divided by n!. Its absolute value is bounded by the number of spanning trees of that incompatibility graph divided by n!. To verify this graph bound, partition connected spanning graphs by their greedy spanning tree in a fixed edge order. For each tree the additional eligible edges may be independently present or absent, with their eligibility the cycle-order criterion for that greedy tree. Their alternating sum has magnitude at most one. The connected expansion itself is the finite formal exponential formula for compatibility: expand products of factors 1 minus the incompatibility indicators, and split arbitrary graphs into connected components.

Root the tree sum at a polymer S. The positive generating series over its possible labeled children and descendants is bounded by z_S^* exp(|S|), because the truncated-depth recursion T_S^(d+1)=z_S^* exp(sum_{T incompatible S} T_T^d) with T_S^0=z_S^* is bounded inductively by this quantity. Consequently the absolute connected logarithmic series anchored at a cell i, by marking a root polymer containing i and overcounting, is bounded by sum_{S: i in D_S} z_S^* exp(|S|). This cancels the root labeling factor. By (3) that bound is at most C_v exp(-a' beta). Apply the same bounds with a further factor two in the activities to see convergence on a common complex scalar disk of radius two multiplying all a_S. For the finite polymer set the formal series agrees near zero with the analytic logarithm. Its exponential therefore equals the finite polynomial partition on the disk, including scalar one; at nonnegative real activities the logarithm is the real logarithm from zero.

Group the absolutely convergent series by the union A of all footprints in a connected logarithmic cluster. Each such cluster has |A| and diam(A) bounded by C_f times the total polymer size with multiplicity, because its footprints join by intersection. Choosing v sufficiently large to dominate |A| exp(eta diam(A)), for any fixed eta>0, gives a family of bounded measurable potentials phi_A(z_A) such that

    log Z_poly(z) = sum_A phi_A(z_A),
    sup_i sum_{A: i in A} |A| exp(eta diam(A)) ||phi_A||_infty
                  <= C_eta exp(-a' beta).                      (4)

The potentials need not be smooth. The norm and equality are uniform for all good reference configurations, including their finite tags. The baseline reference remains the massive convex law. The added interactions act only in its good-domain variables.

This concludes the positive exact representation and the small norm estimate. A separate mixing argument is needed to use (4), particularly for actual observables that read replaced polymer interiors. The conditional compatible gas given z has small activities and allows a small-occupancy comparison; the reference marginal can be treated by hereditary convex block coupling with bounded small interactions. These two steps can be combined without using any independence of the reference measure in (2).

## Review points

1. Check the simultaneous reset of the entire bad set S and the uniform Haar loss. The all-good denominator is obtained by mapping all of S into the good balls and preserving goodness of all other unreset cells, rather than inferring it from a lower bound on an event probability.
2. Verify compatible component geometry and all-tag integrations in the exact factorization. A common good reference is essential, and the polymer activities can depend on the retained exterior fine variables and tags.
3. Check the tree summability, anchored root count, and exponential interaction norm in (3)–(4).
4. Check local boundary conditions before extending to free subregions. A near-boundary defect may have a reset neighborhood intersecting pinned coordinates, even if its exterior is in the regular good balls. The collective reset needs the stronger supergood pin smallness in Section 1 and all affected tags free, or a geometric guarantee that its reset lies wholly within the free region. Arbitrary outside-good pins also need a new convex reference argument. No finite-region version for these general pins is part of this statement.
