# YM-LEM8yr2 — Annular mixing with a joint observed defect tail

## Proposed statement

The native one-step posterior of LEM8y (ordinary SU(2) Wilson input, exact November stochastic tags) has an averaged off-diagonal output score bound beyond a mesoscopic distance. Fix the odd scale L, patch order J, positive kernel parameters, Branches and BlockControl. Assume the local reset and convex chart of LEM8y, the massive convex comparison of LEM8k Section 1, and the actual observed joint curvature tail (7) of LEM8yr. All constants below may depend on these fixed parameters. Write d(e,f) for coarse-cell lattice distance between the two marked bonds; either the periodic max metric or any uniformly equivalent lattice metric works. There are C,D,c,h>0 such that for sufficiently large beta, in fitting tori and for d(e,f)>=D beta,

    E_nu |partial_e partial_f log nu(c)|
       <= C rho^2 exp[-c min(d(e,f), exp(h beta))],              (1)

where rho is the observation noise coefficient, proportional to beta, and the derivatives are in unit quaternion tangent directions. A fixed enlargement of the fitting condition is imposed for chart and reset supports. For closer marks use the trivial C rho^2 bound.

If the coarse volume is at most exp(B beta) for a fixed finite B, it follows that

    sup_e sum_{f: d(e,f)>=D beta}
        E_nu |partial_e partial_f log nu(c)|
              <= C_B beta^5 exp(-c' beta)                       (2)

for some c'>0 and all sufficiently large beta. The contribution beyond exp(h beta) is smaller than every exp(-b beta) with b fixed. This is an averaged far-interaction estimate in a finite ordinary Wilson first step. It is conditional on the cited paper results, needs independent review, and provides no control on general induced inputs, growing L,J, or all-function normalized correlations. In particular it does not establish the program's continuum trajectory.

## 1. Actual augmented local specification

At each coarse cell i group the finite number of independent active fine links with starting cell i, its site-frame tag and the outgoing bond tags. Denote these augmented variables by Z_i. The gauge-fixed integrated likelihood is exact by root-preserving gauge invariance, and may be represented by sampling the source tags on the gauge-fixed fine fields. Conditional on c, the joint posterior of the Z_i has a density against a product of Haar measures and finite counting measures. Its nonnegative factors are the ordinary fine Wilson plaquette weights, site-frame masses, conditional bond-predictor masses and translated noise weights of Block.lean 31–67. Their supports have a fixed finite diameter R. The conditional tag probabilities may vanish for some assignments. All factorizations below are statements for almost every assignment with positive conditional normalizer. Nonnegative finite products suffice.

If a set T of coarse cells separates a region I from its exterior O with respect to all factor supports, then under this posterior, Z_I and Z_O are conditionally independent given Z_T. Indeed after pinning Z_T every remaining factor reads I only or O only, and the product normalizer factorizes. The same argument applies in the presence of additional pins on either side. This includes annular separator strips of width greater than R in the periodic distance to a marked bond.

The mixed output log derivative is the covariance under this exact joint posterior of two marked noise scores, by LEM8yr Section 4. Compute the derivative at fixed fine field and tags, before expressing the fine coordinates as relative coordinates to R(c). Each score is a bounded local observable in Z of support radius at most a fixed R_s and oscillation at most C rho, for fixed c. Neither smoothness in fine coordinates on the fallback branches nor positive lower bounds on tag masses are required.

## 2. Hereditary reset with augmented exterior pins

Let b be a fixed small good-chart threshold, chosen to fit the convex branch of LEM8y. For a cell i and a set W containing its entire fixed reset neighborhood, with all required observed coarse faces in the neighborhood good, LEM8y (4) has the following augmented version:

    Pr_c(w_i>=b^2 | Z_{outside W}) <= p_beta=A exp(-a beta)
                                                                    (3)

at large beta. To justify the exterior tags in (3), inspect the LEM8y radius candidate j. At fixed exterior coordinates and tags of its included A,E sets, the common local exterior factor is independent of all reset assignments and included tags. Summing first the included conditional bond masses, then the included site masses, gives one. This produces the exponential comparison to the reset ball for each fixed exterior tag assignment, also if its common factor is zero. All included tags are free in W because it contains the full enlarged reset neighborhood. The integrations for (4) can therefore be made with the augmented variables outside W pinned. Equivalently one conditions on all remaining variables outside each chosen reset region except for the included free tags, compares the unnormalized integrals, and then sums over the appropriate exterior assignments inside W. The finite radius selection event depends only on the fine coordinates. This proves (3) without requiring comparison of pointwise tag probabilities. Conditional union bounds give, for any interior set V whose reset neighborhoods lie in W and whose observed dependencies are all good,

    Pr_c(some cell in V fails its good ball | Z_{outside W})
             <= |V| p_beta .                                    (4)

The ball condition may be componentwise, by reducing b if needed to ensure that any coordinate outside its smaller ball implies w_i>=b^2. The exterior fine values and tags elsewhere are arbitrary.

## 3. One annular separator

Choose a fixed integer M larger than the reset radius, all convex factor and dependency enlargements in LEM8yr Section 4, and R. Fix a center o for the mark e and put r(i)=dist_max(i,o). Consider an annulus

    W = {i: |r(i)-r|<=w}

of half-width w, with w much larger than M. Assume every observed coarse face needed for the reset of its interior cells and convex comparison of its inner strip lies in the good-angle range. It suffices to require goodness on W enlarged by M. Define

    V = {i: |r(i)-r|<=w-M},
    U = {i: |r(i)-r|<=w-2M},

and take T={i: |r(i)-r|<=R+1}. Then T is a separator, T lies in U, and dist(T,outside U)>=w-2M-R-2 by the Lipschitz property of r(i). Increase M by any fixed amount needed for full factor supports and reset neighborhoods.

Given arbitrary augmented exterior outside W, (4) bounds the probability of any bad fine coordinate in V by |V|p_beta. Let G be the event all fine variables in V lie in their good balls. On G, disintegrate over all augmented variables outside U. The event G, for any such exterior assignment compatible with G, restricts the remaining fine variables just to their product log balls. Every factor reading an interior variable has its full support in V, or reads a fixed exterior variable there. In particular both endpoint frame patches of every included predictor use good fine coordinates. Every affected frame and predictor is on the deterministic smooth branch and its masses are uniform. All included tag-only dependence disappears. The conditional fine law on U is exactly the LEM8y convex conditional chart with good pins. Its tags in U are independent uniform masses and independent of the interior fine coordinates. Its pinned-good comparison law has the same free cell set and coordinate domain.

For clarity about this last factorization, an exterior frame tag read by an included predictor is fixed and irrelevant on the deterministic branch. An interior frame tag used by an exterior predictor changes no factor on that branch, because the full support of such a factor also lies in V. This is the support-margin condition of LEM8yr. Other factors, possibly with vanishing tag masses, are common to all interior assignments and cancel on compatible exteriors.

Use (3) of LEM8k for the convex comparison. It bounds the TV change of the complete marginal on T when a single good pin j is changed by min(1,C beta exp(-a_0 dist(j,T))), for a fixed a_0>0. This estimate allows arbitrary bounded tests supported anywhere in T and has no multiplicative |T|. Compare the whole T fine marginal for the good exterior assignment to the fixed comparison exterior with all relative logs zero. Only the finitely many pins in the R-enlargement of U's boundary affect the free law, and they are in V by the margin. Change them successively along segments inside their log balls. This bounds the TV distance by

    C beta |W| exp[-a_0 (w-2M-R-2)].

Adding independent uniform T tag coordinates does not change TV. The fixed comparison is a probability measure on the complete augmented T state space, with its fine coordinates in the good balls. It depends on c,W,T but not the actual exterior. Integrate over the actual good exterior assignments inside W relative to G together with the bad event (4). Thus for all admissible exterior assignments outside W the T marginal is within TV

    epsilon(W) = |W| p_beta
                    + C beta |W| exp[-a_0 (w-2M-R-2)]             (5)

of that fixed probability. Its uniform diameter is at most min(1,2 epsilon(W)). No assumption on the pins across the outer boundary of W was needed. In total variation the charge of the bad event is its actual conditional probability, not a ratio to the probability of a chosen fine pattern.

## 4. Radial separator chain

Choose annuli W_1,...,W_m centered at increasing radii r_1<...<r_m, with consecutive centers separated by at least 4(w+M+R+R_s+1). Their required observed good-face neighborhoods are disjoint. Each contains the central separator T_j just constructed. T_1 separates the e-score support from each other separator; T_m separates that support from the f-score support. Assume the f-score is entirely outside W_m. The augmented posterior is a finite-range product specification, so conditional on each separator Z_{T_j}, all variables strictly inside it and strictly outside it are independent. Therefore the marginal sequence of separators is an inhomogeneous Markov chain in descending radius, and the conditional distribution of the e-score is attached at its innermost end.

For any good observed annulus W_j, the conditional distribution of its separator given all exterior of W_j has diameter at most min(1,2 epsilon(W_j)) by (5). Every conditional distribution of that separator given outer separators or outer variables outside W_j is a mixture of these conditional distributions. Hence the diameter for the descending radial transition, in particular given the next outer separator, has the same bound. For the outermost step one can condition directly on the full exterior of W_m, including the distant score. On a bad observed annulus every such diameter is bounded by one. Write q_j=min(1,2 epsilon(W_j)) for a good annulus and q_j=1 otherwise.

If X denotes the inner e-score, the oscillation of E[X|Z_{T_1}] is at most osc(X). A transition with TV diameter q contracts the oscillation of any bounded function by q. Applying this iteratively to the Markov conditional expectations, ending with E[X|Z_{outside W_m}], gives oscillation at most osc(X) product_j q_j. To see that the outermost mixture is the last transition, condition on T_m and outside W_m. The inner score expectation depends only on T_m by separation. Averaging this function over T_m conditional on outside W_m therefore gives the claimed last step. The f-score Y is measurable outside W_m, so

    |Cov_c(X,Y)| <= osc(X) osc(Y) product_j q_j.                 (6)

These steps hold for each fixed observed c. There is no conditional independence assumption on the good/bad classifications of the annuli. Exact conditional independence is used only at the complete fine-and-tag separators.

## 5. Averaging bad annuli and choice of scales

By LEM8yr (7), every deterministic set F of observed coarse faces has joint bad-curvature probability at most exp(-a_1 beta |F|) for a fixed a_1>0. A bad observed annulus has at least one bad face in its prescribed enlargement. Let H=exp(h beta) rounded down, with

    4h < (1/2) min(a,a_1).

For all centers r<=H and w<=H, the volume and the number of coarse faces in an annulus enlargement are at most C(1+H)^4, uniformly on periodic tori by counting wrapped sites of a given distance. Choose w=ceil(K beta), with K large enough that a_0 K>4h+min(a,a_1). At large beta, (5) then gives a common upper bound epsilon<=exp(-a_2 beta) for some a_2>0. The fixed constants and the polynomial beta factor are absorbed into this rate. For k distinct bad annuli, select one bad observed face from each enlargement; these faces are distinct by the spacing. A union bound using the joint tail over at most [C(1+H)^4]^k choices bounds their joint badness by exp(-a_3 beta k), with a_3>0.

For each j let I_j be the indicator of bad observed annulus. Increase beta so 2 epsilon<1. Then (6) and the joint badness estimate imply

    E_nu product_j q_j
      <= E_nu product_j [2epsilon+(1-2epsilon)I_j]
      <= [2epsilon + exp(-a_3 beta)]^m
      <= exp(-a_4 beta m),                                      (7)

for some a_4>0. This is the expansion by subsets, using only deterministic-set joint tails. In particular there is no use of independence of observed shells.

Take annuli between the two supports, with outer radius bounded by min(d(e,f)-R_s-2,H), and satisfy the above spacing and fitting margins. With fixed D sufficiently large, when d(e,f)>=D beta and beta is large, the number m is at least c_5 min(d(e,f),H)/beta. This follows by a regularly spaced list of radii of spacing C_5 beta and omission of the at most fixed number of endpoints needed for the inner and outer supports. A periodic ball defined by distance to o suffices: local interactions crossing from a radius below the separator to one above it must read the separating strip. The construction only needs a nonempty far exterior containing the second mark. If the torus has different shorter side lengths, counting cells and faces by C(1+r)^4 still overestimates their numbers; the assumed fixed-size local geometry must fit. Restrict to equal sides if needed by the specific kernel's fitting hypothesis.

Use (6) with the marked noise scores in Section 1, then (7) and the lower bound on m. This proves (1). For (2), sum over shells of radius d≤H, each with at most C(1+d)^3 bond marks in four dimensions. The exponential sum for d>=D beta is bounded by C(1+beta)^3 exp(-c D beta) times rho squared. Beyond H use the volume upper bound, giving C rho squared exp(B beta-cH). This is superexponentially small in beta. Adjust constants to obtain (2).

## 6. Review targets and limitations

Check in particular that the augmented exterior pins in (3) leave all affected reset tags free, and that the good-shell factor cancellation in Section 3 has enough margin to cover predicates, complete frame patches and tags of all affected predictors. Verify that the convex covariance estimate applies to the entire separator marginal and that the convex boundary pins are changed inside the good product domains. The exact finite-range posterior factorization must be made in the augmented gauge-fixed variables. A Markov assertion for fine variables alone after unrestricted tag integration would require additional justification.

The annuli use fixed-width interaction supports, a width of order beta for the good buffer, and a maximum radius exp(h beta) dictated by the two exponential defect rates. A pointwise bad-observation exterior can still have large interactions. The averaging in (7) uses the ordinary Wilson first-step joint observed tail. The resulting integrated physical-window summability controls distant marked noise-score covariance, rather than all-function conditional maximal correlation, and it does not transfer automatically to an induced-law tower. Handling the local part of the coarse Hessian and any growing RG parameters is a separate requirement.
