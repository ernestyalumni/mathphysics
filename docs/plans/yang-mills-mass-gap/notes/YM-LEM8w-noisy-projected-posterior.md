# YM-LEM8w — Compact posterior control for a noisy projected average

## Proposed result

Consider an ordinary one-step Wilson law with the factor-two projected map of Hexagon v7, followed by independent normalized SU(2) noise on the projected coarse links. Let the noise precision be between two fixed positive multiples of the fine Wilson coefficient. The full posterior, given the noisy coarse output, has a global energy coercivity estimate and a uniformly convex product chart around a reference with sufficiently small observed coarse plaquette angles. The conditional exponential reset tail of LEM8u extends to every free posterior coordinate, including the latent projected links. In an observed good patch this yields pointwise mesoscopic bounds on off-diagonal derivatives of the exact coarse log density, through its posterior score covariance.

This is a controlled stochastic variant of the exact projected chart. The actual November kernel has its own weighted connectors, site and bond tags, and arbitrary scale factors. It requires a separate geometric and posterior analysis. The small-curvature restriction and the uncomputed fine-chart pattern correlations also leave a uniform coarse mixing estimate open. Paper candidate pending independent review.

## 1. Exact posterior disintegration

Write beta=beta_W and use quaternion angle distance d on SU(2), with the Wilson action S=sum_p(1-cos theta_p). Let V=Vhat(U) be the projected coarse link field of Definition 438, and let c be the observed noisy output. Conditional on U, choose each observed coarse link independently with probability-Haar density

    q_rho(c_e|V_e)=Z_rho^(-1) exp[-rho(1-tau(c_e V_e^-1))],

where tau=ReTr/2 and Z_rho is independent of the center by Haar invariance. Assume throughout

    0<r_- <= rho/beta <= r_+<infty.

The block tree gauges that are identity at coarse roots preserve V exactly, so the same tree-gauge disintegration applies after weighting by this noise. By source Proposition 444, the full posterior of V and the 45 private group coordinates per cell, given c, has product-Haar density proportional to

    exp[-beta S(Gamma(V,z))
        -rho sum_e (1-tau(c_e V_e^-1))] prod_k J_k(V,z)^(-1).      (1)

Here the analytic inverse Gamma and its positive local Jacobian are the ones in LEM8j/u. The posterior is positive for every assignment, including exterior pins, and is globally well-defined for every c. Use independent relative group coordinates: the 17 inside active links u, each nonroot crossing ell V_e^-1 in its pair, and each latent coarse link V_e c_e^-1. This is a triangular group-Haar change of variables, preserving product Haar. In particular V remains a free coordinate rather than a prescribed value after this change.

The reference at fixed c takes all these relative variables to I: inside links identity, all crossings of a pair equal c_e, and V=c. The reference fine plaquettes of types zero and one have identity holonomy for arbitrary c, whereas each type-two plaquette is its associated observed coarse plaquette.

## 2. Global coercivity and local reset

Let w_i be the sum of squared angle distances of the 49 relative group coordinates based in cell i (17 inside, 28 nonroot, four latent projected links). Define

    S_soft = S(Gamma(V,z)) + (rho/beta) sum_e (1-tau(c_e V_e^-1)).

The first 45 terms of w_i satisfy the global local bound (1) of LEM8u with latent coarse field V; its constants did not depend on that field. The remaining four satisfy directly d(V_e,c_e)^2 <= (pi^2/2)(1-tau(c_e V_e^-1)). Therefore there is a fixed range and C such that every w_i is controlled by C times the local terms of S_soft whose complete relative-coordinate supports lie in that range. The constants are uniform in c and beta and depend on r_- only through a fixed lower bound on the noise coefficient. All these terms are nonnegative. Their incidence is bounded, and w_i<=49 pi^2.

For resetting the relative variables of a finite block B, all affected plaquette terms obey the same bound as LEM8u (2), using reference observed c and the local Lipschitz constants of Gamma. The new noise terms obey that bound as well, since their angle at the reference is zero and their coefficient is at most r_+. Their chart support is exactly one latent link. The product of Jacobian factors has exactly the same finite-range uniform upper/lower ratio when changing B. Thus every ingredient of the proof of LEM8u (3)--(6) holds for S_soft with fixed adjusted constants, dimension 49 per cell, and the same growth argument (the volume bound uses 49 pi^2).

For each fixed b>0 there are consequently positive R_*, delta, e_*, A_b, independent of beta and volume, such that if the observed coarse plaquettes in the R_* neighborhood of i have angles <=delta, then for every free region W containing that neighborhood and arbitrary fixed exterior relative coordinates,

    P_c(w_i>=b^2 | outside W) <= min(1,A_b exp(-beta e_*)).       (2)

The conditional probability is in the actual posterior (1). The proof integrates over a product probability-Haar replacement ball inside the selected reset block. It does not restrict exterior coarse latent links to a good chart. As in LEM8u, selected disjoint reset neighborhoods give exponential connected-cell cluster estimates for eligible bad cells in (2), conditional on c.

## 3. Uniformly convex posterior product chart

Take logarithms of the 49 relative group coordinates in balls of common radius r<pi/4. At a reference with V=c and inside/nonroot deviations zero, the type-zero and type-one part has zero gradient. More generally it vanishes for every latent V whenever the first 45 relative coordinates are zero. Since it is a sum of nonnegative smooth plaquette terms, its whole gradient vanishes identically on that reference submanifold. Differentiating this identity in a latent V direction shows that its Hessian has zero mixed block with the first 45 coordinates and zero latent-latent block there.

Its first 45 coordinates have the same uniform strictly positive Hessian bound d_* at reference as LEM8j (2), for every latent V. In the relative coordinates the observation action is exactly rho sum_e (1-cos |A_e|) for the four latent logarithms A per cell. At reference its Hessian is rho I in those variables and has no cross block with the other variables. Thus the two parts of the normalized energy S_soft have at reference a joint lower Hessian bound min(d_*,r_-) I.

If the observed coarse plaquette at a type-two term has angle <=delta, its reference logarithmic plaquette action has bounded nonnegative quadratic Hessian plus a possibly negative chain-rule correction of size C delta on its fixed variable support, exactly as in LEM8j Section 3 but including latent variables. Every local derivative through third order of the fine action and of the noise terms is uniformly bounded in the product chart (for the latter use rho/beta<=r_+). Bounded incidence permits reducing the reference lower bound by at most C'(r+delta) in the whole chart. Choose r and delta positive to keep half of min(d_*,r_-). For both the chart Haar factors and the exact inverse Jacobian, the negative log density has bounded second derivatives with fixed range as in LEM8j. For sufficiently large beta these perturbations therefore give

    lambda beta I <= Hess U_c <= Lambda beta I,
    spatial Hessian first moment <= C beta,                     (3)

where U_c is the negative log posterior density relative to Lebesgue product coordinates. This holds on the product of balls at every observed good coarse field, and on any local chart window whose affected type-two reference plaquettes are all good and whose fixed neighboring relative coordinates lie in the balls. It holds as well after freezing any subset of the chart coordinates in their balls. The bounded derivatives follow from the compact local inverse, and the constants have no factor depending on the number of cells. The auxiliary law obtained by deleting type-two plaquette terms with bad observed c has the same derivation if an arbitrary observed c is given.

In particular the positive latent observation penalty removes the flat directions of the type-zero/type-one energy on the reference submanifold. This is a statement on the posterior, whose variables include the latent coarse configurations. It is separate from the induced output measure of c.

## 4. Buffered posterior score covariance

The conditional reset tail (2) and convex comparison (3) give a local derivative estimate of the *output* density. Let e and f be distinct observed links with cell-base distance D. Fix a radius r_b much larger than the fixed interaction range around e, with r_b<D/3, and assume all observed coarse plaquettes in its enlargement by R_* and the interaction range satisfy the smallness condition of both Sections 2--3 (use the smaller delta). The posterior good event on this enlarged window is that all relative chart coordinates of those cells lie in their small log balls. By (2) with b the log-ball radius, its posterior failure probability is at most C(1+r_b)^4 p_beta, where p_beta=min(1,A_b exp(-beta e_*)).

Take W to be a radius r_b window around e with finite-range exterior shell. For a bounded real function a of the variables of link e, compare its conditional expectation given the exterior of W to that in a fixed reference-exterior good-window law, restricted to all relative variables in W lying in their good product balls. If the exterior shell is good, the actual conditional law restricted to that product equals the convex comparison law with the actual shell values. The total variation change in the e marginal between this and the reference-exterior chart law is at most C beta (1+r_b)^4 exp(-a_0 r_b). Indeed change the shell cells one by one along straight segments inside their logarithm balls. The derivative of the expectation of a bounded local test is its covariance against the corresponding action derivative, supported near the changed shell cell and of magnitude at most C beta. The weighted vector-form covariance decay of LEM8k (2) applies uniformly to the convex window including its product Neumann conditions and these pinned good values. Integration along the finite-length segment gives the stated bound (taking a coarse overcount for the number of shell cells).

If the exterior shell is bad, or if the conditional draw inside W leaves its product balls, bound the change of expectation by osc(a). Average over the full posterior. The expected conditional failure charge is at most the actual enlarged-window failure probability above, by the tower property of conditional expectation. In particular, with A_0 the reference-exterior chart expectation,

    E_c |E_c[a|outside W]-A_0|
      <= C osc(a) (1+r_b)^4 [p_beta + beta exp(-a_0 r_b)].        (4)

This argument does not estimate a conditional-to-unconditional density ratio for the probability of the good window. It uses its actual failure probability and the conditional convex law on each good exterior shell.

Any bounded function b of the distant link f is exterior measurable. Center b at its posterior mean and use (4) to obtain

    |Cov_c(a,b)| <= C osc(a) osc(b) (1+r_b)^4
                                 [p_beta+beta exp(-a_0 r_b)].    (5)

Constants may absorb the fixed support of either link's cell. This is pointwise at every observed field c with the specified local goodness around e and permits arbitrary c farther away.

Let nu(c) be the exact noisy projected output density from integrating (1). Differentiate its logarithm along independent unit-speed observed link geodesics. In the original latent coordinates V,z, which are held fixed for this differentiation, the only dependence on c in the integrand is the product of noise factors. The score of link e is the derivative of log q_rho(c_e|V_e), a bounded function of that latent link of size <=rho in quaternion angle units. Thus for e!=f

    partial_e partial_f log nu(c)
        = Cov_c(score_e,score_f).                               (6)

There is no direct mixed derivative of the likelihood because the observed coordinates enter in separate factors. The positive compact finite integral justifies differentiating; the relative-coordinate chart employed for (2)--(5) is used only after evaluating these fixed-latent-coordinate score components. Combining (5)--(6) gives

    |partial_e partial_f log nu(c)|
        <= C rho^2 (1+r_b)^4 [p_beta+beta exp(-a_0 r_b)].         (7)

For separations exceeding a constant multiple of beta, a choice r_b proportional to beta gives an exponential in beta times a polynomial, if the observed good patch contains that window. Smaller mesoscopic choices yield the explicit displayed bound. At fixed beta the additive p_beta term prevents summation over arbitrarily remote links by this estimate alone. Therefore (7) does not establish the uniform exponential cube-influence input (5) of R552an.

## 5. Scope and review

The noise precision must stay a positive fixed fraction of beta for the joint Hessian bound; if that ratio vanishes, the lower bound on latent modes in Section 3 changes accordingly. The observation kernel here is a specific noisy projected average with deterministic Vhat and independent central noise. The source November kernel in RG/Block.lean lines 27--68 instead uses a weighted collection of paths and random frame and bond tags with U-dependent likelihood. Applying a similar argument there requires a new global coercivity or local reset estimate for that joint posterior and a treatment of its tags. In addition, a full effective interaction locality and weak block estimate require suppressing the effect of random failure clusters and rare observed high-curvature patches on unbounded-distance correlations.

Review the triangular Haar changes and derivative choices in (1),(6), the latent/inside Hessian blocks at reference, the uniform local reset upper/lower comparisons, and the conditioning and shell integration in (4) without assuming positivity of a truncated polymer expansion. This paper control supplies a stochastic analogue of LEM8u and a local score bound. The physical continuum gap remains open.
