# YM-LEM8yr4 — Conditional mixing of the reconstructed native defect posterior

## Proposed theorem

Assume LEM8yr3 (at 0e6f049d7) and the massive convex comparison of LEM8k Section 1 for the good chart provided by LEM8y. Work on a fitting torus with every observed coarse plaquette in the required fixed good-angle range. All blocking parameters, tag-kernel parameters and chart constants are fixed. For sufficiently large beta choose a block side

    ell = ceil[C_0 (1+log(1+beta))^6],

and require the torus to fit these cubes. For bounded real functions X,Y of the actual augmented fine-and-tag posterior on cell supports I,J, respectively, the following conditional covariance estimate is proposed:

    |Cov_c(X,Y)|
      <= C (1+log(1+beta))^C (|I|+|J|)
             exp[-c dist(I,J)/ell] osc(X) osc(Y).                (1)

Constants are independent of the torus and of the fixed good observed field. The minimum with the trivial covariance bound may be taken. The result includes fallback-frame or predictor observables, since the actual polymer interiors are reconstructed. The proof uses bounded-function total variation estimates and does not give a relative estimate with the actual posterior variances. It is conditional on *globally good* observed curvature. A claim for arbitrary observed fields or partially observed physical collars requires further work.

## 1. Weak bounded perturbations of the convex reference

In the exact representation of LEM8yr3 the good reference marginal mu_tilde has density relative to the convex good mu_0 proportional to exp(sum_A phi_A). Its potential norm satisfies, for a fixed eta_0>0,

    delta_beta = sup_i sum_{A: i in A}
                      |A| exp(eta_0 diam A) ||phi_A||_infty
                <= C exp(-a beta).                             (2)

The reference variables include uniform independent finite tags in mu_0. They can be grouped with the continuous good coordinate cells. No derivatives of phi_A are assumed.

For a translated cube B of side ell, possibly truncated by any fixed set of wholly frozen cells, let K_B and K_B^0 be its conditional resampling kernels in mu_tilde and mu_0. At the same exterior, their density ratio is obtained by tilting with only those potentials reading at least one free variable of B. Their summed absolute bound is at most |B| delta_beta. Normalizing the exponential tilt shows

    TV(K_B,K_B^0) <= C |B| delta_beta

when |B| delta_beta<=1, which holds for the chosen ell at large beta. This estimate is uniform in the good frozen assignments.

If one augmented exterior cell j changes, first consider j within the fixed interaction radius R of B (including a prescribed frozen j inside B). For the convex baseline, LEM8k (3) gives a TV bound for the complete marginal farther than r from j, at most C beta exp(-a_0 r). Maximally couple that marginal and then couple the remaining variables in any fashion. The mean number of mismatched cells is at most

    C(1+r)^4 + C |B| beta exp(-a_0 r).

The independent tags of the baseline may be included without cost. Choose r=O(1+log(beta ell)) to obtain K_0=C[1+log(beta ell)]^4. Couple each perturbed conditional to its respective baseline and join the three couplings by conditional disintegration. Charging |B| for a coupling failure gives the expected Hamming response bound

    C(B,j) <= K_0 + C |B|^2 delta_beta.                         (3)

For dist(j,B)>R, the convex conditional kernels are identical. Only added potentials containing j and meeting the free part of B change. The absolute difference of these energies is at most 2 delta_beta exp(-eta_0 dist(j,B)), by (2), and comparison of their normalized tilts thus gives directly

    C(B,j) <= C |B| delta_beta exp(-eta_0 dist(j,B)).            (4)

These responses hold under all common additional freezing on the good domain. The kernels have measurable densities against the same finite product reference measure. Marginal maximal couplings and their conditional completions can therefore be constructed measurably, and a finite telescoping of changed exterior cells gives the sum of their single-cell response costs.

## 2. Hereditary weighted coupling of the perturbed good law

Choose cell weights w_i>0 with ratios w_i/w_j<=exp(kappa dist(i,j)), with kappa=log(2)/(ell+2R+2) reduced if needed to eta_0/2. The weighted cost of a mismatch in B from a change at j is at most max_{i in B} (w_i/w_j) times its Hamming response, in units of w_j.

For a free cell j outside a resampled cube, the number of near cubes is at most (ell+2R)^4-ell^4. Their weighted response uses factor at most two and (3). For far cubes at distance s the weight ratio is at most exp(kappa(ell+s)), and their number is bounded by C(ell+s+1)^3, by counting translated cube bases at that distance (an infinite-lattice count overestimates on a fitting torus). Use (4) and the exponential distance sum. Therefore the weighted response column divided by ell^4 is bounded by

    C [ (1+log(beta ell))^4/ell + ell^7 delta_beta
                                    + ell^3 delta_beta ].

Choose C_0 large enough, then beta large enough, to make this at most 1/2. For a prescribed frozen discrepancy j also include cubes containing it, using (3) for the truncated free part. The normalized weighted injection at such a pin is at most K(beta)=C[1+log(beta ell)]^4 at large beta.

Compare any two conditional perturbed good laws with the same frozen set S and possibly different frozen assignments. Fix the positive weights. A coupling minimizing expected weighted Hamming cost exists on the finite compact product, since the mismatch cost is lower semicontinuous. Resampling the paired free variables of a translated cube with the conditional couplings above preserves each marginal. Minimality of the original cost bounds the expected cost removed from that cube by the expected single-exterior-response sum. Sum over all translated cubes. Each free cell is removed ell^4 times, the free exterior contribution is bounded by half its removed weight, and the remaining injection is bounded by K(beta) ell^4 times the total weight of the discrepant pins. Thus there exists a coupling with

    E sum_{i free} w_i 1_{mismatch_i}
                       <= 2K(beta) sum_{j discrepant pins} w_j. (5)

This is the usual block response comparison, here with an exponentially weighted tail of bounded potentials rather than just finite range. The argument works even if the perturbation is only measurable. Conditional laws exist for every assignment via the positive density against the good reference conditional measure.

In particular, for two bounded functions of perturbed good variables on supports I_0,J_0, compare the law conditional on any assignment on I_0 to another such assignment, with weights w_i=exp[-kappa dist(i,J_0)]. By (5) the TV diameter of the J_0 marginal is at most 2K(beta)|I_0|exp[-kappa dist(I_0,J_0)]. This yields

    |Cov_mu_tilde(F,G)| <= C K(beta)|I_0| exp[-kappa dist(I_0,J_0)]
                                              osc(F) osc(G).    (6)

The same conclusion holds with further common freezing. There is no such assertion yet for actual bad fine-variable pins.

## 3. Uniform local approximation of the conditional polymer reconstruction

Use D_S for the footprint of polymer S in LEM8yr3, which contains its reconstruction neighborhood and retained exterior dependence. Compatibility is exactly disjointness of footprints. At a fixed good reference z the conditional compatible gas has activities a_S(z) bounded by alpha_S=exp(-a beta |S|). For simplicity enlarge alpha_S by a fixed constant if needed. For every fixed eta_1>0, the animal count from LEM8yr3 shows

    Q_beta = sup_i sum_{S: i in D_S}
                       |D_S| exp(eta_1 diam D_S) alpha_S
                   <= C exp(-a_1 beta).                       (7)

We can compare this gas at fixed z with a restricted gas obtained by setting chosen activities to zero. Write its finite species occupancy variables as bits. Conditional on all other occupancies, the occupancy probability for S is zero if some incompatible polymer is occupied, and a_S/(1+a_S) otherwise. Therefore under any paired exteriors a maximal single-bit coupling has discrepancy probability at most

    alpha_S [1_(activity S changed) +
               sum_{T incompatible S, T != S} 1_(T mismatch)].

For a target local cell set E, put

    v_S = sum_{i in D_S} exp[-eta_1 dist(i,E)].

Minimize the expected weighted occupancy mismatch over couplings of the two gas laws. Paired single-bit Gibbs resamplings preserve their respective marginals (also if some activities are zero). Sum the comparison of removed and added mismatch over the finitely many species. The total coefficient from a discrepant T is bounded by

    sum_{S incompatible T} v_S alpha_S <= Q_beta v_T.

Indeed every such S has some x in D_S intersect D_T. For that x, v_S<=|D_S| exp(eta_1 diam D_S) exp[-eta_1 dist(x,E)]. Sum over x in D_T to overcount all these S and apply (7). The resulting mismatch expectation satisfies

    E sum_S v_S 1_(S mismatch)
               <= (1-Q_beta)^(-1) sum_changed S v_S alpha_S.   (8)

In particular the probability of any discrepancy of a polymer whose footprint intersects E is bounded by the right side.

Let E=I union J, and let r=floor(dist(I,J)/4), with large separation for now. Keep only polymers with footprint wholly inside I^{+r} or wholly inside J^{+r}; set every other activity to zero. These two families cannot have incompatible footprints, so the restricted gas factorizes between the two neighborhoods given z. For each changed polymer S and each i in D_S, choose K=I or J realizing dist(i,E). Since D_S is not contained in K^{+r}, there is an x in D_S with dist(x,K)>r. The triangle inequality implies dist(i,E)+diam D_S>r. Consequently

    sum_changed S v_S alpha_S
       <= exp(-eta_1 r/2)
           sum_i exp[-eta_1 dist(i,E)/2]
                 sum_{S: i in D_S} exp(eta_1 diam D_S/2) alpha_S
       <= C |E| exp(-a_1 beta) exp(-eta_1 r/2).                (9)

The last cell-weight sum is at most C_eta |E| in dimension four, including on tori. The animal count controls the inner sum. Equations (8)–(9) give a small TV comparison of the actual reconstructed state on E: if no discrepant footprint intersects E, each common active polymer affecting E can be reconstructed identically because the reference z is the same and its retained exterior is unchanged. Cells of E outside all polymer neighborhoods retain their identical z values. Reconstruct irrelevant polymer interiors independently if desired. Thus the restricted reconstruction and actual reconstruction of E admit identical coupling except with the bound (9), times a fixed constant for large beta.

The restricted reconstruction of I reads only z in I^{+r}, and that of J reads only z in J^{+r}. They are independent conditionally on z, because their conditional polymer gases factorize and their reconstruction draws are independent. This argument includes arbitrary bounded observables of actual tags and of fine variables inside bad polymers. It does not replace their values by the reference value on the bad event.

## 4. Combine the two couplings

Let F_r(z),G_r(z) be the conditional expectations of X,Y in the restricted reconstructions from Section 3. They are measurable bounded local functions on I^{+r},J^{+r} respectively, with oscillations at most those of X,Y. Their product is the conditional expectation of the product in the restricted joint reconstruction. The comparison of the full and restricted reconstructions on E, first conditional on z then averaged under mu_tilde, bounds the difference of the actual covariance and Cov_mu_tilde(F_r,G_r) by

    C (|I|+|J|) exp(-a_1 beta) exp(-eta_1 r/2) osc(X) osc(Y).

For example subtract the infima of X,Y before applying the TV bound to their product and to their two marginal expectations. The good-reference covariance term satisfies (6), with |I^{+r}|<=C|I|(1+r)^4 and dist(I^{+r},J^{+r})>=dist(I,J)-2r. Therefore writing d=dist(I,J),

    |Cov_c(X,Y)|/(osc(X) osc(Y))
       <= C (|I|+|J|) [ exp(-a_1 beta-c_1 d)
                           + K(beta)(1+d)^4 exp(-kappa d/2) ].

For nearby d use the trivial bound, and for larger d absorb (1+d)^4 into C kappa^(-4) exp(kappa d/4). Since kappa is of order ell^-1 and K(beta),ell are powers of 1+log(1+beta), this proves (1).

The estimates are uniform for all globally good observed fields under the fixed angle cutoffs and all sufficiently fitting tori. They remove the distance-independent conditional failure floor on those fields. For the ordinary Wilson first-step observed law over huge tori the globally good event need not be typical; LEM8yr2 instead obtains an averaged far-row sum by annular separators and joint observed tails. Extending this polymer argument to a sparse set of bad observed holes or a thick partially observed collar would need a corresponding boundary-compatible exact defect representation and is not implied by the conditional good-field theorem.

## Independent review targets

- Verify the small bounded-interaction comparison for near and far single-cell discrepancies and the hereditary weighted column sum, including arbitrary frozen good reference cells.
- Verify that conditional compatible polymer gas updates may use the stated weighted minimum-cost coupling, and that the mismatch source for polymers crossing the two truncation neighborhoods has the exponential bound (9).
- Verify reconstruction coupling for common active polymers and the locality of restricted expectations; in particular their retained exterior variables must lie inside their footprints.
- Trace the hypotheses on globally good observed fields and adequate fitting cubes through LEM8yr3 and the convex comparison. No statement on arbitrary actual exterior fine-and-tag pins follows just from the good-reference coupling.
