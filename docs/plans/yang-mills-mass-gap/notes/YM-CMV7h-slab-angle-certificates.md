# YM-CMV7h — Complete slab-marginal angle certificates and bounded tensor validation task

## Scope

CMV7f reduces an overlapping physical-cell variance estimate to conditional angles of two exclusive shifted skeletons given their common pins. CMV7g supplies a Gaussian control and a sufficient mixed-Hessian criterion. This note gives a complete finite-label lower-certificate procedure for the angle condition, including rigorous comparison to continuous coordinates and an explicit weak defect for discarded labels. It is a prospective tensor/recoupling task. No computation or actual compact-gauge root certificate is claimed.

## 1. Exact centered finite-label criterion

At fixed common pins C=c let a,b denote the complete two exclusive skeleton vectors in a column or larger component. For a finite label partition of each vector, let P=(P_ij) be its joint probability matrix, p_i=sum_j P_ij and q_j=sum_i P_ij, retaining labels of positive marginal mass. Its centered conditional-expectation norm is the operator norm of

    D_p^-1/2 (P-p q^T) D_q^-1/2,                                (1)

where D_p and D_q are diagonal matrices of the masses. To see this, the covariance of any real label functions f,g is f^T(P-pq^T)g, its two weighted squared norms are f^T D_p f and g^T D_q g, and the centered matrix kills the constant directions after weighting. The norm of (1) on the full weighted coordinates therefore equals the maximal correlation on the centered subspaces.

For theta>=0 the following rational-matrix condition is equivalent to this norm being at most theta:

    M_theta = [[theta D_p, P-pq^T],
               [(P-pq^T)^T, theta D_q]]    is positive semidefinite. (2)

Congruence by the two inverse square-root diagonal matrices reduces this to the symmetric off-diagonal block matrix whose nontrivial extremal eigenvalues are theta plus or minus the singular values of (1). This certifies an upper bound on maximal correlation, hence a lower two-block variance constant 1-theta through CMV7f (3). A computed leading singular value of a truncated observable basis gives only a lower bound on maximal correlation.

In a finite-range trial with fixed C, integrate every free-gap coordinate as in CMV7f Section 3. The full joint label matrix of the two exclusive slab layers can be assembled from exact Dirichlet-transfer contractions, allowing one-slab weights, every pair kernel, and all boundary pins. On a path or cycle with many alternating slabs the explicit full label matrix can be large. If the marginal factors into independent columns, apply (2) to each column and tensorize the angle using CMV7f. If a smaller per-gap kernel ratio certificate is available, its neighbor-coupling criterion is a separate sufficient test and avoids assembling the full label matrix. For neither method may an uncontrolled low-rank contraction be treated as the exact law.

## 2. Continuous-label lift and comparison

Let the coordinate reference on the two exclusive vectors be a product lambda_A lambda_B, at fixed c, with measurable bins A_i,B_j of positive reference mass. Approximate the joint probability by the piecewise density

    Q_c(da,db)=sum_ij Q_ij(c) lambda_A(da|A_i) lambda_B(db|B_j).

For this specific law, the maximal correlation of the full continuous a,b coordinates is exactly the maximal correlation of their labels. Given the labels, the within-bin coordinates are independent with the indicated reference laws, and either centered within-bin residual has zero conditional expectation on the opposite vector. Thus the label conditional expectation is the sole nonconstant block that enters the correlation norm. Formula (2) with table Q(c) controls every square-integrable function of the vectors.

To use this for a general full-coordinate test f that can also depend on the eliminated coordinates z, extend the trial Q by retaining the actual conditional distribution of z given (c,a,b). Retain also the actual marginal of c. For the resulting full law, the variance inequality

    (1-theta) D_C^Q(f) <= D_A^Q(f)+D_B^Q(f)                      (3)

holds by CMV7f (3), where A denotes C union the a-vector and B denotes C union the b-vector. These conditional variances are for the full test f including z. Neither the exact conditional density of z nor its discretization is required for the angle implication. The construction simply uses its common conditional kernel in the comparison.

If the actual conditional pair density is multiplicatively bounded relative to Q_c, with m(c)<=dP_c/dQ_c<=M(c), and m(c)/M(c)>=r>0 uniformly in the admissible common pins, then the full conditional coordinate law given c has the same density ratio. For any conditioning sigma-field G including c, conditional variance energy is an infimum of integrated squared prediction errors. At each c its actual energy is at least m(c) times the comparison energy and at most M(c) times that energy. Thus (3) gives

    r(1-theta) D_C^P(f) <= D_A^P(f)+D_B^P(f).                   (4)

Integrate over the original common pins. This preserves the all-L2 assertion. It includes normalization of every bin and all admissible C. In particular, a pointwise bound on the full conditional log density oscillation within bins supplies a comparison to the table law with original bin probabilities by taking the corresponding bin averages. If the relevant masks are discontinuous, a TV approximation can instead yield the following weaker implication.

Let d=E_c TV(P_c,Q_c), using event-TV. Because Q retains the identical conditional law of eliminated z, its full joint TV to P, retaining c, equals d. For bounded f of range O, each conditional variance energy changes by at most d O^2: clip prediction functions to the range of f in the infimum, so squared prediction error is in [0,O^2], and apply TV. Consequently

    (1-theta) D_C^P(f) <= D_A^P(f)+D_B^P(f)
                               +(3-theta)d O^2.                (5)

A further actual-to-trial finite-window TV comparison can be added to d. This form only requires a uniform angle for Q, an averaged TV error, and the stated retained conditioning data. If there is an exceptional subset of c where no angle is certified, one can apply (5) on the good set and pay its actual complementary probability times a bounded range defect there. The conditional pin distribution cannot be replaced by an arbitrary convenient distribution.

One practical reduction of label size is to discard a row/column subset event E^c jointly having conditional mass at most d_c, keep both labels in E (a product of retained row and column sets), and normalize on E. Its conditional joint TV from the original table equals d_c exactly. Formula (5) applies with E_c d_c and any continuous-lift approximation error. It does not give a uniform unrestricted L2 angle after such pruning. Tiny label probabilities can therefore be treated via either rigorous normalized matrix bounds or an explicitly charged weak range defect, provided the root criterion permits that defect.

## 3. Validating a matrix certificate rather than a candidate spectrum

For exact rational finite-state weights, compute the normalized table, positive marginals, and centered blocks exactly. A verified rational LDL decomposition of (2), with nonnegative pivots and legitimate treatment of zero pivots, suffices. Strict positive slack in theta is preferable for interval data. For pair-kernel contractions given by enclosures, propagate all raw weight intervals through positive normalization to enclosures of each P_ij, p_i, q_j, and hence every entry of M_theta. Let M_0 be a symmetric rational midpoint or selected rational approximation. If each entry of M_theta-M_0 has absolute value at most e_kl, the spectral operator norm of the difference is at most max_k sum_l e_kl by symmetry. Certifying

    M_0 - (max_k sum_l e_kl) I >= 0

is sufficient. One may do this after positive diagonal scaling by approximate marginal masses to reduce avoidable precision loss, propagating the interval errors in the scaled matrix and using its congruence to M_theta. The interval estimates must account for all omitted spin/representation contributions, boundary pin ranges, normalization and every required arithmetic error. Lanczos or a singular-value estimate can guide the target theta but is not a standalone proof. The discrete-label residual and the full actual density comparison of Section 2 remain necessary.

When the target is a uniform angle after common pins, an interval cover or a valid analytic bound must cover all required pins (or one must state and pay an allowed averaged bad-pin defect). Averaging centered tables over those pins first discards the conditional angle problem. A finite set of selected pin configurations without such coverage is insufficient.

## 4. Weekend task specification

A bounded CPU or CUDA validation can be carried out before attempting the actual root patch. Register its full fixture geometry, pin convention, label partitions, prediction and independent reduction before runs. Suggested exact controls are:

- Two-state joint table P=1/4 [[1+r,1-r],[1-r,1+r]] at rational r=0,1/4,1/2,3/4. The exact angle is r; (2) passes for theta>=r and fails for 0<=theta<r. The more general 2x2 table angle is |P_00 P_11-P_01 P_10|/sqrt(p_0 p_1 q_0 q_1). Use some strongly unbalanced rational masses to demonstrate why normalization and pivot precision matter.
- Two independent such columns with distinct r_1,r_2. Their product has nonconstant singular values r_1,r_2,r_1 r_2, so the angle is max(r_1,r_2), not their sum or product. Check the exact construction from the raw product weights.
- Construct an alternating path of finite-state slab labels using rational positive pair kernels and one-slab weights, with fixed transverse and endpoint pin indices. Reconstruct its full a-layer versus b-layer table via two independent contractions (a direct tuple sum and gap-matrix contractions). Verify exact entry equality and the PSD certificate (2), including θ values on opposite sides of the exact angle.
- Introduce small disjoint bin quadrature errors or tiny labels with deliberately known omitted weight. Certify the full-state coarse inequality (5), paying actual discarded joint mass once. Compare a true full-state test with dependence on within-bin or eliminated coordinates to the predicted lower two-block variance constant; the within-bin residual is not silently ignored.
- For a centered scalar Gaussian Dirichlet fixture with complete retained slab vectors, use CMV7g (1) to obtain the exact covariance and reference angle. A finite-bin label angle is bounded above by this complete angle by restriction to label functions. Under refining exhausting bin partitions the label angles approach the Gaussian angle, because the maximizing linear functions can be approximated in L2 by their bin predictions. This is a diagnostic on bin refinement and normalization. It does not by itself supply the continuous-lift TV or multiplicative density comparison of Section 2.

GPU contractions are appropriate for repeated pair tables and fixed-pin problems of this type, with an independent CPU reader for selected full tables or a validated reconstruction. After these controls, the physically relevant task is a complete contracted conditional slab law in a legal actual-law trial at a physical opening, not a periodic finite-box vacuum gap. This would need the actual exterior mixture coverage, rigorous finite-label comparison and a validated angle or weak defect small enough for the root threshold. The last-skeleton infrared persistence condition in CMV7c and CMV7g remains separate. No hardware is claimed and no results are registered by this design.
