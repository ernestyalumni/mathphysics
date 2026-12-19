# YM-CMV7d — Finite-cell discretization certificate for the physical patch seed

## Purpose

R552bg–bh demand a quantitative local weak block inequality on a fixed physical patch, with defects averaged over the actual exterior data. CMV7c distinguished this from the later qualitative persistence condition. This note gives an exact finite-state comparison that can be used as a certificate design for that **quantitative** patch input. In particular it handles the orthogonal complement of a finite-dimensional observable basis, which ordinary Ritz or Lanczos upper estimates do not handle.

It is an abstract paper deduction, with a concrete local density comparison available for an actual selected native output (Section 3). No numerical certificate has been produced, and direct discretization at the physical weak-coupling mesh is far beyond the available resources. Tensor representations would have to supply validated density and matrix estimates below. This does not address the physical large-box persistence premise.

## 1. Piecewise constant full-density approximation

Let a finite patch consist of m physical cells. Cell i has continuous/discrete state space X_i with probability reference lambda_i (for example product probability Haar on its group links), and lambda=product_i lambda_i. Let p be its actual positive probability density at a fixed regulator and fixed specified exterior data. The block heatbath update resamples the entire cell i given all other cells. Set

    E_p(f) = sum_{i=1}^m E_p Var_p(f | X_{-i}).

Assume a finite measurable partition of each X_i into positive-measure bins X_{i,l}. Denote the label vector by L. Given a positive probability w_l per product-bin label, define a continuous measure q with density constant on every product bin:

    q(x)=w_l / product_i lambda_i(X_{i,l_i})   when L(x)=l.

Conditional on labels under q, the cell states are independent with their respective restricted reference laws. The label law is exactly w. Let g_lab be a certified variance constant for the ordinary discrete cell heatbath of w:

    g_lab Var_w(G) <= sum_i E_w Var_w(G | L_{-i})

for every real function of all labels. Then

    min(g_lab,1) Var_q(f) <= E_q(f)                             (1)

for every real square-integrable function on the *whole* continuous patch, not only functions constant on bins.

To prove this decompose f=G(L)+k, with G=E_q[f|L] and E_q[k|L]=0. In the q Hilbert space the cell-conditional projections P_i preserve the label subspace: on G they are precisely the discrete conditional expectations. They are self-adjoint, so the orthogonal residual subspace is invariant as well. Thus each cell energy and the variance have an orthogonal splitting into the label and residual terms. On labels the given g_lab bound applies.

For the residual, condition on the whole L. Inside each product bin q is a product probability. Product variance tensorization gives

    E_q Var_q(k|L)
         <= sum_i E_q Var_q(k | L, X_{-i})
         <= sum_i E_q Var_q(k | X_{-i}) = E_q(k).

The left side is Var_q(k), since the residual mean is zero at every label. The second inequality is averaged conditional variance monotonicity. This proves (1). It includes arbitrary variation within each bin. No estimate of an approximation basis tail is assumed. If one works only on gauge-invariant f, a full-space bound (1) is stronger and valid for that class regardless of whether the chosen bins or q are themselves exactly gauge equivariant.

For comparison with the target p, suppose

    m_0 q <= p <= M_0 q,    0<m_0<=M_0<infinity.

Variance is the infimum of mean square errors over constants and each conditional variance is the infimum over predictors measurable in X_{-i}. Applying these two inequalities to every predictor gives Var_p(f)<=M_0 Var_q(f) and E_p(f)>=m_0 E_q(f). Therefore

    (m_0/M_0) min(g_lab,1) Var_p(f) <= E_p(f).                   (2)

In particular a uniform normalized density comparison e^-epsilon <= p/q <= e^epsilon gives the factor e^-2epsilon. If only an unnormalized comparison is obtained, a common normalization changes m_0 and M_0 by the same factor and their ratio is unchanged.

A directly useful weak version does not require pointwise comparison. For bounded f and O=osc(f), the integrated variance functional under a probability P, conditional on any specified coordinates, is the infimum of the mean squared losses among predictors clipped to the global range of f. Each loss is nonnegative and at most O^2. Thus changing the entire patch law in TV by delta changes each such conditional variance, and the full variance, by at most delta O^2. From (1),

    min(g_lab,1) Var_p(f)
        <= E_p(f) + [m+min(g_lab,1)] delta O^2                 (3)

if TV(p,q)<=delta. This form can tolerate discontinuous clip/gate/flag terms if their integrated density comparison is rigorously controlled. It is not permissible to infer delta from closeness of a few observables.

## 2. Exact discrete lower certificate

Write w_l>0 for possibly unnormalized discrete label weights and Z=sum_l w_l. Let D=diag(w_l) and w the column vector of the weights. For a fixed exterior label l_-i let W_{l_-i}=sum_{l_i} w_l and let w^{(l_-i)} be the vector supported on this fiber containing its weights there. The symmetric heatbath Dirichlet matrix is

    L = sum_i [ D - sum_{l_-i}
                    w^{(l_-i)} (w^{(l_-i)})^T / W_{l_-i} ].

For a vector of real label test values v, its discrete energy is v^T L v/Z, and its variance is

    v^T [D - w w^T/Z] v/Z.

Thus a finite-size label gap certificate is exactly the positive-semidefinite inequality

    L - g_lab (D-w w^T/Z) >= 0.                                (4)

The constant vector is in its nullspace, so one can test the inequality on a section obtained by fixing one test coordinate to zero. If weights are rational, exact rational LDL decomposition on that section is one available lower-certificate procedure; sufficiently rigorous interval bounds or other certified PSD decompositions are possible. With positive weights on the full product label set the cell heatbath graph is connected. This calculation uses the whole discrete generator, not a transfer spectrum in one sector.

Approximate Lanczos or Ritz computations generally give upper estimates of the smallest positive quotient, because minimization over a subspace enlarges that infimum. They can find falsifying tests. A **lower** certificate for (4) needs a verified PSD or an eigenvalue lower bound with control of every omitted direction. If label weights themselves are bounded by intervals, one may first certify a rational approximate law and use (2) or (3) for its comparison to the desired continuous law. The continuous residual complement is then covered exactly by (1), although the discrete matrix can still be very large.

## 3. Local density approximation in an actual selected output

There is a simple theoretical way to approximate a fixed actual output conditional law in this manner, independent of signed-gas logarithmic regularity. By the positive native last-step noise mixture (LEM8zb (8), R552ay (1)), the density of any finite output patch, conditional on a specified exterior observation subset, has log oscillation bounded by

    |log p(x)-log p(x')| <= rho sum_{changed links e} d(x_e,x'_e),

pointwise at fixed exterior. Indeed apply the uniform ratio bound to each hidden-input noise product and integrate the common hidden field/tag law, also integrating unobserved output variables. The same conditional normalization is used for both fields. This uses the actual selected push with fixed positive penalty, not a trial approximation.

Partition each individual SU(2) link into measurable bins of quaternion-angle diameter <=h; combine them into a cell label per physical block. If the patch has M_link links, the total log-oscillation in each product bin is at most rho M_link h. Choose h<=epsilon/(rho M_link). If exact bin weights w_l=integral_{bin l} p are used, the piecewise constant density q is the bin average of p and its ratio to p lies between e^-epsilon and e^epsilon on every bin. Alternatively choose certified representative density values times product-bin Haar volumes for approximate weights; the same internal oscillation and the pointwise representative-value accuracy bound their relative error. Normalization of the resulting weights is a common factor and (2) applies.

This is a genuine finite-regulator certificate route for arbitrary fixed collar data. It does not make the weights computable cheaply: the actual induced output density involves the full earlier Wilson push, and even a geometric link net of spacing h requires on the order of h^-3 bins per SU(2) link. The products of labels inside one physical cell and across a physical patch are enormous as its number of sites grows like a^-4. The direct global matrix (4) is consequently impractical without additional structure. A rigorous tensor approximation would need to preserve full density ratios or total variation and certify the lower spectral bound of the resulting label operator, not just reproduce a few moments. For a finite-range reference trial with discontinuous masks the uniform oscillation argument may fail at bin boundaries; (3) remains an allowed alternative if the full integrated error is certified.

## 4. Averaged exterior pins and relation to the threshold

The R552bg local premise concerns the conditional laws q_y^I with exterior data sampled from the actual collar distribution. Its comparison to actual conditional patch laws allows use of a certificate for the latter, with the separate transferred TV cost. For each y in a verified subset of pins use a piecewise constant law and lower gap bound g_0 for the label matrix, with either a common multiplicative factor in (2) or TV error delta(y) in (3). Outside the verified pins set use the trivial variance bound O^2/4 as defect. Because (1)–(3) hold for arbitrary tests for each fixed y, they give the desired weak patch inequality with a measurable pin-dependent defect. Its mean is bounded by the averaged certified TV error times m+g_0, plus the actual probability of the unverified pins times a fixed range coefficient. For a fixed patch shape m is a count of physical cells, not individual fine links. The verified lower gap after multiplicative losses must exceed the desired physical threshold, and the mean defect must vanish in the prescribed regulator returns/opening limit. Bounds under trial pins alone need the actual pin distribution comparison.

The quantitative seed can therefore be attacked by the following concrete finite-package checks:

1. Specify the actual conditional patch marginal or a rigorously compared reference, including the exterior pin law and the interpolation/truncation errors. Fix the physical block update geometry and all required patch shapes.
2. Obtain bin weights or another full-state factorization with a validated density comparison. Product Haar within these bins is used only for the exact complement argument of (1).
3. Give a lower certificate for the relevant complete discrete heatbath energy, e.g. (4), and prove its constants and average pin defect across the cutoff/period/opening sequence. A fixed finite regulator with representative pins is a necessary numerical control but cannot certify those returns by itself.

A quotient below the target gap on a bounded test falsifies that asserted constant at the examined law if its variance is large relative to the proposed defect and numerical error. Quotients passing on a finite test subspace do not furnish a lower bound. A coarse approximation can rigorously challenge a candidate seed either by transferring such a falsifying test to the actual conditional law with the TV/range bound, or by producing the full lower certificate above.

Even success on this quantitative patch gate would supply only the finite-size energy decay step of R552bg–bh. The conditional difference persistence or terminal low-energy event condition of CMV7c on growing physical windows is a separate qualitative infrared premise. Nothing in this discretization converts finite patch positivity into that condition.
