# YM-R255r | What the marginal variational problem and the pointwise loss control

## Result

Opus and Kimi each read YM-R255 and YM-R259. The finite upper test in YM-R255 passes under its coefficient, geometry and time assumptions. The rare event in YM-R259 forces a large inverse coefficient even on an actual invariant derivative. This challenges a uniform pointwise comparison. It does not settle the integrated variational test. The versions through 26f14aa1 and 5aeec954 give the additional hypotheses and details discussed below.

## Labels

**conjectured**. Paper checks using YM-R238, YM-R241, YM-R245, YM-R250, YM-R253 and YM-R254 with their stated hypotheses. No numerical or formal validation. The weights in the two notes belong to exterior gradient forms.

## Evidence

### 1. Filtering and duality

In YM-R255 average the full-field function first. On that space cyclic translation commutes with \(B=(I+\xi\mathcal L)^{-1}\). The weighted \(B\) pairing is its constant-frequency contribution minus half the two first-frequency contributions by discrete orthogonality. The latter are nonnegative. For the residual, Laplace integration of the finite propagation bound in YM-R254 gives \(1/[2(1-b\xi)\sinh(d/\ell)]\). The direct contraction gives one since the operator \(I-B\) lies between zero and one. With \(b\xi\le1/2\), use 1 up to \(d/\ell=\log 3\) and the hyperbolic estimate thereafter. Then \(3e^{-d/\ell}\) works everywhere. The two directions, weight at most \(2\pi^2d^2/m^3\), and \(\sum d^2e^{-d/\ell}\le2e\ell^3\) give \(24e\pi^2(\ell/m)^3\). The last sum follows by integrating \(x^2e^{-x/\ell}\) on \([d,d+1]\). This handles a cut by a merely measurable slice set.

At each exterior the conditional score of block \(b\) has squared dual gradient norm \(H_b\) after centering. The mean exterior derivative pairs with the constant exterior vector \(v\). These representatives are orthogonal for disjoint coordinates. Cauchy with the stipulated energy fractions gives \(W_\eta^{-1}=I+(1-\eta)^{-1}\sum H_b\). In particular YM-R238 (5) has \(W^{-1}=I+4\sum C_bV_b\succeq W_{1/2}^{-1}\) by the block Poincaré inequality. This direction of order is essential. At zero reserve, the exterior jet and interior value may be specified independently at one exterior point by a chart cutoff. This proves pointwise optimality on the unrestricted class. It gives no comparable necessity for an integrated test on a smaller space.

The centered fluctuation in the test function has a penalty of at least \(1+\xi\eta/C_*\) times its squared norm by tensorization, orthogonally to the mean. Allowing the two test pieces to vary independently gives the upper comparison in (4). For the lower one, any exterior test lifts with the full exterior energy. Completing the square in the upper problem yields the dual with weighted divergence. The weak resolvent equation gives \(d^*_\rho(\xi Wdu)=G-u\) in \(L^2\) and hence equality. With Hilbert-valued data the components add in the same norm. A position-dependent frame must still be differentiated inside the divergence. The lift of a two-step invariant conditional mean may contain the alternating mode as well as the constant one. The extra projections in (5) are taken before conditioning.

### 2. Exceptional exteriors and the dual test

The Hölder exponent for \(p=35/4\) is \(2p/(p-1)=70/31\). The incidence sum is six. Only the inverse bound, without a derivative of the inverse matrix, enters the metric term. For the spatial alternative, \(L_{bQ}\le108\) permits the exponential chord comparison with parameter \(1/(108T)\) on \(\sum_b L_{bQ}\min(R_b,T)\). Expanding the product uses the first joint moments on distinct blocks. At \(6(e-1)a_p\le1/2\), integration above one gives the first term in (9). The remaining first moment is at most \(6a_p^p/T^{p-1}\) per box by truncation. The sum over boxes uses no factorization among boxes. With \(T=s_0/(\log n)^2\), \(s_0\) of order \(n^\delta\), the relevant power is \(1+\gamma-p\delta\). At equality the exponential decay in \(t\sim a\log M\) absorbs the fixed powers of \(\log n\). This use of spatial regularity assumes (8) for the candidate vector field.

The two readers asked for the missing growth input in the supplied excerpt. YM-R238 (1) gives \(C_{\max}=(1+(1+t^2/2)e^{3t})/3\). Thus \(2C_*/\xi\le M^{3a-2+o(1)}\) at fixed multiplier with \(\xi=cM^2/t\). The cutoff mass, the reference price and the weighted marginal bound must all hold on the same meshes. The exponential alternative additionally uses the time filter of YM-R254 (8), with its larger harmonic set. No estimate of an actual candidate divergence is among the checks.

### 3. The invariant differential

In YM-R259 the test uses three positive target columns and the center quaternion. They transform by the same orientation-preserving isometry. Varying the fourth, omitted, column through its unshared mark leaves the original test fixed. Every derivative of the original test, including in other exterior slots, is supported in the determinant band. At the aligned targets this is an equatorial band. On the event with errors \(O(t^{-1/3})\), Lipschitz continuity of the column determinant preserves that localization up to \(O(t^{-1/3})\). The spin integral has only logarithmic corrections in the exponent. Comparing the maximum there to balls at the two poles bounds the conditional mean of the squared **full** derivative by \(e^{-d_*t+o(t)}\). Polynomial factors from the cutoff and ball volumes are harmless.

Differentiating the conditional expectation also differentiates the law. At the two poles the omitted column's derivative in the fourth direction gives opposite nonzero limits for the normalized score. Within fixed small caps the signs persist. Each cap has probability at least \(e^{-o(t)}\), and the probability outside both is exponentially small. In the two-copy covariance, same-cap terms vanish because the test is saturated. The opposite-cap terms have a common sign up to the fixed choice of orientation. This proves a lower bound \(t e^{-o(t)}\) on the magnitude of that component of \(p_t\). Thus Cauchy for \(A_t\) and \(A_t^{-1}\) detects the large inverse cost on the indicated exterior mark. The event probability costs at most \(S=126-12\sqrt2\) in the exponential rate by the local trial and the frozen event. For the moment of order \(p\) one obtains a lower rate \(p d_*-S\), positive only above the stated threshold by this argument.

Kimi asked for equivariance of \(A_t\) in the original statement. The estimates before (1) concern the norm of the original-field derivative and a directional component of the conditional mean. Both can be transferred back by the fixed isometry before applying the comparison at the original configuration. This needs no value of \(A_t\) at another configuration. Measurability and the almost-everywhere restriction are required. For the induced quotient coefficient the equivariance requirement does apply. The bounded differential \(J\) gives \(|\bar p_t|\ge |p_t|/\|J\|\), sufficient for the same exponential rate. The native quotient argument instead fixes the tree and uses the original derivative upper bound on the retained coordinates.

Finally the pointwise small-oscillation hypothesis in YM-R238 includes both likelihoods \(1\pm\epsilon(\varphi_t-\mathbb E\varphi_t)\) at sufficiently small amplitude. They have pointwise average one and arbitrarily small log oscillation at each fixed input. The countable limit after division by \(\epsilon^2/4\) is legitimate for almost-everywhere inequalities. This check does not license such tests if a proposed comparison is restricted to actual optimizers.

The four readings are identified by the following SHA-256 digests. The clarifications above were checked against the original reports.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R255 | Kimi K3.1 Pro | c7b9b0ccc14f4206c9b23e201b5d21893fce2f01bd3fd2213636cadaa758746f | 5464b58154364a6a0d947cd57f8dbb888ca756f866bf10ab3390422cbf03fe9c |
| R255 | Opus 5.5 | c7b9b0ccc14f4206c9b23e201b5d21893fce2f01bd3fd2213636cadaa758746f | 2ca620929ed07a4da8b9675510ee31189dd6dd242a57f99785bb17a442e16cef |
| R259 | Kimi K3.1 Pro | eb71219f9f31611d9503ea7ebf6da9d2d1191b3ebb84070fc6517d10ef692291 | 9c0214c027e1969d294fe3cd825e6038ff17a56c4290de65070a3182c7264812 |
| R259 | Opus 5.5 | eb71219f9f31611d9503ea7ebf6da9d2d1191b3ebb84070fc6517d10ef692291 | 002c2ee335fd6b9e5ab82512d4a1a0c18766ad106c4b685a695188dd9e6807c0 |

## Not done / not checked

GAP: no bound on the joint reference and residual at physical scale. No divergence of the integrated variational or entropy cost follows from a pointwise necessity on this event. The rare set, permissible optimizer, derivative energy and cost of cutting off the field must be studied together. No claim about a continuum mass gap.

## Resume here

Combine a normalized feature with a concrete candidate for the marginal divergence. If estimating the bad set directly, retain the candidate's dependence on the exterior instead of multiplying separate typical values.
