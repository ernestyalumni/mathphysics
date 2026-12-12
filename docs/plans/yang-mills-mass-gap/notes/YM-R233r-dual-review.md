# YM-R233r | Review of the exact-mean variational identity

## Result

The reviewed argument gives equality in YM-R233 (3) for each fixed connected compact smooth field and its stated invariant class. The infimum over comparison probabilities is a real number for each positive time. No minimizing smooth law or volume-uniform bound has been obtained. A strictly smaller entropy at any particular finite partition, the main adverse finding in the first reading, is consistent with the limiting equality.

## Labels

**conjectured**. Independent paper readings with follow-up on the mixture step. No formal replay. The general statement uses standard compact Sobolev embedding, elliptic regularity, the representation of relative entropy by continuous test functions and strict separation in a locally convex space. For the application we additionally use the estimates checked in YM-R226r and the fixed-volume heat regularization in YM-R190.

## Evidence

### 1. Finite distributions of labels

The first Grok reading disputed the limit for the entropies. Opus and Kimi accepted it. The explicit two inequalities were then sent for a new review by Grok and Opus. Both follow-up readings agree on equality of the suprema.

In detail, work on the fixed mixture probability space with sample \(\lambda\). Call the barycenter of its partition cell \(T_n(\lambda)\). For a continuous test on the field its integral against this probability differs from its integral against \(\lambda\) by at most the oscillation of the continuous integral functional on a cell of diameter \(1/n\). Compactness makes this tend to zero uniformly over positive-mass cells. The excluded union of all null cells is null. There is no nesting condition. The barycenter of the replacements stays exactly \(\mu\).

For the square-root gradient energy \(E\), Sobolev compactness gives weak lower semicontinuity on the space of laws, and the vector norm chain rule gives convexity, including at zero. Relative entropy \(D\) has these same two properties by its continuous test formula. If the averaged objective is finite, the sublinear upper bound on \(D\) in terms of \(E\) gives integrability of both quantities. For either \(F=D,E\), Jensen bounds the average of \(F(T_n)\) from above by the average of \(F\). The pointwise weak limit, lower semicontinuity and Fatou bound the liminf from below by the same number. In particular even if the two Jensen losses at a fixed mesh are strictly positive their difference with coefficient \(\theta\) goes to zero. Jensen applied to the difference itself would be unwarranted.

The same sublinear bound controls energy on superlevel sets of \(b=D-\theta E\). On these sets strong subcritical convergence of square roots implies convergence of their entropies, by uniform integrability. This gives upper semicontinuity even at singular laws when \(b\) is set to \(-\infty\). For the closed set of attainable pairs with the ordinate decreased arbitrarily, a limiting pair is witnessed by a subsequential probability mixture limit. At \(\mu\) its top ordinate is attained using a possibly infinite mixture. These facts guarantee a strictly positive coefficient of the ordinate in the separation. The continuous potential in (7), averaged over the group, is therefore valid. Smoothing with uniform error at most \(\varepsilon/2\) and shifting up by the same amount raises its mean by at most \(\varepsilon\).

### 2. Contact and signs

For a smooth upper support \(V\), let \(a\) be the maximum of \(b-\int V\). It is nonpositive. Hence \(U=V+a\) gives a contact without increasing the mean. Absolute value preserves the \(L^2\) normalization and cannot increase the gradient cost. The homogeneous inequality is valid for all real invariant arguments, so signed variations at a nonnegative contact are allowed. Differentiating the normalized entropy at norm one cancels the extra \(2f\) term. Averaging test directions extends (8) to all smooth tests on the original manifold.

The bootstrap in Section 4 uses only a fixed smooth positive density and the growth of \(s\log s^2\). In particular there is no division by \(f\) before proving positivity. The annulus argument works with \(\Delta_\mu=-L_\mu\). At the hypothetical positive maximum of \(z-f\) both \(f,z\) lie between zero and one. The function \(s(1-\log s)\) is increasing there. Since \(z\le y\) the upper bound for that function at \(z\) is \(y(1-\log b+A(R-r_0))\). The Laplacian of \(z\) dominates this with the required factor for large \(A\), even with the bounded drift on the annulus. This contradicts the maximum. A common radius below the injectivity radii makes the positive set closed. Connectedness completes the step. A disconnected field with trivial symmetry and two components gives an immediate obstruction to the unrestricted statement.

At contact \(U=\log f^2-\theta L_\mu f/f\). The cross terms from differentiating \(fg\) are \(\int f g^2 L_\mu f\,d\mu\) after integration by parts. This proves (4) and makes \(f^2\mu\) a comparison probability satisfying (2). Integration of \(L_\mu f/f\) against \(\mu\) gives the negative square of the gradient of \(\log f\), integrated against the same law. In particular the reverse relative entropy is subtracted and both integrals are against the original probability. Applying (2) to \(1/f\) confirms nonnegativity of the cost. The construction needs a sequence of smooth upper supports. The limit of such a sequence need not have the same smoothness.

### 3. Consequences and scope

Heat smoothing of the whole family at one time preserves the mean. The fixed-field lower bound on weighted curvature suffices for the limsup bound on its square-root energy. Lower semicontinuity of entropy gives the needed liminf for the objective. Hence the positive smooth test family loses nothing in the supremum. In the product statement the conditional label weights at first coordinate \(x\) are \(\pi_i\int h_i(x,y)d\mu_2(y)\). Their exact sum is one. The directional derivatives in \(y\) see a constant denominator which cancels against the prior. Cauchy–Schwarz gives the marginal estimate in the first coordinate. The reverse bound uses product labels. Both product group and product metric enter the argument.

For the Wilson application the mean-constrained maximizing family in YM-R227 is smooth and positive already. Its energy bound makes the cost in (1) at least half its mean entropy at the specified time. The limiting weight \(Q_*\) is reached by continuity in positive time. That continuity follows from finite convexity, and the diagonal estimate (9) is a separate upper bound on the same cost. One may use the direction from comparison to cost without constructing the optimizer of the dual.

### 4. Reading record

These SHA-256 identifiers cover the public mathematical inputs and complete replies. R233b concerns only Sections 2 and 3 of the expanded text. The final wording clarifies invariance, integrability, the norm chain rule and separate losses.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R233 | Grok 4.7 | f8bce51107d99518f032914effa85ee1c358e2549b8beccf0e0c46e06bb67c6a | e167d6a4ca465ea7bd5ff83567e7d1cdaea92f77488e74ea908f13d9425858f6 |
| R233 | Kimi K3.1 Pro | f8bce51107d99518f032914effa85ee1c358e2549b8beccf0e0c46e06bb67c6a | 1c9a6ce77937299bb92354ad7f9785def7c43c502f80b8bfe5b16a321e5bda73 |
| R233 | Opus 5.5 | f8bce51107d99518f032914effa85ee1c358e2549b8beccf0e0c46e06bb67c6a | 8b223fc4512db5da71f67ed056832dbf5a90610757f6423bb062abbd65e6af1e |
| R233b | Grok 4.7 | f35a643103080223b4469180ea0027b14d20a20e332d99d67ba8d897dd17e21d | f8cebfb55457d919f8995596a13ff80d9e777a43dbcb95be95f6ce46f15b4f49 |
| R233b | Opus 5.5 | f35a643103080223b4469180ea0027b14d20a20e332d99d67ba8d897dd17e21d | 77bd713c9ae1ece6c60c3e2bd95464b2ae6a26bdbdf857b4661983ad14976076 |

## Not done / not checked

GAP: the proof gives no quantitative comparison law at running coupling and no estimate of the cost for any required Wilson volume. Nonemptiness at fixed time can involve laws with very small minimum density. Neither the physical strip bound, a continuum theory nor a mass gap follows.

## Resume here

Test changes of measure on a fixed set of collective coordinates. Any estimate for the resulting conditional fluctuations must include the derivatives of the conditional density and the change of metric.
