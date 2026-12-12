# YM-R232r | Which gradients are controlled after removing the matching

## Result

The two independent readings support the one-layer entropy comparison at running coupling. The common denominator of the maximizing likelihoods doubles the bound on their log gradients. The induced inverse metric must include the derivative of the conditional law. The rare-weight estimate applies to the original measure for chosen sets of coordinates. It leaves open the necessary cost bound for the residual field.

## Labels

**conjectured**. Paper review using the earlier tilted sphere bounds, the matching in YM-R190 Section 3, the full-field moment estimate of YM-R174 (4), and the two-arm observation and optimizer in YM-R216 and YM-R227. No measurements or formal replay of this note.

## Evidence

### 1. Differentiated law

Exactly one selected link per face means that conditional on the residual \(x\) the selected spins are independent with parameters \(t w_e(x)\). The measures are the full periodic measures before any choice of a gauge. Every route transforms by the endpoint rotations. Integrating over the selected spins therefore gives an invariant residual density and preserves simultaneous invariance of each integrated likelihood. By linearity the weighted mean of the likelihoods remains one.

For \(r_e=t|w_e|\), \(s=(\log j)'(r_e)/r_e\) has value \(1/4\) at the origin and is at most \(\min(1/4,1/r_e)\) away from zero. The covariance is bounded by \(sI\). The gap \(g_0=\sqrt{1+r_e^2/2}\) is permitted by the growing bound in YM-R201, since \(1/\sqrt2<\sqrt{35}/8\). Both coefficients extend smoothly in the vector parameter. If the ratio of maximum to minimum of a positive likelihood \(h\) in one spin is at most two, then \(h\le2\mathbb E_e h\) there. Thus
\[
 {\rm Var}_e h\le8g_0^{-1}\mathbb E_e h\,
                         \mathbb E_e|\nabla_e\sqrt h|^2 .
\]
The conditional homogeneous entropy is bounded by this variance divided by \(\mathbb E_e h\), even when that conditional expectation is small. Product entropy tensorization and the chain rule give YM-R232 (3).

For \(g(x)=\mathbb E_x h\) the derivative of \(\sqrt g\) includes \(t{\rm Cov}_x(h,y_e\cdot dw_e)/(2\sqrt g)\) for each selected link. The conditional independence is needed to use a one-spin covariance and then average it. Cauchy–Schwarz gives squared coefficient \(2t^2s/g_0=A_e\). The coefficient \(2A_e\) in the inverse metric gives the factor \(1/2\) on the selected energy, which at \(\theta\ge16\) covers the entropy charge eight. Suppressing this covariance would change the estimate. The upper bound on the tangent cost by a diagonal form uses 18 distinct links per derivative list and six lists for each residual link. Inversion reverses the order, giving \(E_B\le E_W\).

### 2. Occurrences, limits and use of the joint moment

Both readers requested a pointwise occurrence count. For a single output quaternion the two posterior mean vectors in the Gaussian score have difference of norm at most \(2(a_s+b_s)\). The averaged cost for either derivative at the rectangular weight is \(t(2+\sinh2)<6t\). A temporal link affects six transported spatial links. A spatial link appears at most twice, including when the two ends coincide at the final slice. A temporal endpoint is charged to two ends in the separate squared estimate. The 14 of that estimate cannot replace six in the pointwise count. The supremum before differentiation of the normalizer is \(36t\). The log of the common normalizer has derivative bounded by \(36t/\alpha\) because its coefficients are probabilities. Consequently \(72\pi t/\alpha\) bounds the oscillation on one round spin and is below \(\log2\) at the stated size.

At \(\alpha=qd\ge400(t+\sqrt t)\), \(\theta=\alpha^2/(32t)\ge5000\), and \(Q_w=4\sinh2<16\). Thus the Fisher cost absorbs at most half the optimized entropy. Only this optimizer needs the oscillation estimate. The true likelihoods at a restart may have quite different gradients. The dyadic times have lower constant \(q^2/8192\) in \(t\theta_j\ge c4^{-j}m^2\), giving the same summable geometric weights after multiplication by \(64^{-j}\). Both metric comparisons can be used with a heat diagonal at fixed dimension by the projected kernel argument in YM-R227 for the weighted divergence operators specified in the revised note. No heat diagonal is required to define the entropy supremum itself.

For \(|w_e|\ge3\), \(A_e\le2\sqrt2/9\). Six such neighbors give \(B_a^{-1}\le1+48\sqrt2<69\). For \(|w_e|<3\) the six face prices divided by \(t\) sum to more than three for every value of \(y_e\). The six-face sets at different selected links are disjoint. YM-R174 (4) uses distinct faces, untwisted periodic weights, all periods at least three and a bound on \((\log t)/m\) with \(t\ge1\), as available here. Choosing one offending neighbor for each of \(|S|\) specified residual links gives at most \(6^{|S|}\) choices and uses at least \(|S|/18\) distinct selected links. This gives (6) for \(3\gamma t\ge6C\), useful when \(3\gamma t>6C+18\log6\). It plays no role in the one-step implication (7).

### 3. Reading record

The following SHA-256 identifiers refer to the mathematical inputs and complete replies. The revised text spells out the occurrence, symmetry, metric, moment and size conditions.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R232 | Kimi K3.1 Pro | 7294ab09e456f93d2ae3b20bd8a5229932417b45d5a5c0c827eb157582e503aa | 1ce4cdeadf2c32216b846faf441d5ac4e7226a3b59ed40fafd0f957775158616 |
| R232 | Opus 5.5 | 7294ab09e456f93d2ae3b20bd8a5229932417b45d5a5c0c827eb157582e503aa | 6e333b7d2d348dbc7586b037233f110ce03385f2a647863516dec50be5f1ea23 |

## Not done / not checked

GAP: neither the absolute residual cost along the physical sequence nor control of test gradients on the exceptional sets follows from the joint moment. No physical seed or mass gap is obtained.

## Resume here

For another elimination, use the integrated six-route factors or the original product conditional law on enlarged blocks. Recompute the exterior metric and the conditional entropy at that new block size.
