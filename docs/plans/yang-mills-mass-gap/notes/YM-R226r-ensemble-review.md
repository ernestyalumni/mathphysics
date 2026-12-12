# YM-R226r | Review of the joint optimization, rank and heat tests

## Result

The readings support two different finite-volume implications. YM-R226 uses a bound on the dimension or a capped diagonal of a low spectral subspace, invariant Poincaré and a reference cost. YM-R227 uses the averaged log heat diagonal on the unconditioned field. The latter pays the entire initial cost by iterating a contraction. It requires control of the relevant returns, including contributions above every fixed spectral cutoff. Neither physical input has been verified.

## Labels

**conjectured**. Paper review. Two other model families checked the capped argument, and three checked the heat argument. The calculations below reconcile the scope questions. We use the two-arm channel estimates of YM-R216, the product majorant in YM-R173, the spatial comparison in YM-R165 where specified, and the capped single-input step in YM-R222. No measurement or formal replay.

## Evidence

### 1. What is optimized

The weights of the finite source partition are fixed in the optimization. In YM-R226 a prior selection has already changed those weights. Its new average density has an upper bound \(B\), with individual densities bounded by \(e^R\), \(1<B<e^R\). The dual on the normalization constants is coercive by perturbing the vector of ones by \(-\delta\operatorname{sign}c\) with \(0<\delta<\min(1,e^R-1,B-1)\). The pointwise strictly concave problem has a unique continuous optimizer in the parameters. The two optimizer inequalities before and after perturbing a constant give the derivative of the dual and the separate integral constraints.

The pointwise extra multiplier \(b\) for the mean bound is 1-Lipschitz for the maximum norm. On its positive set the weighted density sum is constant, so differentiation subtracts the weighted mean of \(du_a\) over the unsaturated coordinates. There is at least one such coordinate by \(B<e^R\). At almost every point of a cap level set the corresponding derivative vanishes. On the zero set of \(b\), \(db=0\) almost everywhere as well. Thus the derivative subtraction can only decrease the squared norm. This proves the required Fisher upper bound at the optimum without differentiating the selection event.

YM-R227 uses equality of the mean to one and no imposed cap. Each density is bounded by \(1/\pi_i\) at fixed partition by this equality. For the normalization variables in (6), fixing the weighted mean of the variables to zero makes the maximum coordinate coercive on the finite-dimensional hyperplane. The Gibbs optimizer has a common denominator. The difference from its linearly supported objective is the sum of relative entropies with coefficient \(\alpha\), because its normalization terms integrate to the same values on every competitor. Differentiating subtracts the full weighted mean and leaves a variance. The resulting inequality is
\(\bar E\le tQ_w\bar D/\alpha^2\).
The \(4\) from the squared-score bound cancels against the derivative of the square root. The Grok reader questioned whether a constant from the earlier logarithmic Sobolev argument had been reused. The input is the score estimate *before* any entropy inequality. No logarithmic Sobolev coefficient is imported in this step.

For actual labels one must recover the true marginals after every restart. At \(u\ge1\) the likelihood on \(C_u\) conditional on the time-zero cell is invariant. Changing just that marginal and retaining the reference transition gives the correct marginals on later layers. At a Gaussian cut the input density is measurable on the old side, so the conditional transition from the observation to the new side is unchanged. The new side includes the crossing temporal links and permits a repeated final spatial field. Finally, the compact positive joint density at a fixed lattice allows convergence of the partition likelihoods and their logs as the time-zero cells shrink. None of this needs a uniform lower bound on the cell weights.

### 2. Rank and selection in YM-R226

For \(f_a=\sqrt{h_a}\) the low projection has square at most its diagonal \(D_\Pi\). On \(h_a>4D_\Pi\) the high part has square at least \(h_a/4\), so the entropy outside the low comparison costs at most \(4R\overline{\mathcal E}/\Lambda\). The low cost is an average against the changed mean. Jensen gives \(\log(4BN_\Lambda)\). The same argument with diagonal clipped at \(e^{R_{\max}}\) needs \(R\le R_{\max}\) throughout. Opus correctly noted that the enlarged schedule bound must be used when choosing a single common truncation. The amended text imposes it.

For threshold \(z\) discard labels with selection probability below \(e^{-z/4}\). If the claimed tail inequality fails, the retained mass \(p\) exceeds \(e^{-z/5}\). Reweighting by the individual mass gives barycenter at most \(1/p\), with every retained density at most \(e^{9z/4}\). The output divergence is at least \(z\) under each selected input. Its missing information beyond the input layer is at most \(z/4\), so every cut divergence is at least \(3z/4\) by conditional independence under the reference. With \(z\ge32\log(4N_\Lambda)\), the optimized additive charge in (10) is less than \(dz/2\). Consequently failure forces \(d<9\sqrt{18ztQ_w/\Lambda}\). In the weight limit the threshold is \(27 b_0\sqrt{z/s}\), below 28. The original weights return when applying the next tail comparison.

The low and high dyadic sums have coefficients bounded by \(11\sqrt2/(\sqrt2-1)<38\) and \(28\sqrt2/(\sqrt2-1)<96\) respectively. The high errors, starting at \(w\ge z_*\), cost at most \(3e^{-3z_*/40}e^{-z/8}\) when \(w\ge z\). Along with the initial and low errors this fits \(5e^{-z/8}\). At the fixed cap 160, the last contraction and discarded charge in YM-R222 apply unchanged. Kimi flagged the limit order. The revised finite margin includes \(196c_A/L\) and the \(z_*\) term. They need not go to zero at fixed \(L\). After bounding them for large \(L\), take fine hits at one such fixed multiplier. Only the reference \(K_r\) uses the smaller spatial sides.

### 3. Averaged log diagonal in YM-R227

The kernel is relative to \(\mu\). Projection by the site group on either end of the full heat commutes with it, preserves pointwise nonnegativity, and yields the semigroup identity for positive times. Thus \(k_\theta(U,U)=\|k_{\theta/2}(U,\cdot)\|_2^2\ge1\). Extending by zero on the orthogonal complement of invariants is legitimate for the cyclic trace because multiplication by invariant functions preserves both subspaces.

For the symmetric product \(A_N\) in Section 2 the operator is positive semidefinite. Spectral Jensen bounds \(\langle f,A_N f\rangle^N\) by the trace of its \(N\)-th power. Replacing the geometric mean by the arithmetic mean inside the positive cyclic integral gives the upper bound \(\int e^F k_\theta(U,U)d\mu\). The first-order expansion on a smooth unit vector uses only the derivative of the heat at zero and the bounded multiplier. Taking \(F=\log(h_i/k_\theta(U,U))\) at the strictly positive optimizer makes the right side one. The exact mean then removes the likelihood from the average log diagonal. The old input laws at a restart do not have to be smooth.

At \(\alpha=qd\), \(\theta=\alpha^2/(2tQ_w)\), the energy charge is at most half the maximizing entropy. Hence the objective maximum is at most \(2d(1-q)H(\theta)\) by projection. Compactly supported weights give \(Q_w\to4\sqrt{28}/\pi\) since the integral of the reciprocal weight is \(\pi/(4\sqrt{28})\). Continuity at positive heat time justifies the limit. The optional restriction to the marginal of the stretch uses the fact that every optimizer is a function of that stretch, so its norm and integrated energy are unchanged. A different heat diagonal is then required. No comparison to the original heat diagonal follows by omission of coordinates alone.

For the endpoint affinity one needs pointwise nonnegativity of \(T^l\), supplied by Haar integration of Wilson weights. The squared kernel then has affinity at most \(S_m^{-1/2}\) with the product of marginals. At the initial layer deletion of the \(6V\) crossing faces costs at most \(12tV\) in relative entropy. The \(N=2^J\) first steps of distance \(d_J\), followed by \(d_{J-1},\ldots,d_0\), reach at most \(1+3m/8-m/(4N)\le l\) when \(m\ge16N\). Their geometric weights are exactly those of YM-R227 (9). The initial term is \(O(t m^{-3})\). The fourth power in the envelope contributes \(16^j\), leaving \(4^{-j}\) after multiplication by \(64^{-j}\). The dominated sum can be made small by first choosing \(L\) and then moving along its fine sequence. The constant \(4Ac^{-2}\) in this sufficient envelope is about \(8\cdot10^{14}A\). No practical onset is deduced.

### 4. Reading record

The SHA-256 identifiers are for the initial inputs and complete responses. Follow-up text checked here makes the truncation, target, weight cost and limit order explicit.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R226 | Kimi K3.1 Pro | d26bbcd323e728bc47b30afaaecc26c693e87d777b1fd9c80f4c9cd3a3afda4c | a2d5570de123629144dd947864f4be2b495f159945e9fed37799d83d2d369ab2 |
| R226 | Opus 5.5 | d26bbcd323e728bc47b30afaaecc26c693e87d777b1fd9c80f4c9cd3a3afda4c | 903d43c0a386b32138bc3ec3e05b9dcc4f1ec019d6bad2886a08aacc707e53f0 |
| R227 | Grok 4.7 | f0674e652fb0d8e6559bc83b0bff4eb49a2def699657a803b00227c5681ef5da | 7c8c669c50d4074724354c9fd1ebce020423ba252adc0adbf37f1266663b9573 |
| R227 | Kimi K3.1 Pro | f0674e652fb0d8e6559bc83b0bff4eb49a2def699657a803b00227c5681ef5da | 6f3dea8a2117279bcbf3563edc255404412d34fe70532e2bbf30525e70d9a64d |
| R227 | Opus 5.5 | f0674e652fb0d8e6559bc83b0bff4eb49a2def699657a803b00227c5681ef5da | 626ba22fd022c25f45c146ed4df4b7b09483ae07cc2f7dc46b67c2d5a4d18950 |

## Not done / not checked

GAP: no common physical family with either required input is known here. A rank condition at one threshold and ordinary Poincaré with a reference do not by this argument bound the entire heat trace. The heat estimate also does not identify the Dirichlet generator with the physical transfer. No continuum theory or mass gap results.

## Resume here

Use the entropy inequality in Section 3 at the actual maximizer. Its separate link derivatives are controlled for bounded observation amplitudes. Check whether this restricted class admits estimates after integration of selected degrees of freedom.
