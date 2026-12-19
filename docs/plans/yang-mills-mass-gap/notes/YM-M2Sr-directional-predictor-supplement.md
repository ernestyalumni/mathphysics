# YM-M2Sr supplement — A directional finite-sweep estimator for the averaged ratio

This follows the corrected YM-M2Sr sampler audit. It is an elementary population inequality, proposed for separate review and registration if M2 is resumed. No sampler data were acquired.

## Result

The outer-copy finite-sweep estimator can have either bias direction under the systematic Gibbs scan. It can be replaced by a pair of estimators with rigorous population directions, without requiring inner-chain equilibration. Only the quality of the resulting bound depends on the inner mixing. The outer Wilson law and statistical uncertainty still must be controlled.

## Conditional identities

Let \(U\) be distributed by the finite-volume Wilson law, \(g=g_P(U)\), and let F and G be the fine-exterior and coarse-exterior records of design-M2, with \(G\subseteq F\). Write
\[
 v_F=\mathbb E\operatorname{Var}(g\mid F),\qquad
 v_G=\mathbb E\operatorname{Var}(g\mid G).
\]
The exact \(v_F\le v_G\) follows from nested conditional expectation.

For an F predictor, initialize the free links of the inner cube using only F, independently of the actual interior of \(U\) given F. For example use a fixed identity initialization or independent product Haar on those links. Hold F fixed, run any prescribed finite number of independent updates, and let \(h(F,R)\) be the trace prediction (or the mean of several such independent traces). All auxiliary randomness R is conditionally independent of U given F. The chain need not start in equilibrium. Then
\[
 \mathbb E[(g-h(F,R))^2]
 =v_F+\mathbb E[(\mathbb E[g\mid F]-h(F,R))^2]\ \ge v_F .
\]
The cross term vanishes by conditional independence and the defining residual property of conditional expectation. There is no factor one-half here. This is a prediction error, not the outer-to-copy variance estimator. Greater accuracy of the predictor shrinks its nonnegative excess, but no mixing or correctness of the predictor's internal conditional chain is needed for the upper direction.

For a G lower estimate, use the existing independent two copies from the actual outer configuration U (frozen paths H is an equivalent realization of G for invariant observables). Conditional on G and U, let the chains have independent random streams and the same ideal stationary conditional transition \(K_G^s\). Write \(f=g-\mathbb E[g\mid G]\). Each copy marginal is stationary given G because the shared start U follows the target conditional law. Hence
\[
 \frac12\mathbb E[(g(U_s^{(1)})-g(U_s^{(2)}))^2]
 = v_G-\mathbb E\|K_G^s f\|_{L^2(\mu(\,\cdot\,|G))}^2\ \le v_G .
\]
Its expectation increases with s under a repeated stationary composite by L² contraction. The same derivation applies with the finer H record since its equilibrium invariant-observable law agrees with G, as proved in the audit. In that case the squared norm is conditional on the frozen path-link record. The identity holds for ideal stationary kernels; numerical deviations of the implementation need their own enclosure if an exact claim is intended.

## Ratio bound and sampling

Use these two estimators for every plaquette/class of design-M2, with the prescribed nonnegative class multiplicities \(m_k\). Let \(A=\sum_k m_k\sum_{P\in R_k}\mathbb E[(g_P-h_P)^2]\) and \(B=\sum_k m_k\sum_{P\in R_k}\frac12\mathbb E[(g_P^{(1)}-g_P^{(2)})^2]\). Let \(F_*=\sum_km_k\sum_{P}v_F(P)\), \(G_*=\sum_km_k\sum_P v_G(P)\). Then \(F_*\le A\), \(G_*\ge B\), and if \(B>0\),
\[
 0\le \bar\lambda_1=1-F_*/G_*,
 \qquad
 \bar\lambda_1\ \ge\max(0,1-A/B).
\]
This bound also applies to each secondary plaquette separately (when its B is positive). Since \(\bar\lambda_1\le\bar\rho^2\) is the exact geometrical comparison for the registered test, the right side gives a lower bound on \(\bar\rho^2\) in the population. A lower bound of zero is an inconclusive measurement, not evidence of small exterior leakage.

An independent reducer should use all observations with the same outer configuration as one cluster. If statistical estimates give a simultaneous upper confidence limit \(A^+\) and lower confidence limit \(B^-\) for the two population expectations with \(B^->0\), then the corresponding lower confidence limit is \(\max(0,1-A^+/B^-)\). The confidence guarantee is only as good as the underlying outer-equilibrium, autocorrelation, numerical and uncertainty controls. A plug-in ratio of random means alone gives no guaranteed ordering. If \(B^-\le0\), no positive directional ratio can be obtained. In addition to the originally registered diagnostics, report the errors of the predictors, monotone copy-to-copy estimates, and the uncertainty of this conservative population comparison.

## Scope and next step

This is a new estimator design, not permission to change the registered M2 runs silently. The PI has deferred M2. If resumed, amend the design before new acquisition, specify initialization, independent randomness, checkpoints, predictor averaging and the joint statistical rule, then test the two directions on the exact Haar fixture and a small nonzero conditional control. It may avoid needing a certified inner mixing rate for an estimate-level or rigorously enclosed lower comparison, while upper bounds on the averaged constant still require other arguments. No continuum conclusion is implied.
