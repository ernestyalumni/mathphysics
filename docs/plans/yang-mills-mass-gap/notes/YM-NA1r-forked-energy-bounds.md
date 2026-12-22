# YM-NA1r. Conditional block-energy brackets without equilibrating the inner chain

## Result

There is a directional bias problem in the use of the finite-chain NA1 redraw energy as an upper limit on the exact conditional variance. The original registered UNDECIDED classification is preserved. Even stationarity and arbitrarily close half- and full-length estimates do not control this bias.

A pair of independent inner chains started from the observed interior gives a lower bound on the conditional energy. A different pair started using only the exterior gives an upper bound, after a signed product removes the predictor variance. Each identity is exact in expectation at the target equilibrium law, without requiring the interior chains to equilibrate. Their difference controls the residual for the specific observable. The upper bound does not even require the inner transition kernel to preserve the target conditional law. These bounds can be used with the existing importance-weighted window geometry and flowed observables.

## Labels

- **Derived, paper:** the conditional expectation identities, finite-state controls, and block summation. Cross-family review requested.
- **Design only:** the proposed four-copy implementation, calibration, and statistical decisions. No new measurements or data retuning.
- **Scope:** the finite Wilson proxy, with the outer law taken at equilibrium. No native-law or continuum implication.

## Evidence

### 1. Audit of the existing estimand

Review NA1 at 10cc27474. Registration Sections 1 and 4 identify the exact block term with half the squared difference under an independent conditional redraw. This is correct. The simulated redraw is a finite chain initialized at the observed links: the CUDA extraction copies that configuration to every replica (na1_window.cu, ExtractBody), and the host run sets cubes and applies finitely many composites (ym_na1_window.rs, the run loop). The original paper explicitly describes the chain length as an approximation. The registered stationarity test is consistent with target-invariant transitions, rather than evidence of independent redraws.

Write B for the exterior of one block, pi_b for the conditional measure on the interior, X for the equilibrium interior at B=b, and f for a fixed real square-integrable observable of both variables. Set

    m(b) = E_pi_b f,   f_c = f - m(b),   V(b) = E_pi_b f_c^2.

Let K_b^t denote t composites of the actual conditional transition. Given X, draw Y from K_b^t(X, .). If K_b preserves pi_b then Y has the same conditional marginal as X. Thus

    D_t(b) = E[(f(X,b)-f(Y,b))^2 | b]/2
           = V(b) - <f_c, K_b^t f_c>_pi_b.                  (1)

This is an exact expectation identity. If K_b^t is positive semidefinite on centered L2, the estimate is below V. General products of heat-bath projections and over-relaxation transformations need not be self-adjoint or positive semidefinite. Invariance on its own ensures only -V <= <f_c,K_b^t f_c> <= V, hence 0 <= D_t <= 2V. There is no certified upper limit on V from D_t without an error bound. A small growth from half length to full length does not give that error bound.

For a strict stationary example, let X=(A,C) be two independent fair bits, f=(A+C)/2. One transition resamples A exactly, and replaces C by an independent fair bit with probability 1-lambda, leaving it fixed otherwise. This is a positive reversible kernel with gap 1-lambda (in the discrete-step convention). For t>=1,

    V=1/8,  D_t=(2-lambda^t)/16.

Take lambda=999/1000. Between t=10 and t=20 the relative growth is at most 1-lambda^10 <= 1/100, by Bernoulli's inequality, whereas D_20/V <= 51/100. Stationarity holds exactly. Thus the two registered inner controls can pass while the expected block energy is underestimated by at least 49 percent for this admissible slow-component model. This does not estimate the bias in NA1.

Overshooting is possible too. On three uniform states, let K be a cyclic permutation with probability 1-eps and independent uniform reset with probability eps. This strictly positive invariant kernel has, for f=1 on one state and zero otherwise, V=2/9 and D_1=(3-eps)/9>V for eps<1. This is an abstract control for the invariance-only inference, not a claim about the implemented Wilson sweeps.

### 2. An upper estimator from exterior-only predictions

For a fixed exterior b let G_1,G_2 be two predictions of f(X,b), of the same conditional distribution, drawn using only b and fresh independent auxiliary seeds, independent of X given b. They can be functions of an approximate inner chain initialized at a fixed configuration, or of any predictor using b. Set a=E[G_1|b]. By conditional independence,

    U(b) = E[(f(X,b)-G_1)(f(X,b)-G_2)|b]
         = V(b) + (m(b)-a(b))^2 >= V(b).                   (2)

Their distribution does not need to approximate pi_b. It can depend on t. Equation (2) uses a common mean and zero conditional covariance of the two predictors. It also holds if both predictors share a random initialization chosen from b alone, provided the two branches have the same distribution and independent noise conditional on that initialization; in this case the squared discrepancy is averaged over the initialization.

For K>=2 identically distributed conditionally independent predictions, use

    U_sample = [(sum_i (f-G_i))^2 - sum_i (f-G_i)^2]/[K(K-1)]
             = (f-Gbar)^2 - s_G^2/K ,

where s_G^2 is their sample variance with divisor K-1. The two expressions coincide algebraically. Its conditional expectation is unchanged from (2). The integrand can be negative, so truncating individual products or their estimates to zero would change the registered procedure. A one-predictor alternative is E[(f-G)^2]=V+E[(m-G)^2], also an upper bound but with a variance cost even for a perfect independent redraw.

If G_i is f after t steps from an exterior-only law nu_b, then for 0<=f<=1 the upper residual is at most TV(nu_b K_b^t, pi_b)^2. This shows the role of inner equilibration: it improves tightness, rather than validity of (2). The construction neither selects nor uses a uniform conditional mixing constant.

### 3. A lower estimator from two equilibrium-start forks

Use two new inner paths from the *same* observed X, independently conditional on (X,b), with common transition K_b^t. Let their values of f be F_1,F_2. If K_b preserves pi_b, each has marginal pi_b. The law of total variance yields

    L_t(b) = E[(F_1-F_2)^2 | b]/2
           = E[Var(F_1|X,b)|b]
           = V(b) - Var_pi_b(K_b^t f) <= V(b).             (3)

No reversible composition, positivity of K_b, monotonicity of D_t, or coupling between the two predictor starts is needed. The lower residual is nonnegative and tends to zero for this observable under L2 equilibration. For common b, using both brackets,

    U_t(b) - L_t(b) = (m-a_t)^2 + Var_pi_b(K_b^t f).        (4)

Equation (4) pays the conditional predictor error and the retained initial-state variance separately. It bounds the remaining error of either bracket for the selected test, with no model of the full mixing time.

The slow two-bit fixture has L_t=(2-lambda^(2t))/16 and, for the exterior-only deterministic all-zero start and the same t-step kernel, U_t=(2+lambda^(2t))/16. This yields an exact wide bracket while the old half/full test appears successful. For the three-state cycle-plus-reset fixture, taking deterministic start at the state where f=1 and t=1 gives a conditional predictor mean eps/3. Then U_1=2/9+(1-eps)^2/9 and L_1=(2/9)[1-(1-eps)^2]. Both contain V for every eps in (0,1).

### 4. Importance sampling and the proxy

In NA1 notation let q(z)>0 be the registered cube proposal, independent of the interiors given the window/geometry. For the actual finite torus measure, apply (2) and (3) at each exterior, take expectation, and multiply by n^-4 sum_z. Equivalently draw z with q and divide each sample numerator by q(z). Define

    E_J^- <= E_J(u) <= E_J^+ ,

where the two endpoints are the corresponding expected weighted fork products. Terms from cubes outside the support vanish. All flows and ramp definitions stay within the open window; a predictor must use the outside links of the selected cube and independent seeds, never the original interior. If a cube is partly outside the observable support, reset the entire cube, including its portion outside the flow window, before updating it.

A fixed test with Var(u)>0 gives E_J^-/Var(u) <= R(u) <= E_J^+/Var(u). For F1 in NA1, if 4 Var(u)>theta, then 4E_J^+/(4 Var(u)-theta) is an upper bound for Omega_u(theta). Only an upper estimate can exclude a proposed weak-Poincare coefficient. F2 still requires the independently reviewed single-phase amplification hypotheses, including the actual law, so no native conclusion follows from the finite Wilson proxy.

The finite-chain NA1 data and blind second reduction remain useful diagnostics, and their UNDECIDED registered verdict remains on record. The numerical upper limits claimed using the finite-chain redraw are conditional on adequate equilibration, a premise not certified by the existing tests. Equations (2)--(4) provide a new way to quantify the direction of the inner-chain error for the tested observable.

### 5. Finite-sample issues

These are expectation bounds at exact target outer equilibrium. Floating-point approximations, a finite outer burn-in, autocorrelation, and selecting the test with the smallest noisy estimate are separate issues. Splitting one Markov chain into adjacent halves does not create independent training and evaluation samples in general. Use independent training seeds or fix the test before evaluation for the new comparison. Report only empirical errors unless the sampling law or a concentration bound is proved.

For independent equilibrium outer samples, 0<=u<=1, predictors in [0,1], and fixed geometry, each signed upper sample has absolute bound n^-4/q_min (averaging over any number of cubes). Ordinary bounded-variable concentration then yields one-sided confidence bounds; the lower variance may also be estimated with half the squared difference of independent outer values. This explicit bound can be extremely loose, but avoids assuming Gaussian statistical coverage. A finite outer TV error epsilon changes the mean of a bounded signed statistic M by at most 2 epsilon ||M||_infinity. A quantified error would need to be paid before a rigorous upper exclusion. The previous three-standard-error outputs are empirical diagnostics, not assigned coverage probabilities.

The bracket identity is exact for the upper even if the approximate interior kernel is not invariant due to finite precision. The lower requires a target-invariant kernel or a quantified conditional marginal error. If the outer law is wrong, neither comparison automatically bounds the target energy.

### 6. Gaussian calibration and cheap predictor

For a conditional real Gaussian interior Z=m_B+eta, eta of covariance C_B, and quadratic test f(Z)=Z^T A Z with real symmetric A,

    E[f|B] = m_B^T A m_B + tr(A C_B),
    Var(f|B) = 2 tr((A C_B)^2) + 4 m_B^T A C_B A m_B.

These follow by expanding the centered square and using the second and fourth Gaussian moments. Using the first expression as a deterministic exterior-only predictor makes (2) exact. An approximate harmonic extension gives an explicit residual (its conditional-mean prediction error) squared. This calibration tests the method for the free-field window estimator even when a Gaussian gate does not depend on the pins. If the observable includes a ramp, the exact posterior mean of the ramp rather than that of the underlying quadratic is needed for equality; any approximate predictor still gives an upper bound.

## Not done / not checked

No independent review yet, no production acquisition, and no estimate of the NA1 inner-chain bias. No changed interpretation of the registered group decisions. The actual root inequality and continuum control remain open.

## Resume here

Use a separate registered experiment, based on the existing NA1 sampler but with new seeds. At each selected cube, two equilibrium-start forks use the original interior, while two exterior-only forks reset every link based in the cube (identity or independent Haar) before running the same conditional update. Their RNG streams must be disjoint, with a shared exterior but no original interior information in the latter two. The original configuration remains untouched. Measure the same flowed observable on all five copies and output records with explicit fork labels. A cheaper deterministic exterior-only predictor is a useful control. Check the exact Gaussian means (Section 6) and the two finite-state examples independently before a Wilson run. Freeze an independent reducer and a precise budget and decision rule. Require narrow upper/lower energy brackets for any claim that the selected finite-chain energy approximates the independent-redraw energy. Use the upper rather than the old redraw estimate for exclusions, while retaining original diagnostics. No laptop GPU until its cooling problem is resolved.

## Exact control result

The finite-state design was registered at 7dc48993e. Primary source fd57ab4bc and independent Grok source 546250250 were frozen before acquisition. All 16 rows agree as exact rationals (13 valid brackets and three deliberate hypothesis failures), including the full conditional pin-mixture averages, old estimates, upper and lower endpoints. The primary and independent outputs are at 13205a7ae and 52d68f276. The slow t=20 fixture gives V=.125, D=.063738..., L=.064951..., U=.185048... while the old growth check passes. The cyclic example with eps=1/10 has D=.322222... above V=.222222..., so invariance alone does not even fix the direction. The two independence mutations and the nonstationary fork mutation violate the stated bounds as predicted. No Wilson measurement was made. These controls are independent arithmetic checks, not a replacement for paper review or outer-equilibrium verification.

## Literature and attribution

The probability identities use the classical conditional-variance decomposition and conditionally independent replicate products. In nested simulation, Sun, Apley and Staum, *Operations Research* 59 (2011), 998--1007, DOI 10.1287/opre.1110.0932, derive an unbiased variance-component estimator with a bounded number of inner samples per outer scenario. Goda, arXiv:1605.05454, develops related pick-freeze estimators for the variance of a conditional expectation. The use here is a finite-inner-chain *directional bracket* for the specific Wilson block-energy diagnostic. The elementary variance identities and replicate-product method should receive their established attribution. No claim of novelty of the general Monte Carlo mathematics is made, and this limited literature check does not determine priority of the particular application.
