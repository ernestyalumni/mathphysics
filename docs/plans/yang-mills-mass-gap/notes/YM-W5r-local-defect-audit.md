# YM-W5r — Stress test of the defective split and local oscillation decay

Reviewed commit `b56f9ef26` (YM-W5). Same-family independent-session paper audit. Verdict: accept the mathematical reductions with the explicit scope qualification below. No numerical run or model-family-independent review. Checked the source's exact split, tower, finite-speed and continuum arguments at Hexagon v7 main.tex around 8955–9020, 8202–8232, 5918–6060 and 6080–6125.

## 1. Split and conditional bad-event accounting

The projection identity, before applying (X), retains the cross term with W=sum_y (I-Q) Pi_Fy g_y. Summing the source line-by-line gives exactly E>=S-U+Phi-2<W,k>/n'^4. Young's inequality with coefficient 1/(2C_F) on ||k||²=a gives the cross penalty 2C_F(d S+d_D osc(f)^2). The defective fiber bound provides Phi>=a/C_F-(d_F/C_F)osc(f)^2. Combining these leaves a/(2C_F) and q S with q=1-rho²-2C_F d, and the error delta in W5 (1). Touched-set counting yields the stated e/B contribution without changing the cross-error coefficients.

The exact (D) implication d=R rho²/n'^4 and d_D=R d_X/n'^4 follows directly by bounding ||w_y||²<=||Pi_Fy g_y||². The good-fiber event is an event in the full coarse field and its bad contribution to a is at most p_F osc(f)^2/4. The good-exterior event for (X) is in sigma(c outside T), a subalgebra of the fine exterior; decomposing conditional squared norms on that event is legitimate. On the bad event |g_y|<=osc(f) because both F and its conditional expectation lie in the range of f. Summing yields d_X<=n'^(-4)sum_y p_y. The note correctly identifies its volume dependence.

## 2. Actual tower means

Expanding two successive defective splits gives

```
E_2 >= a_2/A_2+a_1/(A_1 B_2)+E_0/(B_1B_2)
                     -(delta_2+delta_1/B_2) osc(f)^2 .
```

Induction gives the stated expansion for K levels, with each conditional-mean oscillation no larger than that of f. Combining with total variance and the defective base estimate produces exactly W5 (2). This argument uses the actual marginals and coarse conditional expectations; no local oscillation control on the means is obtained. The separate requirements on bounded A, products Gamma and defect sum are necessary for the stated uniform bound.

## 3. Finite speed and local oscillation

The source's dependency relation y→z has at most (2n+1)^4=q_n n^4 backward predecessors, since each exterior plaquette-neighbor base lies in z+[-1,n]^4. The continuous-time coupling uses a distinct rate n^(-4) Poisson process per cube. The expected count of strictly ordered times along any prescribed cube sequence is (tau/n^4)^m/m!, including repeated labels by the Poisson factorial moment measure. Tracing backward from a cube meeting S starts with exactly |Z(S)| possible final origins. This gives (3) with s(S)=|Z(S)|/n^4 instead of a bound proportional to the number of elementary links. The support box bound s(S)<=((h+n-1)/n)^4 follows from counting the Minkowski enlargement of the base box, and remains an upper bound when the torus wraps.

For the difference propagation from an initial discrepancy inside V_x, a surviving discrepancy on the observed set either lies in the initial block or has a chronological chain whose first clock follows the deterministic predecessor x. The sum over x counts that predecessor as one of the q_n n^4 possibilities at each backward step. Therefore the W5 a_x(tau) bound sums to |Z(S)| exp(q_n tau), giving J_n(T_tau f)<=s(S)exp(q_n tau)osc(f)^2. Erasing discrepancies during updates only reduces the actual probability. For continuous bounded f on a fixed compact Wilson torus, T_tau f remains continuous: the positive continuous conditional kernel maps continuous functions to continuous functions, and the finite-generator exponential is a uniform-limit series of continuous terms. Gauge covariance preserves invariance.

The covariance decomposition and the truncated-support orthogonality follow from the self-adjoint conditional projections. The source's distance calculation gives precisely k=floor((d+2)/n)-2 at d>=3n-2. The tail at tau=k/(e²q_n) is at most exp[-k(1-e^(-2))], independently of the volume and of beta. The prefactors with the physical support count are consistent.

## 4. Weak estimates and an additional fixed-defect bound

With V(tau)=Var(T_tau f), the derivative V'=-2 E(T_tau f) gives (6) of W5 by integrating V'<=-2 omega V+2 epsilon s_f exp(q_n tau)osc(f)^2. The global-defect version follows in the same way with oscillation contraction. Both bounds charge a genuine defect even if the invariant spectrum has arbitrarily slow modes.

An additional finite-defect consequence is obtained by optimizing the time in the local bound. Assume 0<epsilon<=1 and choose

```
tau=min(k/(e² q_n), log(1/epsilon)/(q_n+2 omega)).
```

At this time

```
exp(-omega tau) <= exp(-omega k/(e² q_n))
                        + epsilon^(omega/(q_n+2 omega)),
sqrt(epsilon exp(q_n tau)) <= epsilon^(omega/(q_n+2 omega)).
```

The finite-speed tail bound is monotone in tau and still holds with the same k because tau<=k/(e²q_n). Thus for uniformly bounded support factors and test oscillations the local weak inequality yields a bound of the form

```
|Cov(f,g)| <= C [(1+k) exp(-omega k/(e²q_n))
                          + epsilon^(omega/(q_n+2 omega))].
```

The constant depends on the two support counts, oscillations and omega, uniformly in the volume. This quantifies the correlation-error floor at a nonzero defect rather than claiming a spectral gap there. At epsilon=0 use the original time choice. It also proves the fixed-physical-distance regulator implication in W5.

## 5. Continuum scope and qualification

The lattice transfer inference from a vanishing global defect at each fixed regulator is valid using the source's local continuous positive-time observables, torus limits, reflection positivity and spectral support inference. The time exponent at that regulator is omega/(e² q_n n), and the source continuum argument can then use its renormalized lattice representatives with no new uniformly bounded-observable requirement.

For the local-defect route, the physical width assumptions imply uniformly bounded s_f,s_g and, at fixed physical delay, uniformly bounded k and chosen tau. If the ordered limits make epsilon vanish, the defect term disappears at each fixed delay. The residual estimate yields the stated lower spectral support m via positivity and density. This argument needs the bounded cutoff observations to be continuous invariant functions, or a justified extension of (4) and the local-oscillation estimate to the actual chosen versions. The note states continuity in Section 4.2, so this is a qualification to carry explicitly into the description of the representatives in Section 5. It also requires the stated dense centered OS subspace and actual separated limit equalities (including the vacuum subtraction); it is not a proof for arbitrary renormalized words of diverging cutoff sup norm.

I find no algebraic or finite-speed error under these hypotheses. Most importantly, neither R475's local gradient estimate nor rare-event probabilities establish the weak *block* resampling inequality (4). Propagation of a local oscillation defect through actual conditional means is a further problem. A sufficient future estimate would control the coarse local oscillations of F=E[f|c] by a positive matrix applied to the fine local oscillations, with an operator norm bounded uniformly in volume and scale after including the cube normalization factors. W5 assumes no such estimate, correctly.

The extra finite-defect bound and the continuity qualification above are independent derivations/checks. Neither changes the research status of the compact Wilson weak inequality or of the physical mass-gap problem.
