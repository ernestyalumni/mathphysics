# Exact one-rim higher-spin character control

D1 section 5.2 calls for cap-two and cap-five one-rim checks
before the full higher-spin streamed contractions. This packet
uses only character fusion and class averaging, independent of
the general spin-matrix and Cartesian programs. It is a CPU
mathematical control, without a full-corner sign or continuum claim.

Let h_n=(n+1)alpha_n^3 and X_n=chi_n(x). Integrating the
one nonshared temporal frame in D0 gives

    H_g(Y) = sum_(n<=K) h_n chi_n(g^-1 x Y^-1).

For n,m let R(n,m)={|n-m|,|n-m|+2,...,n+m}. The normalized
central integral of a translated character multiplies it by
the corresponding central coefficient. Character fusion
chi_n chi_m=sum_(r in R) chi_r yields, exactly,

    M = sum_n h_n alpha_n beta_n X_n
    Z = sum_nm h_n h_m beta_n beta_m sum_R alpha_r X_r
    U = sum_nm h_n h_m alpha_n alpha_m sum_R beta_r X_r
    V = sum_nm h_n h_m sum_R alpha_r beta_r X_r.

For the rotated moments, average the single Y over conjugation.
Schur's lemma gives
P chi_n(A Y^-1) = chi_n(A) chi_n(Y)/(n+1). Moreover the
magnetic integral of chi_n(Y) chi_m(Y) is
J_nm=sum_(r in R) (r+1) beta_r. Thus

    U0 = sum_nm h_n h_m alpha_n alpha_m X_n X_m J_nm
                  / ((n+1)(m+1))
    V0 = sum_nm h_n h_m J_nm sum_R alpha_r X_r
                  / ((n+1)(m+1)).

The latter averages the same g in both replicas. The sign
and orientation of the noncentral ancestor follow from its
quaternion scalar and character recurrence chi_0=1,
chi_1=2*x0, chi_(n+1)=2*x0*chi_n-chi_(n-1).
For a single rim, subsequent simultaneous conjugation of
all outputs is just ordinary class averaging. These formulas
do not replace the common rotation in a multi-rim contraction.

## Exact acquisition

Use K=2 and K=5 in that order. Regimes K=2 haar,
formal-haar, formal-formal; K=5 haar and formal-haar.
Both c0=1; nonzero coefficients vanish under Haar;
formal alpha_n=1/(n+1)^2 and beta_n=1/(2n+1).
Intermediate r up to 2K are retained. Fixtures in order
flat (1,0,0,0), collinear (0,1,0,0), rational
(1,2,2,4)/5. All are unit quaternions.

CSV header K,regime,subset,fixture,moment,numerator,denominator.
Subset 12, moments M,Z,U,V,U0,V0 in order, 90 rational rows.
Same keys independently evaluated by the Cartesian reader
(cap-five Haar-magnetic closed formula is a supplemental
control if an independent full Cartesian expansion is
infeasible). No rounding. Predict all exact rows agree,
Haar temporal gives every moment 1, Haar magnetic gives
M=Z=1 and the four D0 closed character sums. Deliberately
delete the highest shared channel r=2K in the n=m=K flat
formal-Haar V0 term: the lost coefficient must exactly equal
alpha_K^6 alpha_(2K)(2K+1)>0. No assertion on positivity
of formal central laws or physical all-spin estimates.

Freeze source and both independent readers before execution;
one nice-19 CPU for each, 60s/128MiB. No GPU, no new
physical coupling or fixture choice. Retain failures.
