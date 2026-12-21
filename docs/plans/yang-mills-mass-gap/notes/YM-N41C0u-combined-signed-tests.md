# YM-N41C0u — Three combined signed tests for the connected row

**Status.** Paper reduction using N41 (16), the mean and norm bounds of C0s, and the actual-return row diameter lemma of N38k. The three finite cap-two inequalities below are additional prospective tests fixed before the all-ancestor cap-two moments. No uniform physical sign has been obtained from these tests.

The five individual uniform bounds can lose correlations between the corner's invariant and noninvariant responses. The following criterion tests three linear combinations of the same six raw moments and keeps the original common rotation.

## 1. Mixed and axis bounds

Use the N41 notation for each corner C: u, e^0, e, w^0, w, and put e^perp=e−e^0 and w^perp=w−w^0. These quantities are exact nonnegative orthogonal component energies under the true central law. Set gamma=3/5 and

    ell_C = e_C^0 + w_C^0 + gamma(e_C^perp+w_C^perp).

For distinct actual ancestors A,B, the mixed terms B and J in N41 (16) satisfy

    B <= sqrt(b_A b_B),    b_C=e_C^0+gamma e_C^perp,
    J <= sqrt(j_A j_B),    j_C=w_C^0+gamma w_C^perp.

For example B²=e_A^0 e_B^0+e_A^perp e_B^perp/3 <= b_A b_B because gamma²>1/3 and all terms are nonnegative. The same argument applies to J. Cauchy–Schwarz for the two resulting terms gives (B+J)² <= ell_A ell_B.

If u_C<=U_* uniformly, then the axis contribution for A satisfies

    (sqrt(e_A^0)+sqrt(u_B w_A^0))²
      <= (1+lambda)e_A^0+(1+1/lambda)U_* w_A^0 = a_A

for any lambda>0. For B the same estimate holds with A and B interchanged. This uses the actual two-corner formula and allows unequal corners and relative rotation.

If ell_C<=L_* uniformly, then ell_A ell_B <= L_*(ell_A+ell_B)/2. Define

    S_C = 2 a_C + L_* ell_C.

Consequently N41 (16) gives the bound e_joint <= (S_A+S_B)/(2(1−U_*)²). In particular it is sufficient to bound just u, ell, S uniformly on an individual corner.

## 2. A prospective isotropic cap-two allocation

Choose U_*=.075, L_*=.25, lambda=1/4. For the full-spin quantities the three sufficient conditions are

    u <= .075,   ell <= .25,   S < 1369/7680 = (5/24)(1−.075)².

By N38k this gives a strict q=1/2 true-return row comparison for the full connected six-face graph at the specified fixed coupling.

To pass from exact finite cap-two quantities to the full-spin ones, apply the C0s norm estimate to weighted orthogonal ANOVA projections. The weights on the four components (e^0,e^perp,w^0,w^perp) are (1,gamma,1,gamma) for ell, and (2.75,.15,1,.15) for S. Their largest weights are 1 and 2.75 respectively. Thus the difference of the corresponding unnormalized projected norms is at most h for ell and sqrt(2.75)h for S. The mean error m and L=.56 remain unchanged. The u norm still costs m. For all three the full norm upper is (1+m/L) times the finite norm plus its indicated difference divided by L.

It suffices to prove the finite cap-two bounds

    u_K <= .074,   ell_K <= .245,   S_K <= .171.

Use rational upper square roots .272030, .494975, .413522 of these finite bounds and 1.659 for sqrt(2.75). Their C0s propagated squares are respectively below .075, .25 and 1369/7680. Each inequality is an exact rational square comparison using h=.002078 and m=.000424, including 1.659²>2.75. The third test is a coupled linear budget, not a requirement that each of the five separate thresholds pass.

## 3. Directed raw polynomial tests

With the usual six raw moments (M,Z,U,V,U0,V0) and normalized finite ratios at the exact cap, we have the identities

    ell_K = (.6 V + .4 V0 − Z)/M²
    S_K   = (1.75 U0 + .85 V0 + .15 V − Z)/M² − 1.75.

Here the raw U is a moment, and U_* above is the fixed bound on u. These identities follow by substituting the N41 signed ANOVA ratios, keeping their cancellations. Therefore the sufficient tests are polynomials of the same degree as the original five:

    (1+.074)M² − Z >= 0,
    .245 M² + Z − .6 V − .4 V0 >= 0,
    (1.75+.171)M² + Z − 1.75 U0 − .85 V0 − .15 V >= 0.

For a uniformly rounded table with absolute error epsilon=2e−14 on each raw moment, lower tests replace M² by (M−epsilon)² and subtract epsilon, 2 epsilon, and 3.75 epsilon respectively. The companion upper replaces M² by (M+epsilon)² and adds those charges. Positivity of M−epsilon follows from C0s true finite mean at least .559576 and the rounding bound. The exact rational test can use the same signed chart and simplex verifier; no increase in degree, moment order, or independent variable dimension is needed.

Should these three uniform finite tests pass independently, the stated full-spin fixed-graph q=1/2 criterion follows even if one of the prior five-component allocations fails. A failed test is a failure of this sufficient test only. The spatial gluing and running physical scale remain separate open problems.
