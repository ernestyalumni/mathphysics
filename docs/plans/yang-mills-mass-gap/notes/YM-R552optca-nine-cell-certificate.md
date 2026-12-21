# YM-R552optca. A full-cube certificate at side nine

**Status.** New rational paper certificate, separate from R552optc. Awaiting independent review. The R552optc primary arithmetic checker remains frozen on its original three cases, with no result assumed. No computation or measurement was run for this supplement.

## 1. Claim and normalization

In the Gram setting of R552optc, let the full-cube side in cells be r=9, with the same overlapping update geometry and far commutation. Put

    R=10, delta=5/101, c=96/101,
    kappa=(275/303)^4,
    A=22/25, d0=147/200, B=107/200, epsilon=1-A=3/25.

Here A is a scalar coefficient of the identity, not the heat-bath generator, which we denote by L=sum_i Q_i in this note. The parabolic profile w, its correlations a_j and C_d, the exact reduced loss A_j=(1-a_j)/delta, and the weighted patch estimate are precisely as in R552optc Section 2 with this value of R. If the patch gate is g>0 with weak variance defects e_b osc(u)^2, that estimate is

    sum_d C_d G_d >= kappa g D - (g kappa/r^4) sum_b e_b osc(u)^2,
    D=G_0=sum_i ||Q_i u||^2.

We prove

    ||L u||^2 >= [(kappa g - B - epsilon)/A] D
                - [g kappa/(A r^4)] sum_b e_b osc(u)^2.          (1)

Thus one full-cube gate suffices if

    g > (131/200) (303/275)^4.

This exact threshold is strictly less than 97/100: 275/303>907/1000 and (97/100)(907/1000)^4>131/200. It is attainable within the abstract admissible interval g<=1. The actual law's gate and the additional free-box variance input remain unknown. The previous lower obstruction through r=5 from R552opt remains in force.

## 2. Positive Fourier measure with the altered coefficient

Set B_0=B and B_s=(A-c^s)/d0^s for 1<=s<=4, and do not impose positivity of the individual Walsh moments B_s. On signs e in {+-1}^4 use

    p_e=2^(-4) sum_(S subset of [4]) B_|S| product_(i in S) e_i.

As in R552optc, spreading each p_e equally over the angle choices with cos(k_i)=e_i d0 gives a finite positive angular measure if the 16 p_e are nonnegative. In terms of x=1/d0 and j=#{i:e_i=-1}, the required inequality is

    B+epsilon >= f_j(cx)-A f_j(x),
    f_j(t)=(1-t)^j(1+t)^(4-j).                                  (2)

In this fixture,

    1.360 < x=200/147 < 1.361,
    1.293 < cx=19200/14847 < 1.294.

For j=0 use f_0(cx)<(2.294)^4<27.71 and f_0(x)>(2.360)^4>31. The right side of (2) is less than 27.71-0.88(31)=0.43. For j=1 rewrite it as

    A(x-1)(1+x)^3 - (cx-1)(1+cx)^3
      < 0.88(0.361)(13.163) - 0.293(12.056) < 0.655,

using (2.361)^3<13.163 and (2.293)^3>12.056. For j=2 or 4, f_j is nonnegative and increasing for t>1, and f_j(x)<1; hence the right side is at most epsilon f_j(x)<0.12. For j=3, f_3(cx)<0 and its entire right side is at most A(x-1)^3(1+x)<0.12. All bounds are literal rational inequalities and B+epsilon=0.655. This proves positivity of the finite angular measure, including the all-plus and all-minus patterns.

Its Fourier moments are

    b_d=B_s product_mu T_|d_mu|(d0),
    s=number of odd coordinates of d,

where T_j is the Chebyshev polynomial. This follows from Walsh inversion and averaging the independent angle signs. In particular b_0=B and b_d=A-C_d on every nonzero adjacent offset. These exact adjacent identities hold even where the signed Fourier moment is negative.

## 3. All far coefficients

We now prove b_d<=A-C_d for every far offset, including arbitrarily large lags. The only sign facts needed are

    0<v=T_2(d0)=1609/20000<0.081,
    |T_3(d0)|<=d0, T_4(d0)<0, T_6(d0)<0,
    |T_j(d0)|<=1 for every j.

They follow from T_3=d0(4d0^2-3), T_4=2v^2-1, and T_6=4v^3-3v. Since 0.950<c<0.951, direct bounds on (A-c^s)/d0^s show

    B_1,B_2<0,   |B_1|,|B_2|<1/10,
    B_3,B_4>0,  B_3,B_4<1/4.

For the upper bounds one may replace c by 0.950 in B_3 and B_4, and c by 0.951 in the magnitudes of B_1 and B_2; all resulting rational comparisons retain strict margins.

From the exact loss formula R552optc (2),

    1-a_2=17/101,
    A_3>6.5, A_4>10, A_5>13, A_8>19.

Here A_j denotes reduced autocorrelation loss, not a power of the scalar A. For example A_3>9-240/99>6.5, A_4=16-600/99+1020/4950>10, A_5=25-1200/99+3120/4950>13, and A_8=64-5040/99+32760/4950>19. Monotonicity of a_j holds by the interval correlation argument of R552optc, and a_j=0 for j>=9. Consequently

    A-a_2 = 17/101-0.12 > 0.048,
    A-a_3 > 0.20,
    A-a_4 > 0.375,
    A-a_5 > 1/4,
    A-a_8 > B,
    A-a_4^2 > 2(50/101)-(50/101)^2-0.12 > B.

The last inequality follows by monotonicity of 2t-t^2 on 0<=t<=1, with t=1-a_4>50/101.

The far case split is exhaustive.

* If s=3 or 4 and all odd absolute coordinates are at most three, then |b_d|<=B_s d0^s=A-c^s and C_d<=c^s. If any odd absolute coordinate is at least five, |b_d|<1/4 and C_d<=a_5, so A-C_d>|b_d|.
* If s=1 or 2 and some odd absolute coordinate is at least three, C_d<=a_3 and |b_d|<1/10. If all odd absolute coordinates are one, a far offset must have a nonzero even coordinate. If one has absolute value two, |b_d|<(1/10)v<0.009 and A-C_d>=A-a_2>0.048. Otherwise an even coordinate has absolute value at least four, and |b_d|<1/10<A-a_4<=A-C_d.
* If s=0 and some absolute coordinate equals two, |b_d|<=Bv<0.044<A-a_2. If no coordinate has absolute value two but some has absolute value at least eight, |b_d|<=B<A-a_8. The remaining nonzero offsets have absolute coordinates in {0,4,6}. If exactly one coordinate is nonzero, b_d<0 and A-C_d>=A-a_4>0. If at least two are nonzero, |b_d|<=B and C_d<=a_4^2, which has already been paid.

The bounds are independent of the support of G. One can also check the lags outside [-(r-1),r-1]^4 directly: C_d=0 there, and positivity of the angular measure implies |b_d|<=B<A.

## 4. Exact identity and implications

At zero and at every adjacent and far offset the coefficients match in

    A sum_d G_d
       = sum_d C_d G_d + integral G_hat d sigma
                            - (B+epsilon) G_0
         + sum_(||d||_infinity>=2) (A-C_d-b_d)G_d.              (3)

As A>0, dividing (3) by A preserves the signs of every coefficient in the proof. Integrating the nonnegative symbol and using far positivity and the weighted weak patch estimate proves (1). Thus the defect coefficient is the original weighted-patch coefficient divided by A, with no omitted normalization. Interior support and the finite-window return assumptions of the underlying conditional theorem are unchanged.

The conditional claim is solely the Gram rate implication. The smallest size allowing any positive full-cube Gram certificate is now bounded between six and nine, pending independent review. None of the r=6,7,8 cases is decided here. A search over one absolute cosine can have misleading optima if some Walsh sign patterns are omitted. For example, the j=0 and j=1 constraints in (2), jointly minimized over A for fixed x and c with cx>1, already force

    B+epsilon >= (1-c)(1+cx)^3.

Indeed their intersection is A=c[(1+cx)/(1+x)]^3; the j=0 expression decreases in A, while the j=1 expression increases. This lower bound concerns this single-absolute-cosine construction and is not an obstruction for the whole Gram class. It illustrates the need to enforce positivity of every atom.

The actual induced-law weak patch gate at a fixed physical scale, vanishing defects, and the growing-box residual condition (P) are still separate prerequisites. This proof gives no estimate of the continuum Yang--Mills mass gap.

## 5. Exact arithmetic comparison

The primary exact checker was frozen at d2ade0b3dd82f1082f832201620ed0cc442c47b0. A separate Kimi-derived arithmetic reader was adapted by Codex to the declared side-nine parameters, signed target and new threshold before data (freeze 624c98f05, result a2aff3dad). Both bounded replays completed. All 16 sign masses, Walsh moments, four adjacent orbits and 490 far orbits passed. Every reported exact quantity agrees between the two reducers:

| Quantity | Exact result |
|---|---|
| Minimum sign mass | 168883593585916267/155490840970756099200 |
| Minimum finite far slack | 2131537/404000000 |
| Minimizing absolute offset | (0,0,0,2) |
| Threshold g | 1104184915011/1143828125000 |

Primary evidence is `ledger/evidence/YM-R552optca/primary-output.tsv`. The arithmetic comparison is independent of the paper proof of the identity and defect passage, for which a cross-family source review is still pending. Nothing was measured on a Wilson or comparison law.
