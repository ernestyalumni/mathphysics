# YM-R552optc. Explicit full-cube Gram certificates below side 23

**Status.** Paper proof with rational constants, awaiting cross-family review. No optimization, numerical experiment, or solver run. The certificate uses only the full-cube gate of R552opt, its Fourier positivity and far nonnegativity. It is valid for arbitrary finite support of the Gram coefficients. It is a sufficient conditional estimate for the induced-law program, not a result about the actual Wilson gate.

## 1. Statement

Use the setting and notation of R552opt Sections 1 and 2, R552bi and R552ir. In particular,
`D = G_0 = sum_i ||Q_i u||^2`, where u is an interior bounded test on the pinned finite-range comparison law, and

    G_d = sum_i <Q_i u,Q_(i+d) u>,
    G_hat(k) = sum_d G_d cos(k.d) >= 0,
    G_d >= 0 whenever ||d||_infinity >= 2.

Only finitely many G_d are nonzero. We retain the actual comparison-law geometry, conditioning, and finite-scale returns of those notes. For the full patch [r]^4, let g be the weak conditional variance gate, with defect epsilon_b osc(u)^2 on the translate b+[r]^4. Define

    R = r+1, delta = 5/(R^2+1),
    kappa = [(5/6) R(R+1)/(R^2+1)]^4,
    B = M delta.

The following three choices give

    ||Au||^2 >= (kappa g - B) D
                  - (g kappa/r^4) sum_b epsilon_b osc(u)^2.       (1)

| r | R | M | B | kappa | Sufficient threshold for g (exact) |
|---|---|---|---|---|---|
| 13 | 14 | 221/10 | 221/394 | (175/197)^4 | 221 * 197^3 / (2 * 175^4) |
| 14 | 15 | 223/10 | 223/452 | (100/113)^4 | (223/452) * (113/100)^4 |
| 15 | 16 | 112/5 | 112/257 | (680/771)^4 | (112/257) * (771/680)^4 |

All three thresholds are below one. At r=13 the threshold is 1689627433/1875781250, strictly below 901/1000. The requirement is on a patch of fixed physical size in the *actual induced comparison law*, with defects tending to zero in the prescribed returns. At every fixed outer J the number of translates is finite. Thus a positive margin in (1) supplies (Q*) of R552opt as long as the individual weak defects have the stipulated vanishing mean. The free-box residual assumption (P) of R552ir/R552bh is unchanged. Equation (1) concerns the resampling generator, not the physical Hamiltonian.

Theorem A of R552opt still obstructs full-cube tests through side five. This result reduces the sufficient full-cube size below the previous side-23 deformed-weight criterion without using any diagonal-pair gates. The smallest possible size in the abstract Gram class remains between six and thirteen.

## 2. The parabolic product test

For z=1,...,r set p(z)=z(R-z), and zero elsewhere. Write a_j = sum_z p(z)p(z+j)/sum_z p(z)^2 for j>=0, and a_-j=a_j. In four dimensions choose the normalized real weight w(z)=product_mu p(z_mu)/sqrt(sum_z p(z)^2)^4, where the denominator means (sum of the one-dimensional p^2) squared. Thus sum w^2=1. Its autocorrelation is

    C_d = product_mu a_|d_mu|.

Convolution of symmetric, nonnegative unimodal sequences is symmetric unimodal. Here this follows by representing each sequence by a positive sum of indicators of concentric integer intervals: the correlation of two such indicators is the size of their translated overlap, nonincreasing with the absolute displacement. Consequently a_j is nonnegative and nonincreasing, with a_0=1 and a_j=0 for j>=r.

Direct finite sums give

    sum p = (R^3-R)/6,   sum p^2 = (R^5-R)/30.
    c := a_1 = 1 - delta.

Indeed putting m=R-j in the numerator of a_j gives a product A(A+jR) with A=z(m-z). For 0<=j<=r,

    a_j = [(R-j)^5-(R-j)+5jR((R-j)^3-(R-j))]/(R^5-R),
    A_j := (1-a_j)/delta
         = j^2 - j(j^2-1)R/(R^2-1)
               + j(j^4-1)/(5R(R^2-1)).                        (2)

The coefficient of D from the rank-one patch inequality is

    (sum w)^2/r^4 = kappa.

Let S = sum_d C_d G_d. R552opt's weighted patch estimate applies even with a weak variance defect. To see the normalization, let A_b=sum_z w_z Q_(b+z) and let u_b^circ be u centered given the exterior of the patch union. Since <A_b u,u>=<A_b u,u_b^circ>,

    sum_b ||A_b u||^2
      >= 2t (sum w) D - t^2 sum_b ||u_b^circ||^2.

Use g sum_b ||u_b^circ||^2 <= r^4 D + sum_b epsilon_b osc(u)^2 and optimize t=g(sum w)/r^4. For g>0 the result is

    S >= kappa g D - (g kappa/r^4) sum_b epsilon_b osc(u)^2.       (3)

The cases of interest have g>0. No operator gap on an individual patch in the presence of a defect is assumed.

## 3. A finite positive Fourier measure

Fix the rational number d0=381/500. We realize a finite positive, even measure sigma on the four-dimensional angular torus, whose moments are b_d=integral cos(k.d) d sigma. The symbol argument d in b_d is a vector, whereas d0 is a fixed scalar. Define for s=1,...,4

    B_s=(1-c^s)/d0^s,    B_0=B=M delta.

On signs e=(e_1,...,e_4) with e_i=+-1 assign mass

    p_e=2^(-4) [ B_0 + sum_(nonempty S subset of [4])
                               B_|S| product_(i in S) e_i ].

We show p_e>=0. Put x=1/d0=500/381 and j=#{i:e_i=-1}. If f_j(t)=(1-t)^j(1+t)^(4-j), the numerator in p_e is B+f_j(x)-f_j(cx). The interval [cx,x] lies in (1,infinity). For j=0,2,4, f_j is nondecreasing there. For j=3,

    -f_3'(t)=(t-1)^2(2+4t),   x max_([cx,x]) (-f_3') < 1.

For j=1 use the exact expansion

    [f_1(cx)-f_1(x)]/delta
      = x(1+x)^2(4x-2) - 6(x^3+x^4) delta
                  +(2x^3+4x^4) delta^2 - x^4 delta^3.           (4)

The elementary bounds 1.312<x<1.313 imply
x(1+x)^2(4x-2)<22.85, x^3+x^4>5.20 and 2x^3+4x^4<17 (these are rational inequalities). For R=14,15,16, respectively, use the following rational lower and upper bounds on delta:

| R | lower | upper | Upper bound in (4) |
|---|---|---|---|
| 14 | 253/10000 | 254/10000 | 22.85 - 31.2(0.0253) + 17(0.0254)^2 < 22.1 |
| 15 | 220/10000 | 222/10000 | 22.85 - 31.2(0.0220) + 17(0.0222)^2 < 22.3 |
| 16 | 194/10000 | 195/10000 | 22.85 - 31.2(0.0194) + 17(0.0195)^2 < 22.4 |

This proves all 16 masses are nonnegative. For every sign pattern, spread its mass equally over the angle choices satisfying cos k_i=e_i d0, with either sign of k_i in each coordinate. The resulting sigma has total mass B. By Walsh inversion, the expectation of a product of s distinct signs with respect to these masses is B_s. Conditional on the sign pattern, the independent angle signs remove every sine term. Writing T_j for the Chebyshev polynomial with T_j(cos t)=cos(jt),

    b_d = B_s product_mu T_|d_mu|(d0),
    s = number of odd coordinates of d.                         (5)

In particular b_0=B, and for d in {-1,0,1}^4 other than zero,

    b_d = 1-c^s = 1-C_d.

Because sigma is positive, sum_d b_d G_d = integral G_hat(k) d sigma(k) >= 0. The construction does not require positivity of an approximate interpolation of a Fourier symbol.

## 4. Check of every far coefficient

We prove

    b_d <= 1-C_d whenever ||d||_infinity >= 2.                  (6)

This includes offsets beyond the autocorrelation support and beyond any fixed finite cutoff of the Gram array. Use |T_j(d0)|<=1 for all j. The small exact Chebyshev facts needed are

    v=T_2(d0)=20161/125000,    0.16<v<0.17,
    |T_3(d0)| <= d0,         (T_3=d0(4d0^2-3)),
    -19/20<T_4(d0)=2v^2-1<0,
    -19/20<T_6(d0)=4v^3-3v<0.

For example 2(0.16)^2-1 > -19/20, and 3v<0.51. Also d0^4>1/3. We split by parity and absolute coordinates.

* At least one odd coordinate and every odd coordinate has absolute value at most three. Apply |T_1|=d0, |T_3|<=d0 and |T_even|<=1 in (5). This gives |b_d|<=B_s d0^s=1-c^s. Monotonicity of a_j gives C_d<=c^s. This proves (6).
* At least one odd coordinate has absolute value at least five. Since B_s<12 delta (use 1-c^s<=s delta, s/d0^s<=4/d0^4<12), |b_d|<12 delta. Meanwhile C_d<=a_5. Formula (2) gives A_5>=25-120(14/195)>16, using the decreasing function R/(R^2-1). This proves (6).
* All coordinates even, at least one absolute coordinate equals two. Then |b_d|<=Bv and 1-C_d>=1-a_2. The exact comparisons are

      R=14: A_2=25/7     > (221/10) v,
      R=15: A_2=18/5     > (223/10) v,
      R=16: A_2=29/8     > (112/5) v.

* All coordinates even, none of absolute value two, at least one of absolute value at least eight. Formula (2) gives A_8>=64-504(14/195)>27. Hence 1-C_d>=1-a_8>27 delta>B>=|b_d|.
* Remaining even, nonzero vectors have absolute coordinates in {0,4,6}. If exactly one coordinate is nonzero, then b_d<0. If at least two are nonzero, |b_d|<B(19/20)^2 and C_d<=a_4^2. Here (1-a_4^2)/delta=2 A_4-delta A_4^2. The following rational bounds from (2) prove the claim:

| R | Bounds on A_4 | Lower bound on (1-a_4^2)/delta | M(19/20)^2 |
|---|---|---|---|
| 14 | 11.76 < 5354/455 < 11.77 | 2(11.76)-0.0254(11.77)^2 > 20 | <20 |
| 15 | 12 < A_4 < 12.05 | 24-0.0222(12.05)^2 > 20.7 | <20.7 |
| 16 | 12.28 < 4177/340 < 12.29 | 24.56-0.0195(12.29)^2 > 21.6 | <21.6 |

The five cases are exhaustive. In particular they do not replace the unknown tail of G by a bounded number of far coefficients.

## 5. Exact Gram identity and scope

For every even finitely supported array G,

    sum_d G_d
       = sum_d C_d G_d + integral G_hat d sigma - B G_0
           + sum_(||d||_infinity>=2) (1-C_d-b_d) G_d.           (7)

At d=0 use C_0=1 and b_0=B. At nonzero adjacent d the coefficient is one by (5). All remaining coefficients match by definition. The last term is nonnegative by the full far nonnegativity and (6), and the Fourier term is nonnegative. Equations (3) and (7) prove (1). In the normalized exact relaxation of R552opt this is a dual certificate with a positive margin whenever the listed g-threshold holds. No dual attainment, finite support common to all admissible arrays, or optimality of the certificate is assumed.

The proof only uses a single full-cube shape and its signed-weight variance form. Its benefit is a finite explicit target for the actual induced law without the corner-pair gates whose Gaussian mesh behavior is unclear. The cell side in physical units can still be chosen as in R552bi and R552ir. In the actual comparison law one must verify the g gate and vanishing mean defects, together with the distinct free-box variance input (P), before invoking their ordered-limit and physical-spectral reductions. The present proof does not estimate those inputs, the running coupling, or a Yang--Mills mass.

## 6. Next work

1. Independent paper review of the finite positive Fourier measure, all far cases and (7). The rational check interface is in the ledger of this packet. No computed evidence has yet been produced.
2. If lower gate values are needed, optimize the same product profile or generalize sigma to multiple absolute cosine values. For a finite candidate patch and angular distribution, enforce exact adjacent coefficient equality and all far inequalities. With a finite atom set, positive masses and nonnegative PSD weighted patch mixtures are convex variables. The unbounded far region must still be covered analytically, e.g. where C_d=0 use sigma mass <=1; enumerate the finite remaining range rigorously. Do not infer a general dual certificate from a numerical optimum.
3. A finite-support adversary that passes g=1 at sides 6 through 12 would further raise the lower obstruction. Failure of a fixed-support search does not exclude a gapless adversary with larger support. The exact infimum may have no attained finite-support minimizer.

The next mathematical target on the induced law is still a cutoff-uniform weak patch inequality and (P), with explicitly controlled defects. A Gaussian or product-law pass is a calibration, not evidence that the running Wilson law satisfies the gate.

## 7. Exact arithmetic replay

The primary checker was frozen at 2c9c4394ba263d40ea4ce58e2b3a30a6bc7ce036 before execution. An independent Kimi-family reducer was frozen at 0923449f7 from generic definitions before data. Both exact rational replays returned success. The independent result is at d19f9c8b8 (YM-R552optcr). The primary output is `ledger/evidence/YM-R552optc/primary-output.tsv`.

All 48 masses passed the nonnegativity check, and all distinct-sign Walsh identities, four adjacent orbits per R and 7,245 distinct far orbits passed. The independent and primary counts, minimum masses, minimum far slacks and thresholds agree exactly at every R. The primary minimum far slack occurs at absolute offset (0,0,0,2) in all three cases.

| R | Far orbits | Minimum finite far slack | Threshold g |
|---|---:|---|---|
| 14 | 1815 | 60933/344750000 | 1689627433/1875781250 |
| 15 | 2375 | 4097/56500000 | 321766031/400000000 |
| 16 | 3055 | 7593/32125000 | 9624594231/13363360000 |

The finite replay excludes the all-zero vector from its far checks. Beyond the autocorrelation support, |b_d|<=B<1 follows by positivity of the angular measure. The coefficient identity and passage from the weak variance inequality are paper arguments, separate from the arithmetic replay. No actual-law patch gate was computed. This replay checks the constants, not the physical infrared premise.
