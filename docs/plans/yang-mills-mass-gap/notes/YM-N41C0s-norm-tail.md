# YM-N41C0s — Norm-level cutoff allowances for the connected row

**Status.** Conditional paper consequence of the full-spin post-radial bounds in N41C0r (653b4491b), their independent exact arithmetic (8248a4b79), N41's common-frame ANOVA, the verified finite cap-one budget (94a89b22c), and the proposed color-covariance refinement N41Q (5630aabf8). This sharpens the sufficient cap-two uniform tests. The cap-two tests and its physical fourth moments have yet to be established.

## 1. Orthogonal components

Work throughout with the true probability laws of the shared frame g and the magnetic chords Y, at the fixed isotropic benchmark. Let H be the full fixed-ancestor row before the shared-frame integral, H_K its rim cutoff using the exact physical coefficients, M = E H and M_K = E H_K. Put h = sqrt(B_TT) and m = m_T, with B_TT and m_T from C0r. Uniformly in the ancestor, C0r proves

\[
 \|H-H_K\|_{L^2(g,Y)}\le h,\qquad
 |\mathbb E_Y(H-H_K)(g)|\le m,\qquad M\ge L=14/25.
\]

Hence M_K>0 if m<L, even when the truncation has no pointwise sign. No change of the probability law is needed for this argument. Rounding the finite coefficient tables is a separate input; the finite ratios used below must be enclosed for the exact finite K law, with their rounding allowance paid.

Let E_g and E_Y be partial expectations on this product Hilbert space, and P the simultaneous output-conjugation average. The projections E_g(1-E_Y), (1-E_g)E_Y, (1-E_g)(1-E_Y) and their compositions with P give precisely the orthogonal ANOVA components in N41. All are contractions. For an associated nonnegative normalized squared norm v (one of e^0,e,u,w^0,w), denote its finite-cutoff analogue by v_K. The unnormalized difference of its projected vectors is at most h; for u it is at most m, because the vector is obtained by subtracting the g-mean of the Y-expectation. Dividing by the true mean and using M_K/M <= 1+m/L gives

\[
 \sqrt v\le (1+m/L)\sqrt{v_K}+t/L,\qquad
 t=\begin{cases}m,&v=u,\\h,&v=e^0,e,w^0,w.\end{cases}                   \tag{1}
\]

This pays the omitted spin error at the level of a projected Hilbert norm. In contrast to testing a raw linear combination of independently enclosed pair moments, it preserves the exact cancellations between the ANOVA terms and uses no subtraction of nearly equal uncertain quantities.

For a proposed full-spin upper v_* with sqrt(v_*)>t/L, it is sufficient to test

\[
 v_K\le\left(\frac{L\sqrt{v_*}-t}{L+m}\right)^2.        \tag{2}
\]

Directed rational choices of the right side can be made before the finite moment acquisition.

## 2. Explicit cap-two sufficient tests

The C0r independent arithmetic table at 8248a4b79 has, for K=2,

\[
 h<.002078,\qquad m<.000424.
\]

All decimals in the following bounds are rational. For the existing relaxed cap-one allocation, (1) gives the indicated conservative full-spin bounds if **the same finite inequalities are independently proved at cap two**.

| Component | Sufficient exact cap-two upper | Full-spin upper from (1) |
|---|---:|---:|
| e^0 | .03 | .032 |
| e | .04 | .042 |
| u | .06 | .061 |
| w^0 | .025 | .027 |
| w | .22 | .224 |

For checking the square roots on the left use respective ceilings .173206, .2, .244949, .158114, .469042.

The physical joined variance expression of N41 allows unequal corners. For the mixed term in its numerator, apply Cauchy--Schwarz between the two corners' two color amplitudes. If e^0<=E0 and e<=E, then the square of each amplitude is at most the maximum of x^2+(E-x)^2/3 over x in [0,min(E0,E)]. Convexity reduces the maximum to its two endpoints; likewise for w. With the full-spin bounds in the table these amplitudes are below .033 and .130. Each unmixed axis amplitude is below .179+.041=.220 because .179^2>.032 and .041^2>.061*.027. The joined relative variance is consequently below

\[
 \frac{2(.220)^2+(.163)^2}{(.939)^2}<.14.               \tag{3}
\]

The N38k common-return diameter bound then permits q=.24, since .14/(1-3*.14+.14^2)<.24.

The original N38k allocation is also sufficient with *these norm-level* cap-two allowances:

| Component | Sufficient exact cap-two upper | Full-spin upper from (1) |
|---|---:|---:|
| e^0 | .045 | .0467 |
| e | .09 | .0924 |
| u | .05 | .0505 |
| w^0 | .07 | .0722 |
| w | .22 | .2239 |

Use square-root ceilings .212133, .3, .223607, .264576 and .469042, respectively. The e and w color amplitudes are strictly below .0537 and .1294 by the same endpoint argument. The two axis amplitudes are strictly below .2162+.0604=.2766. Thus

\[
 \frac{2(.2766)^2+(.1831)^2}{(.9495)^2}<5/24.           \tag{4}
\]

This permits q=1/2. It is a prospective gain in the cutoff budget, not a revision of the failed N38k cap-one u test or evidence that the cap-two version of that test passes. Both tables require only separately certified finite ratios and their own rounding charges.

## 3. Fourth-moment allowance using a Schatten norm

The Q criterion's mixed color quantity is T = ||Qbar||_HS^2. For its unnormalized version let b(g)=H(g,.)-E_Y H(g). Define the operator A from L^2(g,r) to centered L^2(Y) by

\[
 Af=\int U_r b(g)f(g,r)\,d\nu(g)dr .
\]

The Haar variable r is common to the three output chords. The operator is Hilbert--Schmidt, with AA*=M^2 Qbar. Accordingly ||A||_{S4}=M T^{1/4}. Define A_K with the exact finite coefficient row on the same laws. The unitarity of U_r and the contraction 1-E_Y give

\[
 \|A-A_K\|_{S4}\le\|A-A_K\|_{S2}
 =\left(\int\|b(g)-b_K(g)\|^2\,d\nu(g)\right)^{1/2}\le h.
\]

The triangle inequality in the Schatten-four norm yields the uniform bound

\[
 T^{1/4}\le (1+m/L)T_K^{1/4}+h/L.                     \tag{5}
\]

Replace A by PA to obtain exactly the same estimate for the invariant-color fourth moment T_0. There is no expansion into sixteen unsigned pointwise fourth-product errors. For the invariant fluctuating covariance R_0, replace b by (1-E_g)b and compose with P. Its upper norm estimate is identical. One can use a verified finite operator or Schatten-four norm for that covariance directly, thereby avoiding an uncertain difference T_0-(e^0)^2.

Equations (1) and (5) retain the physical common conjugation and the original central laws. They rely on the C0r norm error, rather than its comparatively larger mixed raw-moment allowance. They can be applied as soon as the relevant finite-moment uniform certificates and their coefficient rounding errors are independently obtained. They give no new full-spin sign without those certificates, nor any physical-scale or continuum conclusion.

## 4. Paper arithmetic check

All directed comparisons in Section 2 reduce to rational squares: for each finite upper v_K and listed ceiling c, verify c^2>=v_K and ((1+m/L)c+t/L)^2<v_*, with h=.002078 and m=.000424. The endpoint amplitude comparisons and (3)--(4) are then exact rational inequalities. They can be checked independently without a contraction, simulation, or undisclosed model call.

