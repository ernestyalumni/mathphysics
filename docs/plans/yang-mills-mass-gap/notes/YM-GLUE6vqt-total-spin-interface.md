# YM-GLUE6vqt. Total-spin truncation using the hidden transverse cycle

## Result

For the isolated diagonal neighbor of GLUE6lq, the four hidden interface links form a four-cycle. Conditional independence of opposite links gives extra character suppression in the exact hidden-only integral. At \(\beta=11949/5000\), keeping all multi-indices with total twice-spin at most 24 yields the pin-uniform relative row-kernel estimate
\[
          |F_y(D)-F_y^{[24]}(D)|<.0036\,F_y(D).                  \tag{1}
\]
This gives the Wilson-smoothed prior and odds comparison of GLUE6vq with \(R=2509/2491\), improving its degree-10 per-link error budget. The real source harmonic feature count falls from \(65,554,433,296\) to \(9,524,671,260\). A total cutoff of 23 gives the weaker relative bound .023 with \(6,201,063,765\) features. These counts remain prohibitive for storing arbitrary dense feature Gram matrices.

All numerical inequalities and combinatorial counts below are symbolic rational bounds and hand arithmetic, not executable tail computations, measurements, or sampled estimates. **Prospective mathematical result, pending independent review.** Source dependencies are GLUE6lq (8f8887177) and GLUE6vq (3c33dd508), using the exact four-crossing-plaquette geometry and the GLUE6o harmonic normalization (9bd65607e).

## 1. All-pin character suppression from the two hidden colors

Keep the normalization of GLUE6vq, so
\[
 F_y(D)=E_{B_{z,y}}\prod_{i=1}^4 K_\beta(D_i\cdot\Xi_i),\quad
 K_\beta(s)=e^{\beta s}/Z_\mathrm{tilt}(\beta)
     =\sum_{j\ge0}(j+1)\rho_j(\beta)U_j(s),\quad
 \rho_j(r)=I_{j+1}(r)/I_1(r).
\]
The hidden-only Wilson law uses the actual 56 hidden-only plaquettes, not the conditional law after inserting the shared factors. Here \(j\) is the usual twice-spin. The quartet \(\Xi_i\) consists of the four transported hidden \(x\)-links. Color them black and white on their transverse four-cycle. Conditional on the other 12 hidden links and one of these colors, the two links of the opposite color are independent. This follows because no plaquette contains both opposite \(x\)-links. Each conditional field has length at most \(5\beta\) because the shared face is absent. The fixed pin transport to \(\Xi_i\) preserves the form and length of its spherical tilt.

For all \(n\ge1\), the Bessel ratio \(R_n(r)=I_{n+1}(r)/I_n(r)\) is the mean axial coordinate for the sphere of dimension \(2n+1\) in ambient dimension \(2n+2\) tilted by \(e^{rs}\). For example integrating its axial Haar density proportional to \((1-s^2)^{n-1/2}\) termwise gives the tilt normalizer proportional to \(r^{-n}I_n(r)\). Its logarithmic derivative is \(R_n(r)\). The derivative is the axial variance, so \(R_n(r)\) increases with \(r\). Integration by parts in the same axial density gives
\[
 R_n'(r)=1-R_n(r)^2-(2n+1)R_n(r)/r>0.                            \tag{2}
\]
Thus \(\rho_j(r)=\prod_{n=1}^jR_n(r)\) is increasing with \(r\) for every \(j\ge1\); \(\rho_0=1\). Values at zero follow by limits.

The zonal harmonic convolution identity of GLUE6o gives the conditional mean of \(U_j(D_i\cdot\Xi_i)\) under a tilt of length \(r\) about axis \(A_i\) as \(\rho_j(r)U_j(D_i\cdot A_i)\). Since \(|U_j|\le j+1\), its absolute mean is at most \((j+1)\rho_j(5\beta)\). Conditional independence of one color and absolute character bounds for the other color therefore give the exact multi-index estimate
\[
 \left|E_B\prod_i U_{j_i}(D_i\cdot\Xi_i)\right|
 \le\prod_i(j_i+1)\,
     \min\left(\prod_{i\in\mathrm{black}}\rho_{j_i}(5\beta),
               \prod_{i\in\mathrm{white}}\rho_{j_i}(5\beta)\right).
                                                                    \tag{3}
\]
This chooses the stronger of the two separate conditional arguments. There is no assumption that all four links are conditionally independent. The minimum is bounded by the geometric mean of its arguments, giving the factor \(\prod_i\sqrt{\rho_{j_i}(5\beta)}\).

The series for each \(K_\beta\) is absolutely uniformly convergent by the termwise bound \(\rho_j(\beta)\le(\beta/2)^j/(j+1)!\). Thus the product may be expanded and integrated term by term. If \(F_y^{[N]}(D)\) retains the terms \(\sum_i j_i\le N\), (3) proves
\[
 \sup_{D,z,y}|F_y-F_y^{[N]}|
 \le\sum_{\sum_i j_i>N}
        \prod_i (j_i+1)^2\rho_{j_i}(\beta)\sqrt{\rho_{j_i}(5\beta)}.
                                                                    \tag{4}
\]
This is an absolute character-sum bound on the discarded terms; no cancellation in a signed spin expansion is invoked. Retaining the minimum in (3) instead of its geometric mean would give a potentially sharper estimate.

## 2. A rational per-spin envelope

Write \(b=\beta/2\), so \(1.427<b^2<1.428\). The Bessel recurrence
\[
         R_n(\beta)=\frac{b}{n+1+bR_{n+1}(\beta)}
]
follows from \(I_n-I_{n+2}=2(n+1)I_{n+1}/\beta\). The upper bound \(R_{n+2}\le b/(n+3)\) inserted into the recurrence for \(R_{n+1}\) gives a lower bound on that ratio. Consequently
\[
      R_n(\beta)\le \frac{b}{n+1}\,s_n,
 \quad s_n=\frac{n+1}{n+1+b^2/(n+2+b^2/(n+3))}<1 .
\]
For the hidden tilt use an upper bound \(t_n\) on \(R_n(5\beta)\) supplied by (2) and \(5\beta<12\). A rational positive \(\widehat t_n\) with
\(\widehat t_n^2+(2n+1)\widehat t_n/12\ge1\)
is such an upper bound. The following rational margins use just these inequalities. The second column is checked by replacing \(b^2\) in the numerator of the added fraction by 1.427 and in its denominator by 1.428. The last column bounds the product \(s_n\sqrt{R_n(5\beta)}\) by squaring the previous two bounds.

| \(n\) | upper bound on \(s_n\) | upper bound on \(R_n(5\beta)\) | upper bound on product |
|---:|---:|---:|---:|
| 1 | .825 | .883 | .776 |
| 2 | .901 | .814 | .814 |
| 3 | .937 | .750 | .813 |
| 4 | .957 | .694 | .798 |
| 5 | .969 | .643 | .778 |
| 6 | .976 | .597 | .755 |
| 7 | .982 | .555 | .733 |
| \(n\ge8\) | 1 | .518 | .733 |

For instance at \(n=2\) the short bound uses \(3/[3+1.427/(4+1.428/5)]<.901\), and \(.814^2+5(.814)/12>1\). Then \(.901^2(.814)<.814^2\). The last row uses the increasing coefficient \((2n+1)/12\) in the quadratic inequality and \(.518<.733^2\). All margins above are rational inequalities, including the equality in the quadratic at \(n=3\).

Replace the first three product bounds by .801 at each step. This dominates their **cumulative** products: \(.776<.801\), \(.776(.814)<.801^2\), and \(.776(.814)(.813)=.513542832<.801^3=.513922401\). Define
\[
  c_1=c_2=c_3=.801,\quad c_4=.798,\quad c_5=.778,\quad
  c_6=.755,\quad c_n=.733\text{ for }n\ge7,\qquad
  C_j=\prod_{n=1}^j c_n,\quad C_0=1.
\]
We have proved
\[
      (j+1)^2 \rho_j(\beta)\sqrt{\rho_j(5\beta)}
        \le \frac{(j+1)b^j}{j!}C_j.                            \tag{5}
\]
The factors \(c_n\) are nonincreasing. For a fixed total \(m=\sum_i j_i\), the product \(\prod_i C_{j_i}\) is maximized by balanced indices, differing by at most one. Indeed moving one unit from an index \(p\) to an index \(q\le p-2\) multiplies this product by \(c_{q+1}/c_p\ge1\). In particular for \(m\ge24\) the upper bound is \(C_6^4(.733)^{m-24}\), since all balanced indices are at least six. Here
\[
       C_6<.514(.8)(.78)(.756)=.242476416<.243,qquad
       C_6^4<.0035 .
\]

The generating function \(\sum_{j\ge0}(j+1)t^j/j!=(1+t)e^t\) gives
\[
 \sum_{\sum_i j_i=m}\prod_i\frac{j_i+1}{j_i!}
 = [t^m](1+t)^4e^{4t}
 \le \frac{4^m}{m!}(1+m/4)^4,
\]
using each falling factorial \((m)_k\le m^k\) in the binomial expansion. For \(N\ge23\), (4) is therefore bounded by the elementary one-dimensional tail
\[
       \mathcal E_N=\sum_{m>N} C_6^4(.733)^{m-24}
                         \frac{(4b)^m}{m!}(1+m/4)^4.             \tag{6}
\]

## 3. Relative error at the benchmark

As in GLUE6lq, sequential one-link expectations under the hidden-only law give the positive lower bound
\[
        F_y(D)\ge\left[\frac{Z_\mathrm{tilt}(4\beta)}
                          {Z_\mathrm{tilt}(5\beta)
                           Z_\mathrm{tilt}(\beta)}\right]^4
                         >16^{-4}.                             \tag{7}
\]
Here is an independent hand margin for the last strict inequality. Equation (2) for \(n=1\) shows \(A(r)=R_1(r)<.883\) for \(r\le12\) because \(.883^2+3(.883)/12>1\). Thus
\(\log[Z_\mathrm{tilt}(5\beta)/Z_\mathrm{tilt}(4\beta)]<.883\beta<2.111\).
The elementary series gives \(e^2<7.4\) (for instance \(e<2.72\) by summing through order six with its geometric tail), and \(e^{.111}<1000/889\) from its geometric upper bound. Their product is less than \(25/3\). Hence the ratio \(Z_\mathrm{tilt}(4\beta)/Z_\mathrm{tilt}(5\beta)>3/25\). Also \(Z_\mathrm{tilt}(\beta)<48/25=1.92\), by its positive series \(\sum_{k\ge0}(\beta^2/4)^k/[k!(k+1)!]\) at the upper argument 1.44. The terms through order three sum to \(1+.72+.1728+.020736\), the order four term is below .0015, and the geometric tail starting at order five is below .000076. Combining gives the strict ratio \(>1/16\) before taking the fourth power.

For total cutoff 24 the first term of (6) has \(m=25\). Since \(b<1.195\), \(b^5<2.44\) and \(b^{25}<87\). Its attenuation relative to the coefficient with \(b=1\) is bounded above by \(.0035(87)(.733)<.224\). Furthermore
\[
 \frac{4^{25}}{25!}(29/4)^4
       < (7.3\cdot10^{-11})(2764)
       <2.018\cdot10^{-7},
\]
using \(2^{50}<1.13\cdot10^{15}\), \(25!>1.55\cdot10^{25}\). The ratio of successive terms of (6), for \(m\ge25\), is
\[
     \frac{4b(.733)}{m+1}\left(\frac{m+5}{m+4}\right)^4<.16.
\]
Thus \(\mathcal E_{24}<1.2(.224)(2.018\cdot10^{-7})<5.425\cdot10^{-8}\). Equation (7) and \(65536<66000\) give the relative bound (1). At cutoff 23 one has \(b^{24}<73\) since \(b>1.194\) and \(b^{25}<87\). The first attenuation is now \(.0035(73)<.256\). Its coefficient with \(b=1\) is at most \((4^{24}/24!)7^4<1.093\cdot10^{-6}\), using \(2^{48}<2.82\cdot10^{14}\), \(24!>6.2\cdot10^{23}\). The successive ratios for \(m\ge24\) are below .17. Consequently
\[
            \mathcal E_{23}<1.21(.256)(1.093\cdot10^{-6}),
                \qquad 16^4 \mathcal E_{23}<.023.                       \tag{8}
\]

These bounds establish positivity of the retained **hidden-integrated** row kernels \(F_y^{[N]}\). They do not assume positivity of a total-cut character polynomial at each raw pair \((D,\Xi)\). The true hidden distribution, including its partition normalizer, was essential to (3)–(8).

## 4. Feature counts and the normalized smoothed law

For each SU(2) quaternion the degree-\(j\) real harmonic space has dimension \((j+1)^2\). For example it is the difference of the dimensions of homogeneous coordinate polynomials of degrees \(j\) and \(j-2\) in four real coordinates. The zonal character kernel uses just that degree harmonic space. The total-degree cutoff retains a sum of tensor harmonic spaces, so its feature count (including the constant) is
\[
        d_N=[t^N]\frac{(1+t)^4}{(1-t)^{13}}
             =\sum_{k=0}^{\min(4,N)}\binom4k\binom{N-k+12}{12}.
\]
In particular the per-link degree-10 feature count and the two total cuts have the following exact counts and sufficient error budgets.

| Retained spins | Features | Pin-uniform interface error used for odds |
|---|---:|---|
| Each \(j_i\le10\) | \(506^4=65,554,433,296\) | \(R=(1001/999)^4\) from GLUE6vq |
| Total \(\sum j_i\le24\) | \(9,524,671,260\) | relative .0036, \(R=2509/2491\) |
| Total \(\sum j_i\le23\) | \(6,201,063,765\) | relative .023, \(R=1023/977\) |

For an explicit hand check of the binomial counts, \(\binom{n}{12}\) for \(n=31,32,33,34,35,36\) is respectively \(141120525,225792840,354817320,548354040,834451800,1251677700\). Use coefficients \(1,4,6,4,1\) in the displayed cumulative formula. These are counts of a complete ambient feature space; actual coefficient rank could be lower. The reduction by a factor of nearly seven for cutoff 24 is an analytic improvement but still leaves billions of features. A dense covariance/Gram implementation at this size is not justified.

For each total cut define the positive \(J_y^{[N]}=E_A F_y^{[N]}\) and row \(\ell_y^{[N]}=F_y^{[N]}/J_y^{[N]}\). Keep the unnormalized shell measure \(\lambda_e(dy)=Z_B(y)W_{z,e}(y)dy\) of GLUE6vq. Its normalized prior must use the replaced \(J_y^{[N]}\); the mixture of exterior priors must be transported by the corresponding partition ratios as in GLUE6vq (3)–(4). Since \(F_y^{[N]}/F_y\in[1-\epsilon,1+\epsilon]\) with the relative error in the table, the proof of GLUE6vq (1) gives
\[
             1+\bar q\le\frac{1+\epsilon}{1-\epsilon}
                                      (1+\bar q^{[N]}).
\]
There is no fourth power on this error budget because (1) or (8) here already bounds the combined four-link kernel. The factor for cutoff 24 is strictly less than \((1001/999)^4\), since \(2509/2491=1+18/2491<1+8/999<(1001/999)^4\). The same finite positive Gram test from GLUE6vq applies to the retained coefficients, with the corresponding variance or angular error threshold. No retained signed matrix inequality has been evaluated here.

## 5. Optional signed compression with exact normalizers

There is a second way to use a discarded-character bound, if one wants to retain the *actual* priors and exact denominators rather than normalize a new positive polynomial kernel. For a fixed actual shell mixture \(\nu\), use its actual marginal \(\mu(dD)=d(D)A(dD)\). Define the uncentered conditional map \(K\) with rows \(F_y/J_y\) and its finite approximation \(K_N\) with signed rows \(F_y^{[N]}/J_y\), using the **exact** \(J_y\). Even if the retained numerator is not positive, the relative estimate
\(|F_y^{[N]}-F_y|\le\epsilon F_y\)
gives
\[
 |(K_N-K)f(y)|\le\epsilon E[|f|\mid y],\qquad
                 \|K_N-K\|_{L^2(\mu)\to L^2(\nu)}\le\epsilon
\]
by conditional Jensen under the exact joint law. Center on both marginal spaces, using the orthogonal projections \(P_\mu,P_\nu\) off constants. Then \(T_N=P_\nu K_NP_\mu\) approximates the exact centered map within the same operator norm. Both projections are needed because the signed rows have not been renormalized.

In finite features \(F_y^{[N]}=b_N(y)^T\Phi_N(D)\), write \(m_N=E_A\Phi_N\). The squared norm of \(T_N\) is exactly the top eigenvalue of a finite Gram product with
\[
 S_N=\operatorname{Cov}_\nu(b_N/J_y),\qquad
 G_N^\circ=E_A[\Phi_N\Phi_N^T/d]-m_Nm_N^T .
\]
The subtracted term is the source-centering projection, and leaves a positive semidefinite matrix. Thus \(r\le\|T_N\|+\epsilon\). A sufficient singleton test with the actual exterior mixture is \(\sqrt{\lambda_{\max}(S_N^{1/2}G_N^\circ S_N^{1/2})}+\epsilon<1/\sqrt2\) uniformly over the two-exterior family of GLUE6v. This is a signed-operator compression; it makes no assertion that retained rows are conditional probabilities. Its drawback is that the exact normalizers and source marginal denominator still require certified treatment. The positive kernel approach in §4 instead supplies finite polynomial denominators and the smoothed-prior transport.

## Open work

The conditional color suppression and total-spin truncation are algebraic consequences of the exact singleton geometry and Wilson fields at the benchmark. An actual practical low-rank or sparse contraction, a certified upper angle on the retained modes, denser masks and the path moment remain open. There were no executable tail/count tables, source builds, numerical acquisitions, or master changes in deriving these bounds.
