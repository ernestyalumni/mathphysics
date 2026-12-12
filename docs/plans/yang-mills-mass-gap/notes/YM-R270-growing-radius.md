# YM-R270 | The cost of predicting a Wilson slice force from a growing cube

## Result

Use the periodic fundamental \(SU(2)\) Wilson law \(e^{-t S}\) with probability Haar reference, \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions, periods \(m,2m,2m,2m\), even \(m\). Let \(p\) denote the Haar density of the time-zero spatial slice \(X\). Fix a directed spatial link \(e\) from the origin in direction \(i\) and a unit color \(a\). Write \(L_{e,a}\) for the derivative by left multiplication by \(\exp(s a)\) and
\[
       b=\tfrac12 L_{e,a}\log p,\qquad
       \ell=\min(m,\lfloor t^{1/12}\rfloor).
\]
Let \(X_R\) contain all time-zero spatial links with both ends in the site cube \([-R,R]^3\). For positive integers \(R\) and absolute \(c,C,A>0\), the following holds when \(\ell\ge A R^8\).
\[
 \boxed{\quad c R^{-4}\ \le\
     \inf_f \mathbb E |b/\sqrt t-f(X_R)|^2
                      \ \le\ C R^{-4} .\quad}                       \tag{1}
\]
The infimum allows every measurable real predictor, varying freely with the inputs. The power eight in the size condition is only sufficient. The matching powers four in the two costs refer to the mean **squared** error. Summing over spatial translates with a separate predictor for each translated link in one fixed direction and color costs order \(t(2m)^3 R^{-4}\) for the unscaled score. Using all three positive directions and three orthonormal colors changes the absolute constants only.

For the lower bound we use an exact annihilator of all these predictors in the nonlinear Wilson law. It is the divergence of a vector field off the observed links. Its linear limit is constructed from a spatial curl supported outside the cube and a harmonic extension in time. This avoids any claim of uniform convergence of regressions from weak convergence.

## Labels

**conjectured**. Paper argument for independent review. Uses the first-action and price estimates of YM-R161b and YM-R174, the common frame of YM-R267 and the force representation of YM-R269. We include the covariance and extension estimates. No numerical or formal evidence. This is a bound in a small range of lattice distances.

## Evidence

### 1. Uniform second moments on a small patch

We use real cochains on oriented positive cells of the integer lattice, including three colors when needed. Write \(d\) for the link-to-face incidence matrix in four dimensions, \(d_s\) for its spatial version. The projection \(\Pi\) onto the closure of the curl range in square-summable four-dimensional face fields acts separately on the colors. Our Fourier transform sums against \(\exp(-ikx)\) with inverse using normalized measure. In either dimension \(d\) acts by exterior multiplication by the vector of \(e^{ik_j}-1\), and \(\Pi\) has symbol \(dd^*/\Delta\) where \(\Delta\) is the squared length of that vector in four dimensions. We use \(\|\cdot\|_p\) for counting norms on deterministic arrays. Random variable norms will carry \(L^p\).

Choose transport paths \(g_x\) from the origin by coordinate order, time first. They are spatial for vertices at time zero. On a four-dimensional patch of radius at most \(\ell/4\) in maximum norm define
\[
        F(p)=\sqrt t\,\operatorname{Im}(g_xU_p g_x^{-1}),
                 \qquad F(h)=\sum_p h_p\cdot F(p)
\]
for a face based at \(x\) and a real test \(h\). By YM-R161b (1) and the one-face estimate in YM-R267 (2),
\[
 \mathbb E \sqrt t\, |U_p-1| \le C,\qquad
 \|\sqrt t\, |U_p-1|\|_{L^j}\le C_j,\qquad
 \sum_{p\ {\rm based\ at}\ x}\mathbb E |F(p)|^2=9+O(1/\ell).       \tag{2}
\]
Use YM-R161b (1) with \(T=t\), \(b=m\) for the mean action, and \(T=t/2\), \(b=m\) for the integrated estimate in YM-R267 (2). The latter is uniform over the choices of one face. No union bound over the patch is needed. Sum \(2t c_p-t c_p^2\) at the site, use translation invariance and \(t\mathbb E c_p^2=O(1/t)\). Transport does not change these lengths.

We claim the following entrywise estimate, stated in bilinear form, for tests supported within \(\ell/16\) of the origin for sufficiently large \(\ell\).
\[
 \left|\mathbb E F(h) F(k)-\langle h,\Pi k\rangle\right|
                        \le C\ell^{-1}\|h\|_1\|k\|_1 .              \tag{3}
\]
It controls raw second moments. All test arrays \(h,k,u\) in (3) and (4) are deterministic, allowed to depend on \(R,t,m\).

For an oriented link \(j=(x,y)\), define \(D_{j,\alpha}\) by varying that link on the left with \(g_x^{-1}a_\alpha g_x\), for a fixed orthonormal color basis. Its reference divergence is at most \(C\ell\) from the path length. For these particular paths the divergence even vanishes. If \(g_x\) uses \(j\), it does so in a last reversed step, \(g_x=g_y U_j^{-1}\), so the left variation becomes a right variation with constant direction \(g_y^{-1}a_\alpha g_y\) on that link. Every hatted link \(g_x U_j g_y^{-1}\) differs from one in each fixed moment norm by at most \(C'\ell^2/\sqrt t\), with the constant depending only on the moment order. For example sort the closed word by axis through adjacent transpositions of different axes and cancel inverse steps within each axis. A coordinate word of length \(O(\ell)\) needs at most \(C\ell^2\) interchanges, and each costs one plaquette deviation by bi-invariance. Each interchange is bounded in the chosen moment norm by the same constant times \(1/\sqrt t\) by (2), also for negative orientations. Minkowski pays at most the number of interchanges, regardless of repetitions, since the conjugating factors are isometries. The coordinate paths and this sorting involve only the local lifted words.

Write \(D_u=\sum u_{j,\alpha}D_{j,\alpha}\) for a deterministic link field \(u\) on the patch and
\[
         W(u)=(t D_u S-\operatorname{div}D_u)/\sqrt t .
\]
With \(\varepsilon=\ell^2/\sqrt t\le\ell^{-4}\), uniformly on the patch,
\[
 \begin{split}
 \| W(u)-F(du)\|_{L^2}&\le C\varepsilon\|u\|_1,\\
 \big\|t^{-1/2}D_u F(h)-\langle h,du\rangle\big\|_{L^2}
                        &\le C\varepsilon\|u\|_1\|h\|_1,\\
 |\mathbb E F(h)F(du)-\langle h,du\rangle|
                        &\le C\varepsilon\|u\|_1\|h\|_1 .
 \end{split}                                                       \tag{4}
\]
Here and below use supports with the neighboring cells included in the patch. For one derivative, insert \(a_\alpha\) or \(-a_\alpha\) into the hatted face at its actual occurrence, with surrounding factors differing from the identity by \(O_{L^4}(\varepsilon)\). Differentiation of the face transport contributes a commutator of size at most \(C\ell |U_p-1|\). This gives the second estimate. For the first, differentiate \(c_p=|U_p-1|^2/2\) at the six incident faces. The real part of \(\sqrt t(\widehat U_p-1)\) is \(O_{L^4}(1/\sqrt t)\), the imaginary part is \(F(p)\). The divergence term is covered by \(\varepsilon\). Finally \(\mathbb E W(u)F(h)=t^{-1/2}\mathbb E D_u F(h)\) by Haar integration by parts, and \(\|F(h)\|_{L^2}\le C\|h\|_1\).

For a face-color coordinate \(p\), let \(u_p\) be the translate of the field with Fourier multiplier \(d^*/\Delta\) applied to the coordinate at the origin. Thus \(du_p=\Pi\delta_p\). The field has bounded second norm, as does its curl multiplied by distance from \(p\). In four dimensions the multiplier of \(u_p\) at the origin and the first derivatives of the projection are \(O(|k|^{-1})\) near zero, square integrable. These classical derivatives off zero give the weak derivatives there as well by removing a small ball and letting its radius go to zero. Plancherel gives the asserted bounds.

Cut \(u_p\) off smoothly at distance \(\sqrt\ell\) about \(p\), identically one on the inner half, and call the result \(v_p\). Then
\[
 \|v_p\|_1+\|d v_p\|_1\le C\ell,\qquad
 \|d v_p-\Pi\delta_p\|_2\le C/\sqrt\ell .
\]
Use the number \(O(\ell^2)\) of sites, the weighted curl bound for the tail, and \(O(1/\sqrt\ell)\) nearest-neighbor differences of the cutoff on \(u_p\). All supports fit the larger patch. Put \(U_p'=F(\delta_p)-F(dv_p)\), now for one scalar index. By (4),
\[
 \mathbb E (U_p')^2
  =\mathbb E F(\delta_p)^2-\|\Pi\delta_p\|_2^2
                  +\|d v_p-\Pi\delta_p\|_2^2+O(\varepsilon\ell^2).
\]
Summing at the site over faces and colors uses (2) and
\(\sum_p\|\Pi\delta_p\|_2^2=9\) there by the multiplier rank. Hence **each** of the nonnegative left sides is \(O(1/\ell)\). For indices \(p,q\) at possibly different sites use Cauchy on \(\mathbb E U_p'U_q'\). Expand this product and use (4) on all curl terms. Writing \(r_p=dv_p-\Pi\delta_p\) gives explicitly
\[
  \mathbb E F(\delta_p)F(\delta_q)-\langle\delta_p,\Pi\delta_q\rangle
   =\mathbb E U_p'U_q'-\langle r_p,r_q\rangle+O(\varepsilon\ell^2).
\]
This calculation includes mixed spatial and temporal faces. All integration by parts is on the actual torus, while all infinite-lattice arrays are truncated before use on the torus. The infinite projection is the reference for the comparison, with no infinite-time approximation to a periodic Gaussian law. Each costs at most \(C/\ell\). This proves (3).

### 2. An explicit upper estimate

On the spatial frequency torus let
\[
 s=(e^{ik_j}-1)_{1\le j\le3},\quad
 \kappa=s^*s,\quad P=I-ss^*/\kappa,\quad
 D=\sqrt{\kappa(\kappa+4)},\quad z=(2+\kappa-D)/2.
\]
Use the value zero at a singular point when needed for integration. For a real spatial face test \(h\) at time zero, the projected squared norm is
\[
          \|\Pi h\|_2^2
              =\int \frac{|d_s^*\widehat h|^2}{D}\,dk .             \tag{5}
\]
We use \(dk\) for normalized frequency measure. This follows by integrating the time resolvent \((\kappa+2-2\cos\theta)^{-1}\). Its Fourier coefficients at \(\kappa>0\) are \(z^{|n|}/D\), by summing geometric series.

At the link and color in (1), let \(G^\pm\) be the two log step derivatives with half spatial price each and one full adjacent electric price. Keep all link variables in taking the derivative. Given \(X\) and the opposite slice \(X'\), the two arm interiors are independent because their links are disjoint and the two endpoint weights split into halves. Reflection \(n\mapsto -n\) fixes both slices and maps one arm to the other with inverted time links, preserving Haar. The conditional means are therefore equal, say \(g(X,X')\). The conditional mean of either derivative given \(X\) alone is \(b\). For a square-integrable slice function \(Y\), the cross product on the right below has expectation \(\mathbb E(g/\sqrt t-Y)^2\) by this independence. Projecting again onto \(X\) gives
\[
 \mathbb E|b/\sqrt t-Y|^2
       \le\mathbb E[(G^+/\sqrt t-Y)(G^-/\sqrt t-Y)].               \tag{6}
\]
The difference is the mean conditional variance, given \(X\), of the derivative projected on the two slices, divided by \(t\). In the common frame \(G^\pm/\sqrt t\) are, up to errors \(O_{L^2}(\varepsilon)\), the linear face functions
\[
 L^+=F_{0i}(0)-\tfrac12(d_s^*F_s)_i(0),\qquad
 L^-=-F_{0i}(-1)-\tfrac12(d_s^*F_s)_i(0)
\]
in color \(a\). Here the temporal indices are the bases of the upper and lower faces at spatial site zero. The old spatial link occurs reversed upstairs and forward downstairs, and the derivative of the log weight has a minus sign. This is (4) applied to the two parts of the action separately at a root link.

For covariance \(\Pi\), the common part of \(L^+\) and \(L^-\) has face multiplier \(-D d_s^*/(2\kappa)\) as in YM-R269. To check this, realize \(\Pi\) by curls of a potential of covariance \(I/\Delta\). The spatial transverse potential \(A_j\) has covariance \(z^{|j-l|}P/D\) between times \(j,l\). The longitudinal part of the time-space curl has covariance \(I-P\) at equal times and zero otherwise, by the symbol of \(d\), and is orthogonal to this transverse field. The transverse parts of \(L^\pm\) are \(A_{\pm1}-(1+\kappa/2)A_0\), read at the chosen component. Subtracting \(-D A_0/2\) leaves \(A_{\pm1}-z A_0\), mutually uncorrelated and uncorrelated with all spatial faces at time zero. These are just second-moment computations.

Let \(h_\infty\) denote the corresponding real spatial face test for that output, with symbol \(-D d_s e_i/(2\kappa)\) in the chosen color. Its coefficients and their nearest-neighbor differences satisfy
\[
 |h_\infty(x)|\le C(1+|x|)^{-3},\qquad
 |\nabla_{\rm lat}h_\infty(x)|\le C(1+|x|)^{-4}.
\]
Indeed use a smooth dyadic partition about zero. On a piece of frequency radius \(\rho\) the symbol differentiated \(j\) times is \(O_j(\rho^{-j})\), directly by rescaling \(\kappa\), and multiplication by a first difference gains a factor \(\rho\) in this estimate. Integrating by parts \(N\) times in a coordinate of maximum \(|x_j|\) bounds each inverse transform by \(C_N\rho^{3+b}(1+\rho |x|)^{-N}\) with \(b=0,1\). Sum with \(N>4\), including the smooth outer piece.

For \(R\ge 8\), multiply by a smooth spatial cutoff equal to one for \(|x|_\infty\le R/4\) and zero outside \(R/2\), with first differences \(O(1/R)\). Write \(h_R\) for the resulting test and \(v=h_\infty-h_R\). All faces and paths used in \(Y=F(h_R)\) belong to \(X_R\). The estimates just proved give
\[
  \|h_R\|_1\le C\log(2+R),\qquad
  \|v\|_2\le C R^{-3/2},\qquad
  \|\nabla_{\rm lat}v\|_2\le C R^{-5/2}.
\]
The right side of (6) in the linear computation with covariance \(\Pi\) is exactly \(\|\Pi v\|_2^2\). By (5), \(\kappa/D\le \sqrt\kappa/2\) and Cauchy,
\[
         \|\Pi v\|_2^2\le\tfrac12\|v\|_2\|\nabla_{\rm lat}v\|_2
                          \le C R^{-4}.                            \tag{7}
\]
In the Wilson law the error from (3) and the two step approximations is at most \(C\ell^{-1}\log^2(2+R)\). This is at most \(C R^{-4}\) in the stated range. The finitely many smaller radii use \(Y=0\) and (2). This proves the upper bound. In fact the same upper estimate applies to the two-slice cost on the right of (6).

### 3. A spatial test from outside the cube

We construct a real test \(h\) of spatial faces at time zero, initially of infinite support. Fix \(j\ne i\) and take a smooth nonnegative function \(\psi\) on \(\mathbb R^3\), nonzero, supported in a small ball in \(3<x_j<4,\ |x|_\infty<5\). Put
\[
  \psi_R(x)=\psi(x/R),\qquad
  w=d_s^*\psi_R,\qquad
  \widehat h=D\widehat{\psi_R}.
\]
Here \(\psi_R\) denotes an \(ij\)-face field with the corresponding orientation sign and color \(a\). The spatial link field \(w\) is transverse, and vanishes on all the observed links. In particular \(d_s^* h\) has transform \(D\widehat w\). For sufficiently large \(R\),
\[
 \begin{split}
  |(d_s^* h)_e|&\ge c_0 R^{-2},\qquad
  \|\Pi h\|_2^2=\int D|\widehat w|^2\,dk\le C,\\
  \|h\|_1&\le C R^2,\qquad \||x|^2 h\|_2\le C R^{5/2}.               \tag{8}
 \end{split}
\]
In a scalar link expression we take the color component \(a\).

For the first assertion the relevant multiplier is, up to sign, \(D\overline{s_j}\). With \(u=Rk\), \(R^{-3}\widehat{\psi_R}(u/R)\) converges to the Euclidean Fourier transform \(\widehat\psi(u)\) by Riemann sums. For any fixed \(N\) it is bounded on the scaled frequency cube by \(C_N(1+|u|)^{-N}\). Indeed apply \(N\) discrete differences to \(\psi_R\) in the largest frequency direction, use the mean value bound and \(|s_j|\ge 2|k_j|/\pi\). The same argument for \(x^\alpha\psi_R\) shows
\[
 |\partial^\alpha \widehat{\psi_R}(k)|
         \le C_{\alpha,N} R^{3+|\alpha|}(1+R|k|)^{-N}.              \tag{9}
\]
Since \(R^2 D(u/R)\overline{s_j(u/R)}\to-2i|u|u_j\) with bound \(C|u|^2\), the rescaled coefficient tends, up to sign, to twice the \(j\)-derivative at zero of \(|\nabla|\psi\), where \(|\nabla|\) has symbol \(|u|\). This derivative is nonzero. For a verification, write
\[
 |u|=(2\sqrt\pi)^{-1}\int_0^\infty(1-e^{-\tau |u|^2})\,\tau^{-3/2}\,d\tau .
\]
The identity follows by integration by parts. Near zero in position space the identity term on \(\psi\) vanishes. Integrating the heat kernel in the second term gives \(-c\int |x-y|^{-4}\psi(y)\,dy\) there with \(c>0\), by substitution. Separation from the support justifies differentiation and \(y_j>3\) gives a strict sign.

For the remaining bounds use (9), \(D\asymp |k|\), \(|\partial^\alpha D|\le C|k|^{1-|\alpha|}\) for orders up to two off zero. The second derivatives are locally square integrable in three dimensions and give the distributional derivatives by exclusion of a small ball. Scaling \(u=Rk\) gives \(\int D|\widehat w|^2\le C\) and \(\|\partial^\alpha(D\widehat{\psi_R})\|_{L^2(dk)}\le C R^{1/2+|\alpha|}\) up to order two. This proves the weighted second-norm estimate. Apply Cauchy with \((1+|x|^2/R^2)^{-1}\), of counting second norm \(O(R^{3/2})\), to obtain the first norm.

### 4. A four-dimensional extension and finite cutoffs

View \(h\) as supported on spatial faces at time zero. Define a four-dimensional link field \(u\) with time component zero and spatial components given at time \(n\) by
\[
                     \widehat u_n(k)=z(k)^{|n|}\widehat w(k).
\]
At time zero this is **exactly** the field \(w\) supported off the observation. In full Fourier variables \(u\) is \(D\widehat w/\Delta=d^*\widehat h/\Delta\) in the spatial components and zero in time. This follows from the coefficients in (5). Hence \(du=\Pi h\). Furthermore,
\[
                 \|u\|_2+\||X'|\,du\|_2\le C R ,                  \tag{10}
\]
where \(X'=(n,x)\) denotes a four-dimensional position.

Indeed \(|\widehat w(k)|\le C_N |k| R^3(1+R|k|)^{-N}\) and its first derivatives are bounded by \(C_N R^3(1+R|k|)^{-N}\) by (9) with one extra power of decay. Write \(r=|k|,\ q=(r^2+\theta^2)^{1/2}\) on the centered frequency cube. We have \(\Delta\asymp q^2\), and \(d/\Delta\) and its first derivatives are bounded by \(C/q\) and \(C/q^2\). The symbol of \(u\) is bounded by \(C_N R^3(1+Rr)^{-N} r^2/q^2\). For first derivatives of \(du\) the same estimate holds with \(r^2/q^2+r/q\) in place of \(r^2/q^2\). Both factors are bounded and the integral of their squares in \(\theta\) is at most \(Cr\), by rescaling. Integrating \(R^6 r(1+Rr)^{-2N}\) in three-dimensional frequency gives \(O(R^2)\). The multipliers are locally integrable with the indicated weak derivatives, again by exclusion of zero. This proves (10).

Take a large absolute constant \(K\) and set \(B=\lceil K R^3\rceil\). Use an inner-half smooth cutoff of radius \(B\) about zero on \(u\), obtaining \(u_B\), and truncate \(h\) to spatial maximum radius \(B\), obtaining \(h_B\). The values of \(u_B\) still vanish at every observed link, and the coefficient \((d_s^*h_B)_e\) is unchanged. From (8), (10) and cutoff differences of order \(1/B\),
\[
 \begin{split}
 \|h_B\|_1&\le C R^2,\qquad
 \|u_B\|_1+\|d u_B\|_1\le C B^2 R,\\
 \|\Pi h_B-d u_B\|_2
      &\le C R^{5/2}/B^2+C R/B
                        \le C K^{-1}R^{-2}.                       \tag{11}
 \end{split}
\]
The first term in the second line bounds the omitted \(h\) by its ordinary second norm. For the second term use the tail of \(du\) and the cutoff commutator on \(u\). These estimates keep the dependence of the leading truncation error on \(K\) explicit.

### 5. Orthogonality in the actual field

Fix the function \(\psi\) in Section 3, which fixes \(c_0\) and a threshold \(R_0\). First choose \(K\ge 1\) and then \(A\) sufficiently large so \(B+2\le\ell/16\) whenever \(\ell\ge A R^8\), for example \(A\ge 16(K+3)\). All supports and their paths and incident cells then fit the patch for (3), including the time support strictly within \(m/2\). Set
\[
                    Y=F(h_B),\qquad Z=W(u_B).
\]
The field generating \(Z\) has zero components on \(X_R\), regardless of how its coefficients depend on these links. Thus
\[
                        \mathbb E[Z\mid X_R]=0                     \tag{12}
\]
exactly, by integration by parts against smooth patch functions and density. Indeed \(D_{u_B}f(X_R)=0\) for smooth \(f\), even for transports using observed links. Including the divergence in \(W\) makes the argument valid also for general paths. On the other hand \(Y\) is measurable on the full slice. Its second norm is bounded by an absolute constant by (3), (8), (11) and \(\ell^{-1} R^4\le 1\).

For quantitative comparison, expand \(\mathbb E|F(h_B)-F(du_B)|^2\) using (3) on the first square and (4) on both remaining terms. More explicitly, put \(H=\|h_B\|_1,\ U=\|u_B\|_1,\ J=\|du_B\|_1\). Then
\[
 \begin{aligned}
 \mathbb E F(h_B)^2&=\|\Pi h_B\|_2^2+O(\ell^{-1}H^2),\\
 \mathbb E F(h_B)F(du_B)&=\langle h_B,du_B\rangle+O(\varepsilon H U),\\
 \mathbb E F(du_B)^2&=\|du_B\|_2^2+O(\varepsilon J U).
 \end{aligned}
\]
The last two identities both use the third line of (4), with deterministic tests \(h_B\) and \(du_B\), respectively. Their errors involve \(\varepsilon\le\ell^{-4}\). Applying (3) to either of them would be too expensive. The leading expression in the difference square is exactly \(\|\Pi h_B-du_B\|_2^2\). The remaining absolute error on the square is bounded by \(C\ell^{-1}R^4+C\varepsilon (H+J+U)^2\), at most \(C A^{-1}R^{-4}+C_K A^{-4}R^{-18}\) since \(H+J+U\le C_K R^7\). Take square roots and use also the first line of (4). It follows that
\[
 \begin{split}
 \|Y-Z\|_{L^2}
 &\le C K^{-1}R^{-2}
        +C\ell^{-1/2}R^2
        +C(\sqrt\varepsilon+\varepsilon)(R^2+B^2 R)\\
 &\le (C/K+C/\sqrt A+C_K/A^2) R^{-2}.                             \tag{13}
 \end{split}
\]
In particular the cutoff size is not paid in the \(\ell^{-1/2}\) term through the much larger link norm. That saving uses the Ward identities for the terms with a curl.

The score \(b/\sqrt t\) has bounded second norm by \(b=-\tfrac t2\mathbb E[L_{e,a} S\mid X]\) and (2). Spatial integration by parts and the root link case of (4) give
\[
  \mathbb E[(b/\sqrt t)Y]
       =-\tfrac1{2\sqrt t}\mathbb E L_{e,a}F(h_B)
       =-\tfrac12(d_s^*h_B)_e+O(\varepsilon R^2).                   \tag{14}
\]
The second estimate of (4) includes the transport derivative even for faces away from the varied root link. The commutator contribution is bounded by \(C\ell H/\sqrt t\le C\varepsilon R^2\) in (14). Choose \(K\) and then \(A\) so the error in (14) and the cost of replacing \(Y\) by \(Z\) in this pairing together are at most \(c_0 R^{-2}/4\). By (8), (12) and (13), every predictor of finite error then satisfies
\[
  \frac{c_0}{4} R^{-2}
       \le|\mathbb E[(b/\sqrt t-f(X_R)) Z]|
       \le C\|b/\sqrt t-f(X_R)\|_{L^2}.
\]
This proves the lower estimate for \(R\ge R_0\) for a fixed absolute \(R_0\) from (8). For \(1\le R<R_0\) use monotonicity of the infimum in the observation radius with the estimate at \(R_0\), increasing \(A\) by the fixed factor \(R_0^8\) and decreasing \(c\) if necessary. This completes (1).

## Not done / not checked

GAP: the window \(\ell\ge A R^8\) allows growth only up to a small power of \(t\) and \(m\). If \(t\) grows like \(\log M\) and \(m=LM\), it is far from powers of the inverse lattice spacing \(M\). In particular the calculation does not establish the predictor cost at distances comparable with the box size, the spectral behavior of a shifted trial operator, or a physical mass gap.

## Resume here

The lower estimate detects the part visible to a spatial curl outside the measured cube. For a larger window one needs improved errors in the compressed second moments and the approximation of the extension by finitely supported fields. For a trial trace test compare this bound to the required error at the second invariant eigenvalue, keeping the ground-state shift explicit.
