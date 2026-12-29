# YM-SEED71qvzvf. A signed test of conditional predictions on one Wilson ring

## Result

Fix the spatial box, coupling and sector. Write \(U=T/\|T\|\) for the positive projected Wilson transfer and \(z_j=\log\operatorname{Tr}U^j\). On an ordinary ring of even period H, observe the central slice Z by revealing successively its links with Gaussian noise. Take two slices Y and Y' at times \(\pm a\), \(h=2a<H\). At each observation predict the current link from Y after subtracting the prediction without Y. Denote this four-vector by b. In this statement B is its integrated squared norm and A its integrated scalar product with the prediction from Y'. The precise law and integration in observation time are in §2.

For \(B>0\) put \(\rho=A/B\). Then
\[
 0\le\rho\le1,\qquad
 z_H\le \frac{2\rho}{1+\rho}\, z_h .                                  \tag{1}
\]
A stronger version averages a concave function against a spectral measure. No stationary vacuum, measured short thermal trace or multiplication of conditional estimates under unrelated pins enters the test. A sufficient ratio for a gain by a factor of eight is \(1/15\). An additive, signed version permits cancellation across links, histories, noise levels and periods. On the doubling schedule it has the coefficient needed to compensate three spatial dimensions.

**Conjectured** paper result. **Source-claims** are the ordinary projected Wilson transfer, the optional sector and the conditional local width bound used only in §6. The width bound follows conditionally for exponents at least .60 from SEED71qvzxoh (1). The argument combines R296 (4)–(8), R331 (1) for three cuts and R391 (4) with an orthogonal projection in the actual noisy conditional law. We give the finite proof including the subtractions. The Gaussian observation is related to R216 §3. The norm improvement in §5 concerns selected likelihoods in a conditional ring, distinct from the stationary transfer hypothesis in R217. The density consequence and physical test are conditional. No numerical acquisition or continuum conclusion is used.

Evidence paths for the local sources are given by

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 35ddf9a72 "$N" | grep -E 'YM-(R(13|216|217|296|331|391)-|SEED71qvz(n-|o-|xo[dh]-))'
~~~

### 1. Three cuts and an exact pressure balance

Take fundamental SU(2), probability Haar and one plaquette weight \(\exp[-\beta(1-\operatorname{Re}U_f)]\), with unit quaternions. Use spatial periods \(2m\) in three axes, \(m\ge3\), \(N=(2m)^3\), and \(n=3N\) positive links on a slice. In the ordinary case
\[
 T(x,y)=a_0(x)a_0(y)\int\exp[-\beta|x-G\cdot y|^2/2]dG,
\]
with \(a_0\) the spatial magnetic half weight and G the product site gauge. This is a continuous strictly positive kernel, positive semidefinite by the exponential series and the commuting orthogonal projection. Its positive trace-class powers use the same spatial Haar measure. Optionally use the even projection under translation by m along a fixed spatial axis as well. Throughout, keep one choice. The Perron value \(\lambda\) and positive unit eigenfunction are unchanged by this projection, by simplicity and symmetry. On a ring one can insert the optional projection once on each nonempty arc between consecutive observed slices, with weight one half for each of the two identifications before normalization. In that case all statements concern the projected slice law. Translation bits after normalization need not be independent or fair.

On the H-ring write \(X_j\) for the slice, \(X_H=X_0=Z,\ Y=X_a,\ Y'=X_{H-a},\ O=X_{H/2}\). Use even \(H>h=2a\ge4\). Let
\[
 J=I_H(Z;Y),\quad R=I_H(Z;Y'\mid Y),\quad
 D_0=D(P^H_{ZY}\Vert P^h_{ZY}).
\]
In the last divergence use separation a in each period. All logs are natural. Write
\[
 L_j=E_H\log U^j(X_0,X_j),\qquad C_j=L_j-L_H\qquad (1\le j\le H).
\]
Each \(C_j\) is nonnegative. Indeed it is the mean conditional KL divergence of the true slice at distance \(H-j\) given \(X_0\) against the Perron transition of that length. The two log Perron terms cancel by stationarity. If desired, without a Perron function one can retain
\[
 C_j=(H-j)g+\sum_{i=j}^{H-1} I_H(X_1;X_{i+1}\mid X_0),\qquad
 g=L_{H-1}-L_H\ge0 .
\]
Divide the Markov bridge conditional density of \(X_1\) given \(X_0,X_{i+1}\) by the one given just \(X_0\). Its expected log is \(L_i-L_{i+1}-g\), also zero for \(i=H-1\).

The pair density on Haar is \(U^a(z,y)U^{H-a}(y,z)e^{-z_H}\), and the joint density of the three cuts uses arc lengths \(a,H-h,a\). Direct division gives
\[
 J=z_H+C_a+C_{H-a},\qquad R=C_a-C_{H-a}-C_h,\qquad
 z_h-z_H=D_0+R+C_h .
\]
In particular \(J-R=z_H+2C_{H-a}+C_h\). For any \(0\le q\le1\),
\[
 \boxed{\quad
 z_H=q z_h+(1-q)J-R-
        \underbrace{[qD_0+2(1-q)C_{H-a}+C_h]}_{\mathcal P_q\ge0}.
 \quad}                                                           \tag{2}
\]
All subtractions have their true longer-period weights. For example \(D_0\) can be retained in whole, projected under a common channel, or replaced by its conditional part on Z given Y with Y still distributed as on H.

### 2. The score of a fresh link

Use a fixed order of the positive links in Z. At each link W let F be the preceding raw links. Observe \(D_s=sW+\sqrt s\,G\), with an independent standard four-dimensional Gaussian G and \(s\ge0\). Write \(A_s=(F,D_s)\), and, in the actual H-ring with this observation, set
\[
 b(Y)=E[W\mid A_s,Y]-E[W\mid A_s],\qquad
 c=E[W\mid A_s,Y,Y']-E[W\mid A_s] .
\]
Use the same F and the very same noisy vector when evaluating \(b(Y')\). Reflection makes the two prediction maps identical. Abbreviate
\[
 \langle u,v\rangle=\sum_W\int_0^\infty E_H[u\cdot v]\,ds,
 \qquad B=\langle b(Y),b(Y)\rangle,\qquad A=\langle b(Y),b(Y')\rangle .
\]
These represent direct sums with the true observation law at each s. Then
\[
                 B=2J,\qquad \langle c,c\rangle=2(J+R).               \tag{3}
\]
For the Gaussian identity, condition on F and use the channel \(rW+G\), \(r=\sqrt s\). For a fixed label let p be the output density with the label given and u the output density with it integrated. Under either law the output derivative in r is minus the divergence of the corresponding density times the posterior mean of W. The spatial gradient of \(\log(p/u)\) is r times the difference of those means. Differentiation and integration by parts give \(\partial_r D(p\Vert u)=r E_p|b|^2\) for that label, using c for the joint label. Bounded inputs justify differentiation and the Gaussian tails on finite intervals. The initial information is zero. At infinity the output divided by r recovers W in probability. Lower semicontinuity of relative entropy and data processing give convergence to the noiseless information, also after averaging by monotonicity. The link chain rule proves (3).

Conditional on complete Z and O the two halves are independent reflected copies. Both include the appropriate temporal links or their integrated kernels. Conditioning further on the added noise changes neither half. Hence
\[
         A=\sum_W\int_0^\infty E_H\big|E[b(Y)\mid Z,O,D_s]\big|^2ds .
                                                                        \tag{4}
\]
In particular \(0\le A\le B\). The tower property gives \(\langle c,b(Y)+b(Y')\rangle=2B\). Projection onto this single sum gives
\[
 2(J+R)\ge \frac{2B^2}{B+A},\qquad
 (1-q)J-R\le J\left(\frac{2\rho}{1+\rho}-q\right).                \tag{5}
\]
The dropped amount on the right of the second bound is exactly half the squared norm of \(c-(b(Y)+b(Y'))/(1+\rho)\). Taking \(q=2\rho/(1+\rho)\) in (2) proves (1). If \(B=0\) then \(0\le z_H\le J=0\).

A spanning tree may come first. Its raw links are independent Haar given any values of the other observed slices, by site gauge averaging on Z alone. These increments vanish. The other \(2N+1\) links can be used as raw links or rotated into the tree frame by the disclosed tree. A simultaneous variant of (3)–(5) holds with Z as one vector W and F empty. It uses independent noise components on all its entries, with a common s. Neither variant conditions the outer law on a selected angular chart.

### 3. A restricted spectral profile and actual conditional redraws

At each fixed \((W,A_s)\), meaning the link index and the observation but **not** the link value, let K act on functions of Y by \(Kf(y)=E[f(Y')\mid A_s,Y=y]\). The conditional marginal of Y is the reference measure. The same half-cylinder decomposition shows that K is a positive semidefinite self-adjoint contraction. Apply it componentwise and take the direct sum over links, observations and s. Thus \(A=\langle b,Kb\rangle\).

For any square-integrable test d on these one-sided data,
\[
 \tfrac12\|c\|^2\ge 2\langle b,d\rangle-\langle d,(I+K)d\rangle .
\]
This is completion of the square against \(d(Y)+d(Y')\). The optimum is \(d=(I+K)^{-1}b\), a bounded operation also at eigenvalue one. Write \(\xi\) for the unit-mass spectral measure of K in b when \(B>0\), and define
\[
         \gamma=\int_{[0,1]}\frac{2x}{1+x}\,d\xi(x).
\]
Then
\[
 \boxed{\quad z_H\le q z_h+J(\gamma-q)-\mathcal P_q,\qquad
              z_H\le\gamma z_h,\quad
             \gamma\le\frac{2\rho}{1+\rho}.\quad}                  \tag{6}
\]
The last inequality is concavity. The first becomes an equality by further subtracting \(\|c-d(Y)-d(Y')\|^2/2\) at the optimum. There is a finite version using \(d_l=\tfrac12\sum_{p=0}^{l-1}[(I-K)/2]^p b\). Its squared completion penalty is at most \(B\,4^{-l}\), by scalar spectral calculus. These powers use the same observation and its actual conditional transition through every step. K is not the transfer restricted to the slice.

For a Wilson sufficient estimate one may also bound (4) from above by keeping pins. At each fixed observation take any stationary contraction S on the true field fixing all functions of \((Z,O,D_s)\). Its adjoint fixes them too. Hence \(\|S b\|^2\ge A\). For example redraw within the half between Z and O containing Y. On any set of links with no common plaquette one may use the product conditional laws given all other links, including the other time layers. This gives
\[
 B-A\ \ge\ \sum_W\int E_H\operatorname{Var}\big(b(Y)\mid
           A_s,\text{all unredrawn field variables}\big)\,ds
\]
for such a projection, with vector variance the sum over components. An arbitrary fixed sequence of these updates instead pays the sum of successive squared projection losses on the **successively updated vector**. The original b is not reused in their sum. Exact disjoint block conditionals fixing Z and O work as well. For optional translation sectors one may condition also on the inserted bits for the redraw. These are lower certificates for regression loss on precisely the observed directions. For example a fraction \(1-\varepsilon\) of B erased in this sense gives \(\rho\le\varepsilon\). No product of unconditional pin probabilities is needed.

### 4. Wilson response, a finite noise interval and a small-coupling check

Under the ordinary law, given all links except W its density is proportional to \(e^{l\cdot w}\) on the unit three-sphere, with l the oriented sum of six three-link staples times \(\beta\), \(|l|\le6\beta\). At observation \(D_s=d\) the field is \(l+d\), so each posterior mean in §2 can be evaluated by averaging
\[
       m(l+d)=\frac{\int w e^{(l+d)\cdot w}dw}{\int e^{(l+d)\cdot w}dw}
\]
in the corresponding **posterior** law of the staples. The tilt observations, earlier reveals and optional bits are included in that law. The formula extends to simultaneous observation of the entire central slice.

For \(s>0\) we have for each current link
\[
 E|b(Y)|^2\le\min\{1,(320+216\beta)/s^2\} .                         \tag{7}
\]
The same holds for c. Here is a proof retaining the first power of the coupling. At fixed staples let \(H(w)=(I-ww^*)l\). Before observation, integrating the divergence on the sphere gives \(E|H|^2=3E(l\cdot W)\le18\beta\). After observation let \(\bar w=m(l+d)\), \(e=d/|d|\) off the null event d zero. The same sphere integration, now applied componentwise to the coordinate functions with spherical Laplacian \(-3w\), gives
\[
 (3+|d|)(\bar w-e)
    = E[W |d|(1-e\cdot W)\mid l,d]-3e+E[H(W)\mid l,d] .
\]
Use all unredrawn links as pins in this calculation if needed. Since
\(2s|d|(1-e\cdot W)\le|d-sW|^2\), the first term has second moment at most \(E|G|^4/4=6\). The second costs 9 and the third at most \(18\beta\). On \(|d|\ge s/2\) the total squared error after division is at most \(12(15+18\beta)/s^2\) in expectation. The complement costs at most \(4e^{-s/8}\le140/s^2\), by the scalar Gaussian tail in direction W. Conditional projection to the one-sided posterior can only reduce the error against e. Subtracting the base prediction gives the smaller squared norm of b, also bounded by one by orthogonal projection. This proves (7).

Thus if restricted to \(0\le s\le S\), use the signed right side of (6) with \(J_S=B_S/2\) and \(\gamma_S\) from the restricted direct sum, plus at most
\[
         (1-q)n(320+216\beta)/(2S).
\]
Indeed the missing part of \((1-q)J-R\) is at most \((1-q)(J-J_S)\) by the pointwise conditional expectation in (3). The same rule applies to (5). This is an absolute error even for very small B. Interpret the retained spectral term as zero if its direct sum is zero. One may use \(2N+1\) in place of n in the sequential tree-first version.

For a check on actual Wilson fields, in the ordinary sector let \(\theta=18\tanh\beta<1\). Fix F and d. The observation adds only one-body fields, and F gives ordinary fixed links. Changing one exterior link in a square changes the log conditional of a link in that square by a function with oscillation at most \(4\beta\). For two such densities the TV distance is at most \(\tanh\beta\), by optimizing the two endpoint likelihood ratios with mean one and ratio at most \(e^{4\beta}\). Count the at most 18 incidences at every unpinned link. If one additional entire slice Y is specified, two choices of that slice give conditional marginals of Y' at TV distance at most
\[
     \delta_* = \min\{1,n\,\theta^{\min(h,H-h)}/(1-\theta)\}.
\]
Indeed couple the conditional single-link random scans by maximal couplings with Y disagreements set to one. At stationarity the disagreement vector on the remaining sites is at most its image under the incidence matrix times \(\tanh\beta\), plus the boundary source. Equivalently average the finite-step recursion and pass to a converging subsequence of the disagreement probabilities, starting both marginals in equilibrium. Every path to Y' from Y has length at least \(\min(h,H-h)\) since a plaquette changes the time of a tail by at most one. Sum the matrix powers and take the union bound on Y'. No smallness of the observed signal was used.

Consequently the oscillation coefficient of K is at most \(\delta_*\). At fixed pins K has a continuous kernel against a strictly positive compact slice law, so any eigenfunction of nonzero eigenvalue is continuous. The centered eigenvalues are at most \(\delta_*\) by oscillation and compactness. Since b is conditionally centered, this proves \(\gamma\le 2\delta_* /(1+\delta_*)\). This check does not apply at large running coupling.

### 5. An alternative signed finite test in the original link variable

Omit the Gaussian observation in this section. At a given prefix F write
\[
 p=P(W\in dw\mid F),\qquad f_y=\frac{dP(W\in dw\mid F,Y=y)}{dp},
 \qquad g_{y,y'}=\frac{dP(W\in dw\mid F,Y=y,Y'=y')}{dp}.
\]
Put \(\alpha=1-q/2\). Denote by \(J_e,R_e\) the link increments in J,R. By the chain rule, with \(C=\int f_Y^\alpha f_{Y'}^\alpha dp\),
\[
 (1-q)J_e-R_e= E\log C -
  E D\left(g_{Y,Y'}p\ \Big\Vert\ C^{-1} f_Y^\alpha f_{Y'}^\alpha p\right)
 \ \le\ E\log\int\big(E[f_Y(w)^\alpha\mid Z,O]\big)^2dp(w).         \tag{8}
\]
The equality integrates the log likelihood against the true joint conditional. In the inequality condition on Z,O, use Jensen and the independent reflected halves, and retain the original integration variable w. In particular w is not replaced by the realized W inside Z.

For each F let \(\mathcal A\) be the conditional expectation from Y to \((Z,O)\) on its true conditional law. It suffices for a nonpositive right side at that prefix that for p-almost every w,
\[
  \|\mathcal A[f_Y(w)^\alpha]\|_2\le
     \|f_Y(w)^\alpha\|_{1/\alpha}=1.
\]
Indeed apply Jensen once more conditional on F. The equality follows from the posterior tower. At \(q=1/8\) this is \(16/15\) to 2 on the indicated functions. For a general positive test near the constant, the linearized squared coefficient is \(1/\alpha-1=q/(2-q)\). The squared coefficient by itself does not imply the nonlinear inequality. The test (5) uses the same ratio threshold exactly on the integrated Gaussian predictions.

For a finite description of each raw conditional density in (8), use a mixture of the normalized staple kernels. For any \(0<\epsilon\le1\) replace \(e^{l\cdot w}\) by
\[
 e^{-|l|}\sum_{j=0}^d\frac{(|l|+l\cdot w)^j}{j!},\qquad
 d\ge 12(\mathrm e-1)\beta+\log(2/\epsilon).
\]
Keep the exact staple normalizer and mixture weights. The omitted relative amount is a Poisson upper tail with mean at most \(12\beta\). Its exponential moment at one bounds it by \(\epsilon/2\). Thus each approximated mixture is a positive polynomial subdensity between \(e^{-\epsilon}\) times its true density and that density. It has at most \(2(d+1)^3\) coefficients after reducing the square of one component. For the log of the last integral in (8), the denominator p in each ratio introduces at most \(\epsilon\) log error in the ratio, because the two log errors are in the same interval of length \(\epsilon\). The total log error is at most \((1+2\alpha)\epsilon\le3\epsilon\), also after taking the conditional means, with those means and outer laws still exact. This is a finite-dimensional description of the fresh densities only. It does not bound the cost of evaluating the conditional mixtures. With \(\log m\asymp\beta\), any fixed exponential precision in \(\log m\) here needs degree only \(O(\beta)\).

### 6. A schedule whose number of periods grows with the coupling

Use \(\log m\asymp\beta\to\infty\) with the same selected coupling and spatial side \(2m\) at every comparison. Only here assume the width input
\[
 z_j\le C_a N\log\beta/b_0^3\qquad
   (j\ge2b_0,\quad b_0=\lfloor\beta^a\rfloor)
\]
for one fixed exponent \(a>0\). The notation a for this exponent is local to this paragraph. For the projected case the full-sector bound also suffices. No uniformity over exponents is required. Let \(H_0=2\lfloor m/2\rfloor\) and \(H_{j+1}=2\lfloor H_j/4\rfloor\), stopping at the last index l with \(H_l\ge 2b_0\). Each earlier step uses \(H=H_j,h=H_{j+1}\) in (2). We have
\[
   m2^{-j}-2\le H_j\le m2^{-j},\quad
   2b_0\le H_l<4b_0,\qquad l=\log_2(m/b_0)+O(1).
\]
The lower bound follows since each halving loses at most one. All powers have the original transfer. Odd m is covered by \(z_m\le z_{H_0}\).

Write \(G_j\) for any upper bound on \((1-q_j)J-R-\mathcal P_{q_j}\) on that step. Examples are (6) with or without the pressure subtraction, the right side of (5) and the sum in (8). Then
\[
 z_m\le \left(\prod_{j<l}q_j\right) z_{H_l}
        +\sum_{j<l}\left(\prod_{i<j}q_i\right) G_j.                 \tag{9}
\]
For example \(\gamma_j\le q_*<1\) throughout yields
\[
 z_m\le C'_a N\log\beta\ b_0^{-3}(b_0/m)^{\log_2(1/q_*)}.
\]
An integrated fraction of erased norm that tends slowly to zero can also be useful. If \(A/B\le1-\delta_j\) at each step, then \(\gamma_j\le1-\delta_j/2\), and the corresponding factor is at most \(e^{-\sum\delta_j/2}\). For example an average \(\delta_j\ge\beta^{-1+\epsilon}\) in the sense of the arithmetic mean, \(0<\epsilon<1\), yields a stretched exponential gain in the count density over any fixed inverse power of the coupling.

For a physical sufficient test take a constant \(0<q<1/8\). The initial term in (9) is \(O_a((8q)^l\log\beta)=o(1)\). A sufficient input for \(\limsup z_m\le c/(1-8q)\), \(c\ge0\), is
\[
                 G_j\le c(m/H_j)^3\qquad(0\le j<l).
\]
Indeed \(m/H_j\le 2^j(1+1/b_0)\). One can instead use the signed weighted sum itself. At \(q=1/10\), \(c=.006\) yields \(\limsup z_m\le .030\) in the full sector, hence \(\limsup S_m\le e^{.030}-1\) and \(\limsup K_m\le .060\). In the even sector \(c=.003\) suffices for the same full-sector limit on K by the additional source inequality \(S_m^{\rm full}\le2S_m^+\) of SEED71qvzn. At exactly \(q=1/8\) on every step the initial allowance is still \(O_a(\log\beta)\). One needs a margin or other payment. No product of small exceptional probabilities is being asserted.

### 7. Gaussian calibration and the unresolved Wilson input

Consider one real stationary scalar mode on a time ring, with step decay \(e^{-\omega}\), \(\omega>0\). For \(H=4a\) put \(u=e^{-a\omega}\). The scalar transfer can be taken to be the Ornstein–Uhlenbeck transition on standard Gaussian measure, with eigenvalues \(e^{-j\omega},\ j\ge0\). Closing it to a ring gives covariance proportional to the sum of the two directional exponentials. Equivalently invert the periodic quadratic form \(\sum_i (x_{i+1}-e^{-\omega}x_i)^2\) by summing the decaying line covariance over period images. Standardize the three observations to unit variance. Then
\[
 c=\operatorname{Corr}(Z,Y)=\frac{u+u^3}{1+u^4},\qquad
 r=\operatorname{Corr}(Y,Y')=\frac{2u^2}{1+u^4}.
\]
Conditional on the scalar noisy observation of Z at s, the conditional correlation between Y and Y' is
\[
       k_s=\frac{r+(r-c^2)s}{1+(1-c^2)s},\qquad
        E b(Y)^2=\frac{c^2}{(1+s)(1+(1-c^2)s)}.
\]
These follow by a rank-one Gaussian update. The regression b is a multiple of the conditionally centered Y, an eigenvector of K of eigenvalue \(k_s\). The joint regression is exactly \((b(Y)+b(Y'))/(1+k_s)\), so the spectral projection in (6) has zero residual. The scalar information values give
\[
 J=-\tfrac12\log(1-c^2),\qquad
 J+R=-\tfrac12\log(1-2c^2/(1+r)),\qquad
 \gamma=2-\frac{\log(1-2c^2/(1+r))}{\log(1-c^2)} .
\]
In the ultraviolet limit \(u\to0\), \(\gamma=3u^2+O(u^4)\). At fixed positive q the forecast cost \(J(\gamma-q)\) has leading term \(-qu^2/2+O_q(u^4)\). After the pressure subtraction, \(z_H-q z_h=-qu^2+O_q(u^4)\). For \(a\omega\downarrow0\), both small arguments inside the two logarithms are comparable to \((a\omega)^2\), hence \(\gamma\to1\). The full transfer gives \(z_H=-\log(1-u^4)\) and \(z_h=-\log(1-u^2)\). Thus this massless limiting regime really does retain the long modes. The example checks the exponents and the direction of the comparison. It supplies no Wilson channel bound.

### 8. A polynomial signal cutoff with a relative Wilson error

For the sequential reveal, the absolute high-signal price after (7) admits a substantial improvement. Put
\[
 w_0=(1+12\beta)^{-1},\quad M_0=2w_0/\sqrt3,\quad P\ge1,\qquad
 S\ge144(1+\beta)^2 .
\]
Then on the same finite geometry,
\[
 \boxed{\displaystyle
 B-B_S\le
   \frac{64(128+36\beta^2)+272 P^2/M_0^2}{S}\,J
       +\frac{4096n e^{-P}}{M_0^2 S}+32n e^{-S/8}.}                 \tag{10}
\]
All histories in this estimate are genuine. In particular it is unnecessary to bound a failure probability after a rare angular selection. For \(\log m=O(\beta)\), taking \(P=C\beta\) with sufficiently large fixed C gives an exponentially small absolute term with any prescribed fixed decay exponent. A polynomial \(S\gg\beta^4\) then suffices for a vanishing relative coefficient. The bound concerns the high signal endpoint, where the noisy reading is nearly exact.

**A single-link relative Fisher estimate.** Use any two Haar densities \(p_0,p_1\) that are mixtures of the normalized tilts with fields of length at most \(6\beta\). Write \(D=D(p_1\Vert p_0)\). We claim
\[
 I=\int p_1|\nabla\log(p_1/p_0)|^2
       \le M_0^{-2}(34P^2D+512e^{-P}).                              \tag{11}
\]
Here and below gradients on the link are spherical. For each of the three left quaternion circles take the complex angular strip of half-width \(w_0\). The tilt exponent has imaginary part of magnitude at most \(6\beta\sinh w_0\le3/5\) and its real change from the unshifted value is at most \(6\beta w_0^2\le1/8\). Thus both densities have positive real part there, and their principal square roots have integrated squared modulus at most \(e^{1/8}\) at every shift. The harmonic argument of SEED23b §2 now gives, for \(\Delta=\sqrt{p_1}-\sqrt{p_0}\) and spherical degree projections labeled l,
\[
        \sum_l\cosh(M_0\sqrt{\lambda_l})\|\Delta_l\|_2^2\le8,
                    \qquad \lambda_l=l(l+2).
\]
Indeed Parseval on the two boundaries averages to the multiplier \(\cosh(2w_0 k)\) at circle frequency k. On each degree the average of the squared frequencies in the three circles, weighted by the squared Fourier coefficients, is \(\lambda_l/3\) by the Laplacian identity. The degree projections commute with the circles. Use convexity of \(\cosh(2w_0\sqrt x)\) in x. This argument works for arbitrary mixtures.

Since \(\|\Delta\|_2^2\le D\) by Jensen and \(x^2/\cosh x\le8e^{-x/2}\) for \(x\ge0\), splitting at \(M_0\sqrt{\lambda_l}=2P\) gives
\[
 \int|\nabla\Delta|^2\le M_0^{-2}(4P^2D+64 e^{-P}).
\]
Use \(\sqrt{p_1}\nabla\log(p_1/p_0)=2\nabla\Delta-\Delta\nabla\log p_0\),
\(|\nabla\log p_0|\le6\beta\) and \(72M_0^2\beta^2\le2\) to get (11).

**Posterior comparison.** With earlier links F and Y given, take \(p_0\) as the conditional law of W given F alone and \(p_1\) that given F,Y. At noisy reading d the posterior laws \(\nu_i\) are obtained by tilting by \(e^{d\cdot w}\). Write \(R=|d|,\ e=d/R\) locally and \(m_i=E_i W\) under \(\nu_i\). The sphere integration of §4, subtracting the two identities, gives
\[
 (3+R)(m_1-m_0)=(E_1-E_0)Q+E_1\nabla\log(p_1/p_0),\qquad
 Q=W R(1-e\cdot W)+\nabla\log p_0 .
\]
If \(R\ge s/2,\ s\ge S\), each \(\nu_i\) is a new mixture of tilts in direction \(u=(d+l)/|d+l|\), length \(k\ge R/2\). For each such tilt
\(E(1-u\cdot W)^2\le15/(4k^2)\). In fact the variable \(1-u\cdot W\) has the gamma law of shape \(3/2\) and rate k weighted by the decreasing factor \((2-x)_+^{1/2}\), then normalized. Since \(|u-e|\le12\beta/R\),
\[
 E_i [R^2(1-e\cdot W)^2]\le
       8 R^2 \frac{15}{4(R/2)^2}+2(144\beta^2/R)^2\le128 .
\]
Here \(1-e\cdot W\le2(1-u\cdot W)+|u-e|^2\). Comparing the square roots by Cauchy yields
\[
 |(E_1-E_0)Q|^2\le
 2(E_1+E_0)|Q|^2 D(\nu_1\Vert\nu_0)
 \le 8(128+36\beta^2)D(\nu_1\Vert\nu_0).
\]
Average the squared identity under the observation law from \(p_1\). The mean posterior divergence is at most D by KL disintegration, and the last squared score term has expectation at most I before the factor from squaring the sum. The exceptional event \(R<s/2\) costs at most \(4e^{-s/8}\) in squared mean difference. Hence
\[
 E_{d|F,Y}|m_1-m_0|^2\le
       s^{-2}[64(128+36\beta^2)D+8I]+4 e^{-s/8}.
\]
Integrate, average the actual F,Y and sum over links. The sum of D after averaging is J. This proves (10).

For example suppose (6) is tested only up to S, giving \(\gamma_S\le q_0\). Then
\[
 J\gamma\le q_0 J+(1-q_0)(B-B_S)/2 .
\]
This follows by splitting the direct sum and using the bound one on its spectral multiplier. Thus the relative term in (10) can be paid by a fixed or polynomially shrinking margin on q. The additive term remains an absolute price to sum in the recurrence. There is still an unestimated range of actual Wilson responses inside this polynomial window.

**GAP.** At growing coupling the missing input is a sufficiently small weighted residual of the one-sided Wilson forecasts under the true conditional reflected transition, or a sufficient signed sum in (9). A local width bound for every fixed polynomial scale justifies the initial term, without bounding this residual in the longer rings. A one-link energy bound on the raw field alone does not give a lower fraction of B erased by redraws. The criterion uses all multiplicities and keeps the original volume at a given cutoff. It yields no continuum statement without the required estimates and returns on the same issued family.
