# YM-R401 | The spatial angular entropy and a loss from observing the whole field

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson probability \(\mu\) in four dimensions, price \(1-\operatorname{Re}U_p\), unit quaternions, probability Haar and coupling \(t\). Let the periods be \(m,N_1,N_2,N_3\) with \(m\) time, all in \([b,2b]\), and put \(W=mV,\ V=N_1N_2N_3,\ L=\log t,\ T_0=\tfrac32L+\log L\). Write \(X\) for the central spatial field. Use the finite gauge-invariant ensembles of YM-R397, energy \(\bar E=\sum_i\pi_i\int|d\sqrt{f_i}|^2d\mu\) in the original round link metrics and nats. Write \(\Gamma_X(\theta)\) for the supremum of \(I(B:X)-\theta\bar E\) and \(\Gamma_U(\theta)\) for the corresponding supremum with the entire field \(U\).

Take \(t\) sufficiently large, \(b_*\) sufficiently large and \(c_0\) sufficiently small. Under the short-box hypotheses below, for
\[
                          b_*\le b\le c_0\sqrt t                   \tag{1}
\]
we propose
\[
 \boxed{\begin{aligned}
    \Gamma_X(\theta)&\le T_0+C(1+b^3/t)
                                     &&(\theta\ge C_E b^2/t),\\
    \Gamma_U(\theta)&\ge 2L+\log L-C_M
                                     &&(0<\theta\le M b^2/t).
 \end{aligned}}                                                     \tag{2}
\]
Here \(M\) is any fixed positive constant. With the trace inputs specified in Section 6 one also has
\[
 \boxed{\begin{aligned}
    \Gamma_X(\theta)&\le T_0+C(1+L^{3/4}) &&(\theta\ge C_E b^2/t),\\
    \Gamma_X(\theta)&\ge T_0-C_M
                   &&(0<\theta\le M b^2/t,\quad
                       m=b\ {\rm even},\quad N_i=2b).
 \end{aligned}}                                                     \tag{3}
\]
In particular on the latter geometry at fixed sufficiently large \(\theta t/b^2\) this gives the proposed \(T_0+O(1)\) through \(b\le t^{1/3}\) and the leading \((3/2+o(1))L\) on the larger range (1). The full-field bound in YM-R397 cannot have \(T_0+O(1)\) as a general replacement for its unspecified log cost on the basis of an argument valid throughout (1). Even when both bounds in (2) apply on the same geometry and duration, the unobserved temporal angle can matter at leading order for the full ensemble.

## Labels

**conjectured**. Paper argument for independent review. For (2) use the deterministic fifth-norm chart, Hessian and inverse bounds of YM-R351, the high-probability coverage of YM-R355, the angular estimates of YM-R326 and the bounded oscillation
\[
                {\rm osc}_{a\in\mathcal A}\log(Y_N(a)/G_N(a))\le C
                                                                         \tag{4}
\]
in the notation of YM-R365 on these boxes. Sufficient inputs are discussed in YM-R370 and YM-R389. The comparison of spatial marginals uses the ordinary, fixed linear slice, including its nonzero temporal modes at zero spatial frequency. The proof of (3) adds short-box transfer bounds and, for its lower estimate, YM-R388. This note makes no assertion of (4) or of the sharp log coefficient throughout the enlarged widths of YM-R397. No measurement or formal replay.

## Evidence

### 1. Signs, the angle law and residual energy

On the unweighted chart use the ordinary mean-zero co-closed slice \(\mathscr V\), \(D\) the positive scalar Laplacian, the counting metric and
\[
       U'_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,
                 \qquad v\in\mathscr V,\quad b[v]_5<\epsilon ,
\]
where \([v]_5=W^{-1/5}\|v\|_5\), \(U'\) is a fixed wrapping sign translate of the original field, and
\[
      \mathcal A=\{a:\max_i N_i|a_i|<0.55\pi,\
                         b\,{\rm dist}(a,\mathcal C)<\kappa\}.
\]
Here \(N_0=m\) and \(\mathcal C\) is the collinear cone. The tuple consists of imaginary quaternions. Put
\[
       y_i=W^{1/4}\operatorname{Im}e^{a_i},\qquad
       \delta=t^{-1/2},\qquad
       z=t S_a(0)=2t\sum_{i<j}|y_i\times y_j|^2 .
\]
The \(y_i\) are bounded. In the normalized density of a specified full chart, the angular probability in \(y\)-coordinates satisfies
\[
      d\mathfrak a(y)\le C \delta^{-6} L^{-1}e^{-c z}\,dy,\qquad
                         \int e^{c' z}d\mathfrak a(y)\le C          \tag{5}
\]
for some \(0<c'<c\). This follows from YM-R326 (2), (10) and (4) exactly as in YM-R365 Section 2. In detail, the angular factor left after taking out \(Y_N/G_N\) is \(e^{-z} L_a\), where \(L_a\) is the determinant factor of that section. Its integral in \(da\) is at least \(c W^{-3}\delta^6 L\). The error \(C\log(2b)\sqrt{z/t}\) is absorbed by half the price, and \(W^3 da\le C\,dy\). For the exponential moment, on the region where \(|y_1|=R\) is largest after a permutation, the other three parallel coordinates cost \(O(R^3)\) and their six transverse coordinates cost \(C\min(R,\delta/R)^6\) by the cross terms. Integrating with \(R^2 dR\) gives at most \(C\delta^6 L\), including the smaller region \(R\le\sqrt\delta\). This proves (5).

Use one cutoff \(\chi_j\) per wrapping sign image as in YM-R397 Section 1, here on the quantities
\[
                  \max_i N_i|a_i|,\quad b\,{\rm dist}(a,\mathcal C),
                                      \quad b[v]_5 .
\]
Take it equal to one below the inner thresholds \(0.54\pi,\kappa/2,\epsilon/2\), and zero before the outer boundary, with Lipschitz transitions finishing halfway to that boundary. Extend by zero outside its image. The original field lies in at least one such inner chart except for probability \(t^{-60}\), by YM-R355 with smaller size thresholds, the initial \(0.53\pi\) handle cap and the angle displacement control in YM-R351 Section 4. At the smallest fixed \(b\) the small-scale estimate \(b\sqrt{L/t}=o(1)\) is sufficient. Take \(c_0\) small enough for the indicated polynomial exponent.

Set \(s_j=\sin(\pi\chi_j/2)\prod_{l<j}\cos(\pi\chi_l/2)\) in fixed order and \(s_\perp=\prod_l\cos(\pi\chi_l/2)\). Draw \(J\) with these squared probabilities. These are gauge-invariant Lipschitz amplitudes, with
\[
          \Pr(J=\perp)\le t^{-60},\qquad
                        \int\sum_j|d s_j|^2d\mu\le C/b^2,            \tag{6}
\]
where the sum includes the fallback. For details, the mean-zero gauge inverse at unit link speed gives \(\sqrt W|\dot a|+\|\dot v\|_2\le C\), as in YM-R381 Section 2.1 by the inverse at zero and \(\|v\|_4\le C\epsilon\). The pinning correction rotates the coordinates simultaneously and does not affect the cutoffs. Angular derivatives thus cost \(C/b\). The fifth-norm derivative costs \(C b W^{-1/5}\) and is supported above its inner threshold. At fixed \(a\) the unweighted transverse law \(\nu_a\) has negative log Hessian at least \(ctD\) by YM-R351 (2). Its entry means vanish by translations and its moments of every fixed order \(p\) are \(O_p(t^{-p/2})\) in order \(p\) by the bounded inverse diagonal and exponential concentration as in YM-R374 (16). Thus the expected value of \(b[v]_5\) is at most \(C b/\sqrt t\). Its Lipschitz constant in the \(D^{1/2}\) metric is at most \(C b W^{-1/5}\) by \(\|w\|_5\le\|w\|_4\le C\|D^{1/2}w\|_2\) on the slice. Consequently the transition has probability at most \(C e^{-ct/b^{2/5}}\) by that concentration. Integrating over the angular marginal and using each image mass at most one proves (6).

Write \(\mathcal O=[X]\) for the spatial gauge orbit. Gauge invariance of the label and the field gives \(I(B:X)=I(B:\mathcal O)\), since the label probabilities conditioned on \(X\) are constant on each orbit. At \(J=j\ne\perp\) one may further disclose the continuous \(a\). The conditional likelihoods and \(s_j\) do not depend on the pinned gauge variables. The fixed-angle log-Sobolev bound for \(\nu_a\) is \(C b^2/t\) by the ordinary gap of \(D\). By the chain rule,
\[
 I(B:X)\le C+C_E(b^2/t)\bar E+
              \sum_{j\ne\perp}\Pr(J=j)\,I(\mathcal O:a\mid J=j).
                                                                         \tag{7}
\]
Indeed first adjoin \(J\) and then the angle to the label for the retained terms. At fixed \(j,a\) bound the residual by the label information of the entire remaining field. Relative to the unweighted reference \(\nu_a\) its label densities are proportional to \(s_j^2 f_i\). Integrating the normalized entropy inequalities against the actual record, angle and label probabilities leaves the gradients of \(s_j\sqrt{f_i}\) integrated against the unweighted chart measure. The forward chart differential in \(v\) has bounded norm. Sum using (6) and the pointwise mean of the likelihoods. The fallback uses the all-link Haar inequality of YM-R397 (20) with cost \(C t^{-1}(\bar E+b^{-2})+C W(t+L)t^{-60}\) by the same product rule on \(s_\perp\sqrt{f_i\,d\mu/d\sigma}\), with \(\sigma\) all-link Haar. These bounds justify (7) without an entropy of the continuous angle itself.

### 2. Cover the spatial triple modulo rotations

Use quotient distance minimizing the Euclidean tuple distance over common \(SO(3)\) rotations. We need a discrete description of the three spatial \(y_i\)'s at resolution \(C\delta\). We show it can use a code \(C_{\rm sp}\) with
\[
            \sum_{j\ne\perp}\Pr(J=j)\,H(C_{\rm sp}\mid J=j)
                                                       \le T_0+C .  \tag{8}
\]
To see this, specify first \(k=\lceil\sqrt z\rceil\). Its weighted entropy and mean \(\log(1+k)\) are bounded by (5), for example by comparison to a geometric mass function. On each \(k\) the cover needs at most \(C L\delta^{-3}(1+k)^3\) cells. Here is an explicit count.

Let \(R\) be the largest length in the spatial triple. Choose a maximizing component with a fixed tie rule. On each dyadic class \(R_0\le R\le 2R_0\) with \(R_0\gtrsim\sqrt\delta\), rotate that vector onto the first axis. The three parallel coordinates cost at most \(C(R_0/\delta)^3\) cells. Each of the other two transverse vectors has length at most \(C k\delta/R_0\) by its cross product with the first. Rotate the longer of the two onto the second axis, retaining the third coordinate of the other with its sign. This leaves three transverse real parameters with at most \(C(1+k/R_0)^3\) cells. A zero longer vector causes no choice. The product is at most \(C\delta^{-3}(1+k)^3\), since \(R_0\) is bounded. For \(R\le\sqrt\delta\) the same rotation rule leaves six parameters of size \(C\sqrt\delta\), with \(C\delta^{-3}\) cells. The zero tuple has its own convention. There are \(O(L)\) classes in total. In each nonempty cell of the retained angular support use one actual spatial representative \(a'_{\rm sp}\) from that cell and set \(a'_0=0\). The inverse sine coordinates give after a common rotation
\[
                           |a_{\rm sp}-a'_{\rm sp}|\le C\delta/b.    \tag{9}
\]
Choose a maximizing perpendicular vector and the common rotation measurably, using any fixed measurable completion at degeneracies. The cutoffs keep both angular tuples a fixed fraction away from the outer boundary in (4)'s chart. Deleting the time component preserves the domain by the competing collinear projection. Each spatial connecting segment at zero time stays in the domain for large \(t\) by (9) and the distance margin.

To use (8) in (7) we need an upper bound for the **remaining** dependence of the slice on the full angle, particularly its temporal entry. The next two sections give one such bound by a Gaussian comparison of just the spatial marginal.

### 3. A projected Fisher bound against the Gaussian at fixed angle

Let \(Q_a=S_a''(0)\) on \(\mathscr V\), and \(G_a=Q_a^{-1}\) extended by zero off the slice. Denote by \(R\) the restriction to the three spatial components at time zero in the pinned representative \(e^v e^a\), so \(Rv\) here is a linear array of spatial **fluctuation** coordinates. Write \(\Sigma_a=R G_a R^*\) and \(\gamma_a\) for the centered spatial Gaussian with covariance \(\Sigma_a/t\). The actual law \(\rho_{j,a}\) of \(Rv\) given \(j,a\) uses the selection weight \(s_j^2\) in \(\nu_a\). We claim
\[
      \sum_{j\ne\perp}\int D_{\rm KL}(\rho_{j,a}\Vert\gamma_a)
                                           \,d\Pr(j,a)
                                        \le C(1+V/t).               \tag{10}
\]

For spatial frequency \(p\) let \(\eta_p=\rho(p)+b^{-1}\), with \(\rho(k)^2=\sum_i|1-e^{\mathrm i k_i}|^2\) in the indicated dimensions. Under unitary Fourier transforms
\[
        \Sigma_a(p)=m^{-1}\sum_l [G_a(l,p)]_{{\rm sp},{\rm sp}},
               \qquad c\,\eta_p^{-1}I\preceq\Sigma_a(p)
                                                  \preceq C\,\eta_p^{-1}I .
                                                                         \tag{11}
\]
The time frequency is \(l\). At the total zero mode the summand is zero. For the upper bound use YM-R326 (4) and the inverse-square sum in the temporal coordinate. For the lower bound, \(G_a(l,p)\) dominates \(c\rho(l,p)^{-2}\) times the ordinary transverse projection. The spatial block of that projection has smallest eigenvalue at least \(\rho(l)^2/\rho(l,p)^2\). Sum over \(l\) with \(\rho(l)\asymp\eta_p\), of which there are at least \(c m\eta_p\). For small \(\eta_p\) use temporal integer indices comparable to \(m\eta_p\), starting at one, and for larger \(\eta_p\) use an interval away from zero. This proves (11), including spatial frequency zero. In particular the spatial restriction is onto.

Let
\[
           \Psi_a(v)=t\big(S_a(v)-S_a(0)-\tfrac12\langle v,Q_av\rangle\big)
                                  -\log(J(a,v)/J(a,0)),\qquad
           M_a=\Sigma_a^{-1/2}R G_a .
\]
The full Gaussian on \(\mathscr V\) has covariance \(G_a/t\). Relative to it the actual conditional law at \(j,a\) has square-root density proportional to \(s_j e^{-\Psi_a/2}\) extended by zero. The amplitude is supported strictly inside the chart. The Gaussian conditional given \(Rv=w\) has mean \(G_a R^*\Sigma_a^{-1}w\) and fixed covariance on the kernel of \(R\). Differentiating its integral of the likelihood and using Cauchy on the derivative of its square root, then using the spatial Gaussian log-Sobolev bound, gives
\[
     D_{\rm KL}(\rho_{j,a}\Vert\gamma_a)
       \le \frac{C}{t\,\nu_a(s_j^2)}
                 \int\big( \|M_a\nabla_v s_j\|^2+
                             s_j^2\|M_a\nabla_v\Psi_a\|^2\big)d\nu_a .
                                                                         \tag{12}
\]
For instance the directional derivative of the full Gaussian conditional mean in the direction \(\Sigma_a^{1/2}p\) is \(G_a R^*\Sigma_a^{-1/2}p\). This explains the projected gradient in (12). Use smooth approximation inside the domain for Lipschitz amplitudes. The normalization \(\nu_a(s_j^2)\) cancels on integration in (10). Since \(M_a^*M_a\preceq G_a\preceq C b^2 I\), the first term contributes \(O(1/t)\) by (6) and the bounded forward differential.

For the second term discard \(s_j^2\) after cancellation and estimate under \(\nu_a\) itself. Put \(F=\nabla_v\Psi_a\). This is a translation-equivariant field projected onto the linear slice. Its law is invariant under translations. The distinct Fourier coefficients have zero cross covariances with the usual complex conjugate, and the mean is zero by omission of the constant. Thus (11) gives
\[
             \mathbb E_a\|M_a F\|^2
              \le\frac{C}{m}\sum_{k=(l,p)\ne0}
                   \rho(k)^{-3}\mathbb E_a|\widehat F(k)|^2,        \tag{13}
\]
using \(\eta_p\le C\rho(k)\) for every nonzero total frequency. The expectation in (13) is unweighted by the selection.

Here are details controlling this last sum. Write \(x=\sqrt t\,v\) for this calculation. Its law has variance bound \(C D^{-1}\) in the gradient form and bounded fixed entry moments as in Section 1. Put \(r_k=\rho(k)^{-2}\) for \(k\ne0,\ r_0=0\). For every nonzero frequency,
\[
              \mathbb E_a|\widehat F(k)|^2
                        \le C\left(1+W^{-1}\sum_l r_l r_{k-l}\right).
                                                                         \tag{14}
\]
Indeed the leading term of \(F\) is the gradient in \(x\) of the local cubic of the action, by the factor \(t\) and \(v=x/\sqrt t\). Test it on a unit Fourier vector at \(k\) and apply the variance bound in \(x\). Its differentiated Fourier component at \(l\) is a linear functional of \(x\) supported at the single complementary frequency with norm at most \(C/\sqrt W\), since both unit Fourier inputs have entries bounded by \(C/\sqrt W\), and the cubic has bounded local incidence. The covariance of \(x\) is bounded by \(C D^{-1}\). Summing the resulting products of the two multipliers gives the convolution in (14), with reversal of a frequency harmless by symmetry. This is the single-frequency calculation of YM-R323 (5). The constant and linear terms in \(F\) from the action vanish by projection and the subtracted quadratic. For the local higher terms the derivative in \(x\) of the tested remainder has squared expected norm at most \(C/t\), by Taylor's estimate \(C t^{-1/2}\) times a bounded local sum of squared entries of \(x\) in the differentiated coefficient, and the fourth entry moments. For the Jacobian term the derivative norm is at most \(C/\sqrt t\) by YM-R351 (2). The variance bound on each remainder now costs at most \(C b^2/t\le C\). Each tested term is centered by translation invariance. This proves (14).

The normalized sum of \(r_k^{3/2}\) times the right side of (14) is bounded uniformly. Indeed the four-dimensional shell count gives \(W^{-1}\sum r_k^q\le C_q\) for \(q<2\). On the frequency group with probability counting measure use Hölder at \(5/4,5\) on \(r^{3/2}\) and the normalized convolution \(r*r\), and Young's convolution bound from \(5/3,5/3\) to \(5\). The required moments are \(15/8,5/3\). Thus (13) is \(O(W/m)=O(V)\). Substitution into (12) proves (10).

### 4. Discard the temporal angle in the spatial Gaussian, keeping the actual links

We compare to just one reference law per code in (8). The relevant cancellation is
\[
            \partial_{a_0}\Sigma_a(p)|_{a=0}=0,\qquad
            \|\partial_a^j\Sigma_a(p)\|\le C_j\eta_p^{-1-j},
                                                               \quad j=1,2 .
                                                                         \tag{15}
\]
For the derivative bounds use YM-R326 (4) on the fixed ordinary slice, the inverse rule and the time sum of \(\rho(l,p)^{-2-j}\), omitting the total constant. To check the vanishing derivative take only a temporal constant in a fixed color direction with scalar parameter \(c\), all spatial constants zero. This is a flat connection. On a mode \((l,p)\ne0\) and a complex adjoint color charge \(\sigma=0,\pm1\), its full action Hessian is
\[
            |B|^2 I-BB^*,\qquad
       B_0=1-e^{\mathrm i(l+2\sigma c)},\qquad
                  B_j=1-e^{\mathrm i p_j}\quad(j\ {\rm spatial})
\]
by the linearized curl at a flat field. The ordinary projection \(\Pi\) at this frequency kills \(B\) at \(c=0\). Therefore the derivative of \(BB^*\) compressed to that fixed slice is zero there. The derivative of the inverse on this slice is consequently \(-4\sigma\sin(l)\rho(l,p)^{-4}\Pi\), with an immaterial possible reversal of the charge convention. The spatial block of \(\Pi\) is even in \(l\). Summing the derivative over \(l\) proves (15), also for \(p=0\) and for a self-opposite mode on an even cycle.

Use the common rotation giving (9) and rotate the spatial fluctuations with it. This preserves (10) by covariance of the Gaussian family, and does not change the spatial orbit. Denote the rotated tuple still by \(a\), and the code representative by \(a'=(0,a'_{\rm sp})\). We have \(|a|\le C/b\). Applying (15) along radial segments to bound the temporal derivative, then along the deletion of \(a_0\) and the short spatial segment in (9), gives
\[
            \|\Sigma_a(p)-\Sigma_{a'}(p)\|
                \le C\big(b^{-2}\eta_p^{-3}
                                  +\delta b^{-1}\eta_p^{-2}\big).   \tag{16}
\]
Deleting just the temporal component stays in the domain throughout by reducing that entry of any competing collinear projection, and radial segments remain inside as well. By (11), the relative covariance eigenvalues stay in an absolute positive compact interval. The squared Hilbert–Schmidt norm of the relative covariance minus identity is at most
\[
             C\sum_{j=0}^{C b}(1+j)^2
                   \big((1+j)^{-4}+\delta^2(1+j)^{-2}\big)
                                   \le C(1+b/t)\le C,              \tag{17}
\]
where \(j\) measures the spatial frequency in units of \(1/b\). The cancellation in (15) removes a term that would otherwise allow an order-\(b\) bound.

The spatial links are \(e^{w_e}e^{a_i}\) at \(w=Rv\). To use the reference at \(a'\) let
\[
             d_i=\log(e^{a_i}e^{-a'_i}),\quad |d_i|\le d_*=C\delta/b,
       \qquad w'_e=\log(e^{w_e}e^{d_i})=d_i+L_i w_e+E_i(w_e).
\]
Only spatial directions occur. The principal logarithm is used in a fixed small neighborhood of one. Indeed \(\max|w_e|\le C\epsilon b^{-1/5}\) throughout the chart. Take \(L_i\) the differential at zero. Smoothness and the identity map at \(d_i=0\) give
\[
       \|L_i-I\|\le C d_*,\quad
       |E_i(w_e)|\le C d_*|w_e|^2,\qquad
                          \|E_i'(w_e)\|\le C d_* |w_e| .
\]
These maps are injective on the support by the exponential coordinates. Write \(L'\) for the repeated block matrix of \(L_i\), and \(d'\) for the spatially constant shift. The affine image \(d'+L'\gamma_a\) has bounded log Rényi integral of some fixed order \(1+\eta>1\) relative to \(\gamma_{a'}\). To verify this, (17) survives the constant-in-space linear map since its additional squared relative error is at most \(C V d_*^2\le C\) by (11) modewise. The mean has squared norm at most \(C t V d_*^2/b\le C\) in the reference precision by (11) at \(p=0\). In reference-whitened coordinates diagonalize the covariance. Each eigenvalue \(\lambda\) stays in a fixed compact interval of positive numbers. Choose \(\eta>0\) so \(1+\eta-\eta\lambda\ge1/2\) throughout. For the centered normal the log integral per direction is
\(-\tfrac\eta2\log\lambda-\tfrac12\log(1+\eta-\eta\lambda)\), bounded by \(C(\lambda-1)^2\) by Taylor. Completing the square with a mean adds at most a constant times its square. This proves the assertion.

For any law \(\rho\) of \(w\) with finite divergence to \(\gamma_a\), apply the entropy inequality to \(\eta\) times the log ratio of the two Gaussian densities, under the affine image of \(\rho\) relative to the affine image of \(\gamma_a\). We obtain
\[
 D_{\rm KL}\big((d'+L' w)_\#\rho\Vert\gamma_{a'}\big)
                              \le C\big(1+D_{\rm KL}(\rho\Vert\gamma_a)\big).
\]
The notation on the left denotes the pushforward by the indicated map. Under the actual conditional laws in (10), replacing this affine image by the image under \(w'\) changes the averaged upper bound by at most \(C b^2/t\). In fact the Jacobian log change is bounded by \(C d_*\sum_e|w_e|\), and the change of the Gaussian log weight is bounded by
\[
                 C t\big(\|E(w)\|_2\|d'+L'w\|_2+\|E(w)\|_2^2\big)
\]
because the reference precision is at most \(C t I\). These estimates follow by change of variables on the support. For the average over records and angles use the unweighted entry moments in Section 1, dropping the bounded selection factors after normalization cancels. In particular the averaged squared norms of \(E(w)\) and \(d'+L'w\) are at most \(C V d_*^2/t^2\) and \(C V/t\), respectively. Cauchy bounds the full average error by \(C V/(bt)=O(b^2/t)\).

For each sign and code take the reference orbit law obtained by drawing \(w'\) from \(\gamma_{a'}\), using \(e^{w'_e}e^{a'_i}\) and undoing the spatial wrapping signs. The actual orbit has exactly this form with the transformed conditional fluctuation. The pinned spatial gauges disappear on passage to the orbit. By data processing, (10) and the preceding estimates the integrated divergence to these references is at most \(C(1+V/t)\). At a fixed sign and code its mean bounds the conditional information of the angle with the orbit, since the excess over that information is the divergence of their mixed orbit law to the same reference. By (8) and the chain rule,
\[
          \sum_{j\ne\perp}\Pr(J=j)\,I(\mathcal O:a\mid J=j)
                                             \le T_0+C(1+V/t).
\]
Together with (7) this proves the first line of (2).

### 5. An obstruction to charging the whole angular tuple

In the quotient of **four** vectors in a fixed bounded ball by common rotations, each ball of radius \(2\delta\) has angular probability at most \(C\delta^4/L\) under (5). We check the extra dimension carefully. At its center \(y^*\) let \(\sigma_j\) be the three singular values of \(w\mapsto(w\times y_i^*)_{i=0}^3\). The orbit admits a cover by at most \(C\prod_j(1+\sigma_j/\delta)\) Euclidean balls of radius \(\delta\), as in YM-R365 (6). Indeed in the exponential coordinates of rotations near the identity, a box of sides \(c/(1+\sigma_j/\delta)\) in principal directions moves the tuple by at most \(\delta/3\), and Haar density is bounded below there. A separated family in the orbit has disjoint smaller balls of this minimum Haar mass. Its Euclidean tube thus has volume at most \(C\delta^{12}\prod_j(1+\sigma_j/\delta)\). The singular values each change by at most \(C\delta\) throughout the tube after alignment.

At an actual tuple in this tube let \(R=\max_i|y_i|\). Two singular values are at most \(C R\), and the third at most \(C\min(R,\delta\sqrt z/R)\) by testing the direction of a longest vector. When \(R\le\delta\) the product is bounded. Otherwise it is at most \(C(R/\delta)^2(1+\sqrt z/R)\le C\delta^{-2}(1+\sqrt z)\) since the vectors are bounded. Thus throughout the tube \(e^{-cz}\prod_j(1+\sigma_j/\delta)\le C\delta^{-2}\). Combining the volume and density bounds proves the claimed probability, including nearly singular orbits.

Take a finite maximal \(\delta\)-separated net of the ambient bounded quotient region. At each retained sign use output amplitudes proportional to
\[
                        (2-\operatorname{dist}(y,y_l)/\delta)_+
\]
over net points \(y_l\), normalizing by the square root of the sum of squares. Include the sign in the output and multiply those amplitudes by \(s_j\). Use one fallback amplitude. The net normalization is at least one, and overlap is uniformly bounded by lifting all nearby centers into an ordinary Euclidean ball about the tuple and using separation in dimension twelve. These are gauge-invariant Lipschitz amplitudes with squared sum one. For the integrated sum of squared derivatives the cost is at most \(C(t/b^2)\). Indeed the angular coordinates have speed at most \(C W^{1/4}/\sqrt W\le C/b\) up to common rotations, invisible to quotient distance. Use the bounded overlap and (6).

Each retained output has probability at most \(C\delta^4/L\) since integration against its sign image only lowers the normalized chart bound. Their combined mass is at least \(1-t^{-60}\). Therefore the output entropy is at least \(2L+\log L-C\), whereas the conditional output entropy given the entire field is bounded by a constant from the overlap and the finite number of signs. These probabilities supply the required test ensembles after approximation. For instance convolve all the probabilities by the same product round heat on all links at a time tending to zero at each fixed geometry, omitting identically zero outputs. Smooth strict positivity and gauge invariance follow from the kernel and its isometry invariance. They still sum to one. Divide by the actual output priors to obtain the normalized likelihoods. Cauchy under the random isometric translations representing the convolution bounds the sum of square-root energies by the convolution of the original sum. Its integral against smooth \(\mu\) tends to the original integrated cost. The information converges by uniform convergence of the finite output probabilities and continuity of finite entropy. This proves the lower bound in (2).

### 6. Translated observations and short-box trace bounds

Here assume the mixed trace estimates of YM-R370 (3), (10) at the short scales used below, as extended to fixed lower sides in YM-R389 Section 6. These imply
\[
       z_A(m)\ge T_0-C,\qquad
       z_A(d)\le K(d;A)\le T_0+C V/d^3
                                   \quad (b_*\le d\le b)              \tag{18}
\]
for the fixed spatial triple \(A=(N_1,N_2,N_3)\). For the first inequality use \(g(m,A)-q mV\le z_A(m)\) with the slope chosen at side \(b\) in YM-R370, and the comparable-box lower bound. For the second use the upper comparison at side \(d\) and its all-period lower bound at \((2d,A)\) in the expression \(2g(d,A)-g(2d,A)\), with the common slope canceling. Only the specified scales need be included as inputs.

A second estimate uses a **finite** angular record \(D_0\) as in YM-R397 Section 2. At each retained sign replace disclosure of the continuous angle by its bin on a fixed grid of side \(t^{-6}\) in the twelve pinned coordinates. The support margin ensures every used cube lies in the angular domain. Including the fallback gives \(H(D_0)\le C L\). In this case
\[
              I(B:X)\le I(D_0:\mathcal O)+C+C_E(b^2/t)\bar E.      \tag{19}
\]
To see this, keep the entire bin as a common domain in the comparison, without differentiating its indicator. In the unweighted density at any \(v\) the variation of \(t S_a(v)-\log J(a,v)\) over the bin is bounded by \(C t^{-6} W(t+b)\le1\). For the derivative use the bounded local action derivatives, the mean-zero gauge inverse and the determinant trace with \(O(W)\) columns and inverse vertex norm \(C b\), as in YM-R397 (7). The comparison law therefore has bounded ratios to the product of uniform measure on the cube and the fixed-center transverse probability. The latter has log-Sobolev constant \(C b^2/t\), and the cube's constant in Euclidean coordinates is \(C t^{-12}\). Tensorization and bounded perturbation as in YM-R397 Section 3 give the bound \(C b^2/t\) in the squared gradient \(|\nabla_v|^2+W^{-1}|\nabla_a|^2\) since \(W t^{-12}\le C b^2/t\). Now apply the cancellation of (7) inside each bin. Its forward differential has bounded norm for input lengths \(\|dv\|_2,\sqrt W|da|\), and the bins are disjoint. The fallback estimate is unchanged. The chain rule first adjoining \(D_0\) to the label gives (19).

The joint law of \(D_0\) and the orbit \(\mathcal O_j=[X_j]\) is independent of \(j\). Here the bin orientation is pinned, and translation of a general representative could change that orientation. To verify the assertion integrate on a fixed sign chart at \(a,v\) with the pinned gauge already removed, as permitted by the orbit and amplitude invariance. In this representative a time translation acts by translation of \(v\) with \(a\) unchanged. A change of the time seam of a wrapping sign is a central site gauge, and spatial sign seams can be taken at the same spatial positions on every layer. All sign cutoffs are invariant under translation because their chart conditions and values are invariant, up to the simultaneous conjugation of repinning. Uniqueness of each chart justifies this assertion also on overlaps. The action, determinant, slice and fifth norm are translation invariant. Thus the integral at fixed sign and angle bin is the same at every layer. The fallback follows by subtraction from the stationary marginal.

It suffices to improve (2) for \(b>t^{1/3}\). Set \(n=\lfloor L^{1/4}\rfloor\) and place \(n\) slices at times \(\lfloor jm/n\rfloor\) for \(0\le j<n\). For large \(t\) their consecutive cyclic distances are at least \(d=\lfloor m/n\rfloor\), with \(b_*\le d\le b\) and \(d\asymp b/n\). Write their orbit observations as \(O_i\) in any fixed order. By the chain rule and nonnegativity of conditional information,
\[
 \begin{aligned}
        n I(D_0:\mathcal O)
         &=\sum_i I(D_0:O_i)
           \le H(D_0)+\sum_{i=2}^n I(O_i:O_{<i}) .
 \end{aligned}
\]
Each preceding collection is outside the open interval of radius \(d\) around its new slice. Conditional independence of the two arcs given the enclosing spatial caps and data processing give
\[
          I(O_i:O_{<i})\le I(X:X_{-d},X_d)
                     \le 2z_A(d)-z_A(m)\le T_0+C n^3
\]
by YM-R389 (2) and (18). The same comparison includes previous slices lying exactly on either cap. Thus (19) gives
\[
              \Gamma_X(C_E b^2/t)\le T_0+C(1+n^3+L/n).
\]
This proves the upper line of (3) by monotonicity, increasing \(C_E\) if needed for both estimates.

For the lower line take \(m=b\) even, \(N_i=2b\) and \(k=\lfloor b/4\rfloor\) in YM-R388 (1). The same trace inputs at \(d=b-2k\) in (18), which is comparable with \(b\), give \(z_A(b)\ge T_0-C\) and \(0\le z_A(b-2k)-z_A(b)\le C'\). If necessary use the fixed-lower-side argument of YM-R389 at the smaller scale or take \(b_*\) in (1) twice its lower threshold. The transfer comparison gives
\[
        \Gamma_X(\theta)\ge z_A(b)-
            (2+1440\sinh(2)t\theta/k^2)\big(z_A(b-2k)-z_A(b)\big)
                              \ge T_0-C_M
                                \qquad(\theta\le M b^2/t).
\]
This completes (3).

## Not done / not checked

GAP: The separation between full and spatial information is a proposed obstruction to a proof using full-field entropy alone. It does not exclude a bounded remainder on one slice at larger \(b\). The direct one-slice estimate pays \(O(V/t)\) against its Gaussian reference, and the translation method pays the shorter-spacing transfer defect in (18). Neither error is uniformly bounded up to \(\sqrt t\). Above that range the enlarged product chart and its derivatives require separate arguments, as does any bound on its actual angular marginal. The results do not prove a physical seed or a mass gap.

## Resume here

Check the use of the stationary entry moments after cancellation of the selection normalizations in (12). Verify the zero spatial mode and the temporal derivative in (15), the change of variables after (17), and the distinct dimensions of the orbit covers in Sections 2 and 5. For the larger widths a suitable comparison would keep the common nonlinear part of the spatial marginal and estimate only its variation in the temporal angle.
