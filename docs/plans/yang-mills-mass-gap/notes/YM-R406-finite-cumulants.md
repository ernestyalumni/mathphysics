# YM-R406 | Finite-box specific heat and cumulants from a signed insertion

## Result

Consider the periodic fundamental \(SU(2)\) Wilson integral \(I_N(t)=\int e^{-tS}dU\) in four dimensions, with product probability Haar and \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions. Write \(\mathbb E_t\) for its probability expectation at **fixed periods** \(N\). Put
\[
  L=\log t,\qquad \sqrt t\le b\le t^{5/8}/L^6,\qquad
             b\le N_i\le2b,\qquad W=\prod_iN_i,\quad q=9(W-1).
                                                                         \tag{1}
\]
All periods are integers. Use the common coefficients \(\beta,\delta\) and bounded constant \(\gamma_N\) of YM-R403. For the entire argument keep \(\gamma_N\) fixed when varying the coupling. Define
\[
 \begin{aligned}
 B(s)&=\log s+\gamma_N,\qquad
 F(s)=\frac q2+3+\frac{\beta W}s+\frac{2\delta W}{s^2}
                                             -\frac1{B(s)},\\
 Y&=\frac{tS-F(t)}{\sqrt W},\qquad
      s(u)=t(1-u/\sqrt W),\qquad \epsilon=t^{-1/16}/\sqrt W .
 \end{aligned}
\]
Write \(O_*(a)\) for a bound \(C L^C a\) uniform in the allowed boxes and coupling, with constants permitted to depend on each fixed cumulant order.

**Two-sided result.** Suppose the raw energy estimate
\[
                 |s\mathbb E_s S-F(s)|\le C L^C t^{-1/16}                         \tag{2}
\]
holds for the same box at \(s=s(u)\) for every \(-1\le u\le1\). This follows conditionally from YM-R403 (2) whenever (1) holds with \(s(u)\) in place of \(t\) for every such \(u\). Any fixed positive relative slack at both ends suffices for large \(t\). Then the ordinary specific heat per site satisfies
\[
 \boxed{\begin{aligned}
 C_N(t)&=\frac{t^2}W\partial_t^2\log I_N(t)
                      =\frac{t^2}W{\rm Var}_t S\\
   &=\frac92+\frac{2\beta}{t}+\frac{6\delta}{t^2}
          -\frac{3/2+1/B(t)+1/B(t)^2}{W}+O_*(\epsilon)\\
   &=\frac92+\frac{2\beta}{t}+O_*(t^{-17/16}).
 \end{aligned}}                                                        \tag{3}
\]
The precision resolves the first correction. It leaves both \(6\delta/t^2\) and the displayed \(1/W\) terms below the error. With \(j(t)=\int e^{-t(1-\operatorname{Re}g)}dg\) and \(Z_N=I_N/j(t)^{3W}\), this gives
\[
                   \frac{t^2}W\partial_t^2\log Z_N(t)
                   =\frac{2(\beta+9/8)}t+O_*(t^{-17/16}).                        \tag{4}
\]
The normalized logarithm need not be convex.

More generally, let \(\kappa_n(Y)\) denote the \(n\)-th derivative at zero of \(\log\mathbb E_t e^{uY}\). For each fixed \(n\ge2\),
\[
 \boxed{\displaystyle
    \kappa_n(Y)
       =W^{-n/2}\left[\prod_{j=1}^{n-1}(j-s\partial_s)\,F(s)\right]_{s=t}
                                                    +O_{*,n}(\epsilon).}          \tag{5}
\]
Also \(\kappa_1(Y)=O_*(\epsilon)\). In particular \(\kappa_3(Y)=9/\sqrt W+O_*(\epsilon)\). All fixed moments and characteristic functions converge to those of a centered Gaussian of variance \(9/2\), along any family obeying the hypotheses as \(t\to\infty\).

**Separate endpoint extension.** It suffices to have (2) for \(u\in[0,1]\) or \(u\in[-1,0]\) if a single-chart moment condition at \(t\) in Section 3 holds as well. Sections 4–5 give this condition under the additional chart and tail estimates stated there. This handles the full closed window conditionally, without extending the range of (2) past either endpoint.

## Labels

**conjectured**. The interior calculation uses the signed estimate on the stated short interval. The one-sided version additionally uses moment estimates with growing order and a weighted chart complement. These dependencies are distinct. No simulations or formal replay. This note concerns finite boxes at large bare coupling.

## Evidence

### 1. Fixed-box response and a polynomial derivative estimate

Let \(A(u)=\mathbb E_t e^{uY}\). The bounded action at fixed \(N,t\) permits differentiation of the exact integral. For \(u\) in the interval of (2), write
\[
 \begin{aligned}
  \frac{A'(u)}{A(u)}
   &=\frac1{\sqrt W}\left(\frac{s(u)\mathbb E_{s(u)} S}{1-u/\sqrt W}
                                                        -F(t)\right)\\
   &=G(u)+O_*(\epsilon),\qquad
     G(u)=\frac1{\sqrt W}\left(\frac{F(s(u))}{1-u/\sqrt W}-F(t)\right).          \tag{6}
 \end{aligned}
\]
In particular \(G(0)=0\). Since \(|F(s)|+|s F'(s)|\le C W\) at these couplings, \(G'\) is bounded on \([-1,1]\). Integration of (6) from zero gives a uniform bound on \(A\) on the available interval. For fixed \(n\ge2\), direct differentiation of the explicit \(G\) gives
\[
         G^{(n-1)}(0)=W^{-n/2}
                 \left[\prod_{j=1}^{n-1}(j-s\partial_s)\,F(s)\right]_{s=t}.
                                                                         \tag{7}
\]
Indeed each derivative of \((1-u/\sqrt W)^{-j}f(s(u))\) brings one factor \(W^{-1/2}\), raises \(j\) by one, and replaces \(f\) by \(j f-s f'\). Derivatives in (7) apply only to the explicit comparison function.

We use two elementary power-series bounds. First there is a fixed \(\rho>0\) for which the Taylor coefficients \(g_k\) of \(G\) satisfy \(\sum_k |g_k|\rho^k\le C\). To check this, write \(v=u/\sqrt W\). The first three terms of \(F(s(u))/(1-v)\) are constant multiples of \((1-v)^{-j}\), \(1\le j\le3\), with coefficients of size \(O(W)\). Subtracting their values at zero leaves weighted coefficient sums at most \(C W\rho/\sqrt W\) before the outside factor. For the final term expand
\[
                \frac1{(1-v)(B(t)+\log(1-v))}
\]
by geometric series, since \(B(t)\to\infty\) and the weighted absolute coefficient sum of \(\log(1-v)\) is \(O(\rho/\sqrt W)\). Products multiply the bounds on weighted sums. This proves the assertion.

Second, for a real polynomial \(P\) of degree \(k\ge1\) on a fixed interval \(J\) symmetric about zero or with zero at one endpoint, one has
\[
                  |P^{(j)}(0)|\le C_{j,J} k^{2j+1}\sup_J |P|                     \tag{8}
\]
for each fixed \(j\). On \([-a,a]\) take \(P(a\cos\theta)\). This trigonometric polynomial has frequencies through \(k\) and each Fourier coefficient is bounded by the supremum. Its derivatives of order \(l\) are bounded by \((2k+1)k^l\sup |P|\). At \(\theta=\pi/2\) the inner derivative is nonzero, giving (8) by induction. On \([0,a]\) or \([-a,0]\) use \(P(\pm a(1-\cos\theta)/2)\) at zero. Its derivative of order \(2j\) contains a nonzero constant times \(P^{(j)}(0)\) and derivatives of lower order, since the inner function starts in degree two. This proves (8) also at the endpoint.

### 2. Two-sided interval

With (2) on \([-1,1]\), (6) gives \(\mathbb E_t e^{|Y|}\le A(1)+A(-1)\le C\). Thus for \(A(u)=\sum a_k u^k\) one has \(|a_k|\le C\), by the absolute moments divided by factorials. Decrease \(\rho>0\) from Section 1 so that \(\sum_{k\ge1}|a_k|\rho^k\le1/2\). Since \(a_0=1\), the reciprocal power series has weighted absolute coefficient sum at most two by a geometric series. That of \(A'\) is bounded by \(C\sum_{k\ge1} k\rho^{k-1}\). Consequently \(A'/A-G\) has bounded weighted absolute coefficient sum at this radius. These series are valid on a complex disk with uniform radius. The small error in (6) has been used only on the real interval.

Take \(k=\lceil4L\rceil\) and truncate the latter difference at degree \(k\). The error on \([-\rho/2,\rho/2]\) is \(O(2^{-k})\), smaller than \(\epsilon\) since \(W\le16t^{5/2}\). Its polynomial truncation has supremum \(O_*(\epsilon)\) there by (6). Apply (8) for any fixed order \(j\) and large \(t\). Each derivative at zero of the polynomial through order \(k\) equals the corresponding derivative of the full difference. This proves (5) by (7), including the first cumulant directly from (6).

For the second cumulant,
\[
              G'(0)=\frac{F(t)-tF'(t)}{W}
              =\frac92+\frac{2\beta}t+\frac{6\delta}{t^2}
                 -\frac{3/2+1/B(t)+1/B(t)^2}{W}.
\]
The identity \({\rm Var}_tY=t^2{\rm Var}_t S/W\) and \(W\ge t^2\) give (3). For the third cumulant the constant \(9W/2\) in \(F\) gives \(9/\sqrt W\), with other terms \(O(1/(t\sqrt W)+W^{-3/2})\). For all higher fixed orders the comparison terms are \(O_n(W^{1-n/2})\). We make no assertion that these smaller terms are resolved by the error.

To check (4), the class integral for \(j\) has density \((2/\pi)e^{-tu}\sqrt{2u-u^2}\,du\) on \([0,2]\) in the price variable \(u\). Let \(X=tu\) under the corresponding single-link probability. The expansion of \(\sqrt{1-u/2}\) through the linear term on \([0,1]\), with the remaining interval exponentially suppressed, gives for \(m=0,1,2\)
\[
  \mathbb E X^m
    =\frac{\Gamma(m+3/2)}{\Gamma(3/2)}
       \frac{1-(m+3/2)/(4t)+O(t^{-2})}{1-3/(8t)+O(t^{-2})}.
\]
Taking the variance yields \(t^2(\log j)''=3/2-3/(4t)+O(t^{-2})\). Subtract three copies from (3).

Finally (5) gives all fixed moment limits by expanding the exponential of the log generating series through each fixed order. At a real frequency \(\xi\), the characteristic function Taylor remainder through degree \(2m-1\) has absolute value at most \(|\xi|^{2m}\mathbb E_t Y^{2m}/(2m)!\). Its upper limit for fixed \(m\) is \((9\xi^2/4)^m/m!\). Letting \(m\) grow gives the Gaussian characteristic function \(e^{-9\xi^2/4}\). This argument applies whenever (5) holds.

### 3. Endpoint argument under a separate moment condition

Now suppose (2) holds only on \(J=[0,1]\) or \(J=[-1,0]\). At \(t\) satisfying (1) at least one such interval remains inside the window for large \(t\). If \(b\ge2\sqrt t\) take \(u\le0\), so \(s(u)\ge t\) and the upper width function is increasing while \(b\ge\sqrt{s(u)}\). If \(b<2\sqrt t\) take \(u\ge0\). Then \(b\ge\sqrt{s(u)}\) and \(s(u)^{5/8}/\log^6 s(u)>2\sqrt t\) uniformly for these \(u\). In either case keep \(b,N\) fixed.

Assume the following separate condition at the original coupling \(t\). Take \(0\le w\le1\) satisfying \(\mathbb E_t[16w f(Y)]=\mathbb E_t f(Y)\) for all bounded scalar tests, and a measurable chart image \(\mathcal U\). Put \(\mathcal H=16w{\bf1}_{\mathcal U}\). Suppose
\[
 \begin{aligned}
   \alpha&=\mathbb E_t[16w{\bf1}_{\mathcal U^c}]=O_P(t^{-P})
                                     &&\text{for any required fixed }P,\\
   \left(\mathbb E_t \mathcal H |Y|^p\right)^{1/p}&\le C p
                                     &&(2\le p\le 16L).
 \end{aligned}                                                        \tag{9}
\]
The constant in the second estimate is independent of the growing order. In the first one a sufficiently large fixed \(P\) depending on the desired cumulant order suffices. This is a condition on **one chart at \(t\)**. No smooth motion of its frequency cutoff with \(s\) is needed.

By (6), \(A\) is uniformly bounded on \(J\). For \(u\in J\) with \(|u|\le1/2\), Cauchy gives
\[
 \left|\mathbb E_t\big[(16w-\mathcal H)Y^j e^{uY}\big]\right|
       \le 4\sqrt{\alpha}\,(C t\sqrt W)^j A(2u)^{1/2},\qquad j\ge0.             \tag{10}
\]
Here \(|Y|\le C t\sqrt W\) by \(S\le12W\). For any fixed \(j\), take \(P\) large enough for (10) to be \(O(t^{-3})\). In particular \(P=20\) suffices for \(j\le2\). We need \(j=0,1\) over the interval and only fixed additional orders at zero.

Set \(k=\lceil4L\rceil\) and
\[
                  P_k(u)=\sum_{j=0}^k\mathbb E_t[\mathcal H Y^j]\,u^j/j!.
\]
For a sufficiently small fixed \(a\in(0,\min(1/2,\rho/2))\), on the part of \(J\) with \(|u|\le a\),
\[
          |A(u)-P_k(u)|+|A'(u)-P_k'(u)|\le C t^{-2}.                            \tag{11}
\]
Indeed for the derivative Taylor error after (10), use
\[
   \frac{a^k}{k!}\,
   \left(\mathbb E_t \mathcal H |Y|^{2k+2}\right)^{1/2}
   \left(\mathbb E_t \mathcal H e^{2\max(uY,0)}\right)^{1/2}.
\]
This is the real exponential integral remainder followed by Cauchy. The last factor is bounded by \((16+16 A(2u))^{1/2}\), and \(2k+2\le16L\). The first moment factor is bounded by \((C(2k+2))^{k+1}\) by (9). Using \(k!\ge(k/e)^k\), choose \(a\) small enough to make the expression \(O(k4^{-k})\). The value estimate uses the same moment with \(a^{k+1}/(k+1)!\). This proves (11). At zero, derivatives of \(P_k\) of any fixed order agree with those of \(A\) up to (10) for large \(t\).

Let \(G_k\) be the degree \(k\) Taylor polynomial of \(G\). Section 1 gives error \(O(2^{-k})\) on the interval. By (6), (11) and boundedness of \(A,G\), the polynomial \(P_k'-G_kP_k\) of degree at most \(2k\) has supremum \(O_*(\epsilon)\) there. Apply (8) at the endpoint zero. All its derivatives of fixed orders are \(O_*(\epsilon)\). By (10) at zero the same holds for \(A'-GA\). Since \(A(0)=1\) and its fixed derivatives at zero are bounded by (9)–(10), the fixed derivatives of \(1/A\) at zero are bounded by induction in the product rule. Hence those of \(A'/A-G\) are \(O_*(\epsilon)\). This proves the one-sided version of (5) and the consequences in Section 2. A uniform complex bound on the missing half of the interval has not been assumed.

### 4. Endpoint inputs and radial moments on the chart

We show how to obtain (9) under additional hypotheses from the chart analysis. The remainder of this note is unnecessary for the two-sided calculation. Use the product domain and notation of YM-R399 with \(\lambda=t^{-1/2}\), \(r=t^{-1/8}\), and the low and high split at \(\max_i|1-e^{\mathrm i p_i}|<r\) and \(\ge r\) on nonzero modes. Write \(D\) for the positive scalar Laplacian on the ordinary transverse mean-zero slice, and \(D_L,D_H\) for its restrictions. Keep one allowed angular tuple \(a\) fixed. Put
\[
 \begin{aligned}
       T_a(x)&=t(S_a(\lambda x)-S_a(0)),\qquad
       V(x)=T_a(x)-j_a(\lambda x),\\
       j_a(v)&=\log(J(a,v)/J(a,0)),\qquad
       \mathcal D=x\cdot\nabla_x .
 \end{aligned}
\]
Here \(j_a\) is the log Jacobian ratio of the full chart, unrelated to the single-link \(j(t)\). Let \(\nu_0\) denote the conditional unweighted transverse probability with potential \(V\) on
\[
             \|x_L\|_\infty<\epsilon_*/(\lambda b),\qquad
             \|x_H\|_\infty<d_*r^2/\lambda ,
\]
and let \(\nu\) denote its restriction, renormalized, to \(\|x_H\|_\infty<L^2\). We use the following inputs, uniformly in \(a\) and the periods.

* The high conditional concentration of YM-R373 (3), (6) on the original product implies that the removed mass is at most \(C W e^{-c L^4}\). On the shrunk product the low marginal coordinates are centered subgaussian at scale \(C r\). The high coordinates conditionally centered are subgaussian at scale \(C\), with conditional means bounded uniformly. These follow from the conditional and marginal curvature in YM-R373 and the shrinking argument of YM-R390 Section 2. In particular the inverse-Laplacian diagonal restricted to low frequencies is bounded by \(C W^{-1}\sum_{0<\rho_p\le2r}\rho_p^{-2}\le C' r^2\) by shell counting, with \(\rho_p^2\) the symbol of \(D\). Translation invariance gives centering on the low mean-zero slice.
* Use the joint variance bound YM-R399 (9) on the shrunk product,
\[
  {\rm Var}_\nu f\le C\,\mathbb E_\nu\|\mathcal W\nabla f\|_2^2,\qquad
  \mathcal W^2=D_L^{-1}\oplus\Gamma D_H^{-1},\qquad
                     \Gamma=1+\lambda^2 b^2 L^4 .                               \tag{12}
\]
Thus \(\|\mathcal W\|\le C b\) and \(\Gamma\lesssim_*\lambda^{-1/2}\). This input allows a loss on high frequencies. No full pointwise Hessian lower bound is used.
* The unscaled Jacobian Hessian \(\|j_a''(v)\|\) is bounded by YM-R373 (5) and the local action derivatives through order four are bounded per face. On the slice both first derivatives vanish at zero by translation invariance. In particular \(\|V''(x)\|\le C\) and \(\|\nabla V(x)\|_2\le C\|x\|_2\), also along the radial segment to zero.

For a fixed sufficiently large constant \(C_0\), consider orders \(2\le p\le C_0 L\), with constants independent of \(p\) in this range. From the preceding concentration, each component satisfies \(\|x_e\|_{L^p(\nu)}\le C\sqrt p\) by direct Gaussian tail integration. Therefore
\[
   \|\mathcal D^2 V\|_{L^{p/2}(\nu)}
         \le C\big\|\,\|x\|_2^2\big\|_{L^{p/2}(\nu)}\le C W p .
\]
For even integer \(p\), integrate the radial vector field \(x(\mathcal D V-q)^{p-1}\) with a smooth interior cutoff against \(e^{-V}\). This gives
\[
 \mathbb E_\nu(\mathcal D V-q)^p
     =(p-1)\mathbb E_\nu[(\mathcal D V-q)^{p-2}\mathcal D^2 V]
                                                   +O(e^{-c' L^4}).              \tag{13}
\]
To check the error, choose a product cutoff equal to one through half the low and shrunk high bounds on each link, vanishing by three quarters, with gradient polynomial in \(t\). The exceptional mass is bounded by \(C W(e^{-c/(\lambda b r)^2}+e^{-cL^4})\), since \(\lambda b r\le L^{-6}\). All factors on the shrunk domain before raising to powers are bounded by fixed polynomials in \(t\). Their powers through \(C_0 L\) cost at most \(\exp(C' L^2)\), absorbed in the stated error. For the sign in (13), divergence of \(x\) is \(q\), and the differentiated test contributes the factor \(p-1\). Hölder on (13) gives
\[
                       \|\mathcal D V-q\|_{L^p(\nu)}\le C p\sqrt W .             \tag{14}
\]
Indeed, when this norm is at least one, divide by its \((p-2)\)-nd power. Intermediate orders follow by increasing to the next even order with a fixed enlargement of \(C_0\).

### 5. From the radial derivative to the action

For clarity the consequence of (12) with increasing order is
\[
       \|f-\mathbb E_\nu f\|_{L^p(\nu)}
          \le C p\,\big\|\,\|\mathcal W\nabla f\|_2\big\|_{L^p(\nu)}
                                  \qquad (p=2,4,8,\ldots).                     \tag{15}
\]
Indeed put \(g=f-\mathbb E_\nu f\) and apply (12) to \(|g|^{p/2}\). For \(p\ge4\),
\[
   \|g\|_p^p\le\|g\|_{p/2}^p+
                  C p^2\|g\|_p^{p-2}\big\|\,\|\mathcal W\nabla f\|_2\big\|_p^2 .
\]
Divide by \(\|g\|_p^{p-2}\) when positive, use monotonicity of norms, then iterate the resulting bound on squared norms. The sum of squared powers of two is \(O(p^2)\). This gives a constant independent of the order. A norm of a smooth vector can first be regularized by adding a positive constant inside its squared norm and then taking a limit.

Set \(R=\mathcal D V-2T_a\). If \(C_3\) is the homogeneous cubic Taylor term of \(S_a\) at zero on the slice, then throughout the shrunk domain
\[
       \|\nabla R-\lambda\nabla C_3(x)\|_2\le C\lambda^2 L^6\sqrt W,
       \qquad \|C_3''(x)\|\le C L^2 .                              \tag{16}
\]
In the action, \(\nabla(\mathcal D T_a-2T_a)=T_a''x-\nabla T_a\), whose quadratic contribution cancels and whose cubic contribution is \(\lambda\nabla C_3\). The remaining terms cost \(C\lambda^2\|x\|_\infty^3\sqrt W\) by Taylor expansion and bounded incidence before projection. For the log Jacobian the gradient of \(\mathcal D j_a(\lambda x)\) costs at most \(C\lambda^2\|x\|_2\) by the Hessian bound along the radial segment. Finally \(\|x\|_\infty\le C L^2\) since \(b\ge\sqrt t\).

We need a second use of (12) before applying (15) to \(R\). Let \(G_3=\|\mathcal W\nabla C_3(x)\|_2\). The vector inside the norm has mean zero by translation equivariance and exclusion of frequency zero. Apply (12) to its components and sum to obtain
\[
  \mathbb E_\nu G_3^2
       \le C\mathbb E_\nu\|\mathcal W C_3''(x)\mathcal W\|_{\rm HS}^2
       \le C L^4\,{\rm Tr}(\mathcal W^4)
       \le C \Gamma^2 W L^5 .                                      \tag{17}
\]
The second inequality uses Schatten Hölder and the third uses \({\rm Tr}(D^{-2})\le C W L\) from the four-dimensional frequency sum. For the scalar \(G_3\), \(\|\mathcal W\nabla G_3\|_2\le\|\mathcal W C_3''\mathcal W\|\le C b^2 L^2\) by (16). Thus by (15)–(17)
\[
       \|G_3\|_{L^p(\nu)}\le C(\Gamma L^{5/2}\sqrt W+p b^2 L^2).
\]
For powers of two through any fixed multiple of \(L\), use (15) on \(R\) itself to get
\[
 \begin{aligned}
    \|R-\mathbb E_\nu R\|_p
      &\le C p\left(\lambda\|G_3\|_p+\lambda^2 b L^6\sqrt W\right)
          \le C' p\sqrt W .
 \end{aligned}
\]
Here \(b^2\le\sqrt W\), \(\lambda\Gamma\lesssim_*\lambda^{1/2}\), and \(\lambda^2 b\le\lambda^{3/4}\). Hence all powers of \(L\) in this step are absorbed uniformly, including the extra \(p\). Increasing to the next power of two handles all intervening orders.

Combine this estimate with (14) and \(2T_a=\mathcal D V-R\) to deduce
\[
                  \|T_a-\mathbb E_{\nu_0} T_a\|_{L^p(\nu_0)}
                          \le C p\sqrt W,\qquad 2\le p\le16L .                    \tag{18}
\]
In restoring the original high domain, the tail \(C W e^{-c L^4}\) absorbs the polynomial bound on \(|T_a|\) raised to order \(16L\), as in (13). This also controls the change of its mean. A bound of arbitrarily high **fixed** polynomial order on that high tail alone would not suffice for this restoration.

Now use the actual angular input of YM-R403, including its coefficient hypotheses, and the unweighted \(h=1\) case of YM-R399. Write \(z=t S_a(0)\). They give
\[
          |\mathbb E_{\nu_0} T_a+z-F(t)|\le C(1+z)
\]
since the angle-dependent errors after subtraction are \(O_*(t^{-1/4})(1+\sqrt z)\) and \(O_*(t^{-1/8})\). For the sign weight and the chart of YM-R403, the joint law in the chart, weighted by \(\mathcal H\), is dominated on nonnegative tests of \(a,x\) by
\[
                 C\,\frac{t^3}{L}\, W^3 e^{-z/2}\,da\,d\nu_0(x).                \tag{19}
\]
In fact the angular density before the sign weight is proportional to \(W^3 e^{-z} L_a\exp(e_a+d_a+\rho_a)\) in the notation of YM-R403 (5). Its additional factors are bounded by \(Ce^{z/2}\) by Sections 1–2 there. Dropping \(w\le1\) in the integrand and using the denominator lower bound of YM-R403 (10)–(11) gives (19). The dependence of \(\nu_0\) on \(a\) is understood. By YM-R403 (7), \(W^3\int e^{-z/4}da\le C t^{-3}L\). Thus under (19), the \(p\)-th norm of \(1+z\) is at most \(C p\) by absorbing \((1+z)^p\) into \(e^{z/4}\) at cost \((C p)^p\). Combining with (18) and \(tS=T_a+z\) on the chart proves the second condition of (9). The first follows from YM-R380 for the fixed \(t\) and the chosen handle cutoff. The power of that placement failure need only be fixed for each conclusion. The growing-order moment bound has been proved on the retained chart, and (10) uses only the required fixed orders on its exterior.

## Not done / not checked

GAP: The two-sided conclusion depends on the uniform signed energy estimate (2) over neighboring couplings on a common fixed box. It cannot be inferred from a value at one coupling. The endpoint extension separately needs (9). Its justification uses the shrunk-law variance inequality, conditional tails, unweighted chart mean, angular coefficient estimates and placement. The derivative estimates of a truncated series are at zero, and use no uniform hypothesis on an analytically continued Wilson pressure.

GAP: The per-site error in (3) becomes \(O_*(t^{-1/16}\sqrt W)\) on multiplication by volume. It does not resolve the order-one second derivative of a matched log partition ratio. These finite boxes with polynomial periods in the bare coupling exclude both an unrestricted thermodynamic limit at fixed \(t\) and the physical family with \(t\) logarithmic in the width. No conclusion about thermodynamic specific heat, the physical trace cost or a mass gap is drawn.

## Resume here

For the interior check (6)–(8) and the bound on the reciprocal power series. For the endpoints check the one-sided sign of the exponential in (10)–(11), the order-independent constant in (15), and the uses of the two different tail estimates in (18) and (19).
