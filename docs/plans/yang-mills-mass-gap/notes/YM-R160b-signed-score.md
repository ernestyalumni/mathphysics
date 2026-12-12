# YM-R160b | A signed projection and an obstruction at arbitrarily small cost

## Result

In the test of YM-R160 one can project **both** the score and the functional against which it is paired. The signed derivative then splits into a one-slice displacement and a pairing of the remaining two interactions. The unprojected four-endpoint second moment can be arbitrarily expensive even on an entire path from independence that stays inside the small-cost regime and passes the projected angle budget. The example is a two-state stress test.

## Labels

**conjectured** for the following paper argument. No Wilson counterexample. The one-slice term was also suggested during the Opus review of YM-R160. This note tests it and projects the second factor as well.

## Evidence

### 1. Isolate the exact signed derivative

Use the hypotheses and notation of YM-R160. Write \(h_2\) for the density on a single spatial slice of the long torus, with the same coupling and spatial size. Put
\[
 \mathcal W=A^3/P_4-A,\qquad L(x,y)=\mathcal W(x,y)/A(x,y),
 \quad k=h_2/h-1,\qquad w=(I+P)^{-1}k .
\]
The division is pointwise, whereas \(A^3\) is an operator power. Positivity at fixed volume justifies the division. The single-end conditional mean of \(L\) under \(p\) is \(k\). Indeed integrating \(A(x,y)\mathcal W(x,y)\) over \(y\) gives \((A^4)(x,x)/P_4-(A^2)(x,x)=h_2(x)-h(x)\) by closing four or two half-periods. Define
\[
        L_0=L-w(x)-w(y).
\]
It is conditionally centered at either end. With \(l,u,Y,R,\bar\Gamma\) from YM-R160, differentiation of the trace gives
\[
 \begin{aligned}
 K_b' &=-2\mathbb E_p[LY]\\
      &=-4\langle w,l\rangle_h-2\mathbb E_p[L_0R]\\
      &=-4\langle u,k\rangle_h
          -2\mathbb E_p[L_0(\bar\Gamma-q(x)-q(y))]                   \tag{1}
 \end{aligned}
\]
for any square-integrable \(q\). The first equality uses \(\mathbb E_pY=0\). The last uses self-adjointness of the resolvent and the additive difference between \(Y\) and \(\bar\Gamma\). Moreover
\[
 \mathbb E_p L_0^2=\|\mathcal W\|_{\rm HS}^2-2\langle w,k\rangle_h
        \le e^{K_b/2}-1-2\langle w,k\rangle_h .
\]
Thus the right side is nonnegative, and
\[
 |K_b'+4\langle w,l\rangle_h|
 \le 2\sqrt{e^{K_b/2}-1-2\langle w,k\rangle_h}
           \inf_q\|\bar\Gamma-q(x)-q(y)\|_{L^2(p)} .                 \tag{2}
\]
For an exact marginal transport the one-slice term vanishes, while the reduction inside the square root remains. The infimum is exactly the norm of \(\,R\,\) by YM-R160 (4). Since \(\langle w,k\rangle_h=\|w\|_h^2+\langle w,Pw\rangle_h\ge\|w\|_h^2\), the subtraction improves the factor whenever \(k\ne0\). Without transport, (1) retains the signed one-slice term. Its sign alone need not determine the sign of the sum. In either case the formula involves quantities that have yet to be bounded. In particular \(h_2\) uses the other period.

### 2. Small cost does not control rare crossed endpoints

Use counting measure on two states. Fix \(0<q_0\le 1/1024\), write \(d=1-q_0,\ a=q_0,\ s_0=da\), and let \(s\) decrease from \(s_0\) to an arbitrarily small positive endpoint. Take
\[
 p_s=\begin{pmatrix}d-s&s\\s&a-s\end{pmatrix},\qquad
 A_s=\begin{pmatrix}\sqrt{d-s}&\sqrt{s}\\\sqrt{s}&\sqrt{a-s}\end{pmatrix}.
\]
The marginal is always \((d,a)\), so \(v=0\) gives \(l=u=0,\ R=Y\). The minimizing trial is \(q=-f\) for \(f(x)=\sum_w Y(x,w)h(w)\). No connected-group transport is used here. At \(s_0\) the joint law is the product. The determinant of \(A_s\) is \(\sqrt{(d-s)(a-s)}-s\ge0\) since \(da\ge s\). Its Hilbert–Schmidt norm is one. Therefore
\[
 \exp(-K_s)=\operatorname{Tr} A_s^4=1-2(\det A_s)^2\ge1-2da,\qquad
 0\le K_s\le-\log(1-2da)\le\frac{2da}{1-2da}<1/17.                 \tag{3}
\]
The determinant decreases strictly in \(s\), so the cost increases as the path runs toward zero. The bound is strict at every \(s>0\) and tends to zero with \(q_0\). For each fixed \(b\) one may realize \(A_s\) by a positive semidefinite step \(T_s=A_s^{2/b}\) with \(Z_b=1\). In two dimensions a strictly increasing positive-power function of a matrix with distinct eigenvalues is a positive scalar multiple of the matrix plus a scalar identity, by linear interpolation on the two eigenvalues. Thus \(T_s\) has strictly positive off-diagonal entries, and the diagonal entries are positive by the spectral representation. The kernel \(A_s\) and joint masses are smooth up to the product endpoint. The step root need not be differentiable at the rank change. Only \(A_s\) is differentiated. If desired, take \(s=s_0(1-z^b)\) with \(0\le z<1\) to regularize the root there. The smaller eigenvalue of \(A_s\) has a simple zero in \(s_0-s\) by the determinant formula, so its \(2/b\) power in \(z\) is \(z^2\) times a positive smooth function. This step only needs integer \(b\ge2\), and one may keep \(4\mid b\) as in YM-R160. Both length integrals use \(|ds|\) and are invariant under this monotone reparametrization.

The exact integrand in YM-R160 (6) at the minimizing trial equals \(\|d A_s/ds\|_{\rm HS}\). Its integral over the entire open-ended path has the upper bound
\[
 \begin{aligned}
   \int_0^{s_0}\|A_s'\|_{\rm HS}\,ds
   &\le (\sqrt d-d)+(\sqrt a-a)+\sqrt{2s_0}\\
   &\le(1+\sqrt2)\sqrt a < 1/8 < \Psi(1/17).
 \end{aligned}                                                       \tag{4}
\]
Use the sum of the variations of the two diagonal entries and the joint Euclidean variation of the two equal off-diagonals. For the last comparison \(\cos(1/8)\ge1-1/128>\exp(-1/68)\).

For the raw score with respect to \(s\), the diagonal entries are \(-1/(d-s),-1/(a-s)\), the off-diagonals \(1/s\). The two independent draws are distinct diagonal pairs with probability \(2(d-s)(a-s)\). On that event \(|\Gamma|\ge 2/s\). Consequently
\[
       \sqrt{\mathbb E\Gamma^2/8}\ \ge\
                  \frac{\sqrt{(d-s)(a-s)}}{s} ,
\]
whose integral diverges at zero for every fixed \(a>0\). On finite subpaths the same integral becomes arbitrarily large by taking the terminal \(s\) sufficiently small. The raw test in (5) of YM-R160 can therefore fail by any prescribed factor while the optimum in (6) passes throughout. Indeed first choose \(q_0>0\) small enough for any prescribed positive cost cap. On \(s\le s_0/2\), \(d-s\ge d/2,\ a-s\ge a/2\). Integrating the raw lower bound down to \(s_{\rm end}>0\) gives at least
\(\tfrac12\sqrt{s_0}\log(s_0/(2s_{\rm end}))\).
Now choose \(s_{\rm end}\) small enough for any prescribed failure factor. This growth occurs near the terminal end and is unrelated to the step root at independence.

## Not done / not checked

GAP: the example does not implement one common additive Wilson action, a connected link group, or consistency under changing the width. It tests a finite positive transfer argument. Failure of the raw second-moment **upper test** is no evidence that the true speed diverges. No uniform estimate of either term in (1) has been obtained in the actual gauge law.

## Resume here

Apply Cauchy–Schwarz only after taking the conditional expectation in the exchange formula and subtracting additive trials. Any estimate using the raw crossed terms must give an independent reason for controlling their mismatched weights.
