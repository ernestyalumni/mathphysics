# YM-R269 | The opposite force at a spatial slice

## Result

Use the ordinary fundamental \(SU(2)\) Wilson law at coupling \(t\) on the periodic box \(m,2m,2m,2m\), with \(m=2r\ge4\) and \(V=(2m)^3\). At one spatial slice \(X\) use the forward and backward gradients \(G^+,G^-\) of the log step weights of YM-R266. Put \(Z=X_r\) for the opposite slice and
\[
    b(X)=\mathbb E[G^+\mid X],\qquad
    g(X,Z)=\mathbb E[G^+\mid X,Z],\qquad
    \Gamma=\mathbb E|g(X,Z)-b(X)|^2 .
\]
These are vectors of all spatial link derivatives, with unit round metrics. Define on the spatial frequency torus with normalized Haar measure \(dk\)
\[
   \kappa(k)=\sum_{i=1}^3|e^{ik_i}-1|^2,\qquad
   \sigma(k)=\sqrt{\kappa(k)(\kappa(k)+4)},\qquad
   z(k)=\frac{2+\kappa(k)-\sigma(k)}2 .
\]
As \(t,m\to\infty\) along any common sequence,
\[
 \boxed{\begin{split}
       \frac{\mathbb E|g(X,Z)|^2}{tV},
       \ \frac{\mathbb E|b(X)|^2}{tV}
               &\longrightarrow {\cal B}
                  =\frac32\int\sigma(k)\,dk,\\
       \frac{\Gamma}{tV}&\longrightarrow0,\\
       \frac{\mathbb E|G^+-g(X,Z)|^2}{tV}
               &\longrightarrow {\cal C}
                  =3\int(1+2z(k))\,dk .
 \end{split}}                                                      \tag{1}
\]
The two positive coefficients satisfy \(2{\cal B}+{\cal C}=27\). Thus conditioning a full step force on the opposite slice in addition to the starting slice changes its prediction by a lower-order amount in the bulk norm. This statement is pointwise along sequences of the original Wilson laws. It needs no average over \(t\).

## Labels

**conjectured**. Paper argument with a parallel Codex derivation for independent review. Uses the finite identities of YM-R266 and the local Gaussian curl limit in YM-R267, with its action and moment inputs. No inference of a physical gap, measurement or formal replay.

## Evidence

### 1. The two actual arm marks

Use time direction zero, and for \(i<j\) traverse a positive face along \(i\), then \(j\), then the two reversed steps. Let \(P(x)\) be the sum of spatial plaquette prices \(1-\operatorname{Re}U_p\) in unit quaternion notation. The forward step at \(X=x\) has weight
\[
      \exp\left[-t(P(x)+P(x'))/2+
                 t\sum_e(x_e\cdot(u\cdot x')_e-1)\right]
\]
with temporal site links \(u\) acting by left and right rotations on the new slice \(x'\). The gradient \(G^+\) in \(X\) is taken before integrating \(u\). Use \(G^-=\nabla_X\log W(X_{-1},u_{-1},X)\) for the incoming crossing, with its half price at \(X\). Reflection \(j\mapsto-j\) fixes \(X,Z\) and takes \(G^+\) to \(G^-\) in the same left frame, inverting the temporal links. The raw variance constant \({\cal C}\) uses derivatives before integration. Projecting out the temporal links of a crossing preserves \(g,b,\Gamma\) by the tower property and may change the raw variance. The Wilson field has the two arc interiors conditionally independent and identically distributed in these orientations given \(X,Z\). Consequently for every square-integrable slice vector \(B(X)\),
\[
  \mathbb E\langle G^+-B,G^--B\rangle
     =\mathbb E|g-B|^2
     =\Gamma+\mathbb E|b-B|^2 .                                    \tag{2}
\]
Also \(b=\tfrac12\nabla\log p\) for the slice Haar density \(p\). The common magnetic derivative cancels in \(g-b\). The identity (2) is valid componentwise. It lets us estimate the nonlinear conditional mean using only local moments and explicit slice functions.

Fix an oriented spatial link in direction \(i\) at time zero. Use left multiplication by the three imaginary unit quaternions to give components of its tangent vectors. Choose the link tail as root of the common transport frame in YM-R267, with spatial paths to every vertex at time zero. Write \(F_t(p)=\sqrt t\,\operatorname{Im}\widehat U_p\) for the transported plaquette variables, \(F_{s,t}\) for their spatial part and \(d_s\) for the spatial curl matrix. In each color, at the fixed link one has
\[
 \begin{split}
  G_i^+/\sqrt t &=
         F_t(0i,0)-\tfrac12(d_s^* F_{s,t})_i(0)+o_{L^2}(1),\\
  G_i^-/\sqrt t &=
        -F_t(0i,-1)-\tfrac12(d_s^* F_{s,t})_i(0)+o_{L^2}(1).
 \end{split}                                                       \tag{3}
\]
The time argument in \(F_t(0i,j)\) is the base of the \(0i\) plaquette above or below the spatial link. To see the signs, varying the old link by left multiplication inserts the negative generator at its reversed occurrence in the upper temporal face, and the positive generator at its forward occurrence in the lower temporal face. The log weight is minus the price times \(t\). In the spatial terms the price receives the usual incidence sign and half weight. In the common frame the error in the derivative of a fixed price times \(\sqrt t\) is \(o_{L^2}(1)\) by YM-R267 (3), from the neighboring transported links converging to one in fixed moments. This calculation compares the forces in one color frame, including both time directions. Rebasing the lower temporal face uses a temporal transport. Its path-change error is controlled by the same fixed-word moment bounds in YM-R267. The second products converge because the joint local limit there is unique, the scaled faces have bounded fourth moments, and the derivative errors vanish in second norm.

### 2. The limiting transverse and longitudinal contributions

By YM-R267, the local moments in (3) converge to those of three independent copies of the Gaussian curl with covariance the orthogonal projection onto the closure of finite four-dimensional curls. We compute in one color. Use spatial symbols \(s_i=e^{ik_i}-1\), and time symbol \(v=e^{i\theta}-1\). Away from \(k=0\) put
\[
         Q=ss^*/\kappa,\quad P=I-Q,\quad C=1/\sigma .
\]
In this section \(P\) is a transverse projection. The value at the zero spatial frequency is immaterial for these integrals. The covariance multiplier of the full limiting curl is \(d d^*/(\kappa+|v|^2)\). Equivalently one can compute its moments by applying \(d\) to a Gaussian link field with covariance \(I/(\kappa+|v|^2)\), using normalized frequency measure. This multiplier is integrable in four dimensions. All calculations below are identities of covariance integrals.

Let \(A_j\) be the transverse part of the spatial link potential at time \(j\), with the spatial frequency left implicit. The spatial curl is \(d_s A_j\), so its spatial adjoint curl is \(\kappa A_j\). For the temporal faces at time \(j\) the transverse component is \(A_{j+1}-A_j\). The longitudinal component \(\xi_j\) is uncorrelated with the transverse field and has covariance \(Q\) at equal times and zero otherwise. Indeed its Fourier expression is \(v Q\) times the spatial potential minus \(s\) times the temporal potential, so its covariance is \((|v|^2 Q+ss^*)/(\kappa+|v|^2)=Q\).

The transverse covariance between times \(i,j\) is \(C z^{|i-j|}P\). In fact the temporal multiplier is \((2+\kappa-2\cos\theta)^{-1}\). Its Fourier coefficients are \(C z^{|j|}\) by the geometric series, since \(z+z^{-1}=2+\kappa,\ z^{-1}-z=\sigma,\ 0<z<1\) when \(\kappa>0\). Put \(c=1+\kappa/2\). The limiting forces in (3) therefore have the expressions
\[
               L^+=A_1-cA_0+\xi_0,\qquad
               L^-=A_{-1}-cA_0-\xi_{-1}.
\]
Their cross covariance and the covariance of the forward force are
\[
 \begin{split}
       \operatorname{Cov}(L^+,L^-)&=C(c-z)^2 P=\tfrac14\sigma P,\\
       \operatorname{Cov}(L^+,L^+)&=\tfrac14\sigma P+zP+Q .
 \end{split}                                                       \tag{4}
\]
Here \(c-z=\sigma/2\) and \(C(1-z^2)=z\). In particular the longitudinal white part makes no contribution to the first line. Replacing the sign or the mark on either arm can change the cancellation.

Taking traces of (4), integrating and multiplying by three colors gives \({\cal B}\) and \({\cal B}+{\cal C}\), since the projection ranks are two and one. The identity \(2{\cal B}+{\cal C}=27\) follows from \(\sigma+2z=2+\kappa\) and \(\int\kappa\,dk=6\). The convergence of fixed moments in (3) and translation invariance now give
\[
        \frac{\mathbb E|g|^2}{tV}
          =\frac{\mathbb E\langle G^+,G^-\rangle}{tV}
                         \longrightarrow {\cal B},\qquad
        \frac{\mathbb E|G^+|^2}{tV}
                         \longrightarrow {\cal B}+{\cal C}.         \tag{5}
\]
Subtracting these two by conditional orthogonality proves the last line in (1).

### 3. Approximating the common part by finite spatial tests

The common transverse term is \((z-c)A_0\). It is a linear function of the spatial faces with multiplier
\[
                   {\cal P}(k)=-\frac{\sigma}{2\kappa}d_s(k)^* .
                                                                    \tag{6}
\]
Indeed \(d_s^*d_s=\kappa P\), and \({\cal P} d_s A_0=-\sigma A_0/2\). The operator norm of the multiplier is at most \(\sqrt{\kappa+4}/2\), with its value set to zero at the single excluded point. Subtracting this common term from \(L^\pm\) leaves transverse parts \(A_{\pm1}-z A_0\), uncorrelated with \(A_0\) and with each other. The longitudinal parts are also uncorrelated with spatial faces and with the opposite arm.

Let \({\cal P}_R\) truncate the spatial convolution coefficients of (6) to offsets of maximum norm at most \(R\). It has real coefficients by the conjugation symmetry. Only convergence in second norm is used, since the multiplier has a directional discontinuity at zero. Since the multiplier is bounded, \(\int\|{\cal P}_R-{\cal P}\|_{\rm HS}^2 dk\to0\) by Fourier completeness. The spatial face covariance multiplier at time zero is
\(\Sigma=C d_s d_s^*\), which has norm at most one since \(\kappa/\sigma\le1\). Thus the error in the mirrored product when subtracting \({\cal P}_R F_s\) in the limiting Gaussian law is precisely
\[
         e_R=3\int \operatorname{tr}
                [({\cal P}_R-{\cal P})\Sigma
                             ({\cal P}_R-{\cal P})^*]\,dk
             \le3\int\|{\cal P}_R-{\cal P}\|_{\rm HS}^2\,dk
               \longrightarrow0 .                                 \tag{7}
\]

At each actual spatial link, form \(B_R(X)/\sqrt t\) by the same finite convolution on the scaled spatial faces, routed to the tail of that output link by fixed spatial paths. This is a function only of the starting slice and is gauge equivariant in the left-multiplication frame at each link. The choice of root can differ between outputs, since products in (2) are taken at the same output. Apply (2) for one link at a time. Translation invariance reduces the normalized sum to the three spatial directions at one site with all three colors. At fixed \(R\), (3) and convergence of the finite moments including all these spatial faces give
\[
         \frac{\Gamma+\mathbb E|b-B_R|^2}{tV}
             =\frac{\mathbb E\langle G^+-B_R,G^--B_R\rangle}{tV}
                      \longrightarrow e_R .                       \tag{8}
\]
Use nonnegativity of both terms on the left to take the limit superior for \(\Gamma/(tV)\) at fixed \(R\) and then use (7). This proves its vanishing. Finally \(\mathbb E|b|^2=\mathbb E|g|^2-\Gamma\), proving the first line of (1). In particular the actual predictor errors \(\mathbb E|b-B_R|^2/(tV)\) converge to \(e_R\) for each of these fixed predictors. The fixed-radius obstruction of YM-R267 allows the error constants to tend to zero as the radius grows.

## Not done / not checked

GAP: The limits here bound the extensive term, with no quantitative interchange of the predictor radius and the mesh. A trial with second eigenvalue of order \(t/M\) in YM-R266 would need a sufficiently small bound of order \(1/(MV)\) for its normalized cost at \(m=LM\). The present \(o(1)\) does not supply such an estimate. The Gaussian computation describes fixed lattice patches and leaves the physical-width force response open. In particular this proof gives no quantitative bound for frequencies of order \(1/m\) or for global holonomies.

## Resume here

Use the spatial multiplier on an embedded box with a time-first transport tree. A quantitative version must control the finite covariance on that box and the error made by restricting the convolution to the available faces. Continue to check the volume power against the single-crossing trace test.
