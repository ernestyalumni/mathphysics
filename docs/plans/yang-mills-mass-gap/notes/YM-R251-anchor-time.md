# YM-R251 | Temporal increments and one smoothed average of the anchored row

## Result

Consider the projected fundamental \(SU(2)\) Wilson field with time period \(m=2r\), spatial sides \(2m\) and bare coupling \(t>0\). Write \(S_j=Z_j/\lambda_0^j\) for the partition function divided by the top transfer power. Unless a spatial comparison is stated explicitly, all \(Z_j\) and \(K_j=2\log Z_j-\log Z_{2j}\) use the same spatial sides \(2m\) and coupling, also when \(j\ne m\). Set \(k=\lfloor m/4\rfloor\ge2\). At a fixed anchor \(x\) let
\[
     f_x(y)=\frac{T^k(x,y)}{\sqrt{T^k(x,x)T^k(y,y)}} ,
\]
and independently draw the anchor from the one-slice marginal on the ordinary ring of period \(k\). The anchored covariance at opposite slices of the period-\(m\) ring is \(J_k\) of YM-R247.

Temporal increments of these rows have an automatic bound. In particular the one-step mean square increment divided by two is at most
\[
               D_1=\frac{1-S_{k+1}/S_k}{S_m}.
\]
We construct one smoothed time average \(G_x\) on the original period-\(m\) field for each anchor. Its mean squared gradient averaged over the anchors and the field is at most \(tD_1/(m I)\), where \(I=\pi/(6\sqrt3)\). Suppose the anchor average of its field variance is bounded by \(C\) times the anchor average of that energy. Then
\[
 \boxed{\displaystyle
     1-S_m^{-1/2}\le
       \frac{S_k}{S_m}
            \left(\frac1{\sqrt2}+\sqrt{\frac{Ct}{m I}}\right)
                      \sqrt{1-S_{k+1}/S_k}.}                        \tag{1}
\]
A right side below \(1/81\) gives \(K_m=2\log Z_m-\log Z_{2m}<1/20\). The variance hypothesis involves just this family integrated over its prescribed anchor law. A separate version permits slow eigenvectors of the full-field gradient form with a quantitative localization hypothesis on their span.

The sufficient reference in (1) can be a bound on the difference \(\log S_u-\log S_m\) for \(2\le u<k\), without an upper bound on either logarithm. The resulting sufficient size of \(C\) is a small constant times \(M^2/t\) at \(m=LM\) and fixed reference. A smooth two-well example demonstrates that arbitrarily small short-time increments and a small reference difference can coexist with persistent opposite covariance.

## Labels

**conjectured**. Paper calculation using the positive transfer and row normalization of YM-R247, the Wilson lift and Gaussian channels of YM-R193 and YM-R215, and the full-field gradient convention of YM-R198. All estimates of the selected response or slow subspace on the physical Wilson sequence are open. No measurements, formal replay or assertion of a continuum mass gap.

## Evidence

### 1. Fixed volume and temporal dispersion

For the transfer calculations let \(T\) be a real symmetric positive semidefinite transfer with continuous strictly positive kernel on a compact metric slice space with a full-support reference probability \(dy\). Here \(Z_j={\rm Tr}\,T^j\) for \(j\ge2\), and \(\lambda_0>0\) is its largest eigenvalue. Put
\[
                a_j(y)=\sqrt{T^j(y,y)},\qquad
          \mathbb P_j(dy)=a_j(y)^2\,dy/Z_j,\qquad
                \mu=\mathbb P_m .
\]
Write \(Y_i\) for the slices of the period-\(m\) ring with probability \(\mathcal W\) and \(X\) for the independent anchor with law \(\mathbb P_k\). We allow any \(2\le k\le r/2\) in the estimates. Define
\[
 J_k=\mathbb E_X{\rm Cov}_{\mathcal W}
                  (f_X(Y_0),f_X(Y_r)),\qquad
 \mathcal D_q=\tfrac12\mathbb E_{X,\mathcal W}
                  (f_X(Y_0)-f_X(Y_q))^2 .
\]
The covariance is taken at fixed anchor, with \(X\) independent of the entire field. Every \(f_x\) is in \([0,1]\). Indeed there are unit feature vectors \(h(y)\) with
\(T^k(y,v)=a_k(y)a_k(v)\langle h(y),h(v)\rangle\).
The continuous Gram representation follows by testing finite sums of approximations to point masses, then completing the span of the resulting feature vectors. Continuity makes this span separable. The operator with kernel \(T^k\) is the Gram operator of the map sending \(g\) to \(\int g(y)a_k(y)h(y)dy\). The product in the reverse order, divided by \(Z_k\), is the second moment operator of \(h(X)\) and has norm \(\lambda_0^k/Z_k=1/S_k\). Hence
\[
 \mathbb E_X f_X(y)^2\le1/S_k,\qquad
 \tfrac12\mathbb E_X(f_X(y)-f_X(v))^2
              \le(1-\langle h(y),h(v)\rangle)/S_k .                 \tag{2}
\]

Take \(q\) modulo \(m\), with \(q_*=\min(q,m-q)\) for the representative in \([0,m]\). For \(q_*>0\) the joint density is \(T^{q_*}(y,v)T^{m-q_*}(y,v)/Z_m\). The second factor obeys
\[
      T^{m-q_*}(y,v)\le
            \lambda_0^{m-q_*-k}a_k(y)a_k(v).
\]
Indeed \(m-q_*\ge k\), so the operator bound by \(\lambda_0^{m-q_*-k}T^k\) gives the diagonal bounds, and the Gram inequality for \(T^{m-q_*}\) controls the off-diagonal. No ordering of off-diagonal kernels from operator order alone is used. Insert (2) and integrate the first factor. The integral needed is
\[
 \iint T^{q_*}(y,v)
          [a_k(y)a_k(v)-T^k(y,v)]\,dy\,dv
   =\langle a_k,T^{q_*}a_k\rangle-Z_{k+q_*}
   \le\lambda_0^{q_*}Z_k-Z_{k+q_*}.
\]
Consequently
\[
                 \boxed{\quad\mathcal D_q
                  \le D_{q_*}:=\frac{1-S_{k+q_*}/S_k}{S_m}.\quad}  \tag{3}
\]
For \(q_*=0\) both sides are zero without a kernel for the identity. For a fixed anchor one has the same estimate with the right side multiplied by \(S_k\).

Write \(\bar f_x=m^{-1}\sum_i f_x(Y_i)\). The opposite covariance is the minimum over lags for the same function, and is nonnegative. To see this, center the function in \(\mu\) and denote multiplication by it by \(B\). The lag-\(q\) covariance is \({\rm Tr}(T^{m-q} B T^q B)/Z_m\). In an eigenbasis the terms are the squared matrix entries of \(B\) times \(\lambda_i^{m-q}\lambda_j^q/Z_m\). Pairing the two orders and using the arithmetic-geometric mean proves the minimum at \(r\), with exponent zero interpreted as the identity even on the null space. These sums are finite since \(B\) is bounded and at least one power has exponent at least two. In particular
\[
      0\le J_k\le\mathbb E_X{\rm Var}_{\mathcal W}\bar f_X
                =\mathbb E_X{\rm Var}_\mu f_X
                             -\frac1m\sum_{q=0}^{m-1}\mathcal D_q .  \tag{4}
\]
The upper bounds on increments alone run in the opposite direction from an upper bound on this variance.

### 2. A relative trace comparison

The covariance has a direct consequence for the trace even when \(S_m\) might be large. Use the operator \(A\) on \(L^2(\mu)\) with kernel
\[
      \ell(y,v)=\frac{T^r(y,v)}{\sqrt{Z_m}a(y)a(v)},\qquad
                a=a_m/\sqrt{Z_m}.
\]
Its norm is \(\lambda=S_m^{-1/2}\) by conjugation with multiplication by \(a\). The opposite pair density in \(\mu\otimes\mu\) is \(\ell^2\), with pointwise square. The covariance operator \(R\) with kernel \(\ell^2-1\) is positive semidefinite by the preceding lag argument, or by the Gram property and removal of the constant projection.

Put \(b=d\mathbb P_k/d\mu\), \(w=b^{-1/2}\) and
\[
        N={\rm Tr}(M_w R M_w A)=\iint R(y,v)w(y)\ell(y,v)w(v)
                                            \,d\mu(y)d\mu(v) ,
\]
where \(M_w\) denotes multiplication. Subtract \(\langle w,Rw\rangle\ge0\). Cauchy–Schwarz in \(\mu\otimes\mu\), with all following integrals in that product law, gives
\[
 \begin{split}
    N&\ge\iint(\ell-1)^2(\ell+1)/\sqrt{b(y)b(v)},\\
    \lambda N
       &\ge \left(\iint|\ell-1|\sqrt{\ell(\ell+1)}\right)^2
        \ge (1-\lambda)^2 .
 \end{split}
\]
Indeed \(\iint\ell\sqrt{b(y)b(v)}\le\lambda\) by \(\int b\,d\mu=1\), and \(\iint\ell|\ell-1|\ge1-\iint\ell\ge1-\lambda\). The ratios and reciprocals are bounded on the fixed compact slice by continuity and strict positivity of all diagonal densities. No bound uniform in the volume is used here.

The scalar inequality \(h^r\le\lambda_0^{r-2k}h^{2k}\) for \(0\le h\le\lambda_0\), \(r\ge2k\), gives \(T^r\preceq\lambda_0^{r-2k}T^{2k}\) in operator order. Applying this to \(A\) under the same conjugation inside the positive trace gives
\[
       N\le\frac{\lambda_0^{r-2k}Z_k^2}{\sqrt{Z_m}}J_k
                  =\frac{S_k^2}{\sqrt{S_m}}J_k,\qquad
            (1-\lambda)^2\le\frac{S_k^2}{S_m}J_k .                 \tag{5}
\]
For the factors in the first inequality, \(w=\sqrt{Z_k}\,a/a_k\). Thus before inserting the separate factor \(1/\sqrt{Z_m}\) from \(A\), the conjugated kernel satisfies
\[
  \frac{w(y)T^{2k}(y,v)w(v)}{a(y)a(v)}
      =\frac{Z_k T^{2k}(y,v)}{a_k(y)a_k(v)}
      =Z_k^2\int f_x(y)f_x(v)\,d\mathbb P_k(x)
\]
by composition. Its pairing with \(R\) gives \(Z_k^2 J_k\).

### 3. Opening a single Wilson crossing

Now use the fundamental \(SU(2)\) transfer. Equip the unit quaternions with the round metric, products with the sum of squared lengths and all link spaces with probability Haar. Write \(V\) for the spatial site count and \(y\) for the \(3V\) spatial links as a vector in \(\mathbb R^{12V}\). The magnetic half weight is \(B_0(y)=\exp[-t\sum_{p\ {\rm spatial}}(1-\operatorname{ReTr} U_p/2)/2]\). With temporal site field \(U\), let \(U\cdot v\) act by \(v_{a,i}\mapsto U_a v_{a,i}U_{a+i}^{-1}\). Use
\[
 D(y,z)=B_0(y)e^{t(y\cdot z-3V)}B_0(z),\qquad
              T(y,v)=\int D(y,U\cdot v)dU .
\]
The kernel before projection is positive semidefinite by the exponential tensor series. Simultaneous site gauges commute with it, so the Haar site projection preserves positivity and makes \(T\) invariant under independent site gauges on the two arguments. In particular the \(a_j,f_x\) are invariant in their slice arguments. All kernels and functions here are smooth at each fixed finite volume and \(t\).

We use \(\mathcal W\) for the full lifted law, of density \(\prod_i D(Y_i,U_i\cdot Y_{i+1})/Z_m\) on product Haar. Integration in the temporal links gives exactly the slice law in Section 1. All field derivatives and the generator below include the temporal links. In round metrics \(|dG|^2\) is the sum of squared derivatives in orthonormal left-invariant frames. On one lifted crossing the ordinary field marginal has density
\[
          \frac{D(y,U\cdot v)T^{m-1}(y,v)}{Z_m}
\]
against \(dy\,dU\,dv\). Let \(\mathcal O\) denote instead the open probability with density \(D(y,U\cdot v)a_k(y)a_k(v)/Q\), where \(Q=\langle a_k,T a_k\rangle>0\). The diagonal comparison of Section 1 shows that the true marginal is at most \(\Gamma\) times this open law, where
\[
          \Gamma=\frac{\lambda_0^{m-1-k}Q}{Z_m}.
\]
The charging identity we need is
\[
 \Gamma\,\mathbb E_X\left[\tfrac12\mathbb E_{\mathcal O}
                          (f_X(y)-f_X(v))^2\right]\le D_1 .          \tag{6}
\]
Indeed applying (2) inside this open expectation gives at most \(\Gamma(Q-Z_{k+1})/(S_k Q)\le D_1\). This uses the same integration as (3). The anchor law is independent of the opened edge.

Under \(\mathcal O\), change variables from \((y,U,v)\) to \((Y,U,Y')=(y,U,U\cdot v)\). Then \(U\) is independent Haar, with the remaining pair symmetric and having density proportional to \(D(Y,Y')a_k(Y)a_k(Y')\). Also \(f_x(v)=f_x(Y')\). For \(s\in\mathbb R\) take
\[
    A_s=\sqrt t\,e^s,\qquad B_s=\sqrt t\,e^{-s},\qquad
                   Z_s=A_sY+B_sY'+N_0 ,
\]
with \(N_0\) independent standard Euclidean Gaussian. In the conditional density given \(Z_s=z\) the product \(A_s B_s=t\) cancels \(tY\cdot Y'\), and both squared input norms are \(3V\). Thus \(Y,Y'\) are conditionally independent under the open law. Their conditional laws generally differ. This assertion is made only for \(\mathcal O\).

At a fixed anchor suppress \(x\), write \(f=f_x\), and use the open conditional means
\[
   F_s(z)=\mathbb E[f(Y)\mid Z_s=z],\qquad
   H_s(z)=\mathbb E[f(Y')\mid Z_s=z],\qquad
                 L_s(z)=(F_s(z)+H_s(z))/2 .
\]
All are in \([0,1]\). Put \(d_f=\mathbb E_{\mathcal O}(f(Y)-f(Y'))^2/2\). We will need two bounds, with expectations in the open law including the independent noise,
\[
 \begin{split}
 \mathbb E\left(L_s(Z_s)-\tfrac12(f(Y)+f(Y'))\right)^2
                      &\le d_f/2,\\
 \int_{\mathbb R}\mathbb E|\nabla_z L_s(Z_s)|^2\,ds
                      &\le d_f .
 \end{split}                                                       \tag{7}
\]
The first bound is the mean of one quarter the sum of the conditional variances by conditional independence. That sum is bounded by the conditional second moment of \(f(Y)-f(Y')\).

For the second, let \(p_s\) be the density of \(Z_s\) and \(v_s(z)=\mathbb E[A_sY-B_sY'\mid Z_s=z]\). Differentiating the translates of the Gaussian gives \(\partial_s p_s=-{\rm div}(p_s v_s)\). For \(F_s\) the covariance of the velocity with \(f(Y)\), conditional on \(Z_s\), is \(A_s{\rm Cov}(Y,f(Y)\mid Z_s)=\nabla_z F_s\) by conditional independence and Gaussian differentiation. For \(H_s\) the velocity covariance is \(-\nabla_z H_s\). Consequently
\[
 \begin{split}
 \partial_s(p_sF_s)&=-{\rm div}(p_s v_s F_s)-{\rm div}(p_s\nabla F_s),\\
 \partial_s(p_sH_s)&=-{\rm div}(p_s v_s H_s)+{\rm div}(p_s\nabla H_s).
 \end{split}
\]
Integration by parts with \(2F_s,2H_s\) and the density equation yield
\[
      \partial_s\mathbb E F_s(Z_s)^2=2\mathbb E|\nabla F_s(Z_s)|^2,
      \qquad
      \partial_s\mathbb E H_s(Z_s)^2=-2\mathbb E|\nabla H_s(Z_s)|^2 .
\]
On bounded \(s\)-intervals all shifts are bounded. The density and its displayed derivatives before division have Gaussian tails up to polynomial factors. Conditional means and their first spatial derivatives are bounded there by the bounded inputs and the covariance formulas. These facts justify the differentiations and integration by parts.

The upper endpoint value for \(\mathbb E F_s^2\) is at most \(\mathbb E f(Y)^2\). At \(s\to-\infty\), \(Z_s/B_s\to Y'\) in probability. Extend \(f\) continuously and boundedly from the compact product of spheres to Euclidean space, for example by radial projection on each link and a continuous cutoff near zero. The predictor \(g_s=f(Z_s/B_s)\) gives
\[
          \mathbb E F_s^2\ge 2\mathbb E[f(Y)g_s]-\mathbb E g_s^2 .
\]
The right side tends to \(2\mathbb E[f(Y)f(Y')]-\mathbb E f(Y')^2\). Thus the integral of \(\mathbb E|\nabla F_s|^2\) is at most \(d_f\). Indeed the difference of the two endpoint second moments is at most \(\mathbb E(f(Y)-f(Y'))^2\), and the integral costs half that difference. This uses only the predictor bound at the lower endpoint, without assuming convergence of \(F_s\) to \(f(Y')\). Interchanging the endpoints and reversing \(s\) proves the same estimate for \(H_s\). Convexity gives (7). This argument only integrates the identities over finite intervals before passing to the two limits.

### 4. A test on the original periodic field

Define
\[
  W(s)=(e^s+e^{-s})^2+12e^{-2|s|},\qquad
  I=\int_{\mathbb R}\frac{ds}{W(s)}=\frac{\pi}{6\sqrt3},\qquad
  w_*(s)=\frac1{I W(s)} .
\]
Indeed by reflection and \(q=e^{2s}\) on the positive half the integral is \(\int_1^\infty dq/((q+1)^2+12)\). For the original ring let \(U_i\) be the temporal field on edge \(i\). At fixed \(x\), with \(L_s\) computed using this anchor and the open law, set
\[
 \begin{split}
   G_{i,x,s}&=\mathbb E_{N_0}L_s(A_sY_i+B_s U_i\cdot Y_{i+1}+N_0),\\
         G_x&=\int_{\mathbb R}w_*(s)\,\frac1m
                                      \sum_{i=0}^{m-1}G_{i,x,s}\,ds .
 \end{split}                                                       \tag{8}
\]
Only the posterior functions use the open law. In (8) each field input belongs to the **original** ring, and the Gaussian noise is integrated out. The conditional means are invariant under simultaneous site rotation of the observation by equivariance of the open pair, the noise and the test. Consequently \(G_x\) is invariant under every site gauge of the full ring, including independent rotations on the two layers of any edge. In the lifted coordinates the upper rotation cancels in \(U_i\cdot Y_{i+1}\), and the lower one acts simultaneously on the two inputs. The time average is also invariant under cyclic time translations. The Gaussian convolution has bounded first derivatives at fixed finite volume uniformly in \(s\), by differentiating its noise density against a function bounded by one. The extra factors from the field maps are \(O(\sqrt t e^{|s|})\), integrable against \(w_*\). This gives a continuously differentiable test, also obtainable by \(C^1\) limits of smooth finite-interval averages.

We claim
\[
 \mathbb E_{X,\mathcal W}|G_X-\bar f_X|^2\le D_1/2,\qquad
          \mathbb E_{X,\mathcal W}|dG_X|^2\le\frac{tD_1}{m I}.       \tag{9}
\]
For the first estimate, \(\bar f_x\) is the time average of the two-end means of \(f_x\). Use Jensen in the noise, time and \(s\) averages. This leaves an average of nonnegative errors on single edges with \(f_x(Y_{i+1})=f_x(U_i\cdot Y_{i+1})\). By time translation each such marginal separately is dominated by \(\Gamma\mathcal O\). Apply (7) and (6) edge by edge. No simultaneous domination on the ring is needed.

For the gradient define
\[
          e_i=\mathbb E_{N_0}|\nabla L_s
                    (A_sY_i+B_s U_i\cdot Y_{i+1}+N_0)|^2 .
\]
By the chain rule the old spatial derivative of \(G_{i,x,s}\) is \(A_s\) times the tangent projection of the Gaussian average of \(\nabla L_s\). For the new one use \(B_s\) and the pullback by the isometry \(v\mapsto U_i\cdot v\). By Jensen their lengths are at most \(A_s\sqrt{e_i}\) and \(B_s\sqrt{e_i}\). The old layers are disjoint across edges, as are the new ones. Thus the spatial squared gradient of the sum is at most \((A_s+B_s)^2\sum_i e_i\). At a fixed edge, an infinitesimal temporal site rotation acts on the six incident links at each site. Each link variation is the sum of two endpoint actions of norm equal to the corresponding generator lengths. Squaring and summing bounds the squared operator norm by twelve. The resulting temporal cost is at most \(12 B_s^2 e_i\). By simultaneous invariance of the averaged observation it can equally be computed with opposite sign on the old links, hence is at most \(12\min(A_s^2,B_s^2)e_i\). Distinct temporal layers are disjoint. Altogether the squared gradient of the sum in (8) is at most \(t W(s)\sum_i e_i\). Cauchy–Schwarz with \(\int w_*^2 W=1/I\) now gives
\[
                      |dG_x|^2\le
                \frac{t}{m^2 I}\sum_i\int_{\mathbb R}e_i\,ds .
\]
Taking expectations is justified by nonnegative integration. For each edge the expectation of the integral is at most \(D_1\), by the open domination, (7) and (6). This proves (9).

Suppose for these tests that
\[
       \mathbb E_X{\rm Var}_{\mathcal W}(G_X)\le
                         C\,\mathbb E_{X,\mathcal W}|dG_X|^2 .       \tag{10}
\]
This is an average over the independent anchor. There is no derivative in that variable, and no individual posterior inequality. An ordinary Poincaré estimate for invariant tests of the full field suffices. Subtracting field means contracts the second norm. Hence (4), Minkowski and (9) imply
\[
        \sqrt{J_k}\le \sqrt{D_1/2}+
                                \sqrt{CtD_1/(m I)} .
\]
Using (5) proves (1).

### 5. A variant for localized slow modes

Let \(P\) be the orthogonal projection of the unconditioned field law onto generator eigenvalues in \((0,\Lambda]\) in the subspace invariant under all site gauges and cyclic time shifts. The nonnegative generator here is the one of the unit-gradient energy of (9). At each fixed finite volume its smooth positive density on the compact connected product manifold gives a discrete spectrum, with only constants at zero. The symmetries preserve the metric and density and thus commute with this generator. Define
\[
 \alpha=\sup\{\|h\|_1:h\in{\rm ran}\,P,\hspace{3pt}\|h\|_2=1\},
\]
with value zero for empty unit sphere. The norms are in the original field probability. This measures the spread of the **whole subspace**.

For every field configuration \(\omega\), (2) gives
\(\mathbb E_X G_X(\omega)^2\le 1/S_k\).
Indeed the function of the anchor in (8) is an average of \(f_X(y)\) over probabilities independent of that anchor, including the two open posterior laws. Jensen gives the pointwise assertion. Consequently
\[
                    \mathbb E_X\|P G_X\|_2^2
                             \le\pi\alpha^2/(2S_k).                 \tag{11}
\]
To check this, let \(H(\omega)\) have values \(P G_x(\omega)\) in the anchor Hilbert space \(L^2(\mathbb P_k)\). Its values lie in a finite-dimensional span since \(P\) has finite rank. For a standard Gaussian \(g\) in that span, \(\langle g,H(\cdot)\rangle\) belongs to \({\rm ran}\,P\). Taking its first norm, then Gaussian expectation, gives
\[
    \sqrt{2/\pi}\,\mathbb E_{\mathcal W}\|H(\omega)\|
      \le\alpha\left(\mathbb E_{\mathcal W}\|H(\omega)\|^2\right)^{1/2}.
\]
This uses the first absolute moment of a scalar Gaussian on the left and Cauchy–Schwarz in \(g\) on the right. The second moment of \(H\) is its pairing with the original vector of tests by orthogonal projection. That pairing is at most \(S_k^{-1/2}\mathbb E_{\mathcal W}\|H\|\). In detail, writing \(v=\mathbb E_{\mathcal W}\|H\|^2\) and \(G(\omega)=(G_x(\omega))_x\), we have
\[
 v=\mathbb E_{\mathcal W}\langle H,G\rangle
     \le S_k^{-1/2}\mathbb E_{\mathcal W}\|H\|
     \le S_k^{-1/2}\sqrt{\pi/2}\,\alpha\sqrt v .
\]
This proves (11), including zero projection. Only \(G\) needs a pointwise bound. For example, if every unit vector in the subspace has second norm at most \(\eta\) off a **common** set of probability \(\sigma\), then \(\alpha\le\sqrt\sigma+\eta\). A bound on isolated eigenvectors alone need not hold for their combinations.

The spectral contribution above \(\Lambda\) is at most \(tD_1/(m I\Lambda)\) by (9). Write \(R_0=S_k/S_m,\ \delta=1-S_{k+1}/S_k\). Repeating the mean subtraction and using (5) now gives the alternative
\[
       1-\lambda\le R_0\sqrt{\delta/2}
           +\sqrt{\tfrac{\pi}{2}R_0\alpha^2+
                        \frac{tR_0^2\delta}{m I\Lambda}} .           \tag{12}
\]
No estimate on the rank of \(P\) is required. All modes relevant to the tests must be included in the indicated symmetry subspace, without imposing an extra spatial center invariance.

### 6. Width order and a finite reference

Fix \(u<k\), \(u\ge2\). Put \(z_j=\log S_j\) and suppose \(z_u-z_m\le D_*\). The function \(z_j\) is nonincreasing and convex by the nonnegative spectrum and Hölder. In particular
\[
       R_0\le e^{D_*},\qquad
       \delta\le z_k-z_{k+1}\le D_* /(k-u).
\]
More generally \(D_q\le\min(1,q D_* /(k-u))/S_m\) in (3) for \(0\le q\le m/2\). The assumption on the difference can be verified in principle by a finite upper comparison. For any integer \(v\ge2\),
\[
    \log Z_u-\log Z_m+\frac{m-u}{v}\log Z_v
          = z_u-z_m+\frac{m-u}{v}z_v\ge z_u-z_m .
\]
At fixed finite volume the excess tends to zero. For a crude explicit bound in the displayed Wilson normalization \(e^{-12tV}\le T(y,y')\le1\), since there are \(3V\) spatial and \(3V\) temporal faces per step counting the two half weights. The constant test gives \(\lambda_0\ge e^{-12tV}\) and \(Z_2\le1\), hence \(z_v\le24tV\). A period at least \(24(m-u)tV/\eta\), rounded up and at least two, therefore costs at most \(\eta>0\) in the comparison. This is a statement about finite ratios with all spatial sizes and couplings held fixed. Their evaluation is a separate issue.

At \(m=LM\) even, \(k=\lfloor m/4\rfloor,\ u=b_0 M\) an integer, let \(L>4b_0>0\) be fixed, \(\gamma=L/4-b_0\) and \(t\sim a_0\log M,\ a_0>0\). Suppose that on a common sequence \(M_n\to\infty\) with these integrality conditions, the difference bound holds with \(D_*\) independent of \(n\), and (10) holds with
\[
       \limsup\frac{Ct}{M^2}\le c_*<\infty,\qquad
                 e^{D_*}\sqrt{\frac{c_*D_*}{I L\gamma}}<1/81 .      \tag{13}
\]
The limit superior is along those same meshes. Since \(k-u=\gamma M+O(1)\), (1) gives \(1-\lambda<1/81\) eventually. Thus
\[
       K_m=2\log S_m-\log S_{2m}
          \le-4\log\lambda<4\log(81/80)<1/20<\log(53/50) .
\]
One can instead use (12), for example with \(\Lambda=c_0t/M^2\), \(c_0>0\), when
\[
     \frac{\pi}{2}e^{D_*}\limsup\alpha^2+
                    \frac{e^{2D_*} D_*}{I L\gamma c_0}<1/81^2 .
\]
The logarithmic running specifies the application and is not used to deduce (13)'s consequence. For a mesh-uniform upper bound \(B_*\) on \(K_u\) at spatial sides \(2u\), YM-R165 (1) gives the bound \((2m/u-1)^3B_*\) for \(K_u\) at sides \(2m\), with unchanged coupling. Its size conditions are positive integers \(u\le m\), temporal period at least \(u\), with no divisibility assumption. This gives \(D_*=(2L/b_0-1)^3B_*\). Indeed \(z_u-z_m\le z_u\le K_u\) with the last two quantities at the final spatial size. This route can make the required constant \(c_*\) very small. The selected Poincaré coefficient and the relative reference are distinct open inputs.

### 7. A smooth obstruction to using the increments alone

Use a single unit quaternion at each time and probability Haar on \(S^3\), with
\[
       T_t(y,v)=B_t(y)e^{t(y\cdot v-1)}B_t(v),\qquad
                  B_t(y)=e^{-t(1-y_0^2)} .
\]
This is a smooth, strictly positive, symmetric positive semidefinite transfer. The conditional Gaussian calculation applies with no temporal gauge variables and with spatial gradient constant no larger than the one in Section 4. This example has a prescribed two-well potential and no gauge variables.

Split the sphere into the two hemispheres distinguished by the sign of \(y_0\), disregarding their common null boundary. Denote by \(T_{\rm diag}\) the operator with just the two within-hemisphere blocks. They are identical under reflection. On opposite hemispheres, writing \(\mathbf y,\mathbf v\) for the last three coordinates, the total price is at least
\[
          1+|\mathbf y|^2+|\mathbf v|^2-\mathbf y\cdot\mathbf v\ge1 .
\]
Thus \(\|T_t-T_{\rm diag}\|_{\rm HS}\le e^{-t}\).

Each diagonal block has top eigenvalue comparable to \(t^{-3/2}\) and all remaining ratios bounded by a fixed \(\theta<1\) for large \(t\). Here is a verification. Restrict the positive hemisphere to the cap \(|\mathbf y|\le1/2\). The omitted pairs have kernel at most \(e^{-t/4}\). In coordinates \(z=\sqrt t\,\mathbf y\) the cap measure is
\[
        (2\pi^2)^{-1} t^{-3/2}(1-|z|^2/t)^{-1/2}dz.
\]
Transform to Lebesgue second norm by the square root of the density, extend by zero outside the rescaled cap and multiply the operator by \(t^{3/2}\). Its kernel converges in Hilbert–Schmidt norm to
\[
        (2\pi^2)^{-1}\exp(-|z|^2-|w|^2-|z-w|^2/2)
\]
by dominated convergence. Indeed the density corrections are bounded on the cap, the two magnetic terms give the integrable envelope after squaring, and \(1-y\cdot v=|y-v|^2/2\). The limiting compact operator is positive semidefinite and has simple positive top eigenvalue by strict kernel positivity. Norm convergence and the variational principle give the stated comparison for the first two eigenvalues, also after adding back the exponentially small omitted part. The scaled Hilbert–Schmidt norms are uniformly bounded.

Let \(A_t=T_t/\|T_t\|\), \(A_0=T_{\rm diag}/\|T_{\rm diag}\|\), and let \(\Pi_t\) project onto the two top block states. Then \(\|A_t-A_0\|_{\rm HS}\le C t^{3/2}e^{-t}\) by the norm comparison, and for \(j\ge2\)
\[
       \|A_t^j-\Pi_t\|_1
         \le C\big(j t^{3/2}e^{-t}+\theta^{j-2}\big) .               \tag{14}
\]
Here the norm is trace norm. Telescope the difference of the two powers. Besides the Hilbert–Schmidt difference, at least one other factor is available with uniformly bounded Hilbert–Schmidt norm, and all remaining factors are contractions. Here \(\Pi_t\) is the top-two projection of \(A_0\). The block remainder is bounded in trace norm by \(\theta^{j-2}\|A_0\|_{\rm HS}^2\), since each remaining normalized eigenvalue \(h\) satisfies \(h^j\le h^2\theta^{j-2}\). Also \(\|A_t^j-A_0^j\|_{\rm HS}\le j\|A_t-A_0\|_{\rm HS}\) by telescoping.

Choose \(t=4\log M,\ m=LM,\ k=\lfloor m/4\rfloor,\ u=b_0M\) as above. For all periods between \(u\) and \(2m\), (14) gives \(S_j=2+o(1)\) uniformly. The reference difference tends to zero, and (3) gives \(\sup_q\mathcal D_q\to0\). Yet \(K_m\to\log2\), and in fact \(J_k\to1/4\).

For the last assertion write \(\Pi_t\) as the sum of the two normalized positive block eigenfunction products, and denote its diagonal by \(q_t\). Equation (14) implies convergence of the marginal densities at \(k,m\) in first norm to \(q_t/2\), in the sense that their differences from this moving density vanish. Indeed one can test the diagonals against all bounded multiplication operators using trace norm duality. The diagonal integral identity for powers \(j\ge2\) follows by composition of two Hilbert–Schmidt factors. The opposite pair density differs in first norm by \(o(1)\) from the pointwise square of \(\Pi_t\) divided by two, by Hilbert–Schmidt convergence of \(A_t^r\). Moreover \(f_x(y)\) differs in second norm under two independent \(q_t/2\) draws by \(o(1)\) from the indicator that the two coordinates are in the same hemisphere. In fact multiply \(f_x(y)\) by the product of the square roots of the diagonals of \(A_t^k\) to recover its kernel. Replacing those diagonal factors by the square roots of \(q_t\) costs \(o(1)\) in second norm since \(0\le f_x\le1\) and the diagonals converge in first norm. The limiting comparison kernel is \(\Pi_t(x,y)\), equal to the product of these last square roots times the same-hemisphere indicator. This proves the claim. With these approximations, the independent anchor has a fair hemisphere bit and the two targets share one fair bit. The conditional covariance tends to \(1/4\), by boundedness and the marginal error estimates.

Thus even an asymptotically constant trace over the tested periods and small increments at **all** lags need not control the opposite covariance. For this example rebuild (8) with its own open and periodic laws and no temporal gauges. Its spatial factor \((e^s+e^{-s})^2\) is at most \(W(s)\). Here (1) precludes (10) with \(Ct/M^2\) bounded, since the relative reference difference tends to zero. This obstruction concerns a smooth abstract transfer with the Gaussian crossing structure only.

## Not done / not checked

GAP: Neither (10) at the required coefficient nor the alternative localization estimate in (12) has been obtained on physical Wilson fields. An estimate on the relative reference is still needed. The auxiliary open law is used to construct the test and pay for the gradient, while the remaining variance or spectral hypothesis concerns the unconditioned periodic field. The paper argument establishes no continuum limit or physical mass gap.

## Resume here

Estimate the slow projection of the time average (8) at the physical generator scale. Keep the anchor outside the field energy and use the full symmetry sector of the test. If comparing two widths, retain the common bare coupling and final spatial size in the relative reference.
