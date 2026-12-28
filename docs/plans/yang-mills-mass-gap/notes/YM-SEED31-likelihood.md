# YM-SEED31. Signed force and covariance response on a Wilson skin

## Result

The compensated Hessian in SEED30b can be bounded using two centered covariance responses. The first is the change of the conditional covariance of the outward force at the endpoint. The second is the response to the observation of the conditional covariance of the endpoint score. Formula (5) retains their signed cross term. Equations (8)–(10) bound the extra radial term using the unit quaternion constraint. This costs a fourth power of the inverse coupling in the crude **total** bound, which is inadequate on its own when the number of links grows too fast. The estimate with conditional face information is sharper in a different regime.

Equations (12)–(13) give the relative and total tests. At fixed geometry and decreasing \(\beta\), the actual signed parallel term divided by gradient energy tends to zero even as the relative curl tends to seven. The Hessian divided by gradient energy tends to ten. The factor \(1/\beta\) on this cost therefore obstructs the proposed small-cost test at that end of the coupling range. The required large-distance bounds at growing coupling remain open.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED28–30b and the first-mask geometry. The PI supplied the base-curvature comparison. Same-family collaborators contributed the centered covariance representation and the short-tube Hessian calculation. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED28-bochner SEED29-parallel SEED29b-tubes \
         SEED30-alternating SEED30b-filter
do
    git show 4d290dea4:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The endpoint likelihood

Use SEED30 §§1–3 at \(T=\infty\) throughout. On the unselected Wilson torus with periods \(4s,8s,8s,8s\), let \(Y=\partial_{j_0},\ R=R_i=\partial_{j_0-i}\), \(j_0=\lceil3s/4\rceil,\ D=j_0-\lfloor s/4\rfloor\), with \(2\le H\le i\le D-1\). The skins read all positive links anchored on the vertex boundary of the corresponding box. Keep \(\bar Y=(B_Y,C(Y))\) and all m late links U in real quaternion coordinates. Use only the tangential core of R for the derivatives. Put \(n_i=\#\{\text{core links of }R_i\}\). Both derivative indices of a Hessian range over this core.

The initial data are \((R,\bar Y)\), with expectation given them denoted \(E_0\). The terminal data are \((R,Y)\), with expectation \(E_\infty\). Subscript zero here always refers to the initial posterior at the given coupling. Let \(K^+\) be the force on the core from the outward normal plaquettes alone, one face \(f_e\) per core edge e. If \(c_e=1-\operatorname{Re}U_{f_e}\), the face contribution to the action is \(c_e\) and the force is its gradient times \(-\beta\). Write
\[
 k_a=E_a K^+,\qquad \Sigma_a=\operatorname{Cov}_a(K^+),\qquad
 N=k_\infty-k_0,\quad G=E_0[NN^*] .
\]
Here and below \(a=0,\infty\) or an intermediate observation. In particular \(E_0 N=0\) and \(\Sigma_0=E_0\Sigma_\infty+G\). The normalized prediction, bracket, energy and Hessian cost are those of SEED30,
\[
           A=A_i=\tfrac12 E|N|^2,\qquad H_*=H_i=[|\nabla_i^2 F_i|^2].
\]
Let L be the core Hessian of the log density ratio of R given \((\bar Y,Y)\) versus R given \(\bar Y\), evaluated at the actual readings. Then
\[
 \begin{split}
 L &=\Sigma_\infty-\Sigma_0
           +\beta\,\operatorname{diag}_e\{(E_\infty-E_0)c_e\, I_3\},\\
 L+G&=\Sigma_\infty-E_0\Sigma_\infty
           +\beta\,\operatorname{diag}_e\{(E_\infty-E_0)c_e\, I_3\}.
 \end{split}                                                       \tag{1}
\]
Indeed the gradient of the log ratio is N. The parallel force is fixed by R and the inward conditional law is unchanged by any Y reading at fixed R. The inward and outward terms have zero conditional cross covariance by separation. Differentiating a conditional integral twice gives the sum of the mean raw force derivative and the conditional force covariance. On a sphere factor the Hessian of \(c_e\) is \((1-c_e)I_3\), and there is no second core link on this outward face. This proves the sign in (1). The same formula for the first line applies with the terminal reading replaced by a noisy one. All differentiation holds the reading and bin maps fixed.

### 2. Centering the accumulated matrix

Couple the simultaneous observations by \(O_t=tU+W_t^0\) with independent standard Brownian motion, and use the filtration \(\mathcal E_t=(R,\bar Y,O_{[0,t]})\). For any real \(z\in\mathbb R^{4m}\) denote by \(\langle\cdot\rangle_z\) the initial law tilted by \(\exp(z\cdot U)\), normalized by \(Z(z)=E_0\exp(z\cdot U)\). This is exactly the posterior at \(z=O_t\), since \(|U|^2=m\). In particular the tilts retain the actual Wilson pins. Define
\[
 n(z)=\langle N\rangle_z,\qquad V(z)=\operatorname{Cov}_z(N),\qquad
 T(z)=\langle L\rangle_z,\qquad J(z)=\partial_z n(z).
\]
Use the letter T here for a matrix function only. In this section \(V(z)\) is a covariance. With \(dI_t=dO_t-\langle U\rangle_{O_t}dt\) the innovation, the score and its matrix quadratic variation are
\[
    N_t=n(O_t),\qquad dN_t=J(O_t)dI_t,\qquad
                Q_t=\int_0^t J(O_v)J(O_v)^*dv.
\]
In fact \(J(z)=\operatorname{Cov}_z(N,U)=\operatorname{Cov}_z(K^+,U)\) by conditioning on Y. Thus this is the same Q as in SEED30b (9). From the conditional means of \(NN^*\) and L,
\[
 \begin{split}
 dV(O_t)&=(\partial_z V)(O_t)dI_t-dQ_t,\qquad V(0)=G,\\
 dT(O_t)&=(\partial_z T)(O_t)dI_t,\qquad T(0)=-G .
 \end{split}                                                       \tag{2}
\]
For example the derivative of V is the covariance of
\((N-n)(N-n)^*\) with U under the tilt. This follows also by subtracting the differential of \(N_tN_t^*\) from that of the conditional second moment. At infinity U is recovered exactly, so \(V(O_t)\to0,\ T(O_t)\to L\). At any finite time the likelihood Hessian is \(T(O_t)+V(O_t)\), by total covariance in (1). All limits at fixed geometry are in square mean by bounded raw forces, bounded conditional second derivatives and the stopped product bound for Q in SEED30b §4.

### 3. Static integrals with the actual weights

For \(m>0\) put
\[
   d\nu(z)=Z(z)\left\{\int_0^\infty(2\pi t)^{-2m}
             e^{-|z|^2/(2t)-tm/2}\,dt\right\}dz .                 \tag{3}
\]
This random measure depends on the initial data. Its mass can be infinite. It integrates any nonnegative function of z to its expected occupation integral given these data, by mixing the Gaussian density of \(O_t\) and applying Tonelli. When there are no holes all costs vanish. With Hilbert–Schmidt norms, summing over the derivative index too, put
\[
 \begin{split}
  D_L &= E\|L+G\|^2=E\int\|\partial_z T\|^2 d\nu,\\
  D_V &= E\|Q_\infty-G\|^2=E\int\|\partial_z V\|^2 d\nu,\qquad
  2A=E\int\|J\|^2d\nu .                                            \tag{4}
 \end{split}
\]
These are square isometries in (2). In particular they involve neither a supremum over tilts nor a reweighted prefix distribution. SEED30b (9) now gives the signed identity
\[
 \boxed{\displaystyle
 2H_*=D_L+D_V+2E\int\langle\partial_z T,\partial_z V\rangle\,d\nu
              \ \le\ (\sqrt{D_L}+\sqrt{D_V})^2 .}                  \tag{5}
\]
The cross integral is absolutely integrable by (4). A second form, useful when V can be estimated from above in the directions seen by J, is
\[
       D_V=2E\int \operatorname{tr}(J^* V J)\,d\nu-E\|G\|^2 .        \tag{6}
\]
Apply the product rule to the squared norm of V in (2) and use its terminal value. In the affine Gaussian experiment of SEED30b §5 the score is linear and the conditional covariance of that score is deterministic at each time. In that model use time-dependent posterior coefficients since the signal need not have constant norm. Both centered quantities on the left sides of (4) for L and Q vanish separately, even for many independent modes.

### 4. A Wilson reduction of the diagonal cost

The score from the one outward face at e is \(\beta\) times its imaginary quaternion in a suitable frame, up to sign. In particular, with \(X_e=\beta c_e\),
\[
                 |K^+_e|^2=2\beta X_e-X_e^2 .                     \tag{7}
\]
Write \(\Delta=E_\infty-E_0\) on raw variables and define
\[
    D_\Sigma=E\|\Sigma_\infty-E_0\Sigma_\infty\|^2,\qquad
    \mathcal C_i=\sum_e E|\Delta X_e^2|^2 .
\]
In (7), express the conditional second moment of \(K^+_e\) as the trace of the diagonal covariance block plus the squared conditional mean. Subtract its initial average. A block trace costs at most \(\sqrt3\) in Hilbert–Schmidt norm. Centering \(|k_{\infty,e}|^2\) at its conditional mean costs at most centering at \(|k_{0,e}|^2\) in square norm, and the latter difference is at most \(2\beta|N_e|\). Replication of the scalar on the three diagonal entries costs another \(\sqrt3\). Equation (1) therefore gives
\[
   \sqrt{D_L}\le (1+3/(2\beta))\sqrt{D_\Sigma}
              +\sqrt{6A}+\frac{\sqrt{3\mathcal C_i}}{2\beta}.       \tag{8}
\]
The term involving A has a vanishing relative cost at growing coupling, without a tail bound on the endpoint force. The remainder \(\mathcal C_i\) tests changes in a second moment of the face action.

Here are two bounds with explicit scales. Set
\(\mathcal I_i=\sum_e I(X_e;Y\mid R_i,\bar Y)\)
in nats. For every \(u>0\),
\[
 \mathcal C_i\le
 \min\left\{
   24\cdot16\cdot2^{3/2} n_i,\quad
   u^4\mathcal I_i+2^{5/2}16^4 n_i e^{-u/4}
        \right\}.                                                  \tag{9}
\]
Use the unconditional SEED29 §4 moment \(E\exp(X_e/2)\le2^{3/2}\). For the first bound use orthogonal projection and \(x^4\le24\cdot16 e^{x/2}\) for \(x\ge0\). For the other bound clip \(X_e^2\) at \(u^2\). Its conditional difference is bounded by \(u^2\) times the total variation distance between the terminal and initial laws of \(X_e\). Squaring and averaging costs at most half \(u^4\) times the conditional information, by Pinsker. The residual projection costs at most \(E[X_e^4\mathbf1_{X_e>u}]\le16^4 2^{3/2}e^{-u/4}\) by \(x^4 e^{-x/4}\le16^4\). Use twice the sum of squares. No additivity of the information over different e is asserted.

Combining (5) and (8), for \(A>0\),
\[
 \boxed{\displaystyle
 \sqrt{\frac{H_*}{\beta A}}\le
 (1+3/(2\beta))\sqrt{\frac{D_\Sigma}{2\beta A}}
       +\sqrt{\frac3\beta}
       +\sqrt{\frac{3\mathcal C_i}{8\beta^3 A}}
       +\sqrt{\frac{D_V}{2\beta A}} .}                             \tag{10}
\]
For instance if \(A\ge c\,\beta n_i/i^5\), the crude squared contribution from \(\mathcal C_i\) is \(O_c(i^5/\beta^4)\). This part is negligible for \(i=o(\beta^{4/5})\) under that stated lower bound. We have not proved this lower bound by differentiating an information asymptotic. At \(i\asymp s\) with slower coupling growth, the first entry of (9) can be much too large.

### 5. Spatial signs and the cost of summing

Use \(L_i^\parallel\) for the signed parallel face Hessian called \(L_i\) in SEED30, and B for the sum of positive face parts in SEED30b. Let \(D_p\) be the covariant increment sum on a base tangential face with noncore velocities zero. For \(A>0\) put
\[
 q_*=\frac{E\sum_e |N_e|^2\max_{p\parallel:\,e\in p} c_p}{2A},
 \qquad \gamma_*=\frac{E\sum_p |D_p N|^2}{2A},\qquad
 P_i=\tfrac12 E\langle N,L_i^\parallel N\rangle .
\]
The eigenvalue error on a face is bounded in operator norm by
\(\|L_p-D_p^*D_p\|\le4 c_p+3\sqrt{2c_p}\)
by SEED28 (5). If the right side is \(\epsilon_p\), we have
\(L_p\succeq-\epsilon_p I_p\) on that face, hence
\((L_p)_+=L_p+(-L_p)_+\preceq D_p^*D_p+2\epsilon_p I_p\).
By four incidences, Cauchy, and the signed cosine coefficient at most one,
\[
 \left|P_i/A-\gamma_*\right|\le16q_*+12\sqrt{2q_*},\qquad
 P_i/A\le\gamma_*+12\sqrt{2q_*},\qquad
 \frac{E\langle N,BN\rangle}{2A}\le\gamma_*+32q_*+24\sqrt{2q_*}.
                                                                    \tag{11}
\]
For q one can use the terminal entropy inequality directly. With uniform core edge, density \(|N_e|^2/(2A/n_i)\) and its entropy \(\mathcal L_i\), one has \(q_*\le2(\mathcal L_i+\log4+(3/2)\log2)/\beta\) by the same single-face moment. No accumulated-variance entropy penalty is needed. This need not be small if the terminal square is supported on rare faces.

Set \(x_i=H_i/(\beta A_i)\). For the gradient trial a sufficient pair of relative tests at \(H<i\le D-2,\ W_i>0\) is
\[
 \frac{A_i}{\beta}\ge4W_i/i,\qquad
      x_i+\frac2\beta+\frac{P_i}{A_i}\le4/3 .                      \tag{12}
\]
One can use the signed value or the upper comparisons in (11), and (5) or (10). The filtered test of SEED30b can instead use \(x_i\le1/4\) with \(z_i\ge328/405\) in its (12) at sufficiently large \(\beta\) and the same gradient lower bound.

Here is an absolute version with no small denominator. In SEED30 (6) take \(d_j=(-1)^j w_j,\ w_j=((j+1)/s)^{3/2}\) for \(H\le j\le D-2\), zero outside. Use \(u_i=(d_i-d_{i-1})/(4\beta)\) with the core gradient or zero, whichever gives more. Then a valid lower bound on the total loss is
\[
 \mathcal J_{\rm lin}=
  \sum_{i=H}^{D-1}\frac{(w_i+w_{i-1})^2}{16\beta}
      \left(4A_i-P_i-\frac{H_i+2A_i}{\beta}\right)_+ .
\]
With the starting conditions of SEED30, it suffices that
\[
 \left(\sum_{j=H}^{D-2}
         \frac{(j+1)^3-j^3}{s^3}W_j-\mathcal J_{\rm lin}\right)_+
                                                     =o(1).         \tag{13}
\]
This fixed multiplier is more conservative than optimization. For an additive budget, squaring the four terms of (10) with factor four gives a contribution to the upper bound on \(H_i\) of \(3\mathcal C_i/(2\beta^2)\) from the radial residual alone. Thus this part reduces the lower test by at most
\(3\sum_i(w_i+w_{i-1})^2\mathcal C_i/(32\beta^4)\)
relative to dropping just that entry in the four-square bound. If \(A_i=0\), the gradient vanishes and so does its Hessian by smoothness and positive density. The same upper bound then holds. Since \(n_i=O(s^3)\), the crude estimate is \(O(s^4/\beta^4)\). With \(u=24\log s\) in (9) the alternative is
\[
 O\!\left(\frac{\log^4 s}{\beta^4}\sum_i(w_i+w_{i-1})^2 \mathcal I_i
                       +\frac{s^{-2}}{\beta^4}\right).
\]
At \(\beta\asymp\log s\) this sufficient route needs an absolute small sum of the conditional informations for a vanishing radial charge. Even that would leave the two covariance costs and the pairing to be controlled.

### 6. An obstruction in the true strong-coupling law

There is a uniform elementary floor. On one active link, freeze all other links and \(\mathcal D\). Its Wilson density has ratio of maximum to minimum at most \(e^{12\beta}\) by its six faces. On Haar \(S^3\), the squared Hessian integral is at least the gradient square integral, by integrated Bochner with Ricci 2 and the first positive eigenvalue 3. Indeed the eigenvalues are \(l(l+2)\) from restrictions of harmonic homogeneous polynomials in four variables, by radial separation of the Euclidean Laplacian. Transfer this inequality by the density ratio, sum the diagonal blocks of the Hessian and integrate. For every geometry and observation depth,
\[
                            H_i\ge e^{-12\beta} A_i.                \tag{14}
\]
Even without a geometry-uniform expansion, \(x_i\) diverges as \(\beta\downarrow0\) wherever \(A_i>0\). The parallel operator norm is at most 16 by the four-incidence estimate of SEED30b. Hence this divergence cannot be canceled by the signed parallel price in (12).

A sharper fixed-size calculation uses exactly the SEED29b margin, nonempty late set, finite label alphabet, integer h there equal to i here, and \(T=\infty\). In this paragraph write \(E_{\rm Haar}\) for expectation under the full product Haar law. Put \(\tau=(\beta/4)^{4i}\) and
\[
    Z_*=\sum_p C_p\chi(U_p),\qquad
    C_p=\chi(U_{p'})-E_{\rm Haar}[\chi(U_{p'})\mid\bar Y],
\]
with the same transverse squares opposite holes as in SEED29b. Then
\[
   \frac{H_i}{A_i}=10+O_{\rm geom}(\beta),\qquad
   \frac{P_i}{A_i}=O_{\rm geom}(\beta),\qquad
   \gamma_*=7+O_{\rm geom}(\beta).                                  \tag{15}
\]

For the proof, \(N=\tau\nabla_i Z_*+O_{\rm geom}(\beta\tau)\) by SEED29b. The finite pin integral and its logarithm have uniform Taylor remainder estimates also through two core derivatives by compactness and positivity near zero. To pass to L use the conditional Hessian formula. If g is the log density of the pair \((R,Y)\) against product Haar, then
\[
      L=\nabla_i^2 g-E_0\nabla_i^2 g-\operatorname{Cov}_0(\nabla_i g).
\]
The conditional covariance is \(E_0 NN^*=O_{\rm geom}(\tau^2)\). The first difference has the identical connected-support subtraction of SEED29b, now differentiating the R character twice. Therefore \(L=\tau\nabla_i^2 Z_*+O_{\rm geom}(\beta\tau)\). The uniform likelihood comparison against Haar survives conditioning on the actual label by dividing by the conditional mean density. Finally \(\|Q_\infty\|_{L^2({\rm HS})}\le2\|N\|_4^2=O_{\rm geom}(\tau^2)\) by SEED30b §4. This justifies the leading term through the entire observation integral, including late times.

At product Haar with Y fixed, \(-\Delta_{\rm core} Z_*=12 Z_*\), since each character uses four distinct core links, linearly in each quaternion, with eigenvalue three per link. Integrated Bochner therefore gives \(\int|\nabla_i^2 Z_*|^2=10\int|\nabla_i Z_*|^2\). The leading denominator is positive uniformly at fixed alphabet by SEED29b §4. This proves the first ratio by (5) or SEED30b (9). For the second, integrate each term
\(\langle\nabla_i\chi(U_p),L_t\nabla_i\chi(U_q)\rangle\)
at product Haar, where here \(L_t\) is a **single face** Hessian. For distinct p and q an edge of one source lies outside both t and the other source, killing the average by linearity, as in SEED29b. For equal sources flip one t edge by the central minus sign. The Hessian changes sign and the two gradients either both change sign or both are unchanged in tail frames. The expectation is zero. The last ratio is SEED29b (1) with a core denominator, which has the same leading coefficient because the tube gradients are supported on the core. This proves (15).

## Not done / not checked

**GAP:** The strong-coupling obstruction concerns the derivative tests, even when the information itself is small. It gives no negative conclusion at growing \(\beta\). At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) the actual summed Wilson estimate (13) remains open. Take cutoff first at fixed issued outer index and then the same outer returns. Keep the starting term of SEED30 (10). A separate Poisson estimate still needs the incoming price from SEED27. The other terms of the first mask, the other masks and the continuum gap are unresolved.

## Resume here

The third centered moment in \(\partial_z V\) and the second derivative of the endpoint likelihood can cancel in (5). Seek an observation scheme with a computable joint cost for both, preserving the gradient energy and the physical endpoints. The Hessian cost itself can depend on the order of observations.
