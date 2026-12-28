# YM-SEED71n. A positive gauge-covariant bottom action

## Result

The transverse energy missing at the free end of the SEED71m Wilson collar is a positive function of the tangential Laplacian applied to **bottom curls**. I give a normalized Wilson trial with this quadratic limit, keeping the original outer history. The untruncated multiplier matches the missing energy of the infinite planar Gaussian problem at every nonzero frequency. A finite open box is treated by a Dirichlet prescription with explicit boundary and approximation scope.

The approximation in §4 controls the change of the actual signed second moment, including the conditional normalizers. It can use degree \(O(s^2\log(2+\beta s))\) at polynomial accuracy. This can reach across the whole bottom box. A fixed-degree approximation leaves a strictly positive Gaussian mismatch. No bound on the final signed second moment follows from the quadratic match.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71i–m. The PI suggested the positive resolvent mixture, adjoint transport and a correction restricted to a region on which the paired flips act by site gauges. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71i-odd-kernel SEED71j-product-reference SEED71m-collar
do
    git show 115fb687a:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The exact remaining energy in the plane model

Keep the SEED71m spatial Fourier convention \(q_i=e^{ik_i}-1,\ \lambda=|q|^2,\ L=\lambda-|q_j|^2\), and put \(0<\alpha<1,\ \alpha+\alpha^{-1}=2+\lambda\) when \(\lambda>0\). The retained stack extends to depth H. Its last tangential potential has transverse component u. The minimum for the continuation beyond H is
\[
 \inf_{v_0=u}\sum_{l\ge1}\left(|v_l-v_{l-1}|^2+\lambda|v_l|^2\right)
       =(1-\alpha)|u|^2,\qquad v_l=\alpha^l u .
\]
The bottom spatial curl itself is already priced in the retained action. The parallel component extends constantly at zero cost. Thus the extra **squared** energy is the squared norm of the bottom spatial curl times
\[
 f(\lambda)=\frac{1-\alpha}{\lambda}
   =\frac{\sqrt{1+4/\lambda}-1}{2}
   =\frac1{2\pi}\int_0^4\frac{\sqrt{(4-t)/t}}{\lambda+t}\,dt.         \tag{1}
\]
Use the sine substitution of SEED71l §2. The extra action has a factor \(1/2\). This gives \(D_\infty(k)=1+L+(1-\alpha)L/\lambda\) for the observed j entry, independently of H, by minimizing the continued problem. At zero frequency the extra stiffness \(1-\alpha\) extends continuously by zero. This equality is for the planar quadratic form. Determinants from a fixed Gaussian quadratic integration are independent of its boundary potential.

### 2. The finite Wilson law

Use the periodic pure SU(2) field of sides \(4s,8s,8s,8s\) with face cost \(c_f=1-\operatorname{Re}U_f\) in unit quaternions. Keep the one-bit parity, F the original free interior, V the \(54s^2\) longitudinal shell links per level \(0\le x_j<s\), O all links off F and V, and \(\mathcal H_0=\sigma(O,B)\) with the boundary chart \(B=(P,W,[K])\). Write \(\lambda_0\) for the original conditional law of \(F,V\) there. Retain the deletion \(J_H\) of all time–space plaquettes based at time \(2s-H-1\), \(1\le H<s\).

On the bottom time slice \(2s-H\) take the open spatial vertex cube \(C=[0,s-1]^3\). Use only spatial edges with both endpoints in C. At x define the three imaginary quaternion curvatures
\[
             F_\sigma(x)=\operatorname{Im}U_{x,\sigma}
\]
for the three oriented positive spatial planes \(\sigma\), setting a missing face to zero. The base is x. For fields of imaginary quaternions at sites use the real inner product summed over C. Define the adjoint Dirichlet operator
\[
   (D_U b)(x)=6 b(x)-\sum_{y\sim x,\ y\in C}
                                      \operatorname{Ad}_{U_{xy}} b(y),
             \qquad U_{yx}=U_{xy}^{-1}.
\]
The energy is the sum over unoriented internal edges of \(|b(x)-\operatorname{Ad}_{U_{xy}}b(y)|^2\) plus \(|b(x)|^2\) for each missing neighbor of x. It dominates the scalar Dirichlet energy of \(|b|\). The scalar first eigenvalue is \(6(1-\cos(\pi/(s+1)))\) by the sine basis. The adjacency norm is at most 6 by Cauchy–Schwarz. Hence
\[
                  c/s^2\le D_U\le12 I                              \tag{2}
\]
in quadratic form order with the identity understood on both sides. This includes arbitrary, possibly reducible, links.

For \(g=f\) or a positive approximation below take
\[
 \mathcal B_g=\frac12\sum_\sigma\langle F_\sigma,g(D_U)F_\sigma\rangle,\quad
 W_g=\exp\{\beta\sum_{p\in J_H}c_p-\beta\mathcal B_g\},\qquad
        d\lambda_g=\frac{W_g}{\int W_g\,d\lambda_0}\,d\lambda_0 .   \tag{3}
\]
The outer distribution remains the original one. Under \(\lambda_g\) expose the visible links with independent fair signs per layer, exactly as under the true law. Denote the resulting joint comparison by \(\mathbb Q_g\) and the true joint law by \(\mathbb P\). All these laws are equivalent at finite parameters. No determinant is multiplied into (3). It defines a trial directly.

Gauge covariance of the site fields, conjugacy of \(D_U\) by the site adjoints, and functional calculus give exact gauge invariance of \(\mathcal B_g\). All bottom links used are free in F. A hidden level flip \(T_r\) from SEED71d acts here by the site signs divided at \(x_j=r\), including the trivial action on the internal edges for \(r=s-1\). Hence the correction is unchanged by the paired transformation \(T_r,V_r\mapsto -V_r\) of SEED71m, meaning apply \(T_r\) to F and negate that visible layer. The prefix orientation estimate (6) there is unchanged. Full periodic bottom transport outside C is not used in this argument.

At identity the first derivative of \(F_\sigma\) is the tangential curl. The Hessian of the correction is the corresponding curl form with scalar Dirichlet multiplier \(g(D_I)\) in each color, since both curvature factors vanish at identity. The same statement in a pure gauge uses the transported frame. This requires no small-field event. It does not approximate the nonlinear action uniformly by its Hessian.

### 3. Local positive terms and their limits

Put \(T=I-D_U/12\). Use the geometric expansion of (1) with
\[
 d_l=\frac1{2\pi}\int_0^4\frac{\sqrt{(4-t)/t}}{12+t}
                                 \left(\frac{12}{12+t}\right)^l dt,
 \quad f_R(x)=\sum_{l=0}^R d_l(1-x/12)^l,\qquad R\ge0 .              \tag{4}
\]
Then \(d_l\asymp(l+1)^{-1/2}\). For the upper bound compare the integrand with \(Ct^{-1/2}e^{-clt}\), and for the lower integrate through \(1/(l+1)\). For \(0<x\le12\) the positive series gives
\[
 \begin{split}
  0\le f(x)-f_R(x)&\le f(x)e^{-(R+1)x/12},\\
         x(f(x)-f_R(x))&\le C(R+1)^{-1/2}.                          \tag{5}
 \end{split}
\]
Indeed each geometric remainder has ratio \(((12-x)/(12+t))^{R+1}\) to its full resolvent. Use \(x f(x)\le\sqrt x\). In particular the absolute missing bottom **stiffness** in the plane model is uniformly small at large R. For fixed R it is strictly positive for \(0<x<12\).

For finite R the action is a sum of nonnegative local prices. Even powers give \(\langle F,T^{2a}F\rangle=\|T^aF\|^2\). Odd powers give \(\langle b,Tb\rangle\) with \(b=T^a F\), namely
\[
 \frac1{12}\sum_{\{x,y\}\subset C,\ x\sim y}
                      |b(x)+\operatorname{Ad}_{U_{xy}} b(y)|^2
  +\frac1{12}\sum_{x\in C}(6-\deg_C x)|b(x)|^2 .
\]
Each summand reads a bounded neighborhood of radius \(R+2\), with a uniform finite multiplicity at fixed R. By bounded transport and Cauchy–Schwarz it is bounded by \(C_R\) times a sum of squared bottom plaquette chords in that neighborhood. No pointwise sign of cross terms of the expanded polynomial is required.

This also specifies the bulk Hessian limit in (3). On any fixed compact tangent variation well inside C, the finite polynomial calculation agrees with the infinite planar one once the margin exceeds its propagation distance. The remainder for compactly supported **face** data at \(D_I\) is uniformly \(O_{\rm support}((R+1)^{-1})\) in quadratic form, even as s grows. Indeed the Dirichlet \(T_I\) has kernel given by the lazy nearest-neighbor walk killed on exit. Its l-step entries are bounded by \(C(l+1)^{-3/2}\) by comparison with the free walk and Fourier integration of \((1-\lambda/12)^l\). Multiply by \(d_l\) and sum the tail, paying the squared counting first norm of the data. This proves the local Hessian convergence for the untruncated action. For the infinite planar symbol use (1) directly. There is no assertion of exact finite-box equality to the exterior of the original torus.

For a finite R and fixed H the bottom coefficient on a transverse mode is \(\lambda f_R(\lambda)\) in place of \(1-\alpha\). Its minimized boundary energy is **strictly smaller** for \(L>0,\ 0<\lambda<12\). To see this, use the infinite continuation minimizer in the trial form. Its bottom transverse amplitude is \(\alpha^H\) times the nonzero transverse part of the boundary value. Equation (5) therefore leaves a nonzero shift in the integrated single-site precision at each fixed R.

### 4. A paid finite approximation under the nonlinear law

Let \(N_C\le3s^3\) be the number of bottom faces. Equations (2), (5) and \(|F_\sigma|\le1\) give the **uniform** estimates
\[
 0\le\mathcal B_f\le C s^4,\qquad
 0\le\beta(\mathcal B_f-\mathcal B_{f_R})
            \le C\beta s^4 e^{-c(R+1)/s^2}=:\varepsilon_R.        \tag{6}
\]
Thus the conditional normalizer in (3) lies between \(e^{-C\beta s^4}\) and \(e^{2\beta |J_H|}\) for both choices. More importantly the quotient \(W_f/W_{f_R}\) and the quotient of their normalizers lie in \([e^{-\varepsilon_R},1]\). After normalization the density ratio in either direction lies in \([e^{-\varepsilon_R},e^{\varepsilon_R}]\). This continues to hold on every pushforward, including at the same \(\mathcal H_0\) after averaging over the independent signs. The comparison uses neither a lower bound on any bin mass nor a Taylor estimate on a high-probability subset. It can achieve \(\varepsilon_R\le(\beta s)^{-a}\) for any fixed \(a>0\) by choosing \(R\ge C_a s^2\log(2+\beta s)\) for \(\beta\ge1\). This statement involves degree, without a bound on computational work.

Alternatively a finite mixture of positive covariant resolvents also approximates the symbol. Drop \(0<t<\epsilon\) in (1) and divide \([\epsilon,4]\) into intervals with endpoint ratio at most \(1+\eta\). On each interval take the upper endpoint resolvent times the exact weight of that interval. The lower approximation \(\tilde f\) satisfies
\[
      0\le x(f(x)-\tilde f(x))
                    \le (2/\pi)\sqrt\epsilon+\eta\, x f(x) .
\]
This follows by \(x/(x+t)\le1\) and comparing neighboring denominators. A geometric partition needs \(O(1+\eta^{-1}\log(4/\epsilon))\) terms for \(0<\eta\le1\). To convert this **stiffness** estimate into a nonlinear uniform price in (6), the crude cost is \(C\beta s^5(\sqrt\epsilon+\eta)\), using the inverse spectral floor of (2). A few fixed resolvents need not pay this cost. Resolvents also have no finite propagation cutoff.

### 5. The signed input

Let \(\mu\) be the original conditional visible law after center symmetrization and let \(m=A/C_{\rm even}\) denote the original conditional connector sign mean as a function of the layer assignment, with \(A,C_{\rm even}\) from SEED71i §1. Write \(E_{\rm aug}\) for the original augmented law that exposes \(\bar V\), and \(E_{\rm W}\) for the original Wilson law. At fixed outer history the comparison and signed integral are
\[
 \begin{split}
   w_g(v)&=\frac{E_{\rm aug}[W_g\mid\mathcal H_0,\bar V=v]}
                       {E_{\rm W}[W_g\mid\mathcal H_0]},\\
   \mathcal T_g(\mathcal H_0)&=\int m(v)^2/w_g(v)\ d\mu(v),\\
   e^{-\varepsilon_R}\mathcal T_{f_R}(\mathcal H_0)&\le
       \mathcal T_f(\mathcal H_0)\le
       e^{\varepsilon_R}\mathcal T_{f_R}(\mathcal H_0).            \tag{7}
 \end{split}
\]
Here \(w_g\) is the conditional visible density of \(\mathbb Q_g\) relative to \(\mu\). In particular the original sign and its common even pressure remain inside (7). They are not recomputed under the trial. The last bounds are pointwise at almost every original history by (6).

For any observable event E of the history and exposed layers and any \(b>0\),
\[
 E_{\rm W}|m|\le\mathbb P(E^c)+
              \Pr(\mathcal T_g>b)+\sqrt{b\,\mathbb Q_g(E)} .        \tag{8}
\]
Indeed the signed mean modulus is even, and on E and the retained histories use Cauchy–Schwarz against the comparison. Taking E to be the entire space gives a sufficient small-moment criterion. One can always cap the last bound per history by one. A separating event, if proved for that g, allows a larger threshold. The event for the uncorrected collar cannot simply be reused.

## Not done / not checked

**GAP:** For the full compensation no estimate on \(\mathcal T_f\) or separating event with an affordable signed threshold is proved. The Gaussian continuation analysis fixes a quadratic form. It does not settle the nonlinear response or a sign cancellation. Use the same \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) with cutoff first at fixed issued index, then the prescribed outer returns. The signed channel and the other chart terms remain open.

## Resume here

At each fixed polynomial order, check the localized Wilson estimate with the additional bottom prices included. For the infinite series the long paths in the curvature transport affect even a local link variation. They require a separate response comparison.
