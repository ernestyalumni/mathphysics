# YM-R366 | A logarithmic transfer shift from one row under stochastic heat

## Result

Take the usual periodic fundamental \(SU(2)\) Wilson field, positive coupling \(t\), probability Haar and unit round link metrics. Use spatial periods \(2n,2n,2n\), and even time \(m=2r\ge4\). First hold the spatial size and coupling fixed throughout. For the positive projected transfer set
\[
       A=T/\|T\|,\quad S_j={\rm Tr}\, A^j,\quad z_j=\log S_j,\quad
       K(m,n,t)=2z_m-z_{2m},\quad F_m(x,x')=
              \frac{A^m(x,x')}{\sqrt{A^m(x,x)A^m(x',x')}} .
\]
Let \(X\) be the spatial slice at time zero, \(X(s)\) the same slice after stationary stochastic heat of duration \(s\) with energy \(\int |du|^2d\mathbb P\) on **all** original links, and \(X'\) an independent draw of that slice. Put
\[
    a_m(s)=\mathbb E F_m(X,X(s)),\qquad
    a_m(\infty)=\mathbb E F_m(X,X'),\qquad
    \Phi_m(s)=-\log a_m(s).
\]
These are the bounded scores of YM-R364 before taking the log. Our proposed shift for every integer \(1\le k<r\) and \(s\ge0\) is
\[
 \boxed{\begin{gathered}
      \Phi_m(s)\le
             \left(10+c_{\rm sh}\,\frac{ts}{k^2}\right)(z_{m-2k}-z_m),
                         \qquad c_{\rm sh}=1440\sinh 2,\\
    0\le\Phi_m(s)\le\Phi_m(\infty),\qquad
                     z_m\le\Phi_m(\infty)\le K(m,n,t).
 \end{gathered}}                                                      \tag{1}
\]
There is no separate Euclidean row loss in this test. Define \(\gamma_m(s)=\Phi_m(s)/\Phi_m(\infty)\) when the denominator is positive, and zero otherwise. The test for growth of \(z\) toward shorter time reads
\[
 \boxed{\qquad
 z_{m-2k}\ \ge\ \left(1+
              \frac{\gamma_m(s)}{10+c_{\rm sh}ts/k^2}\right)z_m .
       \qquad}                                                       \tag{2}
\]
The heat statistic has to be large **relative** to its equilibrium value on the log scale. When both affinities are tiny, a small additive error in either original expectation can be inadequate.

Section 7 sums (2) for several periods on one fixed spatial torus. At a bounded spatial reference cost the resulting condition is only on an average of these fractions at one physical stochastic heat time. A separate version needs no reference and uses a shorter heat time. Section 8 treats the additional change of geometry needed for a recurrence *between* matching aspect ratios. Section 9 checks the shift on a massive scalar Gaussian field.

## Labels

**conjectured**. Paper proof for independent review. The Gaussian cut and entropy estimates build on YM-R283. The moment for a pinned arm and the thermal comparison come from YM-R296. The actual row is that of YM-R352 and YM-R364. The needed comparisons for (1) are derived below. Applications changing spatial sizes use YM-R165 (1). There is no measurement, formal replay or physical mass-gap conclusion.

## Evidence

### 1. The two endpoint probabilities and an exact ratio moment

Write \(X_i\) for the spatial slices, \(Y=X_r\), and set \(C_0=X\), \(C_i=(X_i,X_{-i})\) for \(1\le i\le k\). Denote spatial Haar by \(\sigma\), put \(D_m(x)=A^m(x,x)\) and let \(\rho=D_m\,d\sigma/S_m\). With the two magnetic half weights the transfer step is
\[
 T(x,z)= e^{-t(M(x)+M(z))/2}
         \int \exp[-t\|x-G\cdot z\|^2/2]\,dG ,
\]
where \(M\) is the spatial price, the sum of \(1-\operatorname{Re}U_p\) on spatial faces in quaternion notation. The ambient norm is on the quaternion list and \((G\cdot z)_{ab}=G_a z_{ab}G_b^{-1}\). The Gaussian kernel is positive semidefinite. The simultaneous site averaging projection commutes with the magnetic and Gaussian step. These facts give the positive transfer and its cyclic product law after integration of temporal links. Kernels and finite powers used here are smooth and strictly positive at every fixed geometry.

The chain from \(C_0\) through \(C_k\) to \(Y\) is Markov by cutting the two arcs of the ring. Let \(\ell_i(U,y)\) denote the density of \(Y\) given \(C_i\) relative to \(\rho\), with \(U\) the full field. Explicitly,
\[
 \ell_i(U,y)=
  \frac{A^{r-i}(X_i,y)A^{r-i}(y,X_{-i})}{A^{m-2i}(X_i,X_{-i})}
                 \frac{S_m}{D_m(y)} .                               \tag{3}
\]
At zero the two arguments \(X_i,X_{-i}\) coincide. In the following calculation \(y\) is an external variable. The base probability \(P\) draws \(U\) from the ordinary Wilson law \(\mathbb P\) and \(y\) independently at \(\rho\). Define \(Q=\ell_k P\) and \(P_0=\ell_0 P\). Under \(Q\) the joint law of \(C_0,\ldots,C_k,y\) is the actual ring law of these variables with \(Y\) in the last slot. The physical slice \(Y(U)\) is still integrated in \(U\).

Let \(\phi\) be a unit positive top eigenfunction of \(A\) for eigenvalue one in \(L^2(\sigma)\). The compact positive operator attains its positive top Rayleigh value. Taking the absolute value and applying the strictly positive continuous kernel provides this choice. Put \(x=X,c=X_k,d=X_{-k}\), write \(U_1=A^k,\ V_1=A^{r-k}\), and define
\[
  R_c=\frac{V_1(c,y)\phi(x)}{A^r(x,y)\phi(c)},\quad
  R_d=\frac{V_1(d,y)\phi(x)}{A^r(x,y)\phi(d)},\quad
  W=\frac{D_m(x)\phi(c)\phi(d)}{\phi(x)^2 A^{m-2k}(c,d)},\quad
                          b=z_{m-2k}-z_m .
\]
Then
\[
     \frac{\ell_k}{\ell_0}=R_cR_dW,\qquad
          \mathbb E_Q R_c=\mathbb E_Q R_d=e^b,\qquad \mathbb E_QW=1.
\]
Indeed the four-variable density under \(Q\) in spatial Haar is
\[
     U_1(x,c)U_1(x,d)V_1(c,y)V_1(d,y)/S_m.
\]
For \(R_c\) integrate \(d\), obtaining the factor \(A^r(x,y)\) that cancels its denominator. Integrating \(x\) then uses \(U_1\phi=\phi\) and leaves \({\rm Tr}\,V_1^2/S_m\). The calculation for \(R_d\) is identical with the arms exchanged. For \(W\), first integrate \(y\) and then both \(c,d\) by the same eigenfunction equation. The remaining integral is \(\int D_m\,d\sigma/S_m=1\).

Two consequences by Hölder and by Jensen, respectively, are
\[
 \boxed{\begin{aligned}
    \int\ell_k^{4/3}\ell_0^{-1/3}\,dP&\le e^{2b/3},\\
    D(Q\Vert P_0)=I(Y:C_k\mid X)&\le 2b .
 \end{aligned}}                                                      \tag{4}
\]
Here and below \(D\) between probabilities denotes relative entropy in nats. The information identity follows from the Markov property. The first inequality of (4) controls the change from a moving separator back to the original slice.

### 2. A Gibbs probability built from Gaussian cuts

Cut between \(C_i\) and \(C_{i+1}\) for \(0\le i<k\), orienting the two crossings outward from time zero. Let \(G_i\) contain their temporal links, inverted on the backward arm. Set
\[
    H_i=C_i,\qquad J_i=G_i\cdot C_{i+1},\qquad
    Z_{i,u}=\sqrt t\,(e^u H_i+e^{-u} J_i)+N .
\]
In \(H_0\) duplicate \(X\) once, so both signal lists have the same size. Each observation uses an independent standard real Gaussian in the ambient quaternion coordinates. Only one cut at a time is needed. Under the physical law the two sides have separate weights and the cross factor \(\exp(t H_i\cdot J_i)\), with \(G_i\) assigned to the outer side. Multiplication by the observation density cancels that factor. Thus the sides are conditionally independent given \(Z_{i,u}\), including at \(i=0\). Under \(P\) the additional \(y\) is independent. Under \(Q\) only the outer side is tilted at each fixed \(y\). In particular, under either \(P\) or \(Q\) the conditional law of \(C_i\) given \(y,Z_{i,u}\) is the same.

Let \(r_{i,u}(y,z)\) be the likelihood of \(Q\) relative to \(P\) on \(y,Z_{i,u}\). It is the conditional expectation of \(\ell_k\) under the base given \(y,Z_{i,u}\), and also the likelihood on \(y,X,Z_{i,u}\), by separation. Under \(Q\) the observed pair \(y,Z_{i,u}\) has the actual physical law of \(Y,Z_{i,u}\). This follows by conditioning on \(C_k\), since even the last included cut uses only the part through that level and its auxiliary noise. Thus
\[
  \mathbb E_Q\log r_{i,u}(y,Z_{i,u})=I(Y:Z_{i,u})\ge I(Y:X),\qquad
  \mathbb E_{P,N} r_{i,u}(y,Z_{i,u})^{4/3}\ell_0^{-1/3}\le e^{2b/3}.
                                                                         \tag{5}
\]
For the first estimate the two physical sides are independent given the cut observation, so \(I(Y:X\mid Z_{i,u})=0\). Hence \(I(Y:Z_{i,u})=I(Y:X,Z_{i,u})=I(Y:X)+I(Y:Z_{i,u}\mid X)\). Use conditional Jensen given \(y,X,Z_{i,u}\) followed by (4) for the second.

Define
\[
 \begin{gathered}
 n_i=\min(i+1,k-i),\qquad M_*=\sum_{i=0}^{k-1}n_i\ge k^2/4,\qquad
 p_i=n_i/M_*,\qquad w(u)=(1-|u|)_+,\\
 F(U,y)=\sum_i p_i\int_{\mathbb R} w(u)
            \mathbb E_N\log r_{i,u}(y,Z_{i,u})\,du,\qquad
 Z_*=\int e^F\,dP,\qquad h=e^F/Z_*,\qquad R=hP,\qquad
 \Delta=-\log Z_* .
 \end{gathered}
\]
The expectation over \(N\) in \(F\) holds \(U,y\) fixed. The output likelihood lies between the positive minimum and finite maximum of \(\ell_k\) at this geometry. The scores in the output variables and their derivatives on the amplitude interval are bounded at fixed size, by differentiating ratios of Gaussian mixtures with bounded means. For example a log gradient difference is a difference of posterior means. Further derivatives use their centered moments. The compositions and Gaussian averages are smooth in the fields, with finite derivatives, and \(h\) is positive and bounded above and below. It is a **joint** probability density on the field and label. Its label marginal need not be the original prior.

Jensen gives \(Z_*\le1\). Also \(\Delta=D(R\Vert P)-\mathbb E_R F\) is the minimum of \(D(\widetilde R\Vert P)-\mathbb E_{\widetilde R}F\) over probabilities, by subtracting \(D(\widetilde R\Vert R)\) from that expression. Testing \(Q\), using (5) and \(D(Q\Vert P)=I(Y:C_k)\), gives
\[
             0\le\Delta\le I(Y:C_k\mid X)\le2b .
\]
By Jensen on the definition of \(F\) and (5),
\(\int e^{4F/3}\ell_0^{-1/3}\,dP\le e^{2b/3}\). Take a log after writing this integral in the probability \(R\) to obtain
\[
 \boxed{\qquad
   D(R\Vert P_0)
     \le 3\log\int h^{4/3}\ell_0^{-1/3}\,dP
     \le 4\Delta+2b .
          \qquad}                                                     \tag{6}
\]

All the densities in (3) are invariant under separate site gauges at their spatial arguments. For \(i>0\) the two signals at each arm transform by a common site rotation in the frame of \(X_i\) or \(X_{-i}\). At zero both arms transform by the same rotation. The Gaussian reference is orthogonally invariant. This gives invariance of the averaged \(F\) and \(h\) under the original site rotations and under the separate ones on \(y\). Reflection around zero exchanges the arms and leaves these averages unchanged. The proof below uses the full gradient, including temporal-link derivatives. No invariance under a change of electric center sector is imposed.

### 3. A path budget for the two reference probabilities

All divergences in this section have \(R\) as their first law and include the label \(y\) in the observation. Use the base \(P\) as second law for
\[
   D=D(R\Vert P),\quad D_i\ \text{on } C_i,\quad
   D_{[i]}\ \text{on } C_i,G_i,C_{i+1},\quad
   d_i(u)\ \text{on } Z_{i,u}.
\]
Use tildes for the same divergences with second law \(Q\). The noise kernel is the same under every law. Write
\[
 \begin{gathered}
  L_i=D_{[i]}-D_i,\qquad R_i=D_{[i]}-D_{i+1},\qquad
  \widetilde L_i=\widetilde D_{[i]}-\widetilde D_i,\\
 e_i=\int w(u)\big(D_{[i]}-d_i(u)+\widetilde d_i(u)\big)\,du .
 \end{gathered}
\]
These are nonnegative. Since the logarithmic output likelihood has expectation \(d_i(u)-\widetilde d_i(u)\) under \(R\),
\[
 \Delta=\sum_i p_i(D-D_{[i]})+\sum_i p_i e_i
          \ \ge\ \sum_i\left[
   \left(\sum_{j<i}p_j\right)L_i+
   \left(\sum_{j>i}p_j\right)R_i+p_i e_i\right].                     \tag{7}
\]
For the inequality project onto the segment, reveal a chosen triple at \(j\) first, and add the other crossings successively in both directions. Under \(P\) each extension depends on the past only through the adjacent level, by the same cut factorization after temporal integration. In the entropy chain rule, conditioning the input extension on only that level and the label can only decrease its average divergence by convexity. This charges \(L_i\) for \(i>j\), and \(R_i\) for \(i<j\). Average in \(j\). The inclusion of the label in the initial observation counts its marginal divergence exactly once.

Two additional facts are
\[
 \widetilde L_i=R_i+\widetilde D_{i+1}-\widetilde D_i,\qquad
                    \widetilde D_i\le e_i\qquad(0\le i<k).           \tag{8}
\]
For the first, the likelihood of \(Q\) relative to \(P\) on the triple and label is \(\ell_{i+1}\) by the Markov property, so \(\widetilde D_{[i]}-\widetilde D_{i+1}=R_i\). For the second, enlarge the observed \(C_i,y\) to include \(Z_{i,u}\). In the chain rule against \(Q\), charge the output divergence \(\widetilde d_i(u)\) and then the conditional divergence of \(C_i\) given the label and output. The latter has the same reference under \(P\) and \(Q\) by Section 2. It is at most \(D_{[i]}-d_i(u)\) by data processing on the triple with its observation. Integrate with \(w\). No such estimate is used for \(\widetilde D_k\).

### 4. Controlling the two ends of the cut list

We give details of the Gaussian derivative argument to track its use with **two** different reference laws. Set
\[
      J_i^*=\int w(u)^2\,
        \mathbb E_{R,N}\big|\nabla_z\log r_{i,u}(y,Z_{i,u})\big|^2du .
\]
We will use the two estimates
\[
                  J_i^*\le 2(L_i+\widetilde L_i),\qquad
                  J_i^*\le12 e_i .                                 \tag{9}
\]
The second one will pay for both end cuts, even when \(k=1\).

Fix \(i\). Write \(a=\sqrt t\,e^u,\ c=\sqrt t\,e^{-u}\). For the law \(R\) versus \(P\) let \(\Delta_H,\Delta_J\) be the differences of posterior means of \(H_i,J_i\) given \(y,Z_{i,u}\), and set
\[
          A_H=\mathbb E_{R,N}|a\Delta_H|^2,\qquad
          A_J=\mathbb E_{R,N}|c\Delta_J|^2.
\]
Use tildes versus \(Q\). Then
\[
       d_i'=A_H-A_J,\qquad
       \widetilde d_i'=A_H-\widetilde A_J .
\]
Indeed the gradient of the log output density ratio is \(a\Delta_H+c\Delta_J\). Each Gaussian mixture density evolves in \(u\) by the negative divergence in \(z\) of the density times the conditional mean of the velocity \(aH_i-cJ_i\). Differentiating the relative entropy and integrating by parts pairs the score with the difference of the two mean velocities. The mixed terms cancel. The extra label marginal has constant divergence in \(u\). The first posterior difference is unchanged between the comparisons because the reference mean of the inner signal is unchanged by the outer tilt. All differentiations can first be done on compact \(u\) intervals. Bounded means there give Gaussian tails, finite scores and domination of the differentiated densities, uniformly in the conditioning variables at each fixed geometry.

Let \(b_i(u)\) be the divergence for \(R\) against \(P\) when \(C_i\) is added to \(y,Z_{i,u}\). Thus
\[
       \max(D_i,d_i(u))\le b_i(u)\le D_{[i]},\qquad
                   A_J\le-b_i'(u) .
\]
To see the derivative inequality, subtract the known \(aH_i\) at fixed \(C_i\). The remaining channel has velocity \(-cJ_i\), so the negative derivative is the squared mean difference for \(cJ_i\) with the additional observation. Under the reference, that extra observation does not change the posterior mean of \(J_i\) by separation. Under the input, conditional Jensen bounds the squared mean difference for the smaller observation by the larger one. The identical assertion holds with tildes because \(Q\) also separates the two sides. In particular \(\int_{\mathbb R} A_J\,du\le L_i\) and \(\int_{\mathbb R}\widetilde A_J\,du\le\widetilde L_i\), by integration on bounded intervals followed by monotone convergence.

The score of \(Q\) against \(P\) is the difference of the two compared scores, with the inner terms canceled. Hence
\[
  \mathbb E_{R,N}|\nabla_z\log r_{i,u}|^2
     \le 2(A_J+\widetilde A_J)
     =4 A_J-2(\widetilde d_i-d_i)' .
\]
The integral estimate just proved and \(w\le1\) give the first part of (9). For the second use \(|(w^2)'|\le2w\) almost everywhere and integrate by parts,
\[
 \begin{aligned}
  \int w^2 A_J
    &\le\int (w^2)'(b_i-D_{[i]})
                         \le 2\int w(D_{[i]}-d_i),\\
  -2\int w^2(\widetilde d_i-d_i)'
    &=2\int (w^2)'(\widetilde d_i+D_{[i]}-d_i)\le4 e_i .
 \end{aligned}
\]
The subtracted constants have zero boundary contribution. This proves \(J_i^*\le12 e_i\) and avoids a charge on the outer terminal likelihood.

### 5. The energy of the Gibbs trial

The tent probabilities give
\[
                       \sum_i p_i^2 J_i^*\le 20\Delta/M_* .          \tag{10}
\]
For each end index \(0,k-1\), counted only once if equal, use the second part of (9) with \(p_i=1/M_*\). For \(1\le i\le k-2\) the smaller of the two cumulative probabilities in (7) is at least \(n_i(n_i-1)/(2M_*)\). Thus \(p_i^2\) is at most \(4/M_*\) times either cumulative probability. Apply the first part of (9) and (8). The terms \(2p_i^2(L_i+R_i)\) sum to at most \(8/M_*\) times the corresponding path budget. In the remaining sum
\[
           2\sum_{i=1}^{k-2}p_i^2(\widetilde D_{i+1}-\widetilde D_i)
\]
drop the initial negative term. The internal positive coefficients before the factor two are at most \(3p_i/M_*\), since \(n_{i-1}\le n_i+1\). The last coefficient \(p_{k-2}^2\) is at most \(4p_{k-1}/M_*\). Use \(\widetilde D_i\le e_i\) throughout, including that last term. The resulting cost at most \(8\sum p_i e_i/M_*\), plus the two ends at most \(12\sum p_i e_i/M_*\), proves (10) by (7). For \(k\le2\) there are no interior terms.

We now bound the full derivative in the original unit metrics. For any field tangent \(\xi\),
\[
 \sum_i\int_{-1}^1 |dZ_{i,u}[\xi]|^2du
       \le 2t\sinh(2)\sum_i
              (|dH_i[\xi]|^2+|dJ_i[\xi]|^2)
       \le36t\sinh(2)\,|\xi|^2 .
\]
Each spatial link occurs at most twice among the \(H_i\), counting duplication at zero. For \(J_i\), differentiating the product of three unit factors gives squared norm at most three times the sum of squared tangent lengths. Each spatial link occurs at most once there, and each temporal link at most six times, once per incident transverse edge. The spatial links at zero only occur in the two \(H\) copies. Each nonzero layer contributes at most once through \(H\) and once through \(J\), with combined coefficient at most four. The total coefficients are therefore at most four for spatial and eighteen for temporal coordinates. The signals contain no derivative of the auxiliary noise.

In the directional derivative of \(F\) apply Cauchy to the cut index, amplitude on \([-1,1]\) and noise, keeping \(p_i w(u)\) on the score and using the last bound on the signal derivatives. It holds uniformly at the given configuration for all unit tangents. Taking the gradient norm before integration and then using (10) gives
\[
 \mathcal E(\sqrt h)
   =\frac14\mathbb E_R |dF|^2
   \le 9t\sinh(2)\sum_i p_i^2J_i^*
   \le 720\sinh(2)\,\frac{t}{k^2}\Delta .                           \tag{11}
\]
The form integrates over \(P\) and acts only on the original links. In particular no derivative in the label is needed.

### 6. Return to the original row and the sign of the test

With \(\langle f,\mathcal L f\rangle_P=\int |df|^2dP\) in the original unit round metrics, let \(\mathcal L\) be the nonnegative full generator and \(\mathsf H_s=e^{-s\mathcal L}\) its semigroup, keeping the external label fixed. By (3) the two square-root rows at anchors \(x,x'\), with reference \(\rho\), have inner product \(F_m(x,x')\). Thus
\[
         a_m(s)=\langle \sqrt{\ell_0},\mathsf H_s\sqrt{\ell_0}\rangle_{P}.
\]
There is a simple variational lower bound on this heat overlap. Write \(g=\sqrt h\), \(\psi_u=\mathsf H_u\sqrt{\ell_0}\). Positivity and compactness bound the latter away from zero at this geometry. Integration by parts gives
\[
 \frac{d}{du}\mathbb E_R\log\psi_u
   =-\int d(g^2/\psi_u)\cdot d\psi_u\,dP
   =\int \big(|g\,d\log\psi_u-dg|^2-|dg|^2\big)\,dP
   \ge-\mathcal E(g).
\]
By symmetry and Jensen,
\[
 \log a_m(s)=\log\int\psi_{s/2}^2\,dP
       \ge 2\mathbb E_R\log\psi_{s/2}-\mathbb E_R\log h
       \ge-D(R\Vert P_0)-s\mathcal E(g).
\]
Now (6), (11) and \(\Delta\le2b\) yield the first line of (1).

The spectral theorem gives \(a_m(s)\ge a_m(\infty)\), since the stationary full heat projects at infinity onto constants for each fixed label. This follows also from the positive finite-volume Poincaré gap of a smooth positive density on the compact connected product. The operator of \(F_m\) relative to \(\rho\) is unitarily equivalent to \(A^m/S_m\), by multiplication by the square root of the density of \(\rho\). Hence
\[
        e^{-K(m,n,t)}=\iint F_m^2\,d\rho\,d\rho
                \le a_m(\infty)\le 1/S_m
\]
by \(0\le F_m\le1\) and the operator norm. This proves (1)–(2), including the case \(\Phi_m(\infty)=0\), which forces \(z_m=0\). For a certified lower bound on \(\gamma_m\), use an **upper** bound on \(a_m(s)\) and a strictly positive **lower** bound on \(a_m(\infty)\), with the zero-denominator convention handled separately. A high score here means a large fraction of log decorrelation, so under (1) it forces a large drop from \(z_{m-2k}\) to \(z_m\).

### 7. A list of periods with the same transfer

For a fixed spatial side \(2n\) and coupling take even periods
\(h_0<h_1<\cdots<h_N\) with \(h_i-h_{i-1}=2k_i\), \(h_0\ge2\). Use (2) at \(h_i,k_i\), with \(s_i=k_i^2/(c_{\rm sh} t)\). A smaller heat time is also allowed. Then
\[
    z_{h_N}\le z_{h_0}\prod_{i=1}^N(1+\gamma_{h_i}(s_i)/11)^{-1}
           \le z_{h_0}\exp\left[-\log(12/11)\sum_{i=1}^N
                                                   \gamma_{h_i}(s_i)\right].
                                                                         \tag{12}
\]
The last estimate is the chord bound from concavity of \(\log(1+x/11)\) on \([0,1]\). Since \(K(h_N,n,t)\le2z_{h_N}\), a failure \(K(h_N,n,t)\ge1/20\) forces
\[
             \log(12/11)\sum_{i=1}^N\gamma_{h_i}(s_i)
                                      \le\log(40 z_{h_0}).          \tag{13}
\]
In the failure case \(z_{h_0}\ge z_{h_N}>0\), so its logarithm is defined. Each heat law in this sum is the original law on its own ring. There is no assumption that a heat semigroup or marginal is unchanged between periods. The recurrence itself uses only one transfer.

**One physical reference.** Take \(h_0=b_0 M,\ h_N=n=LM,\ L=b_0+2N\), with \(b_0\) a fixed positive integer and \(b_0M\) even. Let all \(k_i=M\). The heat time is \(M^2/(c_{\rm sh}t)\) for every test. If the separate smaller geometry satisfies \(K(b_0M,b_0M,t)\le B_0\) for a common \(0<B_0<\infty\), YM-R165 (1) gives
\[
                 z_{h_0}\le K(h_0,n,t)
                                 \le(2L/b_0-1)^3B_0 .
\]
Thus a failure forces the sum in (13) before its prefactor to be at most
\(\log(40(2L/b_0-1)^3B_0)/\log(12/11)=O_{b_0,B_0}(\log L)\). Any common positive lower bound on the **average** of these fractions at arbitrarily large fixed eligible \(L\) suffices for a hit, provided it and the reference bound hold simultaneously along arbitrarily fine eligible meshes at each such \(L\). For a common lower bound \(\eta>0\) on the average, choose one such \(L\) with \(\eta(L-b_0)\log(12/11)/2>\log(40(2L/b_0-1)^3B_0)\). The conclusion is then \(K(LM,LM,t)<1/20\) along those meshes at that fixed multiplier. No change to the bare parameter is allowed between the two spatial sizes.

**No reference.** Take \(n=h_N=m=LM\) even, \(t\asymp\log M\), at one fixed multiplier. Choose
\(N=\lceil A_0\log m\rceil,\ k=\lfloor m/(4N)\rfloor,\ h_i=m-2k(N-i)\).
Eventually \(k\ge1,\ h_0\ge m/2\). Each step kernel is between \(e^{-12tV}\) and one for \(V=(2m)^3\), since each magnetic or electric list has \(3V\) faces and each price is at most two. The constant trial gives \(\|T\|\ge e^{-12tV}\), and \({\rm Tr}\,T=\int T(x,x)d\sigma(x)\le1\) by the positive continuous kernel trace formula. Thus \(z_{h_0}\le z_1\le12tV\). If on an arbitrarily fine sequence the average at \(s=k^2/(c_{\rm sh}t)\) is at least \(\eta>0\), and \(A_0\eta\log(12/11)>3\), (13) fails eventually there. This uses a heat time of order \(m^2/(t\log^2m)\). The reference-free conclusion requires this shorter time estimate. A fixed positive fraction of \(m^2/t\) cannot be substituted using monotonicity in the needed direction.

### 8. Optional recurrence when the spatial geometry also changes

In this section set \(n=m\) and take \(m>4k\). Discrete convexity of \(j\mapsto z_j\) follows from Cauchy on consecutive spectral moments. Its increments are nonpositive. Therefore
\[
  z_{2m-4k}-z_{2m}
      \le \frac{4k}{m-4k}(z_m-z_{2m-4k})
      \le \frac{4k}{m-4k}z_m .
\]
Let \(a=\gamma_m(s)/(10+c_{\rm sh}ts/k^2)\). If \(a\ge2k/(m-4k)\), (2) and \(K(m,m,t)\le2z_m\) give
\[
 \begin{aligned}
 (1+a-2k/(m-4k))K(m,m,t)
   &\le K(m-2k,m,t)\\
   &\le (2m/(m-2k)-1)^3 K(m-2k,m-2k,t).                            \tag{14}
 \end{aligned}
\]
Indeed subtract \(K(m,m,t)\) from the middle expression. The difference is twice \(z_{m-2k}-z_m\) less the displayed longer-period difference. For the second line use YM-R165 (1) at unchanged \(t\).

For instance, if \(\gamma_m(k^2/(c_{\rm sh}t))\ge\eta>0\) and \(k/m\le\eta/500\), \(0<\eta\le1\), the left coefficient in (14) is at least \(1+\eta/12\). The right spatial factor is at most \((1+4\eta/498)^3\le1+\eta/40\). Thus \(K(m,m,t)\le(1-\eta/20)K(m-2k,m-2k,t)\). This last test requires matching aspect ratios and a small step fraction. It is distinct from the fixed-transfer iteration (12).

### 9. A scalar check of the time shift

Consider Lebesgue reference on a single real coordinate and the symmetric kernel
\[
 T(x,z)=\exp[-t(x-z)^2/2-t\mu^2(x^2+z^2)/4],
 \qquad \mu=2\sinh(\omega/2),\quad \omega>0 .
\]
It is positive semidefinite by the Gaussian factorization. The Gaussian ring integral at integer period \(j\) equals
\((2\pi/t)^{j/2}/(2\sinh(j\omega/2))\). Indeed the precision divided by \(t\) has eigenvalues \(\mu^2+4\sin^2(\pi l/j)\). Their product is \(e^{j\omega}(1-e^{-j\omega})^2\) by factoring over the roots of unity. The leading eigenvalue is obtained by taking \(j\)-th roots, giving \(z_j=-\log(1-e^{-j\omega})\). The normalized open kernel is
\[
              F_m(x,x')=\exp[-\beta (x-x')^2],\qquad
                     \beta=\frac{t\sinh\omega}{2\sinh(m\omega)} .
\]
To see the mixed coefficient, the interior minimizer with fixed endpoints has value
\((x\sinh((m-i)\omega)+x'\sinh(i\omega))/\sinh(m\omega)\) at \(i\).
The mixed price derivative from the first step is \(-t\sinh\omega/\sinh(m\omega)\), and the interior Gaussian determinant is independent of the endpoints. Symmetry and unit diagonal after normalization give the formula for \(F_m\).

The full ordinary Gaussian heat has independent orthogonal coordinates with relaxation rates \(t q_l\), where \(q_l=\mu^2+4\sin^2(\pi l/m)\). The variance of the single coordinate difference after heat time \(s\) is
\[
                 \frac{2}{mt}\sum_{l=0}^{m-1}\frac{1-e^{-st q_l}}{q_l}.
\]
The scalar normal integral and \(\log(1+x)\le x\) therefore give
\[
   \Phi_m(s)\le\frac{\sinh\omega}{m\sinh(m\omega)}
                         \sum_l\frac{1-e^{-st q_l}}{q_l}.
\]
Also \(z_{m-2k}-z_m\ge(e^{2k\omega}-1)/(e^{m\omega}-1)\) by \(-\log(1-u)\ge u\). Using \(1/\sinh(m\omega)\le2/(e^{m\omega}-1)\) and \(e^{2k\omega}-1\ge2k\sinh\omega\) yields
\[
 \frac{\Phi_m(s)}{z_{m-2k}-z_m}
   \le\frac1{mk}\left(st+2\sum_{j\ge1}
                          \min\{st,m^2/(16j^2)\}\right)
   \le\frac{st}{mk}+\frac{\sqrt{st}}k
   \le\frac12+\frac{st}{k^2} .
\]
Here use \(\sin(\pi j/m)\ge2j/m\) to the midpoint, then bound the decreasing sum by its integral from zero. The last inequality uses \(st/(mk)\le st/(2k^2)\) and \(\sqrt{st}/k\le1/2+st/(2k^2)\). Thus this scalar check supports the direction and scale of the shift with room in the constants. Products add both log quantities. This calculation does not apply the compact Wilson theorem to noncompact variables.

## Not done / not checked

GAP: A useful positive lower bound on the actual heat fractions remains open. Taking a log of a very small affinity can require high precision. The smaller-geometry reference in Section 7 is an additional absolute estimate when that version is used. The fixed-geometry criterion avoiding it requires an earlier heat time. The scalar control tests a transfer inequality and supplies no such interacting estimate. There is no continuum construction, uniqueness result or physical mass-gap claim.

## Resume here

Check the two uses of separation in (5) and (8), the end-cut integration by parts in (9), and the change from the trial probability to the original row in (6) and Section 6. For a physical application the useful direction is a lower bound on log decorrelation relative to its independent-anchor value over many actual periods, on one spatial geometry at a time.
