# YM-R284 | Lifting one likelihood with its opposite prediction fixed

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson law \(\mu\), spatial sides \(2m\), time period \(m=2r\ge4\), bare coupling \(t>0\), and plaquette weight \(\exp[-t(1-\operatorname{ReTr}U_p/2)]\). Write \(X,Y\) for the spatial fields at times zero and \(r\), with common probability \(\rho\). The energy is
\(\mathcal E(F)=\int |dF|^2d\mu\) in the product unit round link metrics, including every temporal link. For a normalized nonnegative invariant density \(h\) on \(X\) with finite entropy, put
\[
   Ph(Y)=\mathbb E_\mu[h(X)\mid Y],\qquad
   D_0=\operatorname{Ent}_\rho h,\qquad D_r=\operatorname{Ent}_\rho Ph .
\]
All entropies are in nats, with \(\operatorname{Ent} h=\int h\log h\) for a probability density.

There exists a normalized full-field density \(H\), invariant under site gauges and even under time reflection about zero, such that
\[
 \boxed{\begin{aligned}
   \mathbb E_\mu[H\mid Y]&=Ph(Y),\\
   \frac{r^2}{2\pi^2t}\mathcal E(\sqrt H)
        +D(h(X)\mu\Vert H\mu)+\operatorname{Ent}_\mu H&\le D_0 .
 \end{aligned}}                                                     \tag{1}
\]
In particular \(\mathcal E(\sqrt H)\le(2\pi^2t/r^2)(D_0-D_r)\). The square root is taken **after** constructing a density with the specified endpoint. The statement permits rare input events and zeros of \(h\). It uses no spectral gap.

If the full ring in this sector satisfies
\(\operatorname{Ent}_\mu(F^2)\le 2C\mathcal E(F)\) for \(\int F^2d\mu=1\), (1) implies
\[
              D_r\le\frac{4\pi^2Ct}{r^2+4\pi^2Ct}\,D_0 .            \tag{2}
\]
Indeed \(D_r\le\operatorname{Ent}_\mu H\) by conditioning, and the same upper bound applies to \(\operatorname{Ent}_\mu H\). Smooth tests in the assumed inequality suffice by form approximation and entropy lower semicontinuity. For finite labels \(A\) assigned at \(X\) with invariant conditional input densities and original field mixture, summing (2) gives the same contraction of \(I(A:Y)\) relative to \(I(A:X)\).

The construction in (1) treats one likelihood at a time and uses the actual Wilson bridges. It need not hold for an arbitrary channel. For instance if \(Y=X\) and the underlying form has only constants in its kernel, a nonconstant \(h(X)\) would give \(D_0=D_r\) and force \(H\) constant despite the required conditional expectation. Applying it separately to densities \(h_k\) of prior weights \(\pi_k\) with \(\sum_k\pi_k h_k=1\) gives \(\mathbb E_\mu[\sum_k\pi_k H_k\mid Y]=1\). It does not establish the pointwise full-field identity \(\sum_k\pi_k H_k=1\). Section 6 specifies which marginals are preserved.

## Labels

**conjectured**. Paper proof for independent review. Uses the two-arm decomposition of the Wilson law as in YM-R216, YM-R273 and YM-R280. The argument below develops the continuous bridge, motion of the initial potential, entropy identity and projection. It uses no heat estimate on the physical trajectory. No numerical measurement or formal replay.

## Evidence

### 1. A path inserted in each crossing

Let \(C_i\) be the spatial fields at \(i,-i\), taking a single field at \(C_0=X,\ C_r=Y\). Write \(G_i\) for the temporal site links crossing from level \(i\) to \(i+1\), oriented outward, inverting the negative-arm links. For signal lists only, repeat \(X\) or \(Y\) if two copies are needed. Put
\[
 \begin{array}{c|cc}
       & B_i^- & B_i^+\\ \hline
    i=0 & G_0^{-1}\cdot C_0 & C_1\\
    1\le i<r & C_i & G_i\cdot C_{i+1}.
 \end{array}
\]
The site action is \(x_{ab}\mapsto g_a x_{ab}g_b^{-1}\). The lists are in \(\mathbb R^d,\ d=24(2m)^3\), with \(6(2m)^3\) unit quaternion entries. The electric factor on this crossing is exactly \(\exp[-t|B_i^--B_i^+|^2/2]\) by summing the quaternion inner products. All other factors are internal to levels or other crossings.

Given the original field \(U\), insert independent real vector Brownian bridges on the open time intervals \((i,i+1)\), with
\[
 Z_{i+v}=(1-v)B_i^-+vB_i^++t^{-1/2}\beta_i(v),
             \qquad 0<v<1 ,
\]
where the centered standard bridges have covariance \((\min(v,v')-vv')I\). At integer levels record \(Z_i=C_i\) itself. Denote the augmented probability by \(\widehat\mu\). Multiplying the conditional bridge densities by the electric factor gives products of ordinary heat kernels with generator \(\Delta_z/(2t)\), up to a constant independent of the physical field. Explicitly the denominator of the conditional bridge density is the time-one kernel and its exponential is exactly the electric factor. Consequently conditioning on any interior \(Z_u\) separates the inner and outer banks, including their path observations. At the first cut assign \(G_0\) to the inner bank and at all remaining cuts assign \(G_i\) to the outer bank. At an integer level the separation is the original Markov property. The same separations hold after multiplying the law by a factor of \(X\) and by the exponential of a time integral of individual observation potentials. At a cut this latter integral splits into its two parts.

Site gauges in the frame used at cut \(i\) act simultaneously on both signal lists and the entire bridge, independently on the two arms. One can rotate the centered bridge noise accordingly without changing its law. At the first cut the frame at \(C_1\) has separate gauges, even though the transported old list comes from two copies of \(X\). At the last cut the frame at \(C_{r-1}\) likewise has separate gauges. Time reflection swaps the arms. All the conditional expectations of invariant sources used below are taken with the corresponding invariant versions, obtained by symmetry or averaging over the compact actions.

### 2. A bounded motion of the source potential

First assume \(\phi=\log h\) is bounded by \(L\) in absolute value. Write
\[
  \omega=\pi/r,\qquad a(u)=\cos^2(\omega u/2),\quad
  w(u)=-a'(u)=\tfrac\omega2\sin(\omega u),\quad
  \lambda(u)=w(u)/a(u)=\omega\tan(\omega u/2) .
\]
Here \(0<u<r\), \(\int_0^r w=1\), and \(2\lambda'=\lambda^2+\omega^2\).

For \(0\le\theta\le1\) introduce laws \(\nu_\theta\) proportional to
\[
 \exp\left((1-\theta)\phi(X)
       +\int_0^r w(v)\ell_\theta(v,Z_v)\,dv\right)\widehat\mu ,
\]
using the ordinary probability normalization initially. Choose \(\ell_0=0\) and solve
\[
              \partial_\theta\ell_\theta(u,z)
                    =\mathbb E_{\nu_\theta}[\phi(X)\mid Z_u=z].      \tag{3}
\]
This is an ordinary differential equation in bounded measurable functions modulo null sets for the original joint law of a uniform time and its observation. For existence, the conditional expectation at the right is a ratio of the original conditional expectations with and without \(\phi(X)\) multiplying the exponential. It is bounded by \(L\). Along an interpolation of two potentials its derivative is a conditional covariance of \(\phi(X)\) with the integrated potential difference, bounded by \(2L\) times the uniform norm of that difference. The same calculation gives continuity in \(\theta\) at fixed potential. These bounds give existence and uniqueness by iterating the integral equation on subintervals of length less than \(1/(1+2L)\). In particular \(\|\ell_\theta\|_\infty\le\theta L\). Jointly measurable versions are obtained by the integral iteration. The symmetric subspace is preserved by (3).

Use the partial, **unnormalized** forward message
\[
 q_\theta(u,Z_u)=\mathbb E_{\widehat\mu}
   \left[\exp\left((1-\theta)\phi(X)
          +\int_0^u w(v)\ell_\theta(v,Z_v)\,dv\right)\,\Big|\,Z_u\right].
\]
Differentiation at fixed \(u\) and conditional separation at \(u\) give
\[
 \partial_\theta\log q_\theta(u,Z_u)
  =\mathbb E_{\nu_\theta}\left[
         -\phi(X)+\int_0^u w(v)
             \mathbb E_{\nu_\theta}[\phi(X)\mid Z_v]\,dv
                \,\Big|\,Z_u\right]
  =-a(u)\mathbb E_{\nu_\theta}[\phi(X)\mid Z_u].                    \tag{4}
\]
The second equality follows by conditional separation at \(v<u\). All integrands are bounded, so the argument gives the identity for almost every interior time and separately at the final level. At \(u=r\) the derivative is zero. Thus \(q_\theta(r,Y)=Ph(Y)\) for every \(\theta\). Integration over \(Y\) proves that every original normalizing constant was one.

Write \(V(u,z)=w(u)\ell_1(u,z)\), and \(R(u,z)=\log(q_0(u,z)/q_1(u,z))\). Equation (4) gives
\[
            R=a\ell_1,\qquad V=\lambda R,\qquad
            |R|\le L a,\quad |V|\le L w .                          \tag{5}
\]
The two endpoint laws of the motion are
\[
       d\nu_0=h(X)d\widehat\mu,\qquad
       d\nu_1=\exp\left(\int_0^r V(u,Z_u)du\right)d\widehat\mu .
\]
They have exactly the same \(Y\) marginal. In particular the pole of \(\lambda\) at the last level causes no divergence of the integrated potential.

### 3. Two opposite derivatives on a bridge

Put
\[
             J_j(u)=\mathbb E_{\nu_j}R(u,Z_u),\qquad
             I_j(u)=\frac1{2t}\mathbb E_{\nu_j}|\nabla_z R(u,Z_u)|^2
                       \quad(j=0,1).
\]
On every open bridge interval the identities are
\[
       J_0'=-I_0-\lambda J_0,\qquad
       J_1'= I_1-\lambda J_1 .                                    \tag{6}
\]

Here are the forward and backward densities and the signs in detail. On a fixed cut the law of \(Z_u\) under \(\nu_j\) has density \(F_j(u,z)B_j(u,z)\) with
\[
 \partial_u F_j=\tfrac1{2t}\Delta F_j+V_j F_j,\qquad
 -\partial_u B_j=\tfrac1{2t}\Delta B_j+V_j B_j,\qquad
                         V_0=0,\quad V_1=V .
\]
The initial measures of \(F_j\) are the inner endpoint measures of \(B_i^-\) with all earlier weights included. The terminal measures of \(B_j\) are the corresponding outer measures of \(B_i^+\) including all later weights. Each is finite with compact support. Put the common reference constant in the same factor for both laws. The path representation in Section 1 then gives \(R=\log(F_0/F_1)\), since the reference forward density cancels in the ratio. Equivalently, expand the exponential of the integrated bounded potential as a sum of ordered time integrals and use Gaussian kernel composition. This gives the heat integral equations with the displayed initial and terminal measures and proves the two differential equations in the distributional sense.

For a smooth compactly supported time-dependent test \(b_1\), differentiating and integrating by parts gives
\[
 \frac d{du}\mathbb E_{\nu_j} b_1(u,Z_u)=\mathbb E_{\nu_j}
     \left[\partial_u b_1-\tfrac1{2t}\Delta b_1
                         -\tfrac1t\nabla\log F_j\cdot\nabla b_1\right].
\]
Apply this to \(R\) using
\[
 \partial_u R-\tfrac1{2t}\Delta R
      =\tfrac1{2t}(|\nabla\log F_0|^2-|\nabla\log F_1|^2)-V .
\]
Subtracting the respective first-order terms gives \(-|\nabla R|^2/(2t)\) and \(+|\nabla R|^2/(2t)\), respectively, as well as \(-V\) in both cases. This proves (6) with (5).

The calculation is valid initially as an integrated identity on compact subintervals of the cut. Each forward density is between two fixed positive multiples of the ordinary heat convolution of its compact initial measure by boundedness of \(V_j\), with the corresponding reversed bounds for \(B_j\). The integral equation
\[
 F_j(u)=P_{u-i}\alpha_j+
               \int_i^u P_{u-v}(V_j(v)F_j(v))\,dv
\]
uses the real Gaussian heat \(P\) in this display and initial measure \(\alpha_j\). It gives continuous densities and first spatial derivatives on the open interval. Indeed the integrated first derivative near \(v=u\) has the integrable bound proportional to \((u-v)^{-1/2}\) on compact subintervals. More explicitly, dividing the absolute first derivative of the integrand by \(P_{u-i}\alpha_j(z)\) bounds it by a fixed multiple of
\[
        \frac{t(|z|+R_0)}{u-i}+\sqrt{\frac{dt}{u-v}},
\]
where the initial support lies in the ball of radius \(R_0\). To see this, condition a Gaussian bridge from the initial point to \(z\) at \(u\) and take the conditional mean of the absolute kernel derivative factor \(t|z-Z_v|/(u-v)\). This also gives a linear growth bound for the spatial log gradients away from the ends. The backward densities obey the reversed estimate. Time continuity and continuity of the first derivatives follow by cutting off the short integrable interval and using kernel continuity on the rest.

One justification of the product and log rules above is to smooth the four density equations in space and time inside the open interval. On compact subsets the positive densities and their first spatial derivatives converge uniformly. The smoothed source terms \((V_j F_j)\) and \((V_j B_j)\) converge in local first norm, so after division by the smoothed positive densities the extra errors in the log and product equations vanish there. Carry out the smooth integrated calculation first with a spatial cutoff equal to one on a ball. Pass to the smoothing limit on its support and then remove the cutoff. The original Gaussian tail bounds, (5), and the linear growth bounds for log gradients make all terms with cutoff derivatives vanish and justify the last limit. In particular the integrated (6) is valid with locally absolutely continuous \(J_j\). On the open cut use the continuous representative \(V=\lambda R=\lambda\log(F_0/F_1)\), continuously differentiable in space with gradient of at most linear growth on compact time subintervals by the log gradient estimates. Invariance under the simultaneous site rotations and arm exchange holds pointwise by continuity and the positive observation densities.

### 4. Integer levels and the entropy budget

There is no uncharged jump of \(J_j\) at the intervening levels. Here are details since the bridge endpoints lie on lower-dimensional sets and use different frames.

For either message, let \(T_b\) be its partial exponential up to level \(b\). These random variables are bounded above and below by positive constants and vary uniformly continuously with \(b\) since the potential is bounded. As \(u\downarrow i\) on cut \(i\), replace \(T_u\) by \(T_i\) at uniform error tending to zero. Its conditional mean on the old signal is the one given \(C_i\). For \(i=0\) the old signal determines the orbit of \(X\). Otherwise this is just \(B_i^-=C_i\). The conditional mean given \(Z_u\) is the prediction of this old-signal mean through a channel, since the future is independent of the interior given the level, and at the first cut the initial density itself is readable from the transported signal. As \(Z_u\to B_i^-\) in probability, the prediction converges in second norm to that mean. To see this first use bounded continuous functions on the signal space as candidate predictors and then approximate the measurable mean in second norm.

For the other end fix \(0<\epsilon<\delta<1\) and write \(b=i+1\). First use \(T_{b-\delta}\) to predict at \(Z_{b-\epsilon}\), at a uniform error \(O(\delta)\) relative to \(T_{b-\epsilon}\). Given the new signal \(B_i^+\) and the path through \(b-\delta\), the prediction channel is Gaussian with mean
\[
       B_i^++(\epsilon/\delta)(Z_{b-\delta}-B_i^+)
\]
and covariance \(\epsilon(1-\epsilon/\delta) I/t\). At fixed \(\delta\) it reveals asymptotically no extra information about the bounded variable \(T_{b-\delta}\) after revealing \(B_i^+\). Indeed replacing its mean by \(B_i^+\) changes the joint probability by a total variation tending to zero, since the shift in standard deviation units tends to zero almost surely. Conditional squared prediction errors for bounded tests change by \(o(1)\) under this replacement, using the infimum over predictors clipped to the same bound. Thus the prediction using \(B_i^+\) and the observation converges in second norm to the prediction using \(B_i^+\) alone. The observation by itself recovers the latter prediction asymptotically, by the continuous approximation just used. Let \(\delta\) decrease to zero.

The resulting message given \(B_i^+\) agrees with that at \(C_b\). At \(i=0\) this signal is \(C_1\). At \(i\ge1\) the conditional integral of \(T_b\) over the inner bank and bridge, given \(C_b,G_i\), depends on these fields through \(B_i^+\) alone, by the crossing factor. It is invariant under independent site rotations of the two old frames, by change of variables in that bank and bridge. Thus it is already a function of \(C_b\), including for the two transported copies of \(Y\). This proves the agreement. Taking logs preserves the convergence since the messages are bounded away from zero. The two tilted probabilities have bounded densities relative to \(\widehat\mu\). Hence the claimed continuity of \(J_j\) at every seam follows.

Set \(D(u)=J_1(u)-J_0(u)\). By (6) and the choice of \(\lambda\),
\[
           \lambda^2(I_0+I_1)=(\lambda^2 D)'-\omega^2\lambda D .    \tag{7}
\]
The initial boundary term vanishes. For the final one, restrict the two probabilities to the observation at \(u\) and its outer bank. Their log density ratio in order zero to one is
\[
            R(u,Z_u)-\int_u^r V(v,Z_v)dv
\]
by conditioning at \(u\). Its absolute value is at most \(2La(u)\). Their total variation there is \(O_L(a(u))\). Since \(|R|\le La(u)\), this gives \(D(u)=O_L(a(u)^2)\), and \(\lambda^2D\to0\) as \(u\uparrow r\). This cancellation uses both laws. Boundedness of each separate \(J_j\) would be insufficient.

Integrate (7) over the open intervals with cutoffs at the ends, pass across internal seams by the continuity just proved, and take the endpoint limits. The nonnegative integrals converge by monotonicity and \(\lambda D\) is integrable by (5). Writing \(D(P\Vert Q)\) for relative entropy as distinct from the scalar \(D(u)\), we obtain
\[
 \begin{aligned}
 \int_0^r \lambda^2(I_0+I_1)\,du
   &=\omega^2(\mathbb E_{\nu_0}-\mathbb E_{\nu_1})\int_0^r V(u,Z_u)\,du\\
   &=\omega^2\big[D_0-D(\nu_0\Vert\nu_1)-D(\nu_1\Vert\widehat\mu)\big].
 \end{aligned}                                                      \tag{8}
\]
Indeed the integral of \(V\) is the log likelihood of \(\nu_1\) relative to \(\widehat\mu\). In particular
\[
     \int_0^r \mathbb E_{\nu_1}|\nabla_z V(u,Z_u)|^2du
        \le 2t\omega^2\big[D_0-D(\nu_0\Vert\nu_1)
                                      -D(\nu_1\Vert\widehat\mu)\big].           \tag{9}
\]

### 5. Projection to the original field

Define
\[
       H(U)=\mathbb E_{\rm br}
                    \exp\left(\int_0^r V(u,Z_u)\,du\right),
\]
where the average is over the independent centered bridges at fixed field. Then \(H\mu\) is the original-field marginal of \(\nu_1\). First truncate the time integrals to compact subintervals of each open cut. Denote the resulting integral by \(W\) and \(H_{\rm tr}=\mathbb E_{\rm br} e^W\). With both ends of each cut omitted, the spatial derivative bounds of Section 3 and the finite Gaussian first moments allow differentiation under this average. No uniform pointwise derivative bound at the omitted ends is used. The bridge factors are independent at fixed field.

For a unit tangent of the original field write \(U_i^-,U_i^+\) for the two spatial tangent lists after the indicated isometric transports, varying only spatial links. In the usual frame the temporal variation contributes a site action on \(B_i^+\), with Lie algebra field \(\xi_i\). Write \(p_i,q_i\) for its actions on \(B_i^-,B_i^+\). At the first cut interchange the two lists and use reversed bridge time in this derivative calculation, since the old field is the transported one. Inversion of the temporal links is isometric. Simultaneous rotations of the two signal lists and the centered bridge in the common frame preserve the averaged factor by invariance of \(V\). The derivative of the averaged factor along this diagonal orbit vanishes. Decompose the signal tangent by subtracting half the common infinitesimal rotation in that derivative. Use this same rotation for the **entire bridge** at a cut. No independent rotations of the noise at different times are permitted.

In this notation the adjusted signal tangent at fraction \(v\) of the cut is
\[
       L_i(v)=(1-v)(U_i^--p_i/2)+v(U_i^++q_i/2).
\]
Write \(U_\pm=(U_i^-\pm U_i^+)/\sqrt2\),
\(P_+=(q_i-p_i)/\sqrt2,\ P_-=(q_i+p_i)/\sqrt2\). Direct integration gives
\[
 \int_0^1 |L_i(v)|^2dv
   =\tfrac12|U_++P_+/2|^2+\tfrac16|U_--P_-/2|^2
   \le4\left(\frac{|U_i^-|^2+|U_i^+|^2}{2}
                        +\frac{|p_i|^2+|q_i|^2}{24}\right).
\]
This is Cauchy with coefficient \(1+3=4\) on the first square and a factor three less on the second. Each spatial tangent occurs twice across the cuts, including the repeated endpoint, and each temporal link once. The variation of a spatial link at sites \(a,b\) is \(\xi_a x_{ab}-x_{ab}\xi_b\). Six incident links per site give \(|p_i|^2,|q_i|^2\le12|\xi_i|^2\). The integrated bound summed over cuts is therefore at most four.

In the derivative of \(H_{\rm tr}\) use this adjustment, Cauchy in time, then Cauchy in the measure \(e^W\) times bridge probability. Taking the tangent supremum gives
\[
       \frac{|dH_{\rm tr}|^2}{H_{\rm tr}}
               \le4\,\mathbb E_{\rm br} e^W
                      \int_{\rm tr}|\nabla V(u,Z_u)|^2du ,
\]
where the expectation on the right applies to the product. Restore the omitted intervals. Their lengths tend to zero and \(V\) is bounded, so the truncated exponentials converge uniformly to the full ones. The right side integrated against \(\mu\) converges by (9). Closedness and lower semicontinuity of the ordinary gradient form yield
\[
       \mathcal E(\sqrt H)
               \le\int_0^r \mathbb E_{\nu_1}|\nabla V(u,Z_u)|^2du .
\]
Apply (9) and decrease the two divergences by projection to the original field. This proves (1) for bounded \(\log h\).

For a general density of finite entropy take \(h_n\) proportional to \(\min(h,n)+1/n\). Then \(h_n\to h\) in first norm with convergence of entropies, by domination using \(1+h+h\log^+h\). The constructed square roots have bounded first Sobolev norm on the fixed compact product with strictly positive smooth density. They have a strongly second-norm convergent subsequence by compact Sobolev embedding there, so their squares converge in first norm. This compactness is only used at a fixed finite box. Conditional expectation is a first-norm contraction. The symmetries, normalization and prescribed endpoint pass to the limit. Lower semicontinuity of both divergences follows by the bounded continuous variational formula and of the energy by closedness. This finishes (1).

### 6. Which laws are fixed

The exact equality at \(Y\) also holds conditioned on \((Y,G_{r-1})\), with the right side still \(Ph(Y)\). Under either density the last crossing variables are independent probability Haar given \(Y\), by averaging independent site gauges at \(C_{r-1}\). More generally any gauge-invariant field probability has product Haar marginal on an edge forest. Root each tree and average its site gauges successively, obtaining independent Haar on its edges. Thus all individual link marginals are fixed even before taking a prior mean. The argument does not fix the joint law of a spatial slice with its cycles at an intermediate time.

The same construction can stop at an earlier level \(k\ge2\) with separate arms at \(C_k\). Replace \(r\) by \(k\) in the schedule and energy coefficient, retaining the original outer bank in the reference. Then the **entire** outer law starting with \(C_k\) is the one under \(h(X)\mu\), since the message given \(C_k\) agrees and the original conditional outer law given \(C_k\) is unchanged. If the last included crossing is counted with the outer variables its free gauges again give independent Haar. The earlier final spatial tangents occur only once there, which suffices for the same upper estimate.

For a finite ensemble of densities \(h_j\) and priors \(\pi_j>0\) with normalized individual densities and pointwise prior mean one, let \(P_0\) be the original joint law \(\pi_jh_j(X)\mu\), \(P_1\) the lifted law \(\pi_j H_j\mu\), and \(\bar H=\sum_j\pi_j H_j\). Here the positive weights sum to one and the densities can vanish. Write \(p_0,p_1\) for the two label posteriors given the field \(U\), with \(A\) the label. The two label and endpoint laws agree. Averaging (1) and using the chain rule twice gives
\[
 \begin{aligned}
 &\frac{r^2}{2\pi^2t}\sum_j\pi_j\mathcal E(\sqrt{H_j})
       +D(\mu\Vert\bar H\mu)+D(\bar H\mu\Vert\mu)\\
 &\quad +\mathbb E_\mu D(p_0\Vert p_1)+I_{P_1}(A:U\mid Y)
            \ \le\ I_{P_0}(A:X)-I_{P_0}(A:Y) .
 \end{aligned}                                                      \tag{10}
\]
In fact \(\sum_j\pi_j D(h_j(X)\mu\Vert H_j\mu)=D(P_0\Vert P_1)\), and
\(\sum_j\pi_j\operatorname{Ent}_\mu H_j=D(\bar H\mu\Vert\mu)+I_{P_1}(A:U)\).
In particular \(p_1\) is defined \(\mu\)-almost surely. The entropy deficit controls the symmetrized discrepancy of the full mixture.

There is an exact pointwise normalization with a quantified cost to the prescribed joint law. Let \(u_j=\sqrt{\pi_j H_j},\ q=|u|\), and set \(\gamma(q)=(\pi/2)\min(q,1)\). Define a new conditional label distribution
\[
       p'_j=\sin^2\gamma(q)\,\frac{u_j^2}{q^2}
                                  +\cos^2\gamma(q)\,\pi_j ,
\]
with \(p'=\pi\) at zero. Under the original field probability \(\mu\) this is a probability kernel at every point, with
\[
  \frac{r^2}{2\pi^2t}\sum_j\mathcal E(\sqrt{p'_j})
        +\mathbb E_\mu D(p_0\Vert p')
        \le \frac{\pi^2}4\,[I_{P_0}(A:X)-I_{P_0}(A:Y)] .          \tag{11}
\]
For the energy use the map to pairs
\((\sin\gamma(q) u_j/q,\cos\gamma(q)\sqrt{\pi_j})_j\).
Its radial derivative has norm at most \(\pi/2\) and its angular derivative norm at most \(\sin\gamma(q)/q\le\pi/2\), with orthogonal outputs for radial and angular directions. Taking each pair norm is contractive. These continuous Lipschitz maps give the Sobolev bounds by smooth approximation or the Lipschitz chain rule. For the entropy,
\[
  D(p_0\Vert p')\le D(p_0\Vert p_1)-2\log\sin\gamma(q),\qquad
  -2\log\sin\gamma(q)\le(\pi^2/4)(q^2-1-2\log q).
\]
For \(0<q<1\) compare the absolute derivatives from \(q\) to 1 using \(\sin(\pi q/2)\ge q\) and \(\cos(\pi q/2)\le\pi(1-q)/2\). For \(q\ge1\) the left side vanishes. The last right side has expectation \((\pi^2/4)D(\mu\Vert\bar H\mu)\). This proves (11) by (10).

The joint law \(p'_j\mu\) has exactly the original field probability. Data processing in (11) controls its error in the joint label and endpoint law in divergence from the original law. Its label priors may have changed. With their actual values \(\pi'_j=\int p'_j d\mu\), the normalized densities \(p'_j/\pi'_j\) have pointwise prior mean one. More precisely, for the new law \(P'\),
\[
 \sum_j\pi'_j\mathcal E(\sqrt{p'_j/\pi'_j})
       =\sum_j\mathcal E(\sqrt{p'_j}),\qquad
 D(P_0^{(A,Y)}\Vert {P'}^{(A,Y)})
       \le \mathbb E_\mu D(p_0\Vert p').
\]
This gives absolute control of the prior error in total variation. It gives no uniform relative error for arbitrarily small priors. Positive original priors stay positive by finiteness of that divergence. These statements keep the two uses of the construction distinct.

## Not done / not checked

GAP: Preserving both the specified original joint label and endpoint law and the pointwise full-field mixture, at a comparable energy cost, is open here. No assumption of a physical logarithmic Sobolev bound, pressure estimate or heat dissipation has been verified. This finite calculation proves no unconditional seed, continuum limit or mass gap.

## Resume here

Look for a simultaneous normalization preserving the posterior at \(Y\). Test any proposed correction on arbitrarily small prior weights and on the distinction between one spatial link and a whole slice. For a use of (11), keep the error in the law of the source and the endpoint in the information accounting.
