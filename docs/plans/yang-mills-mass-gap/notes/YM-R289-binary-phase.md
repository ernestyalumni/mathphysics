# YM-R289 | A binary phase preserving the field and the endpoint

## Result

Let \(\mu\) be the ordinary untwisted fundamental \(SU(2)\) Wilson probability, with plaquette weight \(\exp[-t(1-\operatorname{ReTr}U_p/2)]\), \(t>0\), time period \(m=2r\ge4\) and spatial sides \(2m\). Write \(X,Y\) for the spatial fields at times zero and \(r\). Use
\[
               \mathcal E(F)=\int |dF|^2d\mu
\]
in the product unit round metrics on **all** original links. A sign \(A\) is drawn at \(X\), independently of the rest given \(X\), with site-gauge-invariant conditional probabilities. These may vanish or be deterministic. Put \(\pi_\pm=\Pr(A=\pm1)\) and
\[
       \delta=I(A:X)-I(A:Y),\qquad
       J(z)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{\cos^2\theta+z}}
          \le\frac{\pi}{2}\operatorname{arsinh}(1/\sqrt z)
                         \quad(z>0).
\]
The last bound uses \(\cos\theta\ge1-2\theta/\pi\). Entropies use natural logs.

There exist probabilities \(p_+,p_-\) on the full ring, invariant under site gauges and even under time reflection about zero, such that
\[
 \boxed{\quad p_++p_-=1,\qquad
       \mathbb E_\mu[p_\pm\mid Y]=\Pr(A=\pm1\mid Y),\qquad
       \int p_\pm\,d\mu=\pi_\pm .\quad}                               \tag{1}
\]
At \(\delta>0\) they satisfy
\[
 \boxed{\quad \mathcal E(\sqrt{p_+})+\mathcal E(\sqrt{p_-})
                   \le \frac{15t}{r^2}\,\delta J(\delta)^2 .\quad}   \tag{2}
\]
At \(\delta=0\) the probabilities can be constant. Thus for positive priors the two normalized likelihoods \(H_\pm=p_\pm/\pi_\pm\) have the prescribed individual predictions at \(Y\), **pointwise** prior mean one, and prior mean square-root energy given by the left side of (2). No factor inverse in the smaller prior is required. The cost is of order \((t/r^2)\delta(1+\log^2(1/\delta))\). Section 5 removes the logarithms when the source probabilities are bounded away from zero and one, with constants depending on that bound.

The distinction from YM-R284 is the simultaneous constraint in (1). The construction uses one path phase for both labels, with the opposite conditional mean fixed exactly. It does not apply an odds normalization to separate scalar lifts.

## Labels

**conjectured**. Paper proof for independent review. Uses the continuous bridge representation and simultaneous rotation estimate of YM-R284. The prediction, evolution, loss accounting and endpoint regularization are given below. No numerical measurements or formal replay.

## Evidence

### 1. Observations on a single augmented probability

Let \(C_i\) be the pair of spatial fields at \(i,-i\), with single fields at \(0,r\). The outward temporal link sets \(G_i\) from \(i\) to \(i+1\) in this level description use inverses on the negative arm. For the following two lists only, repeat \(X\) or \(Y\) if needed. Write
\[
 \begin{array}{c|cc}
           & B_i^- & B_i^+\\ \hline
 i=0       &G_0^{-1}\cdot C_0&C_1\\
 1\le i<r &C_i&G_i\cdot C_{i+1}.
 \end{array}
\]
The site action on a spatial link is \(x_{ab}\mapsto g_a x_{ab}g_b^{-1}\). The lists have dimension \(d=24(2m)^3\). At this cut the crossing weight is \(\exp[-t|B_i^--B_i^+|^2/2]\). Under \(\mu\) and conditionally on the whole field \(U\), insert independent standard centered vector Brownian bridges \(\beta_i\) by
\[
       Z_{i+v}=(1-v)B_i^-+vB_i^++t^{-1/2}\beta_i(v),
           \qquad 0<v<1,\qquad Z_i=C_i .
\]
Thus a bridge coordinate has centered covariance \(\min(v,v')-vv'\) before scaling. All expectations without a subscript will use this single augmented law. Multiplication by the crossing weight cancels the denominator of the conditional bridge density, giving successive heat kernels for \(\Delta_z/(2t)\) on each open cut. The other factors are internal to the two banks, with \(G_0\) in the inner bank and \(G_i\) for \(i>0\) in the outer bank. Given \(Z_u\), earlier and later observations are independent. This also holds at integer levels by the product of consecutive crossing factors.

For \(v\le u\) let \(K_{u,v}\) take a function of \(Z_v\) to its conditional mean given \(Z_u\). Then \(K_{u,v}K_{v,s}=K_{u,s}\) for \(s\le v\le u\). Put
\[
         M_0(X)=\mathbb E[A\mid X],\qquad
         M_u=K_{u,0}M_0,\qquad |M_u|\le1 .
\]
In formulas involving observation functions we suppress their spatial argument when no ambiguity results. In particular \(K_{u,v}M_v=M_u\).

All conditional expectations here can be taken in jointly measurable versions by using the joint law with independent uniform observation times. Identities used under a time integral hold up to time-null sets, and conditioning at the finitely many integer levels is imposed separately. In their common frame the two lists and the bridge rotate simultaneously under site gauges, with independent rotations on the two arms. At the first cut the frame \(C_1\) has this property even though the old endpoint is duplicated. At the last cut the frame \(C_{r-1}\) also has it. Time reflection swaps the arms. The conditional mean \(M_u\) is invariant under these frame rotations and the swap. We take invariant versions by symmetry and compact averaging.

### 2. The phase equation and the exact endpoint

Use for now an increasing continuously differentiable function \(\theta:[0,r]\to[0,\pi/2]\), with \(\theta(0)=0,\ \theta(r)=\pi/2,\ \theta<\pi/2\) before \(r\), and bounded derivative. Write
\[
      W=\sin\theta,\qquad a=\cos\theta,\qquad W'=a\theta'.
\]
An auxiliary real observation function \(b_u\) solves
\[
 b_u=1-\int_0^u K_{u,v}
                  \left(\frac{W(v)W'(v)M_v^2}{b_v}\right)dv,
                     \qquad a(u)\le b_u\le1 .                       \tag{3}
\]
Start iteration at \(b=a\). The right side is increasing in \(b\) and at \(a\) is bounded below by
\(1-\int_0^u W\theta'=a(u)\).
All iterates are at most one. The increasing limit satisfies (3) by domination by \(W\theta'\), also at \(r\), where the integrand need only be defined before \(r\). The bounds are independent of the prior. All iterates preserve the two symmetries of the observations.

Set, for \(u<r\),
\[
       R_u=a(u)/b_u,\qquad \Omega_u=-\theta'(u)M_u R_u .
\]
Thus \(0<R_u\le1,\ |\Omega_u|\le\theta'(u)\). Define \(V_u=W(u)M_u+\mathrm i b_u\) with \(\mathrm i^2=-1\). Its real and imaginary equations give
\[
         V_u=\mathrm i+\int_0^u K_{u,v}(\mathrm i\Omega_v V_v)\,dv
             =\mathbb E\left[
              \mathrm i\exp\left(\mathrm i\int_0^u\Omega_v(Z_v)\,dv\right)
                              \,\Big|\,Z_u\right].                  \tag{4}
\]
Indeed \(-\Omega b=W'M\), so the real part integrates to \(W(u)M_u\) by conditional prediction. The imaginary part is (3). For the second equality expand the path exponential by its ordinary time integral equation and condition first at the time of the integrand. The earlier part of the path is conditionally independent of the later observation there. This gives the same linear integral equation. Iterating its difference for two bounded solutions gives a bound proportional to \((\int_0^u\theta')^n/n!\) for every \(n\), proving uniqueness. The integral equation also verifies the last level without division by \(b_r\).

It follows that \(|V_u|\le1\), so
\[
          b_u^2\le1-W(u)^2M_u^2,\qquad
          R_u\ge R^0_u:=\frac{a(u)}{\sqrt{1-W(u)^2M_u^2}}
                                      \quad (u<r).                  \tag{5}
\]
In particular the phase
\[
                 \Theta=\pi/2+\int_0^r\Omega_v(Z_v)\,dv
\]
lies in \([0,\pi]\). At the terminal time (4) gives \(\mathbb E[\cos\Theta\mid Y]=M_r\). Take
\[
                 p_\pm(U)=\mathbb E_{\rm br}
                                   [(1\pm\cos\Theta)/2\mid U] .
\]
The conditional average is over the inserted bridges alone. These probabilities obey (1), including the original priors by integration. The symmetries follow by rotating or swapping the centered bridges in that average.

### 3. Differential identities, seams and singular endpoints

For a scalar observation function \(F_u(z)\) on an open cut use
\[
 \mathscr A_u F=
       \frac1{2t}\Delta_z F+
       \frac1t\nabla\log L_u\cdot\nabla F,\qquad
                  \mathscr P F=\partial_u F-\mathscr A_u F .
\]
Here \(L_u\) is the original **forward** density from the inner bank and the observation density is \(L_u B_u\) with \(B_u\) the backward density from the outer bank. Each solves the respective heat equation on the open cut. In this section \(B_u\) denotes a real density distinct from the endpoint lists. We use
\[
 \frac d{du}\mathbb E F_u(Z_u)=\mathbb E(\mathscr P F)_u(Z_u),\quad
        \mathscr P M=0,\qquad \mathscr P b=-WW'M^2/b .              \tag{6}
\]
The first formula follows by differentiating \(L_u B_u\) and using integration by parts. For the others note that \(L_u M_u\) is the forward heat of the initial signed measure, whereas \(L_u b_u\) is a heat integral with source \(-L_u WW'M_u^2/b_u\) by (3). In particular for a smooth scalar function \(\varphi\),
\(\mathscr P\varphi(M)=-\varphi''(M)|\nabla M|^2/(2t)\).
All gradients in Sections 3 and 4 are in the observation coordinate.

Here are details of regularity for these calculations. On an open cut, \(L_u\) is the heat of a positive compactly supported measure on the old list and is strictly positive. The forward numerators for \(M,b\) start from bounded multiples of that measure. On any closed subinterval inside the cut their ratios have continuous spatial first derivatives of at most linear growth. For \(M\) differentiate the Gaussian kernel. For \(b\), the integral term has a bounded weight \(|WW'M^2/b|\le W\theta'\). The absolute first derivative of its heat kernel integrand, divided by \(L_u(z)\), is bounded by a schedule constant times
\[
                \frac{t(|z|+C_0)}{u-i}+\sqrt{\frac{dt}{u-v}}
                         \quad(i<v<u<i+1),
\]
where \(C_0\) bounds the old signal. This is the conditional mean bound on \(t|z-Z_v|/(u-v)\) given the old endpoint and \(Z_u=z\), by the Gaussian bridge formula. The singularity in \(v\) is integrable. Cutting off a short interval at \(u\) and using kernel continuity on the rest gives continuity of the numerators and their first spatial derivatives. On compact subintervals \(b\ge a>0\).

For (6) and the following composition rules, one may smooth the density equations inside the open cut in space and time. On compact sets the densities and their spatial first derivatives converge uniformly. The source terms converge in local first norm. The denominators of the smooth compositions stay bounded away from zero there. Thus the integrated rules for the smooth equations pass to the limit against a compactly supported spatial cutoff. Removing the cutoff is valid by the original Gaussian tails, bounded observation functions on the subinterval and the linear gradient bounds. Equivalently one can use the heat integral equations and one spatial integration by parts. Smooth radial spatial cutoffs equal to one on \(|z|\le n\), zero for \(|z|\ge2n\), with gradient bounded by \(C/n\), suffice. They can be chosen independently of all priors and assignment probabilities. These arguments give local absolute continuity of the expected quantities used below.

At integer levels the messages in (6) have matching limits in second norm along the augmented path. To see this for \(M\) and \(b\) use respectively the bounded path variable \(M_0(X)\) and
\[
            1-\int_0^u WW'M_v^2/b_v\,dv
\]
with all factors evaluated at time \(v\). Their conditional expectations on \(Z_u\) are the messages. The second variable changes uniformly little when a small time interval is removed. At the start of a cut \(Z_{i+v}\) converges in probability to the old signal as \(v\downarrow0\). The prediction of a variable from the past is the prediction of its old-signal conditional mean, by separation. This conditional mean is recovered in second norm by approximating it by bounded continuous old-signal functions. At the first cut the transported old list determines the orbit of \(X\), which suffices by invariance.

At the end \(j=i+1\) of a cut, first stop the path variable at \(j-\eta\) with fixed \(\eta>0\). For \(0<\varepsilon<\eta\), given that past and the new signal, the law of \(Z_{j-\varepsilon}\) has mean \(B_i^++(\varepsilon/\eta)(Z_{j-\eta}-B_i^+)\) and covariance \(\varepsilon(1-\varepsilon/\eta)I/t\). Replacing its mean by \(B_i^+\) changes this joint law by total variation tending to zero since the shift in standard deviation units tends to zero almost surely. Bounded squared prediction errors then differ by \(o(1)\), uniformly over predictors clipped to the bound. Thus the observation adds asymptotically no predictive power after the new signal is given, and it recovers functions of that signal by continuous approximation. Let \(\eta\) decrease to zero. For \(i\ge1\) the conditional mean given the new list equals the one given \(C_j\). Conditional integration on the inner bank and bridge given \(C_j,G_i\) uses only \(G_i\cdot C_j\), and is invariant under independent rotations of the two old frames. It is therefore a function of \(C_j\) alone, also for the two copies of \(Y\). At \(i=0\) the new signal is \(C_1\) directly. This gives the stated matching, including the two ends. For \(R\) and \(R^0\) division is needed only before \(r\).

Use \(\varphi(x)=((1+x)\log(1+x)+(1-x)\log(1-x))/2\), continuous on \([-1,1]\). The difference of \(\mathbb E\varphi(M_0)\) and \(\mathbb E\varphi(M_r)\) is exactly \(\delta\) since the prior contribution cancels. In (6) first use \(\varphi((1-\varepsilon)x)\), \(0<\varepsilon<1\). Integrate over cut interiors, pass to all seams using the preceding continuity, and pass to the ends by continuity and monotone convergence of the nonnegative spatial cost. Let \(\varepsilon\downarrow0\). The curvature increases to \(1/(1-x^2)\), so
\[
            \int_0^r\mathbb E\frac{|\nabla M_u|^2}{1-M_u^2}du
                                            =2t\delta .              \tag{7}
\]
On a saturated set with zero derivative the integrand is defined by zero. This also follows from the indicated regularization. If \(\delta=0\), strict convexity and equality in conditional Jensen imply \(M_0(X)=M_r(Y)\) almost surely. The positive opposite density relative to product Haar forces both functions to be constant. The constant probabilities already prove the Result in this case.

### 4. Controlling the phase gradient by the lost information

For \(u<r\) put \(k=WW'/a^2=-a'/a\). Equation (6) gives
\[
        \mathscr P R=-k R(1-M^2R^2)-\frac{|\nabla R|^2}{tR} .      \tag{8}
\]
Both terms are nonpositive. Since \(R(0)=1\) and \(R\ge0\), integration across the cuts up to any \(u<r\) and monotonicity of the accumulated cost give
\[
              \int_0^r\mathbb E|\nabla R|^2/R\,du\le t .             \tag{9}
\]
This does not divide by a limiting \(b_r\).

For the sharper weighted bound use \(F(u,x)=a(u)(1-W(u)^2 x^2)^{-1/2}\). Then \(R^0=F(u,M)\), and
\[
  \partial_u F=-k F(1-x^2 F^2),\qquad
  F_{xx}=\frac{aW^2(1+2W^2x^2)}{(1-W^2x^2)^{5/2}},\qquad
  a^2 F_{xx}(1-x^2)\le3 .
\]
The last inequality uses \(a^2,1-x^2\le1-W^2x^2\). The derivative in \(z\) of the reaction \(-kz(1-M^2z^2)\) is at most \(2k\) for \(0\le z\le1\). Because \(R-R^0\ge0\) by (5), the reaction difference in that order is at most \(2k(R-R^0)\). Thus \((a^2)'=-2ka^2\) cancels the upper bound upon subtraction of the equation for \(R^0\) from (8). We obtain
\[
   \mathscr P\big(a^2(R-R^0)\big)
        \le -\frac{a^2}{t R}|\nabla R|^2+
                           \frac{a^2 F_{xx}(u,M)}{2t}|\nabla M|^2 .
\]
The weighted difference starts at zero and is nonnegative. Apply (6), sum across the cuts up to \(u<r\) and use (7). The endpoint limit costs nothing since the left-hand boundary value can be dropped at every such \(u\). Consequently
\[
             \int_0^r a^2\mathbb E|\nabla R|^2/R\,du\le3t\delta .     \tag{10}
\]

Set \(D_u=M_u R_u\). By (7), (9), (10), \(R\le1,\ |M|\le1\) and the second-norm triangle inequality over space and time,
\[
 \begin{aligned}
   \int_0^r a^2 \mathbb E|\nabla D|^2du
       &\le(\sqrt2+\sqrt3)^2t\delta\le10t\delta,\\
   \int_0^r \mathbb E|\nabla D|^2du
       &\le(1+\sqrt{2\delta})^2t\le5t .
 \end{aligned}
\]
For the last inequality use \(\delta\le\log2<7/10\). Choose the deterministic schedule for a parameter \(z>0\) by
\[
               \theta'=(J(z)/r)\sqrt{\cos^2\theta+z}.
\]
Separation of variables gives the required two endpoints and finite derivative at both ends. Since \(\Omega=-\theta' D\),
\[
        \int_0^r\mathbb E|\nabla\Omega|^2du
                \le \frac{t J(z)^2}{r^2}(10\delta+5z).             \tag{11}
\]
In particular \(z=\delta\) is admissible when \(\delta>0\). One can use an upper bound on \(\delta\) instead. For a fixed such parameter the whole schedule and the regularization intervals are independent of the individual priors.

### 5. A linear loss bound for source probabilities in a fixed interior interval

Suppose \(|M_0|\le h<1\) almost surely, so \(|M_u|\le h\). Put
\[
       \alpha=\max(0,3h^2-1)<2,\qquad
       J_\alpha=\int_0^{\pi/2}(\cos\theta)^{-\alpha/2}d\theta<\infty.
\]
The reaction derivative in Section 4 is now at most \(\alpha k\). Replace the weight \(a^2\) there by \(a^\alpha\). Since \(1-W^2 M^2\ge1-h^2\), the same calculation with \(a^\alpha F_{xx}(1-M^2)\le3/(1-h^2)\) yields
\[
           \int_0^r a^\alpha\mathbb E|\nabla R|^2/R\,du
                                    \le3t\delta/(1-h^2).
\]
Here the bound on the second derivative follows by using \(a\le\sqrt{1-W^2M^2}\) and \(1-M^2\le1-W^2M^2\). Choose \(\theta'=(J_\alpha/r)(\cos\theta)^{\alpha/2}\) by integrating up to \(\pi/2\). The schedule reaches that value exactly at \(r\). It has bounded continuous derivative. The resulting variant of (11) is
\[
        \int_0^r\mathbb E|\nabla\Omega|^2du
          \le \frac{t\delta}{r^2}J_\alpha^2
                          \left(\sqrt2+\sqrt{3/(1-h^2)}\right)^2 .    \tag{12}
\]
This requires bounds on the probabilities conditional on the **input**. Positive label priors alone do not imply them.

### 6. Returning to the ordinary Wilson form

Here we show
\[
       \mathcal E(\sqrt{p_+})+\mathcal E(\sqrt{p_-})
                       \le\int_0^r\mathbb E|\nabla\Omega|^2du .       \tag{13}
\]
First truncate the integral defining \(\Theta\) to closed subintervals of the open cuts and multiply \(\Omega\) by smooth radial spatial cutoffs as in Section 3. The truncated observation functions have bounded first spatial derivatives on the retained domains. Use the same notation \(p_\pm,\Theta\) temporarily for this operation. Symmetry is preserved. The conditional expectations in (1) are needed only after removing the truncation.

In the derivative of the bridge-averaged probability we may adjust the signal tangent by an infinitesimal simultaneous site rotation of the two lists in their common frame, using the **same** rotation for an entire cut. Indeed the Gaussian bridge law is invariant under that constant rotation, the phase contribution at every retained time is invariant under simultaneous rotation, and all other bridge noises are independent. This works even though the cosine is applied after summing the phases from all cuts. Rotations that depend on the bridge time would not follow from that argument.

For a unit tangent of the physical field let \(U_i^-,U_i^+\) be the two spatial tangent lists in their frames, varying only spatial links. In the usual orientation let \(p_i,q_i\) be the site actions on the two lists by the infinitesimal temporal rotation \(\xi_i\), so that the extra unadjusted variation of the second list is \(q_i\). At the first cut exchange the list names and reverse \(v\) in this tangent calculation because there the old list is transported. Temporal inversion is an isometry. Subtract half the simultaneous action and obtain
\[
 L_i(v)=(1-v)(U_i^--p_i/2)+v(U_i^++q_i/2),\qquad
                  \sum_i\int_0^1 |L_i(v)|^2dv\le4 .                \tag{14}
\]
To see the constant, use \(U_\pm=(U_i^-\pm U_i^+)/\sqrt2\), \(P_\pm=(q_i\mp p_i)/\sqrt2\). The integral is
\[
 \tfrac12|U_++P_+/2|^2+\tfrac16|U_--P_-/2|^2
       \le 4\left(\frac{|U_i^-|^2+|U_i^+|^2}2+
                               \frac{|p_i|^2+|q_i|^2}{24}\right).
\]
The variation at a spatial link \(x_{ab}\) is \(\xi_a x_{ab}-x_{ab}\xi_b\). The six incident links at a site give \(|p_i|^2,|q_i|^2\le12|\xi_i|^2\). Each original spatial tangent occurs twice over the cuts including the two duplicated endpoints. Each temporal tangent occurs once. This proves (14).

Write \(p=p_+\) temporarily and \(B=\int_0^r \nabla\Omega\cdot L\,du\) for the adjusted directional derivative inside the average. Cauchy gives
\[
 \begin{aligned}
  |\partial p|^2
    &=\tfrac14|\mathbb E_{\rm br}[\sin\Theta\, B\mid U]|^2\\
    &\le p(1-p)\,\mathbb E_{\rm br}[B^2\mid U]\\
    &\le 4p(1-p)\,\mathbb E_{\rm br}\left[\int_0^r
                                     |\nabla\Omega|^2du\,\Big|\,U\right].
 \end{aligned}
\]
Here \(\mathbb E_{\rm br}\sin^2\Theta\le1-(\mathbb E_{\rm br}\cos\Theta)^2\) at fixed field. Take the tangent supremum. The sum of the two square-root energies has density \(|dp|^2/(4p(1-p))\) for \(0<p<1\). The same upper bound on the integrated energy at zeros follows by replacing the pair of square roots with \(\sqrt{p+\varepsilon},\sqrt{1-p+\varepsilon}\) and using lower semicontinuity, since the derivative vanishes wherever the preceding right side is zero.

Finally take increasing interior time intervals exhausting each cut and radial cutoff radii tending to infinity. These may be the same deterministic sequences for all priors. The phases converge almost surely by boundedness and time integrability of \(\theta'\), so the conditional probabilities and their square roots converge in second norm. The truncated observation gradients converge in integrated second norm by (11) or (12) and the cutoff derivative bound \(C/n\) times \(|\Omega|\le\theta'\). No spatial radius depending on a small probability is required. This passage is at a fixed box and schedule, without asserting a uniform convergence rate as \(\delta\) decreases. Lower semicontinuity of the closed energy proves (13) for the probabilities in (1), and (11) proves (2).

### 7. What the estimate would test

For instance let \(D_{\rm in}=I(A:X)\), \(D_{\rm out}=I(A:Y)\). The binary family in (1) is feasible for a comparison over full-ring probability densities in the form domain with the original priors and pointwise mean one. Its mean entropy is at least \(D_{\rm out}\) by data processing. Thus for each \(s>0\) the value of the entropy minus \(s\) times the mean square-root energy on this particular family is at least
\[
             D_{\rm out}-(15st/r^2)\delta J(\delta)^2 .
\]
For example, if a deterministic initial bit has opposite mismatch tending to zero then \(\delta=H(A\mid Y)\) is bounded by the binary entropy of that mismatch by predicting with the same bit at \(Y\). At every fixed \(s=\tau m^2/t\) the cost term tends to zero, even if the bit is initially deterministic given \(X\). The actual family depends on this bit. YM-R283 instead compares via a maximizer at fixed priors without prescribing its endpoint. If smooth positive tests are desired for a supremum, regularize the lifted probabilities by a small mixture with the constant prior followed by the original invariant heat at a time decreasing to zero. This preserves the prior and the pointwise sum. For a fixed positive floor the square-root energies converge by form convergence of the bounded probabilities and the smooth chain rule. Removing the floor does not increase the limiting upper energy bound by convexity of the square-root energy in the density. The exact endpoint belongs to the unregularized form-domain probabilities of (1).

## Not done / not checked

GAP: The logarithmic cost for unrestricted conditional input probabilities has not been removed. This proof addresses one binary source and gives no simultaneous prescription for many labels on a common transformed field. It supplies no physical Wilson pressure, heat dissipation or trace bound. No continuum construction or mass gap follows here.

## Resume here

Test whether the weighted estimate (10) can be strengthened near \(a=0\) without the fixed interior assumption of Section 5. A many-label extension must maintain both the pointwise probability simplex and the prescribed vector of terminal predictions. Mixing separate scalar lifts generally changes one of these constraints.
