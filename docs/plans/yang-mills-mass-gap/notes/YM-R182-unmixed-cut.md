# YM-R182 | An unconditioned variance test for moving Gaussian cuts

## Result

On the physical Wilson strip we can use a single cut marginal for every value of the source slice. The price for doing this is a condition on unusually high likelihood ratios. A fixed upper quantile suffices. We also give estimates with a moment of the logarithm of the likelihood ratio. All the tests use bounded total change of an information quantity, except for one variant that starts from the ordinary information at a chosen earlier cut.

For example let \(R\ge1\) be the **same** cutoff on the strip. On a set of cuts of measure at least \(m/4\), suppose the likelihood ratio exceeds \(R\) with probability at most \(3/424\) under the joint law, and the variance test for its clipped square root has coefficient at most \(m/[150(1+\log R)]\). Then \(K_m<\log(53/50)\). This is a sufficient condition on one strip at the specified coupling. We do not prove either input uniformly in the cutoff.

## Labels

**conjectured**. Paper argument from a parallel Codex investigation, based on the lift of YM-R173 and the Gaussian interpolation in YM-R180. We give the needed interpolation calculations here. No measurements or formal replay.

## Evidence

### 1. A single marginal and its likelihood ratios

Fix \(m=2l\ge8\), spatial periods \(2m\), and dimensionless Wilson coupling \(t>0\) for fundamental \(SU(2)\). Write \(Z_j=\operatorname{Tr} T^j\), \(S_j=Z_j/\|T\|^j\) and \(K(j;m)=2\log Z_j-\log Z_{2j}\) for the projected transfer \(T\) on this fixed spatial box. Let \(K_m=K(m;m)\). In the separate lift for each \(1\le n\le l-2\), take the central source slice \(U\), opposite slice \(O\), two old slices \(X\) at times \(\pm n\) and two new slices \(Y\) at \(\pm(n+1)\). The density uses one unprojected temporal step on each chosen crossing as in YM-R173 (1). Absorbing the separate weights into left and right factors, it is proportional to
\[
             L(u,x)\,e^{t x\cdot y}\,R_0(y,o).
\]
Here \(x,y\) are concatenations of \(N=6(2m)^3\) unit quaternions, with \(|x|^2=|y|^2=N\). Write
\[
         Z=A X+B Y+G,\qquad A=\sqrt t\,e^s,\quad B=\sqrt t\,e^{-s},
             \quad -\infty<s<\infty ,
\]
where \(G\) is an independent standard Gaussian vector in \(\mathbb R^{4N}\). The unsubscripted \(Z\) is an observation. Expanding the conditional Gaussian density cancels the interaction since \(AB=t\). At fixed \(z\) the two sides are independent, with extra factors \(e^{Az\cdot x}\) and \(e^{Bz\cdot y}\). In particular there is a chain \(U\to X\to Z\to Y\to O\).

Let \(\rho\) be the law of \(U\), \(\mu=\mu_{n,s}\) the ordinary law of \(Z\), \(P\) the joint law of \(U,Z\), and
\[
           h_u(z)=\frac{dP}{d(\rho\otimes\mu)}(u,z),\qquad
           \mathbb E_0=\mathbb E_{\rho\otimes\mu}.
\]
The variance coefficient for a scalar function \(f\) of a positive argument means any finite \(C=C(n,s)>0\) for which
\[
 V_f:=\int\operatorname{Var}_\mu f(h_u)\,d\rho(u)
       \ \le\ C\,\mathcal E_f,\qquad
 \mathcal E_f:=\mathbb E_0|\nabla_z f(h_u)|^2.                         \tag{1}
\]
In each occurrence the indicated test function is enough. An ordinary Poincaré bound on invariant functions of the **unconditioned** measure \(\mu\) with the same coefficient implies (1). The two arms allow independent site gauges, acting on the old and new fields of each arm **simultaneously** and on the corresponding Gaussian link vectors by the same orthogonal left and right multiplications. This leaves the projected outer powers, the two unprojected crossings and the Gaussian construction unchanged in law with \(u\) fixed. Consequently \(h_u\) is invariant. No separate old-only or new-only gauge symmetry of a crossing is used.

The Gaussian part has a simple comparison to the two-field marginal in the lift. Suppose that marginal satisfies a Poincaré bound with coefficient \(C_{\rm pair}\) for smooth, simultaneously gauge-invariant functions of \(X,Y\) and the product of unit-sphere metrics. Then one can take \(C=1+(A^2+B^2)C_{\rm pair}\) in (1). Indeed split the variance of \(w(AX+BY+G)\) by conditioning on \(X,Y\), for a smooth invariant \(w\). Gaussian Poincaré bounds the first term by \(\int|\nabla w|^2\,d\mu\). The conditional mean is invariant by orthogonality. Its squared product gradient is at most \((A^2+B^2)\mathbb E[|\nabla w|^2\mid X,Y]\) by tangent projection and Jensen. Apply the assumed inequality to this mean. Smooth approximation gives the same conclusion for the clipped tests. This comparison requires the Poincaré constant of the lifted pair, which can differ from a constant for two consecutive physical slices.

For a convex function \(\Phi\) normalized by \(\Phi(1)=\Phi'(1)=0\), define \(F_\Phi=\mathbb E_0\Phi(h_u)\). In the smooth cases below,
\[
         \frac{dF_\Phi}{ds}
           =\mathbb E_0\Phi''(h_u)|\nabla_z h_u|^2
           =\mathcal E_f,\qquad f'=\sqrt{\Phi''}.                       \tag{2}
\]
Indeed the unconditional and \(u\)-conditional Gaussian densities obey continuity equations with velocities
\(v(z)=\mathbb E[AX-BY\mid z]\) and \(v_u(z)=\mathbb E[AX-BY\mid z,u]\).
The formula follows by differentiating the observation with the same \(X,Y,G\) in \(s\). Their difference is \(\nabla\log h_u\), since the two conditional means of \(Y\) agree and differentiation in \(z\) gives the score \(A\mathbb E[X\mid z]+B\mathbb E[Y\mid z]-z\) and its conditional version. Differentiating the perspective of \(\Phi\) and integrating by parts gives
\(\mathbb E_0 h_u\Phi''(h_u)\nabla h_u\cdot(v_u-v)\), proving (2). The likelihood ratio for \(U,X\) relative to its marginals is bounded above and away from zero at this fixed box by compactness and strict positivity. By conditional averaging the same bounds hold for \(h_u\), uniformly in \(s\). On bounded \(s\)-intervals the Gaussian tails and bounded velocities and scores of the ratios justify these operations. The clipped case below follows by smoothing the convex function near the junction, with bounded second derivatives on the fixed likelihood interval. At points on a level set of positive measure the gradient vanishes almost everywhere there.

The limits of \(F_\Phi\) as \(s\to+\infty,-\infty\) are the same divergences for \((U,X)\) and \((U,Y)\), respectively. For the first use processing from \(X\) and lower semicontinuity under \(Z/A\to X\). For the second use the chain through \(Y\) and
\[
 I(U;Z\mid Y)\le I(X;Z\mid Y)\le A^2N/2
\]
by testing the conditional Gaussian against the reference with mean \(BY\) and covariance the identity. In the augmented joint law the posteriors of \(U\) given \(Z,Y\) and given \(Z\) coincide. Pinsker and the last bound therefore show convergence to zero of the expected total variation between the posteriors given \(Z\) and given \(Y\). The divergence is the expectation of the integral of \(\Phi\) of the posterior density relative to \(\rho\). Its change tends to zero by the uniform likelihood bounds and Lipschitz continuity there. This also proves the endpoint assertion for the stated piecewise smooth functions.

Traverse each cut from \(+\infty\) to \(-\infty\) and then increase \(n\). The endpoint laws are the physical ones, so (2) telescopes across these separate lifts. We use counting measure in \(n\) times Lebesgue measure in \(s\). In particular the integral of the nonnegative right side of (2) is the total decrease of \(F_\Phi\).

### 2. The lower bound retained on every cut

Set
\[
   B_u=\int\sqrt{h_u}\,d\mu,\qquad D=1-\int B_u\,d\rho
           =\tfrac12\mathbb E_0(\sqrt{h_u}-1)^2 .
\]
This is one minus the affinity. By the chain to \(O\) it is bounded below by one minus the affinity for \(U,O\). For clarity, the opposite-slice density is \(T^l(u,o)^2/Z_m\) with common marginal density \(h_0\) relative to slice Haar. Its affinity is
\[
      \langle\sqrt{h_0},T^l\sqrt{h_0}\rangle/\sqrt{Z_m}
                  \le \|T\|^l/\sqrt{Z_m}\le e^{-K_m/4},
\]
where the last step uses \(\|T\|^{2m}\le Z_{2m}\). Thus a failure of the strict conclusion forces
\[
      K_m\ge\log(53/50)
       \quad\Longrightarrow\quad D\ge1-(50/53)^{1/4}
          \ge \delta,\qquad \delta=3/212.                              \tag{3}
\]
The last inequality follows by concavity of the fourth root at one. In particular \(D\) stays uniformly positive even if a chosen scalar event on the original fields has tiny probability.

### 3. A quantile criterion without a high moment

For fixed \(R\ge1\) use \(\Phi_R(x)=x\log x-x+1\) up to \(R\) and the tangent continuation for \(x>R\). This nonnegative function satisfies \(\Phi_R(x)\le1+x\log R\) everywhere. With \(f_R(x)=\sqrt{\min(x,R)}\), (2) gives \(F'_{\Phi_R}=4\mathcal E_{f_R}\). Moreover
\[
 V_{f_R}\ \ge\
   1-P(h_u>R)-\int B_u^2\,d\rho(u)
       \ \ge\ D-P(h_u>R).                                              \tag{4}
\]
Indeed \(\mathbb E_0\min(h_u,R)\ge1-P(h_u>R)\), each mean of \(f_R\) is at most \(B_u\), and \(0\le B_u\le1\). The probability here is for the **joint** sample.

On a failure, restrict to any subset where \(P(h_u>R)\le\delta/2\) and (1) holds for \(f_R\). There \(F'_{\Phi_R}\ge 2\delta/C\). The total available change is at most \(1+\log R\). Hence failure requires
\[
                 \int_{\rm subset}\frac1C\le\frac{1+\log R}{2\delta}.
\]
If \(C(1+\log R)\le m/150\) on a subset of measure at least \(m/4\), the resulting lower bound is \(150(1+\log R)/4\), larger than the right side. This proves the stated test. The same \(R\) is used in the entire telescoping argument. The test can use only the portion \(|s|\le1\) if the measure requirement is met.

There is a second way to pay for the ordinary information without clipping. With \(f(x)=\sqrt x\) the variance is at least \(D\), and the derivative of \(I(U;Z)\) is \(4\mathcal E_f\). On any consecutive set of cuts starting at \(n_0\), the available decrease is at most \(2K(n_0;m)\) by Section 6 below. Thus (3) implies \(\int 1/C\le K(n_0;m)/(2\delta)\) on any tested subset of these cuts. In particular \(C K(n_0;m)\le m/150\) on measure at least \(m/4\) suffices. This version requires a bound on the earlier strip cost or a correspondingly smaller coefficient.

### 4. A defective version with a converse after changing the length

Set \(R=4\). On a subset of measure at least \(m/4\), require
\[
    P(h_u>4)\le\delta/2,\qquad
    V_{f_4}\le\delta/4+C\mathcal E_{f_4},\qquad
    C(1+\log4)\le m/300 .
\]
Under (3), (4) implies \(V_{f_4}\ge\delta/2\), hence
\(F'_{\Phi_4}=4\mathcal E_{f_4}\ge\delta/C\). This would consume at least \(75\delta(1+\log4)>1+\log4\), a contradiction. Thus this test also gives \(K_m<\log(53/50)\).

Conversely suppose \(K_{m_0}\le\log(53/50)\) for some \(m_0\ge512\) at the same coupling. Use \(m=4800m_0\) and the late indices \(m/4\le n\le l-2\). By processing from \(X\), the spatial comparison of YM-R165 and the rate in YM-R170, as combined in YM-R173 Section 5,
\[
 I(U;Z)\le I(U;X)\le\frac{2\cdot7^3}{1699/100}\,(1/400)^2<\delta/8 .
\]
By Jensen under \(P\), \(I(U;Z)\ge -2\log(1-D)\ge2D\). Since clipping at two reduces the distance of \(\sqrt h\) from one,
\[
 V_{f_4}\le\mathbb E_0(f_4(h_u)-1)^2\le2D,\qquad
 P(h_u>4)\le8D .
\]
The probability bound uses \((\sqrt h-1)^2\ge h/4\) for \(h>4\). Thus both requirements on the variance and tail hold even without using the nonnegative energy term. Choose \(C=m/[300(1+\log4)]\). The indices above with \(|s|\le1\) have measure at least \(m/4\). This gives a converse after a fixed length change, with no claim that an ordinary Poincaré inequality for all invariant functions follows from a seed.

### 5. A moment of the logarithm

Fix \(1<p\le2\). Put
\[
  y(x)=\log_+\sqrt{x},\quad
  \Phi''(x)=\frac{1}{4x(1+y(x))^p},\quad
  f(x)=\int_0^{\sqrt x}(1+\log_+r)^{-p/2}\,dr,\quad
  M_p=\mathbb E_P(1+y(h_u))^p .
\]
Here \(\log_+r=\max(0,\log r)\). This \(\Phi\) has the normalization of Section 1 and \(F'_\Phi=\mathcal E_f\). In particular it has bounded total change. More precisely, writing \(d(x)=(\sqrt x-1)^2/2\), we have \(\Phi(x)\le d(x)/(p-1)\). For \(x\le1\), \(\Phi'(x)=\tfrac14\log x\ge d'(x)\), and integrate backwards. For \(x\ge1\) use
\[
   \Phi'(x)=\frac{1-(1+y(x))^{1-p}}{2(p-1)}
        \le\frac{1-e^{-y(x)}}{2(p-1)}=\frac{d'(x)}{p-1}.
\]
Thus \(F_\Phi\le D/(p-1)\).

The variance carries the lower bound
\[
                             D^2\le V_f M_p .                            \tag{5}
\]
In fact fix \(u\) and draw \(a=\sqrt{h_u(z)}, b=\sqrt{h_u(z')}\) from two independent observations with law \(\mu\). Then
\[
 |a-b|\le |f(a^2)-f(b^2)|\,(1+\log_+\max(a,b))^{p/2}.
\]
By Cauchy applied to \(\tfrac12\mathbb E(a-b)^2=1-B_u^2\), the square of this variance is at most
\[
 \operatorname{Var}_\mu(f(h_u))
        \cdot\tfrac12\mathbb E[(a-b)^2(1+\log_+\max(a,b))^p]
 \le \operatorname{Var}_\mu(f(h_u))\cdot
             \int h_u(1+y(h_u))^p\,d\mu .
\]
For the last inequality use \(|a-b|\le\max(a,b)\) and bound the weighted maximum by a sum. Now \(1-B_u\le1-B_u^2\). Integrating and applying Cauchy in \(u\) proves (5).

On a failure, (1), (3) and (5) give
\[
       F'_\Phi\ge\frac{\max(\delta,(p-1)F_\Phi)^2}{C M_p}.
\]
The total change of the primitive with derivative \(1/\max(\delta,(p-1)v)^2\) is at most its integral from zero to infinity. Thus on any tested subset
\[
                    \int_{\rm subset}\frac{1}{C M_p}
                         \le\frac{2}{(p-1)\delta}.                     \tag{6}
\]
It suffices that \(C M_p\le(p-1)m/600\) on measure at least \(m/4\), since \(150>2/\delta\). This avoids a hard cutoff and allows \(p\) arbitrarily close to one at the stated cost in the coefficient.

A variant involving a higher moment has a larger numerical allowance. With \(f(x)=x^{1/4}\), (2) for the divergence \(D\) reads
\[
              D'=4\mathcal E_f,\qquad
              D^2\le(32/27)^2 V_f\,M,\qquad
              M=\mathbb E_P\sqrt{h_u}.
\]
To verify the inequality, take two independent copies \(a,b\) of \(h_u^{1/4}\) at fixed \(u\). In \(\tfrac12\mathbb E(a^2-b^2)^2=1-B_u^2\), apply Cauchy as in (5) and use
\[
           (a-b)^2(a+b)^4\le (32/27)^2(a^6+b^6).
\]
After dividing by the larger sixth power, the bound follows by maximizing \((1-x)(1+x)^2\) on \([0,1]\). Averaging gives the displayed inequality. Since \(D'/D^2\ge729/(256 C M)\) under (1), failure implies
\[
               \int_{\rm subset}\frac{1}{C M}
                       \le\frac{256}{729\delta}<25 .
\]
Hence \(C M\le m/100\) on measure at least \(m/4\) suffices.

### 6. Majorant and the two reference densities

Here the physical transfer gives bounds on all three prices above. Write \(d_j(v)=T^j(v,v)\) and \(\lambda=\|T\|\). The physical joint density of \(U,X\) is
\[
 \frac{ T^n(u,x_+)T^n(u,x_-)\,T^{m-2n}(x_+,x_-) }{Z_m}.
\]
The first two factors in the numerator are bounded together by \(d_n(u)\sqrt{d_n(x_+)d_n(x_-)}\) by kernel positivity as an operator. Define reference probabilities with densities against the appropriate Haar products
\[
 q_U(u)=\frac{d_n(u)}{Z_n},\qquad
 q_X(x)=\frac{\sqrt{d_n(x_+)d_n(x_-)}\,T^{m-2n}(x_+,x_-)}{J},\qquad
 J=\langle\sqrt{d_n},T^{m-2n}\sqrt{d_n}\rangle\le\lambda^{m-2n}Z_n .
\]
Thus the joint law is bounded by \(C_0 q_U q_X\) with
\[
              C_0=Z_n J/Z_m\le S_n^2/S_m\le e^{2 K(n;m)} .
\]
The last inequality uses \(1\le S_{2n}\le S_n\), so \(\log S_n\le K(n;m)\).

Pass \(q_X\) through the actual conditional channel \(X\to Z\) to get a reference \(q_Z\). This channel is independent of \(U\) at fixed \(X\). As densities relative to the true marginals, write \(a=dq_U/d\rho\), \(b=dq_Z/d\mu\). We have
\[
  h_u(z)\le C_0 a(u)b(z),\qquad
  M\le\sqrt{C_0}\,\mathbb E_P\sqrt{a(U)b(Z)}\le\sqrt{C_0}.
\]
Indeed each of \(a,b\) has mean one under the corresponding true marginal. It is important that both reference densities remain present until this last Cauchy step. A pointwise inequality \(h_u\le C_0\) does not follow.

In particular the KL divergence for \(U,X\) is at most \(\log C_0\), since the divergence to the majorizing product dominates the divergence to the product of the actual marginals. Further,
\[
 P(h_u>R)\le e^{K(n;m)}/\sqrt R,\qquad
 M_p\le\left[1+\log(1+e^{K(n;m)})\right]^p .
\]
For the second bound use concavity of \(v\mapsto(1+\log v)^p\) on \(v\ge1\) when \(1<p\le2\), and apply Jensen to \(v=\max(1,\sqrt{h_u})\) under \(P\). These bounds make the costs of a reduction through an earlier trace explicit. The tests themselves may be applied with direct likelihood estimates.

### 7. Why the change of marginal needs care

For comparison, consider a binary experiment at fixed \(u\). Use equal probabilities to choose \(\mu\) or \(h_u\mu\), giving the mixture \(\nu_u=(1+h_u)\mu/2\). For the label taking values \(+1\) on the second choice and \(-1\) on the first, the posterior mean is \(g_u=(h_u-1)/(h_u+1)\). The average variance of the posterior mean is
\[
 H=\int\operatorname{Var}_{\nu_u}g_u\,d\rho
   =\tfrac12\mathbb E_0\frac{(h_u-1)^2}{1+h_u},\qquad
 H'=2\int\!\int|\nabla g_u|^2\,d\nu_u\,d\rho .
\]
The coefficient follows from (2) since the second derivative of \((x-1)^2/[2(1+x)]\) is \(4/(1+x)^3\). The mixed energy is exactly
\[
          \int\!\int|\nabla g_u|^2\,d\nu_u\,d\rho
                     =8\mathbb E_0|\nabla(1+h_u)^{-1/2}|^2.
\]
But there is no general constant bounding \(H\) by the ordinary variance of this last scalar averaged over \(u\).

For an example, choose \(U\) uniformly among \(q\) labels. With probability \(d_0\in(0,1)\) copy the label to \(Z\), and otherwise draw \(Z\) uniformly and independently. Both marginals are uniform and the likelihood is \(1-d_0+d_0 q\,\mathbf 1_{\{z=u\}}\). This gives \(H\to d_0/(2-d_0)>0\), whereas the conditional-in-\(u\) variance under \(\mu\) of \((1+h_u)^{-1/2}\) is at most \(1/q\), since the exceptional value is seen with probability \(1/q\). This tests the scalar variance comparison only. No gradient or Wilson law is being attributed to the finite example. It illustrates why a rare-event estimate or a changed test matters.

## Not done / not checked

GAP: no independent estimate has been obtained for (1) and the likelihood price together on the physical strips \(m=LM\), \(t\sim a\log M\). An earlier fixed-box trace can be very large, and the resulting majorant need not be useful. The coefficient in (1) is specific to an unconditioned marginal, and its uniform behavior in gauge-invariant directions is unknown. These results do not establish a seed or a mass gap.

## Resume here

Test the quantile criterion jointly with the unconditioned variance inequality. A useful input would control only the probability mass above one fixed log likelihood and the variance of the clipped square root on a positive fraction of cuts. Separating the two conditions onto disjoint sets of cuts would not suffice.
