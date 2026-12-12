# YM-R246 | Sharp product calibration for a mixed gradient norm

## Result

On \(n\) independent unit Haar three-spheres, put \(p>1\), \(q=2p/(p+1)\). For finite positive priors and smooth positive normalized likelihoods with exact pointwise mean one, the entropy cost with energy \(\sum_e\|(\sum_i\pi_i|d_e\sqrt{g_i}|^2)^{1/2}\|_q^2\) is at most \(C_p n\theta^{-p}\). For \(\theta\to\infty\) in any fixed polynomial range in \(n\), this is also a lower bound up to a positive constant depending on the range and \(p\). The same conclusion holds on independent copies of a fixed flat torus of positive dimension. In particular the cost tends to zero for \(p>2\) at \(\theta\) of order \(\sqrt n\) divided by any fixed power of \(\log n\). This includes \(p\) near \(8.7\).

Moving the label norm outside the field \(L^q\) norm gives a different answer. A smooth positive binary channel on each coordinate yields information proportional to \(n\) with exponentially small energy in that ordering. For interacting fields a separate scalar entropy inequality for \(q\)-th powers suffices in the correct ordering. Uniform diagonal inverse moments and Haar one-coordinate marginals alone allow an extensive counterexample.

## Labels

**conjectured**. Paper proof on product reference laws and a conditional comparison for the exterior energy in YM-R238 and YM-R245. The Sobolev and entropy inequalities used as inputs are specified below. The Yang–Mills interaction is not a product and no Wilson estimate of the required scalar entropy constant follows from the calibration.

## Evidence

### 1. The product upper bound

For any probability law \(\rho\) write \(\operatorname{Ent}_\rho h=\int h\log h-(\int h)\log\int h\), all integrals relative to \(\rho\). Set \(F_i=\sqrt{\pi_i g_i}\). Then \(\sum_i F_i^2=1\) pointwise, \(\int F_i^2=\pi_i\), and
\[
 D=\sum_i\operatorname{Ent}_\rho(F_i^2),\qquad
 G_e=\left(\sum_i|d_e F_i|^2\right)^{1/2},\qquad
 E_q=\sum_{e=1}^n\|G_e\|_{L^q(\rho)}^2.
\]
The cost \(\Gamma_q(\theta)\) is the supremum of \(D-\theta E_q\) over the ensembles just described. The constant ensemble shows it is nonnegative.

On one unit sphere or fixed flat torus with probability volume, the scalar bound
\[
                 \operatorname{Ent}(|f|^q)\le C_q\int|df|^q
\]
holds for \(1<q<2\). To see this, choose \(r>q\) in the ordinary compact Sobolev–Poincaré range, so that \(\|f-\int f\|_r\le C\|df\|_q\). One can take \(r<dq/(d-q)\) if the one-factor dimension \(d>q\), and a finite \(r>q\) otherwise. This is the usual local Sobolev embedding on a fixed compact connected manifold together with Poincaré. Take nonnegative \(f\) with \(\|f\|_q=1\). Then \(|1-\int f|\le\|f-\int f\|_q\), hence \(\|f-1\|_r\le C'\|df\|_q\). The function \(u^q\log u^q-u^q+1\) is bounded on \(u\ge0\) by \(C(|u-1|^q+|u-1|^r)\). It vanishes quadratically at one and grows more slowly than \(u^r\) at infinity. Integrating proves the scalar bound when \(\|df\|_q\le1\). Above one, Jensen under \(f^q d\rho\) gives \(\operatorname{Ent}(f^q)\le qr\log\|f\|_r/(r-q)\). The bound on \(\|f-1\|_r\) proves the claim there as well. Homogeneity removes the normalization.

Product entropy tensorization gives \(\operatorname{Ent}(h)\le\sum_e\int\operatorname{Ent}_{e}(h)\), with other coordinates fixed in each term. It follows by the entropy chain rule and convexity under averaging the other independent coordinates. Apply the one-factor inequality to \(F_i^{2/q}\) and sum over \(i,e\). The exact pointwise mean enters through Hölder,
\[
 \sum_i F_i^{2-q}|d_e F_i|^q
   \le \left(\sum_i F_i^2\right)^{(2-q)/2}
       \left(\sum_i|d_e F_i|^2\right)^{q/2}
   =G_e^q .
\]
Writing \(A_q=(2/q)^q C_q\) yields
\[
                  D\le A_q\sum_e\|G_e\|_q^q .
\]
For each link maximize \(A_q x^q-\theta x^2\) on \(x\ge0\). With \(c_p=(p/(p+1))^p/(p+1)\), this gives
\[
                0\le\Gamma_q(\theta)
                       \le c_p A_q^{p+1}\, n\theta^{-p}.             \tag{1}
\]
The number of labels is unrestricted and does not occur in the coefficient.

### 2. Sharpness with the label norm inside

Fix a smooth centered nonconstant \(f\) on one factor with \(|f|\le1\), and choose a constant \(0<\eta<1\). Set \(u_\pm=(1\pm\eta f)/2\). Each coordinate passed through this binary channel carries the fixed positive information \(d_0=\int\sum_\pm u_\pm\log(2u_\pm)\). For the product channel on \(N\) payload coordinates, put \(L_s=\prod_{j=1}^N\sqrt{u_{s_j}(x_j)}\) with \(s\in\{+,-\}^N\). Its grouped squared derivative on each coordinate equals \(\sum_\pm|d\sqrt{u_\pm}|^2\) on that coordinate, by \(\sum_\pm u_\pm=1\).

Reserve \(k\) other factors as a gate, with dimension \(D_g=kd\) fixed independently of \(n\), and set \(N=n-k\). In a fixed regular coordinate chart of the gate choose a smooth bump equal to one on a ball of radius \(r/2\), supported in the ball of radius \(r\) with derivative bounded by \(C/r\). For sufficiently small \(r\) write \(\delta=r^{D_g}\) and take \(H\) to be one half the bump plus the constant \(\delta\). The smooth volume Jacobian in the chart is bounded above and below. Therefore \(0<H\le3/4\), \(\int H^2\ge c\delta\), \(\|H\|_q^2\le C\delta^{2/q}\), and \(\|d_e H\|_q^2\le C r^{-2}\delta^{2/q}\) on each gate coordinate.

Use a dummy label with \(F_0=\sqrt{1-H^2}\) and active labels with \(F_s=H L_s\). Set \(\pi_i=\int F_i^2\) and \(g_i=F_i^2/\pi_i\). All priors and likelihoods are strictly positive, all likelihoods have integral one and the pointwise mean is exactly one. The active event has probability \(\int H^2\) and depends only on the gate. Information about the active bit is nonnegative and the active payload contributes \(N d_0\int H^2\). Thus \(D\ge cN\delta\). On a payload coordinate the grouped derivative is \(H\) times the product-channel derivative. On a gate coordinate its square is exactly \(|d_eH|^2/(1-H^2)\). With \(k\) fixed,
\[
     D-\theta E_q\ \ge\
          cN\delta-C\theta\delta^{1+1/p}(N+k r^{-2}).
\]
Choose a fixed sufficiently small \(u>0\) and \(\delta=(u/\theta)^p\). The gate error is negligible compared with \(N\delta\) whenever \(\theta^{2p/D_g}=o(n)\). The payload term then gives \(\Gamma_q(\theta)\ge c' n\theta^{-p}\) as \(\theta\to\infty\). For a specified polynomial range \(\theta\le n^\alpha\), choose \(kd>2p\alpha\). At the square-root scale one may take \(kd>p\), for instance three three-spheres when \(p=8.7\). This proves order sharpness of (1). The lower examples use smooth strictly positive functions even on the part of the gate outside the bump.

### 3. The other ordering and an interacting obstruction

For the product payload channel alone, \(N=n\), the erroneous energy would be \(\sum_{e,s}\|d_eL_s\|_q^2\). Product integration gives exactly
\[
     n C_0 b^{\,n-1},\qquad
     C_0=\sum_\pm\|d\sqrt{u_\pm}\|_q^2,\qquad
     b=\sum_\pm\|\sqrt{u_\pm}\|_q^2<1.
\]
The strict inequality follows since \(q<2\), both functions are nonconstant and \(\int(u_++u_-)=1\). The information is \(n d_0\). Thus the cost with this ordering grows at least linearly at polynomial \(\theta\). In the prescribed ordering the energy of these same labels is \(n\|(\sum_\pm|d\sqrt{u_\pm}|^2)^{1/2}\|_q^2\). The two binary derivatives can have the same support. The pointwise sum over labels eliminates the other-coordinate factors and retains a fixed one-coordinate derivative.

Even genuine grouped energy does not suffice from inverse moments alone. On a pair \(A,B\) of \(SU(2)\) variables use the positive smooth density proportional to
\[
             b_0(A^{-1}B)+b_0(-A^{-1}B)+\varepsilon
\]
relative to product Haar, where \(b_0\) is a fixed nonzero nonnegative bump supported near the identity. Each individual link has exactly Haar marginal by translation invariance. Choose a fixed odd smooth \(f(y)\) with \(|f|\le1\), equal to \(+1\) and \(-1\) on the two bump supports respectively. For the binary channel \(u_\pm=(1\pm\eta f(A^{-1}B))/2\), each output still has mean \(1/2\), and its mutual information stays bounded below by a positive constant as \(\varepsilon\downarrow0\). Each partial derivative of the grouped amplitude vanishes on the bump supports and is uniformly bounded elsewhere, so its squared \(L^q\) norm is at most \(C\varepsilon^{2/q}\). The group operations in \(A^{-1}B\) act by isometries in these estimates. Take independent copies for \(n/2\) pairs and the product of their channels, with an unused link when \(n\) is odd. With all coefficients equal to one, the information is at least \(cn\) and the genuine energy is at most \(Cn\varepsilon^{2/q}\) for large \(n\). Choosing \(\varepsilon\) with \(\theta\varepsilon^{2/q}\to0\) leaves extensive cost. The interaction in this example depends on \(n\), while its one-link marginals and all inverse coefficients stay fixed.

### 4. A sufficient independent input for an exterior field

Suppose the actual law obeys the following scalar entropy estimate with fixed nonnegative coefficients
\[
 \operatorname{Ent}_\rho(|v|^q)\le
     D_0\|v\|_q^q+\sum_e M_e\int|d_e v|^q\,d\rho                    \tag{2}
\]
on the functions \(F_i^{2/q}\) in the ensemble to be tested. It suffices to assume it on all smooth invariant functions when the likelihoods are invariant. One possible independent way of obtaining (2) is an upper tensorization bound for entropy by the sum of the conditional one-link entropies with coefficient \(\kappa\), together with conditional scalar \(q\)-entropy bounds uniformly over the exteriors. Then \(M_e\) can be \(\kappa\) times the corresponding one-link coefficient. The existence of such a tensorization estimate for the running field is a separate hypothesis.

Let \(B_e>0\) be diagonal lower energy coefficients and \(K_e=(\int B_e^{-p}\,d\rho)^{1/p}<\infty\). Hölder gives \(\int B_e G_e^2\,d\rho\ge\|G_e\|_q^2/K_e\). Apply (2), sum over labels, and use the pointwise Hölder inequality of Section 1. Its defect is paid only once because \(\sum_i\|F_i^{2/q}\|_q^q=1\). Optimizing each coordinate now gives the usable estimate
\[
  D-\theta\sum_e\int B_eG_e^2\,d\rho
     \le D_0+
       c_p\theta^{-p}\sum_e
          \big((2/q)^q M_e\big)^{p+1}K_e^p .                       \tag{3}
\]
The same right side suffices when the actual form dominates these diagonal coefficients. The independence assumption applies to the proof of (1) on products. Formula (3) instead uses the scalar entropy input (2) on the actual law and allows dependence among all links and all weights.

There is a separate option restricted to the actual full-field optimizing ensembles of YM-R238 (9). Their \(h_i\) satisfy \(|d_e\log h_i|\le72t/\alpha\) and have log oscillation at most \(\delta_b=504\pi t/\alpha\) on any whole block. At fixed exterior \(z\), the tilt by \(h_i\) changes the marginal of any single block relative to its normalized conditional law by a density between \(e^{-\delta_b}\) and \(e^{\delta_b}\). Indeed let \(h_{i,b}\) be its average over the other independent blocks at fixed exterior. The ratio of its values at any two values of block \(b\) lies between \(e^{-\delta_b}\) and \(e^{\delta_b}\). Integrating this inequality in the denominator variable gives the same bounds on \(h_{i,b}/g_i\), the normalized marginal density. No further normalization is needed. For \(g_i(z)=\mathbb E[h_i\mid z]\), differentiating this normalized conditional integral gives the tilted mean of \(d_e\log h_i\) plus a sum of differences of means of unnormalized block scores. In a unit direction on one link \(e\) the unnormalized score is a sum of \(n_{be}\) plaquette derivatives of absolute size at most \(t\) by quaternion multiplication. Thus its absolute value is bounded by \(tn_{be}\), and \(\sum_b n_{be}=6\). Consequently
\[
       |d_e\log g_i|\le72t/\alpha+6t(e^{\delta_b}-1),\qquad
       G_e\le \tfrac12\big(72t/\alpha+6t(e^{\delta_b}-1)\big).
\]
The second inequality again uses the pointwise mean. For \(\alpha\ge2800t\) the right side is \(O((t+t^2)/\alpha)\). Passing to the forest section in YM-R245 preserves this bound on the partial derivative in each retained chord, since that section holds tree links fixed. The Haar factorization of YM-R245 is needed to preserve the normalizations of the invariant likelihoods. If an independent ordinary entropy input on this family gives \(D\le D_0+\sum_e L_e\int G_e^2\), and \(G_e\le S_e\), then \(\int G_e^2\le S_e^{2-q}\|G_e\|_q^q\). The optimization in (3) applies with \((2/q)^qM_e\) replaced by \(L_eS_e^{2-q}\). Here \((2-q)(p+1)=2\), so the sum in the new right side is \(\sum_e L_e^{p+1}S_e^2K_e^p\) for nonnegative \(L_e,S_e\). This supplies a direct test at the full-field optimizer, even if the unconditional supremum over all exterior likelihoods is larger. It requires an effective bound on the indicated coefficients.

At \(n\) of order \(M^4\) and \(\theta\) at least a fixed multiple of \(M^2/(\log M)^3\), bounded \(K_e,M_e\) give an error of order \(M^{4-2p}(\log M)^{3p}\) in addition to \(D_0\). A slower growth of the coefficients may also be allowed by their explicit sum in (3). The seven-link marginal in YM-R238 and its forest quotient in YM-R245 have no established uniform bound (2) here. Estimates before integrating the seven-link blocks refer to different weights.

## Not done / not checked

GAP: The product exponent and the interacting counterexample above are analytic calibrations. YM-R241 gives a separate paper argument for the inverse moments on the stated blocks. A scalar \(q\)-entropy estimate or a suitable defective version on its gauge-invariant ensemble, and the remaining absolute strip estimate require separate control. No continuum statement follows from the product calculation.

## Resume here

Seek (2) on the retained field or directly on the optimizing likelihoods, tracking both \(D_0\) and \(\sum_e M_e^{p+1}K_e^p\). Equation (3) specifies the permitted growth without requiring independent coordinates.
