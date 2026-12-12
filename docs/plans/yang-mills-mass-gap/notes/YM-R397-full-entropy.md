# YM-R397 | Full-field entropy on a periodic box with separated frequencies

## Result

Use the ordinary four-dimensional fundamental \(SU(2)\) Wilson probability \(\mu\) on integer periods \(N_i\), unit quaternions, product probability Haar, price \(1-\operatorname{Re}U_p\) per face and coupling \(t\). Let \(L=\log t,\ W=\prod_i N_i\), and take
\[
       \sqrt t\le b\le t^{5/8}/L^6,\qquad b\le N_i\le2b,
                 \qquad 1\le s\le b                                \tag{1}
\]
with \(b\) an integer and \(t\) sufficiently large. Here \(s\) can be real. For a finite label \(A\) use positive priors \(\pi_i\) and smooth positive site-gauge-invariant likelihoods \(f_i\) of unit integral, \(\sum_i\pi_i f_i=1\) pointwise. Use the unit round metrics on all original links and put
\[
                       \bar E=\sum_i\pi_i\int |d\sqrt{f_i}|^2 d\mu .
\]

For the full field \(U\) and information in nats, under the inputs below we propose
\[
       \boxed{\displaystyle
        I(A:U)\le C\left(\log t+(b/s)^4\right)+C_E\frac{s^2}{t}\bar E .}
                                                                         \tag{2}
\]
Thus the single-slice \(\Gamma_m(\theta)\) of YM-R388 on any eligible geometry obeys
\[
                \Gamma_m(\theta)\le C(\log t+(b/s)^4)
                                     \qquad(\theta\ge C_E s^2/t).   \tag{3}
\]
The use of the whole field in (2) costs a fourth power. In particular at \(s=b\) the cost is \(O(\log t)\), including at growing durations of order \(t^{1/4}/L^{12}\) at the largest widths. The various shorter durations in (3) allow a variable-step transfer recurrence.

## Labels

**conjectured**. Paper argument for independent review. We assume the deterministic Jacobian and integrated Hessian bounds and the local conditional tail analysis of YM-R373, the injectivity of YM-R375 and the actual probability placement of YM-R380 with its inputs, including YM-R374 on the smaller cubes used there. We use the observation comparison in YM-R343. No transverse pressure expansion on the larger box of (1) is assumed. No measurement or formal replay.

## Evidence

### 1. The local domain, the original law and a finite sign choice

Write \(r=t^{-1/8}\) and \(D\) for the ordinary positive scalar Laplacian on each component. Work on the linear imaginary quaternion link slice \(\mathscr V\) with ordinary divergence zero and orientation means zero. Use counting norms. Let \(\mathscr L,\mathscr H\) be the two orthogonal frequency spaces in this slice, with \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|<r\) and \(\ge r\), respectively. In this note \(v=x+y,\ x\in\mathscr L,\ y\in\mathscr H\) are in **unscaled** link units. Set
\[
 \begin{aligned}
 \mathcal A&=\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
                          b\,{\rm dist}(a,\mathcal C)<\kappa\},\\
 \mathcal X&=\{x\in\mathscr L:\ b\|x\|_\infty<\epsilon_*\},\qquad
 \mathcal Y=\{y\in\mathscr H:\ \|y\|_\infty<d_* r^2\},
 \end{aligned}                                                       \tag{4}
\]
where \(\mathcal C\) is the collinear cone of four imaginary quaternion tuples. Choose fixed small constants as in YM-R373 and YM-R375. For each of the sixteen fixed wrapping signs use the chart
\[
                   U'_{z,i}=g_z e^{v_{z,i}}e^{a_i}g_{z+i}^{-1},
                                                           \qquad g_0=1
\]
of the signed field \(U'\). Sign changes preserve \(\mu\) and the metric. On (4) this is one-to-one by YM-R375. Its differential is nonsingular by the complement matrix bound YM-R373 Section 1 and the pinning shear. With gauge integrated out, the density on each image in these coordinates is proportional to
\[
              e^{-V_a(v)},\qquad
               V_a(v)=t S_a(v)-\log J(a,v),                         \tag{5}
\]
with \(S_a\) the full action and \(J\) the absolute chart Jacobian, using the constant-column metric \(\sqrt W|da|\). In (5) **all** angle-only factors are retained. For the fixed-angle applications of YM-R373 they are immaterial.

We record two differential estimates needed below. For an infinitesimal change of links of counting norm one, the chart velocities, up to simultaneous infinitesimal conjugation of the tuple and the slice, satisfy
\[
                   |\dot a|\le C/\sqrt W,\qquad
                          \|\dot v\|_2\le C(1+b).                    \tag{6}
\]
Also
\[
                        \|\partial_a V_a(v)\|\le C W(t+b).          \tag{7}
\]
Indeed in the mean-zero gauge use the complement \(E={\rm ran}\,d\oplus\{\text{constant arrays}\}\) and matrix \(M_a(v)\) of YM-R373 (4), with \(d\xi\) ordinary first differences. After row factorization by the trivialized exponential differential, the right hand side has norm at most \(C\). Apply \(\|M_a(v)^{-1}\|\le C\) to its projection on \(E\). This controls \(\|d\xi\|_2+\sqrt W|\dot a|\), since the two summands are orthogonal. The remaining transverse column is obtained by projection after subtracting the gauge and angle columns. The bound \(\|\xi\|_2\le C b\|d\xi\|_2\) gives (6). Changing the mean-zero gauge to the pinned one introduces the simultaneous conjugation velocity because a constant gauge acts in that way on both \(a,v\). This does not affect the invariant cutoff functions used below. For (7) each link derivative from a unit tuple direction is bounded, and the action has bounded incidence. In the determinant \(\partial_a M_a(v)\) has norm at most \(C(1+b)\), by the same inverse vertex multiplier bound and the bounded derivatives of the constant-link factors. The trace formula on \(E\), with dimension \(O(W)\), proves (7). All other factors of the determinant in that formula are independent of \(a\).

Fix a large exponent \(P\), for instance \(P=60\). We use two probability estimates on different laws.

* By YM-R380 the **original** Wilson field has probability at least \(1-t^{-P}\) of belonging to at least one of the sixteen chart interiors with
\[
       \max_i N_i |a_i|\le0.54\pi,\qquad
       b\,{\rm dist}(a,\mathcal C)\le\kappa/2,\qquad
       b\|x\|_\infty\le\epsilon_*/2,\qquad
                              \|y\|_\infty\le d_* r^2/2 .           \tag{8}
\]
For the angle margin use the \(0.53\pi\) initial cap after wrapping signs and the \(b L\sqrt{L/t}\,r=o(1)\) displacement in the continuation of YM-R380. Its other three size constants can be decreased by fixed factors.
* In a **specified** chart with its full unweighted density at fixed \(a\), the probability of violating either of the two bounds on \(x,y\) in (8) is at most \(t^{-P}\), by YM-R373 Section 5, uniformly in \(a\). Indeed \(b\le t^{5/8}/L^6\) is eventually below \(c_P t^{5/8}/\sqrt L\). This estimate implies that the original mass of those parts of that chart is at most \(t^{-P}\), by integrating over its actual angle marginal and using that the chart image has mass at most one. No lower estimate for that mass is required.

In each sign image take an amplitude parameter \(\chi_j\in[0,1]\), equal to one on (8) and zero near the boundary of (4), extended by zero outside the image. For example multiply four Lipschitz scalar cutoffs on the quantities in (8), changing from one to zero between its displayed threshold and the midpoint from there to the corresponding outer threshold. These functions are invariant under site gauges since the change of pinned frames rotates the entire tuple and both projections by a common conjugation. Each is Lipschitz at fixed geometry by compact support inside the smooth chart. From (6) the angular contributions to \(|d\chi_j|\) are at most \(C b/\sqrt W\le C/b\). The other contributions are at most \(C(b+r^{-2})(1+b)\) and supported in the second event above. These are almost-everywhere bounds, sufficient for the Sobolev inequalities. Thus
\[
                        \int\sum_j |d\chi_j|^2d\mu\le C/b^2 .       \tag{9}
\]
In particular the angle transition needs no rare-angle assertion.

In a fixed order of signs take
\[
       s_j=\sin(\pi\chi_j/2)\prod_{l<j}\cos(\pi\chi_l/2),\qquad
       s_\perp=\prod_l\cos(\pi\chi_l/2).
\]
Use their squares as selection probabilities given \(U\). They sum to one, the probability of the fallback \(\perp\) is at most \(t^{-P}\), and the sum of their integrated squared derivatives is at most \(C/b^2\) by (9) and the finite product rule. No sign is selected by prescribing another part of the field.

### 2. Angle bins and transverse observations

Upon choosing a sign, record also the bin of \(a\) in a fixed Euclidean grid of side \(\ell=t^{-6}\) in the twelve real angular coordinates. Only bins meeting the support of that sign amplitude are needed. By the margin to the angular boundary each such closed cube lies entirely in \(\mathcal A\) for large \(t\), since \(b\ell=o(1)\). Use a fixed convention on edges of the partition, which have zero measure. The resulting discrete record \(D_0\), with the separate fallback symbol, has entropy at most \(C\log t\) since it has at most \(1+C t^{72}\) possible values.

A bin choice can depend on the pinned orientation. We specify the data used here. The pinned coordinates \(a,x,y\) are computed from the chosen sign chart and do not depend on its interior gauge variables \(g_z\) in that representation. A change of site gauge at the pin can rotate the coordinates and change the bin. We are adding observations to bound information on the full field, and need no invariance of those observations. The original label likelihoods and the selection amplitudes **are** invariant. For fixed \(a,v\) they are independent of \(g_z\), since changing \(g_z\) is a gauge transformation, including after undoing the selected wrapping sign.

For a positive-probability nonfallback record \(d=(j,Q)\) with bin \(Q\), let \(\gamma_d\) be the unweighted prior on this chart restricted to the full product \(Q\times\mathcal X\times\mathcal Y\), expressed in \(a,x,y\) with the pinned gauge integrated out. It has mass \(m_d\le1\). Put
\[
          P_d=\Pr(D_0=d)=\gamma_d(s_j^2),\qquad
                 \nu_d=s_j^2\gamma_d/P_d,\qquad
                 \omega_d=\gamma_d/m_d .
\]
These are the actual coordinate law at that record and the comparison law, respectively. Then
\[
                      D_{\rm KL}(\nu_d\Vert\omega_d)\le-\log P_d    \tag{10}
\]
because \(s_j^2\le1,\ m_d\le1\). The reference is unrestricted by the other charts or the amplitude support. The bin domain is common to both laws. We never differentiate its indicator.

Choose scales \(u_0=b\), followed by \(u_k=\max(s,u_{k-1}/2)\) until reaching \(s\). There are no refinements if \(s=b\). At \(k\ge1\) take the real orthogonal row map \(M_k\) giving coefficients of \(v\) in an orthonormal basis of the slice frequencies \(\rho_\infty<1/u_k\), keeping paired frequencies real. Write \(d_k\) for the number of real rows. Observe
\[
                  Z_k=M_k v+\sigma_k G_k,\qquad
                            \sigma_k=u_k/\sqrt t,                    \tag{11}
\]
with independent standard Gaussian vectors given the coordinates and record, independent of the label given the field. Use the identical channel under the two laws. A frequency count gives
\[
                d_k\le C(b/u_k)^4,\qquad
                             \sum_{k\ge1}d_k\le C (b/s)^4 .           \tag{12}
\]
For each coordinate the centered integer index has size \(O(b/u_k)\) by the sine lower bound, and the last step can be shorter than a halving. The channel on the fallback record has no outputs.

### 3. A log-Sobolev estimate at every comparison history

For a probability \(\eta\) write
\(\operatorname{Ent}_\eta(g^2)=\int g^2\log(g^2/\int g^2d\eta)d\eta\).
At any nonfallback record, for every comparison posterior through scale \(u\) including \(u=b\) before observations, we claim
\[
       \operatorname{Ent}_\eta(g^2)
          \le C\frac{u^2}{t}
               \int\left(|\nabla_v g|^2+W^{-1}|\nabla_a g|^2\right)d\eta .
                                                                         \tag{13}
\]
Here the posterior is the one from \(\omega_d\) on the whole product. There is no curvature assertion for \(\nu_d\) after selection.

First fix \(a\) in the cube. Use (5) and add the negative log likelihoods of (11) up through the indicated scale. The additive terms are
\[
                    \frac{t}{2u_k^2}\|M_kv-Z_k\|^2 .                 \tag{14}
\]
From YM-R373 (3), after returning to unscaled variables the conditional high potential \(V_a(x+y)\) has Hessian in \(y\) at least \(c t r^2 I\), and the low marginal before observations has Hessian at least \(c t D\) on its low space. We use also
\[
 \begin{aligned}
        \|\partial_y\partial_x V_a\|&\le C t r^2,\\
        \nabla_v^2 V_a(v)&\succeq c t D-
                        C t(d_* r^2+\epsilon_*/b+t^{-1}) I .
 \end{aligned}                                                       \tag{15}
\]
Indeed at \(v=0\) the action Hessian has no mixed block by translation invariance and it dominates \(cD\) on the entire slice. The change is at most \(C\|v\|_\infty\) in norm by bounded incidence and third derivatives. The log Jacobian Hessian has norm at most \(C\) by YM-R373 (5). Use \(1/b\le t^{-1/2}=o(r^2)\).

If \(u\le r^{-1}\), at least one observation has been made, since \(b>r^{-1}\). For \(\rho_\infty\ge1/u\) the \(D\) contribution is at least \(1/u^2\). The last penalty (14) supplies \(t/u^2\) on the orthogonal complement. Thus the second line of (15) gives a full Hessian lower bound \(c't/u^2\) after choosing \(d_*\) small, as \(1/u^2\ge r^2\). The earlier penalties are convex. The log-Sobolev inequality on the convex product \(\mathcal X\times\mathcal Y\) in the link variables gives the required bound at fixed \(a\).

If \(u\ge r^{-1}\), all observations made so far involve only the low sector, so the conditional high law is unchanged. The low marginal has Hessian at least \(c't/u^2\) after adding the penalties, by the same frequency split applied to its \(ctD\) bound. At \(u=b\) this follows without observation from the ordinary spectral gap \(c/b^2\) on nonconstant modes. We check the combination of the two inequalities because the full Hessian need not have this lower bound. Let \(\eta_x\) be the high conditional, \(\eta_L\) the low marginal at fixed \(a\), and
\[
                          h(x)=\left(\int g(x,y)^2d\eta_x(y)\right)^{1/2}.
\]
The entropy decomposes into \(\operatorname{Ent}_{\eta_L}(h^2)\) plus the mean high conditional entropy. These are bounded respectively by \(C u^2/t\) times the squared gradient integral of \(h\) and \(C/(t r^2)\) times the high squared gradient integral of \(g\), by the two convex-domain log-Sobolev inequalities. For the derivative of \(h\) in a unit low direction \(p\), at \(h>0\) we have
\[
        \partial_p h=h^{-1}\mathbb E_{\eta_x}(g\partial_p g)
           -(2h)^{-1}\operatorname{Cov}_{\eta_x}(g^2,\partial_p V_a).
\]
The high domain does not move with \(x\). In the high variable \(\partial_p V_a\) is \(Ct r^2\)-Lipschitz by (15), so its centered log moment generating function under \(\eta_x\) at multiplier \(q\) is at most \(C q^2 t r^2\) by the high log-Sobolev inequality. In fact applying that inequality to the square root of a normalized exponential tilt and integrating the derivative of the log moment divided by \(q\) gives this bound for both signs. Apply the entropy inequality to the probability \(g^2\eta_x/h^2\) and optimize \(q\). This gives
\[
       |\operatorname{Cov}_{\eta_x}(g^2,\partial_p V_a)|
          \le C h\sqrt{t r^2\operatorname{Ent}_{\eta_x}(g^2)}
          \le C h\left(\mathbb E_{\eta_x}|\nabla_y g|^2\right)^{1/2}.
\]
Taking the supremum over unit \(p\) after Cauchy on the other term yields
\(|\nabla h|^2\le C\mathbb E_{\eta_x}|\nabla_v g|^2\), without a dimension factor. One may replace \(g^2\) by \(g^2+\delta\) and pass to zero \(\delta\) for zeros. Since \(r^{-2}\le u^2\), this proves the fixed-angle inequality also in this case.

The convex-domain inequalities used here are the same as in YM-R318 (20). The maximum-norm domains are intersections of finitely many quadratic sublevels on linear spaces. They can be exhausted up to null boundaries by their large even-power sum sublevels with the same radii, using the Euclidean length of each projected link. Nontrivial boundaries are smooth by the radial derivative and convexity. The inequalities on these bounded approximating sets pass to the original integrals. For a marginal already having the asserted Hessian one approximates its own low domain, keeping the function defined by the full high integral.

To include the angle, freeze the potential at the center \(a_0\) of the bin. Equation (7) gives a uniform potential change at most \(C\ell W(t+b)\le1\) for large \(t\) throughout \(Q\times\mathcal X\times\mathcal Y\). The penalties (14) are independent of \(a\). Thus the posterior has bounded density ratio in both directions to the product of uniform probability on \(Q\) and the fixed-\(a_0\) posterior. Uniform measure on each interval of length \(\ell\) has log-Sobolev bound \(C\ell^2\) in its Euclidean gradient. To see this normalize \(\mathbb E g^2=1\) and use \(|g|\) with oscillation at most \(B=\ell(\mathbb E|g'|^2)^{1/2}\). For \(B\ge1\) use the upper bound \(2\log(1+B)\) on the entropy. For \(B<1\) use \(\operatorname{Ent}(g^2)\le{\rm Var}(g^2)\le C B^2\). Tensorization with the fixed-angle inequality follows by the same entropy decomposition with a constant conditional law and Cauchy. Since \(W\ell^2\le C u^2/t\), the product has (13). Bounded density ratios preserve it up to a constant by the representation of entropy as the infimum over \(c>0\) of the integral of \(g^2\log(g^2/c)-g^2+c\), a nonnegative function. This proves (13) uniformly in all outputs, with no bound assumed for angular curvature across the full tube.

### 4. One divergence cost through all scales

At a fixed positive-probability nonfallback record let \(P,Q'\) be the laws of the output list under \(\nu_d,\omega_d\), respectively. By (10) and data processing
\[
                            D_{\rm KL}(P\Vert Q')\le-\log P_d .      \tag{16}
\]
All Gaussian output densities are strictly positive on their respective real ranges. Let \(\bar v_k\) be the comparison posterior mean of \(v\) from the preceding outputs and define the standardized prediction error
\[
                           R_k=\sigma_k^{-1}(Z_k-M_k\bar v_k).
\]
Under \(Q'\), conditionally on the earlier outputs, for any fixed vector \(p\)
\[
          \log\mathbb E_{Q'} e^{p\cdot R_k}
                    \le \tfrac12|p|^2+
                         C\frac{u_{k-1}^2}{t\sigma_k^2}|M_k^*p|^2
                    \le C' |p|^2 .                                  \tag{17}
\]
The new noise is independent and (13) gives the centered exponential estimate for the linear form in \(v\) by the same exponential tilt argument. Use \(\|M_k\|\le1,\ u_{k-1}/u_k\le2\). In particular for the first observation the previous posterior is just the unweighted comparison at the bin.

As in YM-R343 (20)–(22), take \(p=\sqrt{2c}\,G\) for independent standard Gaussian \(G\) in \(d_k\) dimensions and a small fixed \(c>0\). Integrating the exponential bound gives \(\mathbb E_{Q'}(e^{c|R_k|^2}\mid Z_{<k})\le e^{C d_k}\). Iterate successively from the last observation to the first, since \(R_k\) depends only on outputs through \(k\). Transfer the sum by (16) and the entropy inequality to get
\[
                       \mathbb E_P \sum_k |R_k|^2
                               \le C(-\log P_d+\sum_k d_k).
\]
At each step the conditional label information is at most the input information of the true Gaussian channel. Compare that channel to the Gaussian with the predicted mean and the same noise covariance. The averaged divergence is \(\tfrac12(\mathbb E_P|R_k|^2-d_k)\), since the fresh noise is independent of the previous observations and input. This upper bounds the information by nonnegativity of the divergence of the actual output to the chosen predictor. Summing, then averaging the records using (12), proves
\[
                I(A:Z\mid D_0)\le C\left(\log t+(b/s)^4\right).    \tag{18}
\]
There is only one charge for the record, even when the number of observations grows. For \(s=b\) the left side is zero.

### 5. Residual entropy and the exceptional law

At a retained record let \(l_z(v)\) be the density of the entire output history \(z\) conditional on \(v\), one if the list is empty. The comparison posterior is proportional to \(l_z\gamma_d\). At label \(i\) the actual posterior is proportional to \(f_i s_j^2 l_z\gamma_d\), with the functions evaluated back on the field after undoing the selected wrapping sign. The pinned gauge variables are independent Haar in both laws. Use the comparison posterior as common reference for the label divergences, which upper bounds conditional information. Applying (13) with \(u=s\) and integrating the joint output and label probabilities cancels the normalizations. Specifically the squared density ratio root has the factor \(s_j\sqrt{f_i}\) before a scalar normalization, and the actual joint weight at this record is
\(\pi_i\int f_i s_j^2 l_z\,d\gamma_d\). The resulting integrated upper bound for this record is
\[
    C\frac{s^2}{t}
       \sum_i\pi_i\int\left(|\nabla_v(s_j\sqrt{f_i})|^2
                   +W^{-1}|\nabla_a(s_j\sqrt{f_i})|^2\right)d\gamma_d ,
\]
since integrating \(l_z\) over outputs gives one. Gradients are on the bin interior. The domain is common, so no derivative of a bin indicator or of the observations occurs. In the original free tangent metric the differential of \(e^{v_{z,i}}e^{a_i}\) has norm at most \(C\) as a map with input squared norm \(\|dv\|^2+W|da|^2\). Multiplications by gauge and sign factors are isometries. Thus the integrand is bounded by \(C|d_U(s_j\sqrt{f_i})|^2\). Sum over disjoint bins at each sign, then over signs and labels. By the product rule, the pointwise mean of the likelihoods, the sum of squares of the amplitudes and (9), the total contribution is at most
\[
                         C (s^2/t)(\bar E+b^{-2}).                  \tag{19}
\]

For the fallback let \(q\) be the original density relative to all-link product probability Haar \(\sigma\), and \(P_\perp=\int s_\perp^2d\mu\le t^{-P}\). Relative to this Haar reference, the conditional information multiplied by \(P_\perp\) is bounded by
\[
                   \sum_i \pi_i\,\operatorname{Ent}_\sigma
                                      (s_\perp^2 f_i q).
\]
Again the joint masses cancel the conditional denominators. Use on the entire \(4W\)-link product the inequality
\[
                \operatorname{Ent}_\sigma(g^2)
                   \le C t^{-1}\int |dg|^2 d\sigma+
                              C W\log t\int g^2d\sigma .             \tag{20}
\]
For completeness, normalize \(\int g^2=1\). The product round heat semigroup \(P_\tau\) dissipates entropy at four times the energy of the square root, which decreases by convolution and Cauchy. At \(\tau=1/t\) the kernel supremum is at most \((C t^{3/2})^{4W}\) by the one-link harmonic sum \(\sum_{l\ge0}(l+1)^2e^{-\tau l(l+2)}\) and diagonal Cauchy. This bounds the remaining entropy and gives (20) by homogeneity, also for Lipschitz amplitudes by approximation.

The pointwise norm squared of \(d\log q\) is at most \(C t^2 W\) by bounded incidence and the original price. Therefore (20), the product rule on \(s_\perp\sqrt{f_i q}\) and (9) give total fallback charge at most
\[
            C t^{-1}(\bar E+b^{-2})
                       +C W(t+\log t)P_\perp
                  \le C(s^2/t)\bar E+C .                           \tag{21}
\]
This estimate permits an adverse energy concentration on the exceptional configurations, since the energy term itself is left unweighted by their probability.

Finally
\[
                I(A:U)\le H(D_0)+I(A:Z\mid D_0)
                                          +I(A:U\mid D_0,Z).
\]
Bound the last term by (19) and (21). With the record size and (18) this proves (2). The single-slice information is at most that of \(U\), giving (3) by subtraction and the supremum.

## Not done / not checked

GAP: The assumptions on high and low curvature, the determinant, injectivity and the probability placement need independent review. So do (6) on invariant cutoffs, the joint posterior inequality and the use of the same angle bins through the final posterior. No estimate on a physical box with \(b\) exponential in \(t\) follows from (2). The bound on this restricted range leaves a logarithmic allowance and supplies no physical seed or continuum mass gap.

## Resume here

Check the fixed unscaled thresholds in (4), the pinning shear in (6), and the use of the two distinct laws in (8)–(9). In (13) check separately the regime with only low observations and the regime where the most recent observation restores the full Hessian. Finally check the cancellation of the bin normalizations and the fallback product heat cost.
