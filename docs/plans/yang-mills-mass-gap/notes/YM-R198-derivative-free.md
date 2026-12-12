# YM-R198 | Derivative-free correlation and the square of the conditional loss

## Result

The full Hodge energy estimate of YM-R196 has a version with **neither test differentiated**. On a periodic four-dimensional fundamental \(SU(2)\) Wilson field with \(t>0\), hold any specified link values fixed. Use the ordinary conditional density on the other links. Suppose it has Poincaré coefficient \(C\) for the product of unit round metrics. Two sets of link coordinates at circular time distance at least \(D\) have squared maximal correlation at most
\[
   \min\{1,\,5e^{-\kappa D}\},\qquad
                   \kappa=\operatorname{arcosh}(1+1/(3tC)).         \tag{1}
\]
In particular the bound is independent of the number of observations, including when each observation is an entire spatial field. It controls the operator norm. To bound **total** information we separately sum over the links of a separator, using conditional laws.

At \(m=LM\), \(L\) fixed, \(t\sim a\log M\), \(a>0\), it would suffice to have the indicated partly pinned estimates with \(C\le m^2/(c t(\log m)^2)\) for any fixed \(c>54\), subject to the exceptional-set charge below. The coefficient 54 replaces the 384 sufficient in YM-R196. This remains an open physical input.

For fixed \(0<t\le7/20\) the same argument gives \(K_m<1/20\) for every even \(m\ge224\) with spatial periods \(2m\). The later growth implications that require \(m\ge512\) keep that restriction.

## Labels

**conjectured**. Paper calculation. Use the same periodic conventions, full Hodge form, local counts and transfer input as YM-R196. The application at fixed coupling uses its estimate (8), including the two residual-field comparison results it cites. No numerical measurement or formal replay. No mass gap in physical units is inferred.

## Evidence

### 1. Vanishing weight on the source

Use the time of a spatial link and the midpoint time of a temporal link on the time circle. All periods are at least four. We first establish (1) for smooth real \(F,G\) with mean zero, variance one and disjoint coordinate supports at time distance at least \(D>0\). The support here is the list of coordinates on which a test depends. Let \(A\) be the times of the coordinates of \(F\), and define a diagonal multiplier on one-forms, constant on the field manifold, by
\[
      v_i=\kappa\min(D,{\rm dist}({\rm time}(i),A)),\qquad
                   Q_i=\sinh v_i,\qquad R_i=\cosh v_i.
\]
In particular \(Q\,dF=0\). No inverse of \(Q\) will be used.

Use \(a_s=dP_sF\), with \(P_s\) the scalar reversible heat flow of the free product under its conditional Wilson law. Write \(\mu\propto e^{-W}\) times product Haar. By the weighted one-form identity in YM-R196 Section 2,
\[
 a'_s=-\mathcal H a_s,\qquad
 \mathcal H=dd^*+d^*d=\nabla^*\nabla+{\rm Ric}+\nabla^2 W .
\]
The first two terms on the right of the last equality commute with \(Q\). By symmetry of \(W_{ij}=(\nabla^2 W)_{ij}\), for \(h_s=Qa_s\) we get
\[
 \frac12(\|h_s\|^2)'=
 -\langle h_s,\mathcal H h_s\rangle
 -\frac12\sum_{i,j}(Q_i-Q_j)^2\langle a_{s,i}, W_{ij} a_{s,j}\rangle.
                                                                      \tag{2}
\]
All norms and inner products here use the conditional law. To verify the sign, expand \(-\langle Q^2a,\mathcal H a\rangle+\langle Qa,\mathcal H Qa\rangle\) and pair the two orders. We will use an absolute bound on the sum.

Since \(\cosh^2((x+y)/2)\le\cosh x\cosh y\),
\[
        \tfrac12(\sinh x-\sinh y)^2
               \le(\cosh(x-y)-1)\cosh x\cosh y.
\]
For the symmetric matrix of block norms \(\|W_{ij}\|_{\rm op}(\cosh(v_i-v_j)-1)\), the row bound is \(b=3t(\cosh\kappa-1)=1/C\). Indeed each spatial row has at most two time-one and four time-half mixed occurrences, with each block contribution at most \(t\). Each temporal row has at most twelve time-half occurrences. Use \(\cosh(\kappa/2)-1\le(\cosh\kappa-1)/4\). This bound holds pointwise including with any number of links fixed.

Thus the second term of (2) is at most \(b\|Ra_s\|^2=b(\|h_s\|^2+\|a_s\|^2)\). The first term is at most \(-\|d^*h_s\|^2\). Multiply by \(e^{-2bs}\), use \(h_0=0\) and the ordinary energy identity \((\|P_sF\|^2)'=-2\|a_s\|^2\), and obtain
\[
       \int_0^S e^{-2bs}\|d^*h_s\|^2\,ds
                   \le b\int_0^S e^{-2bs}\|a_s\|^2\,ds\le b/2 .      \tag{3}
\]
Here \(h_s\) need not be exact. The use of the full nonnegative Hodge energy addresses this issue.

On every coordinate of \(dG\) the multiplier \(Q\) equals \(\sinh(\kappa D)\). Hence
\[
 \begin{split}
  |\langle F,G\rangle|
  &\le\frac1{\sinh(\kappa D)}
       \left|\int_0^S\langle d^*h_s,G\rangle ds\right|
         +|\langle P_S F,G\rangle|\\
  &\le\frac{e^{bS}}{2\sinh(\kappa D)}+e^{-S/C}.
 \end{split}                                                         \tag{4}
\]
The middle integral is bounded using (3) and \(\int_0^S e^{2bs}ds\le e^{2bS}/(2b)\). The last term uses Poincaré only for scalar relaxation of the source. When \(x=\kappa D\ge\log 5\), take \(S=(C/2)\log(2\sinh x)>0\). Squaring gives \(4e^{-x}/(1-e^{-2x})\le5e^{-x}\). For \(0\le x<\log5\) the unit bound suffices. Smooth approximation in each coordinate set proves the same assertion for all square-integrable tests, giving (1). Constants and empty coordinate sets need no estimate.

### 2. Regression of a one-link density

Let \(m\ge8\) be even, with even spatial periods at least four and spatial volume \(V\). Let \(X,Y\) be the full opposite slices at \(0,m/2\) and let \(U_1,\ldots,U_N\) be a separating list as in YM-R196 Section 3. Take the link times within \(w\) of zero, \(D=m/2-w-1>0\). Require the Poincaré bound at every prefix except a measurable set of probability \(p_i^{\rm bad}\) for the prefix preceding \(U_i\).

At a good prefix use the conditional law \(\mu\), including \(U_i\) as a free link. As in YM-R196, let \(F_z\) denote the one-link conditional density at \(z\) relative to Haar, conditioned on every other link, and put
\[
     p_Y(z)=\mathbb E_\mu[F_z\mid Y],\qquad p(z)=\mathbb E_\mu F_z.
\]
The coordinates of \(F_z\) and \(Y\) are at time distance at least \(D\). By (1) and taking the centered regression as the second test,
\[
 \mathbb E_\mu|p_Y(z)-p(z)|^2
                  \le5e^{-\kappa D}{\rm Var}_\mu F_z .
\]
The one-link tilt satisfies \(0<F_z\le H_t=\sup_{0\le r\le6t}e^r/j(r)\) with \(j(r)=\int_{S^3}e^{r y_1}d\sigma(y)\). In particular \({\rm Var}_\mu F_z\le H_t p(z)-p(z)^2\). Relative entropy is bounded above by chi-squared divergence, so
\[
 I_\mu(U_i;Y)
   \le\int_{S^3}\frac{\mathbb E_\mu|p_Y(z)-p(z)|^2}{p(z)}\,d\sigma(z)
   \le 5(H_t-1)e^{-\kappa D}.                                       \tag{5}
\]
This uses only \(\int p\,d\sigma=1\). We do not divide a global error bound by the minimum of a high-dimensional density. On bad prefixes use \(I_\mu(U_i;Y)\le\log H_t\) by comparison with Haar.

The transfer and chain-rule inequalities of YM-R196 (1) and (6) now give
\[
       K_m\le 10N(H_t-1)e^{-\kappa D}
                       +2\log H_t\sum_i p_i^{\rm bad}.               \tag{6}
\]
Full conditional Poincaré can be weakened to \(\|P_S(F_z-p(z))\|_2\le e^{-S/C}\|F_z-p(z)\|_2\) at the one time in (4) where \(x\ge\log5\). The tests \(F_z\) are smooth, and (4) only needs approximation for the far regression in this case. The other cases followed by Cauchy without any heat-flow hypothesis.

### 3. Physical and fixed-parameter applications

Let \(V=(2m)^3,\ N=O(V),\ w=O(1)\). For \(t\sim a\log m\), \(a>0\), use \(H_t=O((1+t)^{3/2})\) as proved by the small cap integral in YM-R196. With \(C=m^2/(c t(\log m)^2)\) we have
\[
              \lim_{m\to\infty}\frac{\kappa D}{\log m}
                                =\sqrt{c/6}.
\]
For fixed \(c>54\) this is strictly greater than three. The first term of (6) then goes to zero. For example, \(\log H_t\sum_i p_i^{\rm bad}\le1/50\) would give \(K_m<1/20\) eventually on those hits. This comparison works also along arbitrarily fine applicable meshes with a fixed \(L\) in \(m=LM\). In the full Poincaré version the empty prefix must eventually be good under this budget. Its failure probability is zero or one and \(H_t\to\infty\) since \(e^{-6t}j(6t)\to0\) by dominated convergence. Thus (1) then forces all normalized correlations across every fixed positive fraction of the time period to vanish. No physical estimate of this strength is supplied.

At \(0<t\le7/20\) use the residual-link collar of YM-R196 Section 5 with \(w=1,\ N\le11V\). Every prefix has coefficient at most 27 by its conditional variance calculation. Thus \(\kappa\ge13/50\), \(H_t-1\le e^{6t}-1<8\) and
\[
              K_m\le2^{13}m^3 e^{-(13/50)(m/2-2)} .
\]
At 224 the logarithm of the bound is at most \(13\cdot0.695+3\cdot5.5-28.6<-3\). Here \(\log224<5.5\) follows from \(e^5>144,\ e^{1/2}>1.6\). The log bound decreases thereafter, since \(3/m<13/100\). Use \(e^3>20\). This proves the finite claim, independently of any later growth threshold.

### 4. A transfer consequence without any pin

Fix the spatial torus. If the **unconditioned** four-dimensional Poincaré coefficient is bounded by \(C\) along arbitrarily long even times at this same \(t>0\), then every positive eigenvalue of the projected transfer below the top has ratio to the top at most \(e^{-\kappa/2}\).

Indeed, let \(\psi_0>0\) be the normalized top eigenfunction and \(\psi\) a real normalized orthogonal eigenfunction with ratio \(r>0\). The strictly positive smooth transfer kernel on the compact slice makes the top eigenvalue simple and the quotient \(f=\psi/\psi_0\) bounded. For every fixed integer distance \(d>0\), the two-slice law tends as the time period tends to infinity to the stationary law with density
\[
      \psi_0(x)\,(T/\|T\|)^d(x,y)\,\psi_0(y).
\]
In the periodic formula the long arc divided by its top power converges in Hilbert–Schmidt norm to the top projector by the spectral theorem, and the normalized partition function converges to one. The short arc is Hilbert–Schmidt, so bounded tests pass to this limit by Cauchy. In that law each \(f\) has mean zero and variance one and the correlation at distance \(d\) equals \(r^d\). Center \(f\) and divide by its standard deviation in the slice law on each finite torus. This standard deviation tends to one. Apply (1) to those two single-slice observables on the long torus, take this limit, then take \(d\)-th roots and let \(d\to\infty\). The cited full-field coefficient at most 27 is uniform in the spatial size for the fixed interval \(0<t\le7/20\). For other fixed \(t<\sqrt{60/473}\) one can use YM-R196 (8).

## Not done / not checked

GAP: a uniform bound for the unconditioned law in Section 4 would control the top transfer ratio. It would not by this argument bound the total excited-state contribution at a specified growing volume. Section 2 uses conditional estimates to address that distinction. No argument here obtains the physical one-time relaxation bounds or their exceptional-set charge. A finite lattice rate in the specified stationary limit does not establish the continuum gap or uniqueness.

## Resume here

Try to estimate the average of the squared regression in (5) by a weighted sum of scalar heat variances at finite times. This may avoid a uniform exceptional-set test. Check any proposed one-scale estimate after summing over the full separator.
