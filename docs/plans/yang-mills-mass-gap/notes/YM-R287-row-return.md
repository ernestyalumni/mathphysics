# YM-R287 | The information retained by one spatial slice

## Result

Use the ordinary fundamental \(SU(2)\) Wilson ring with probability Haar, coupling \(t>0\), time period \(m=2r\) and spatial periods \(2m\). Use unit round metrics on **all** links. Write \(\mu\) for the field probability and \(\rho\) for the law of the spatial field at Euclidean time zero. At the **same spatial geometry and coupling** put
\[
 S_j={\rm Tr}(T/\lambda_0)^j,\quad z=\log S_m,\quad
 K_m=2z-\log S_{2m},\quad D_h=\log(S_m/S_{m+r}),\quad
 \delta=1-e^{-2D_h},
\]
with \(T\) the positive semidefinite projected transfer and \(\lambda_0\) its top eigenvalue.

Use the stationary full-field heat \(e^{-s\mathcal L}\) for the Dirichlet form \(\int |dF|^2d\mu\). Let \(X_s\) denote **the same spatial slice at Euclidean time zero**, observed at stochastic heat time \(s\) modulo site gauges. Thus \(X_0\) and \(X_s\) are observations of two configurations related by the full heat. They are different from a pair of spatial slices at opposite Euclidean times in a single configuration. Write
\[
          I_{\rm slice}(s)=I(X_0:X_s)
\]
in nats. Arbitrary site rotations are quotiented out separately at each reading. There is no choice of a row, sign, partition or optimal assignment in this statistic.

For even \(m\ge128\), at \(s_*=m^2/t\), the following two tests suffice together.
\[
 \boxed{\quad
      D_h\le1/50,\qquad I_{\rm slice}(s_*)\le1/20
                      \quad\Longrightarrow\quad K_m<1/20 .
       \quad}                                                      \tag{1}
\]
More quantitatively, under \(D_h\le1/50\), any failure \(K_m\ge1/20\) would imply
\[
           I_{\rm slice}(s_*)\ >\ \frac{19}{360}>\frac1{20},
               \qquad I_{\rm slice}(s_*)\ >\ \frac{K_m}{14} .       \tag{2}
\]
There are also bounds at other times. If \(K_m\ge1/20\) and \(D_h\to0\) along growing rings, then
\[
 \liminf\frac{I_{\rm slice}(\tau m^2/t)}{K_m}\ge1
                \qquad \text{for every fixed }\tau>0 .             \tag{3}
\]
This remains true for a growing multiplier \(\tau\) if \((1+\tau)\delta\to0\). No upper bound on \(K_m\) is needed. Section 4 gives a finite loss with no rounding to equal classes.

## Labels

**conjectured**. Paper implication. Use a trace-class projected Wilson transfer with continuous pointwise positive kernel, positive semidefinite in spatial Haar. The smooth probability on the compact original product defines a reversible heat at positive time with nonnegative generator normalized by \(\langle F,\mathcal L F\rangle_\mu=\int |dF|^2d\mu\). The heat commutes with site gauges, reflection in time and the Euclidean time translations by invariance of this metric and law. Inputs are the transfer identities of YM-R264 (1) and (4), the argument for \(p>19/40\) and the heat comparisons of YM-R280 (3)–(4). The observed heat can also be compared with YM-R271. The derivation uses no sampling, no formal replay and no assumed numerical value of a Wilson log-Sobolev constant.

## Evidence

### 1. An observation inequality

Consider a stationary reversible Markov evolution \(W_s\) with law \(\mu\). Let \(X_s\) be a fixed measurable observation in a standard Borel space, and let \(H(X_s)\) be unit vectors in a real separable Hilbert space with pairwise inner products in \([0,1]\). Define
\[
 b=\|\mathbb E H\|^2,\qquad v=1-b,\qquad
 U(s)=\mathbb E\langle H(X_0),H(X_s)\rangle-b .
\]
By the semigroup property and reversibility \(U(s)\) is the squared norm of the centered feature after running half the heat, so \(0\le U(s)\le v\). Write \({\rm kl}(a,b)\) for the relative entropy between Bernoulli probabilities of parameters \(a,b\), with the usual extended values at the ends. Then
\[
 \begin{split}
 I(X_0:X_s)&\ge {\rm kl}(b+U(s),b)\ge 2U(s)^2,\\
 I(X_0:W_{s/2})&\ge I(X_0:X_s),\qquad
 I(X_0:W_{s/2})\ge U(s).                                         \tag{4}
 \end{split}
\]
Indeed, given the pair of observations, draw one success with conditional probability their feature inner product. Its mean for independent observations is \(b\), and its mean for the joint law is \(b+U(s)\). Passing both through the same channel cannot increase relative entropy. For the binary quadratic estimate the second derivative in the first argument is \(1/[a(1-a)]\ge4\), and value and first derivative vanish at equality. Boundary cases follow by limits.

For the second line first use the Markov property on the full state. Given \(W_{s/2}\), let \(P\) denote the conditional law of \(X_0\) and \(Q\) its marginal. The diameter of the feature image is at most \(\sqrt2\). Subtract the common part of \(P,Q\) and use the two remaining means. This gives
\[
      \|\mathbb E_P H-\mathbb E_Q H\|^2\le 2\,{\rm TV}(P,Q)^2
                                    \le D(P\Vert Q).
\]
Here total variation is the supremum over events and the last step follows from the binary bound on one event attaining this supremum. Average and use stationarity and reversibility. One may also apply this argument to the conditional law given \(X_s\) alone, and take the projection on the feature at that time. It gives \(I(X_0:X_s)\ge U(s)^2/v\) for \(v>0\).

On the Wilson ring the sector of invariant functions even about Euclidean time zero is preserved. The heat pairing on a feature in that sector is unchanged by restriction. The spatial observation modulo gauges takes values in a compact metrizable quotient. Its conditional law of the full ring is the true equilibrium law given that orbit. Consequently the diagonal of the compressed kernel at time \(s\) is the squared norm of the conditional density of \(W_{s/2}\) given \(X_0\), relative to \(\mu\). Its integrated log bounds \(I(X_0:W_{s/2})\) from above by Jensen with the conditional density as weight. This is the same heat convention as in YM-R271. In formulas, if \(q_x\) denotes the conditional density just described and \(\rho_*\) the observation marginal, then
\[
 I_{\rm slice}(s)\le I(X_0:W_{s/2})
       =\int d\rho_*(x)\int q_x\log q_x\,d\mu
       \le\int\log\!\left(\int q_x^2d\mu\right)d\rho_*(x).
\]
Gauge and reflection invariance of the conditional law make the last expression the compressed return also for the restricted heat. The statistic in (1) only uses the two endpoint slices. The process of these observations need not itself be Markov.

### 2. The normalized row and the finite threshold

With spatial probability Haar \(dx\), write \(d\rho=a(x)^2dx,\ a(x)^2=T^m(x,x)/Z_m,\ Z_m={\rm Tr}\,T^m\). The feature to insert in (4) is
\[
              H(x)(y)=\frac{T^r(x,y)}{\sqrt{Z_m}\,a(x)a(y)}
                     \quad\text{in } L^2(\rho).
\]
The projected transfer makes it invariant under gauges at each end separately. The composition law gives unit row norm. Its pointwise nonnegativity and Cauchy give precisely the inner-product range used in (4). As an operator with reference \(\rho\), the kernel is unitarily conjugate to \(T^r/\sqrt{Z_m}\). Applying its norm bound to the constant function shows \(b\le1/S_m=e^{-z}\). In particular \(v\ge p=1-e^{-z}\).

Assume \(D_h\le1/50,\ K_m\ge1/20\). The argument in YM-R280 Section 5 gives \(p>19/40\). Briefly \(S_{2m}\ge1\) gives \(p>1/41\). In \(S_{m+r}=\sum x_i^{3/2}\) with \(x_i=(\lambda_i/\lambda_0)^m\), bound each nonprincipal \(\sqrt{x_i}\) by \(\sqrt{S_m-1}\). This gives
\[
   1-e^{-D_h}\ge p(1-\sqrt{p/(1-p)}).
\]
The right side is concave on \((0,1)\) and above \(1/50\) at \(1/41\) and \(19/40\), excluding the intervening interval. The centered feature is the one in YM-R280 (4). At \(m\ge128\) its stochastic heat pairing satisfies
\[
                        U(s_*)>v/3\ge p/3 .
\]
The identification uses the same equilibrium marginal, spatial size and time-reflection sector. Either spatial endpoint in that result can be used here by Euclidean translation, which commutes with the full heat. The reflected subspace is needed only for the feature itself. Therefore (4) implies
\[
        I_{\rm slice}(s_*)>2p^2/9>2(19/120)^2=361/7200.
\]
Projecting the conditional mean as just after (4) improves this. Indeed by conditional Cauchy with the centered feature at time \(s_*\),
\[
 I_{\rm slice}(s_*)\ge U(s_*)^2/v>v/9\ge p/9>19/360 .
\]
This leaves a margin of \(1/360\) over \(1/20\) in (1). By the second line of (4) one could instead ask for \(I(X_0:W_{s_*/2})\le19/120\), an observation with the full field on its second side.

### 3. A lower bound uniform in the log trace

Let \(x_i=(\lambda_i/\lambda_0)^m\). Jensen on \(\sqrt{x_i}\) with probabilities \(x_i/S_m\) gives \(S_{2m}/S_m\ge e^{-2D_h}\). Since \(S_{2m}\le S_m\), we have
\[
                       z\le K_m\le z+2D_h.                         \tag{5}
\]
Under the finite hypotheses of Section 2, use two ranges.

* For \(\log(40/21)\le z\le5/2\) one has
\[
            \frac{28}{9}(1-e^{-z})^2>z+\frac1{25}.
\]
In fact the left side minus the right side is increasing up to \(\log 2\) on this interval since \(56e^{-z}(1-e^{-z})/9>1\) there. From \(\log 2\) onward the difference is concave. At the two outer endpoints positivity follows from \(\log(40/21)<13/20\) and \(e^{5/2}>12\), using positive exponential series through degrees three and six respectively. Thus \(14I_{\rm slice}(s_*)>K_m\) by the quadratic estimate.
* For \(z\ge5/2\) one has \(b\le e^{-z}<1/3\) and \(b+U(s_*)\ge1/3\). Binary relative entropy increases in its first argument above \(b\) and decreases in \(b\) below the first argument. Consequently
\[
   I_{\rm slice}(s_*)\ge{\rm kl}(1/3,e^{-z})
                \ge z/3-h_2(1/3)>(z+1/25)/14 .
\]
Here \(h_2\) is binary entropy in nats. Use \(h_2(1/3)=\log 3-(2/3)\log 2<16/25\), for example from \(\log 3<11/10\) by the exponential series and \(\log2>69/100\) by the first two terms of \(2\operatorname{arctanh}(1/3)\). The last comparison holds at \(5/2\) and its slack increases.

These ranges give (2). The all-rank comparison would not follow from the quadratic estimate alone.

### 4. Other heat times

For \(s=\tau m^2/t\) use
\[
                   L_\tau=(4+252\tau/25)\delta .
\]
For even \(m\ge4\) the next implication replaces the pressure hypothesis by the time-dependent condition \(L_\tau\le1/2\), which entails \(\delta\le1/8\). Under that condition
\[
 \boxed{\qquad
     I_{\rm slice}(s)\ge
               (1-L_\tau)(K_m-2D_h)-h_2(L_\tau).
       \qquad}                                                     \tag{6}
\]
Indeed the opposite Euclidean row correlation \(M\) of the centered feature satisfies \(v-M\le\delta\) by YM-R264 (1). With \(\Delta=v-\|Pf\|_2^2\) as in YM-R280, one has \(\Delta\le2(v-M)\). The preceding heat loss estimate YM-R280 (3) uses \(C=stQ_0/(2r^2)=126\tau/25\), so
\[
                 v-U(s)\le (2+C)\Delta\le L_\tau.
\]
This part uses only \(m\ge4\) even. In (4) set \(a'=b+U(s)\ge1-L_\tau\). The binary divergence is at least \(a'\log(1/b)-h_2(a')\), which is at least \((1-L_\tau)z-h_2(L_\tau)\). Apply (5). If \(z=0\), positivity gives \(K_m=D_h=0\), and \(b=1\) also implies \(z=0\), and the assertion is trivial. Divide by \(K_m\ge1/20\) before sending \(L_\tau\) and \(D_h\) to zero to obtain (3).

Even at a fixed pressure threshold one can allow any longer **fixed** heat time with a smaller target. In the setting of Section 2, Jensen for the spectral probability of the centered feature gives
\[
 U(\tau s_*)/v \ge (U(s_*)/v)^\tau > 3^{-\tau}\quad (\tau\ge1).
\]
For \(0<\tau<1\) use monotonicity. Hence \((19/40) 3^{-2\max(1,\tau)}\) suffices by \(I_{\rm slice}(s)\ge U(s)^2/v\) as the information threshold at time \(\tau s_*\) in place of \(1/20\) at \(s_*\). For \(\tau\) growing at fixed pressure this lower bound can vanish.

## Not done / not checked

GAP: no pressure bound or stochastic information bound along the tuned Wilson trajectory. In (1) the two estimates have to hold together at one fixed multiplier and arbitrarily fine prescribed inputs. Finiteness of either quantity on a single lattice is insufficient. A scalar probe of the heat generally gives a lower bound on the required information, which cannot certify the proposed upper bound. There is no assertion of continuum existence, uniqueness or physical mass gap.

## Resume here

Study \(I_{\rm slice}\) under the equilibrium heat, with the spatial site quotient at both ends. A direct upper bound could avoid the initial cost of the remaining links in a full heat trace. A useful first check is the area dependence and the time scale for a massive Gaussian field with a temporal coordinate.
