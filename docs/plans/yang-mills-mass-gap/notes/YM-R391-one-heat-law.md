# YM-R391 | Transfer contraction using one terminal ring

## Result

Use the ordinary fundamental \(SU(2)\) Wilson field at coupling \(t>0\) on time period \(m=2r\) and spatial periods \(2m\), with probability Haar and unit round link metrics. Fix this geometry and coupling. Write \(T\) for the positive projected transfer,
\[
  A=T/\|T\|,\qquad S_j={\rm Tr}\,A^j,\qquad z_j=\log S_j,\qquad
  D_j(x)=A^j(x,x),\qquad K_m=2z_m-z_{2m}.
\]
Let \(\rho_m(dx)=D_m(x)d\sigma(x)/S_m\) be the single spatial slice marginal with spatial reference \(\sigma\). Let \(\Gamma_m(\theta)\) be the one-slice ensemble cost of YM-R300 (4) and YM-R388, defined in Section 1. It uses the field on the **terminal ring of period \(m\)**.

Choose integers \(1\le a<r\), \(N\ge1\) and set
\[
    d=\lfloor (r-a)/N\rfloor-1,\qquad
       d\ge28,\qquad \theta=d^2/(2304t),\qquad
       W_a=\int\log\frac{D_{2a}(x)}{D_m(x)}\,d\rho_m(x).
\]
Then we propose the comparisons
\[
 \boxed{\begin{aligned}
          z_m&\le 2^{-N}z_{2a}+(1-2^{-N})\Gamma_m(\theta),\\
          z_m&\le \Gamma_m(\theta)+\frac{I_a-I_r}{2^N-1},
       \qquad I_j=I(X_0:X_j),\\
    0\le I_a-I_r&\le I(X_{r-a}:X_r\mid X_0)\le W_a\le z_{2a}-z_m .
 \end{aligned}}                                                      \tag{1}
\]
Only one stochastic heat law is needed, at one time if using the logarithmic return in place of the ensemble cost. The second inequality and the variant with a single conditional information use only the original ring. No heat information at period \(2a\) or at intervening periods occurs in (1). The transfer power \(2a\) is at the same spatial geometry as \(m\). It need not itself have matching spatial aspect ratio. Section 3 gives the exact additive subtractions, including the cost of changing the conditional closing law.

This is an alternative to the multiple-period list in YM-R388 (9). It uses an earlier single-arc estimate on the actual terminal ring and keeps its signed terms through the iteration. Changing the period can change the field marginal required of a calibrated optimizer. Section 5 gives an example of the sensitivity to changing that marginal.

## Labels

**conjectured**. Paper deduction from YM-R300 (17)–(18) with its stated heat-time conditions, using the transfer bookkeeping of YM-R296 (4)–(8). The single heat observation and the proportional distance gains are inputs from that work. We isolate a shorter transfer power by an exact one-ring subtraction. The optional logarithmic return replacement invokes YM-R271 (1), and a change of spatial size uses YM-R165 (1). No measurements, formal replay or physical mass-gap claim.

## Evidence

### 1. The cost and the stronger form of the one-arc input

Let \(\mu_m\) be the full field law with spatial slices \(X_j\). A finite label \(B\) has priors \(\pi_i>0\) summing to one and conditional densities \(f_i(U)\) relative to \(\mu_m\) on the whole field \(U\). Use smooth positive site-gauge-invariant densities with \(\int f_i d\mu_m=1\) and pointwise \(\sum_i\pi_i f_i=1\). Set
\[
        \Gamma_m(\theta)=\sup
             \left\{I(B:X_0)-\theta\sum_i\pi_i
                            \int|d\sqrt{f_i}|^2d\mu_m\right\}.
\]
All links vary in the derivative. No center sectors are discarded. The cost is nonnegative and nonincreasing in \(\theta\). At positive time the input can be enlarged to
\[
               H_m(\theta)=\int \log p_\theta(x,x)\,d\rho_m(x),
\]
where \(p_\theta\) is the kernel relative to the orbit law of the same spatial orbit observed at the two ends of the unconditioned stationary field heat. The integral evaluates it on each representative's orbit. This replacement is YM-R300 (4) via YM-R271, including site projection. There is no semigroup assumption on the two observed slices by themselves.

For \(1\le j\le m\), use \(X_m=X_0\) and write
\[
 \begin{gathered}
       L_j=\mathbb E_m\log A^j(X_0,X_j),\qquad
       g_j=L_j-L_{j+1}\quad(j<m),\qquad
       C_j=L_j-L_m=\sum_{i=j}^{m-1}g_i,\\
       I_j=I(X_0:X_j)=z_m+C_j+C_{m-j}\qquad(1\le j<m).
 \end{gathered}
\]
The expectation always uses the terminal ring. Using \(A\) in place of \(T\) absorbs the top eigenvalue normalization of YM-R300. The information formula follows from the pair density \(A^j(x,y)A^{m-j}(y,x)/S_m\) and the common marginal. The sequence \(g_j\) is nonincreasing and nonnegative. Indeed given \(X_0\) the ring is a bridge. Dividing the conditional next-step density given \(X_0,X_{j+1}\) by that given only \(X_0\) yields
\(I(X_1:X_{j+1}\mid X_0)=g_j-g_{m-1}\).
Conditional data processing proves monotonicity. Also \(g_{m-1}\) is the mean divergence of the true one-step conditional law from the Markov transition with density \(A(x,y)\phi(y)/\phi(x)\) for a positive top eigenfunction \(\phi\). The terms in \(\log\phi\) cancel by the common marginals. This proves the signs, as in YM-R296.

Take a segment \(u<v\le r\), \(u\ge1\), length \(\ell=v-u\), \(d_i=\ell-1\ge9\). For
\[
        0<q<1,\qquad q\ge14/d_i,\qquad
                 \theta_i=\frac{q^3 d_i^2}{576t(1-q)}
\]
the input we use is
\[
        I_v\le q\{z_m+C_u+C_{m-v}-\ell g_{m-1}\}
                                      +(1-q)\Gamma_m(\theta_i).
                                                                    \tag{2}
\]
Here \(q\ge14/d_i\) ensures the \(q\ge2P\) condition with \(P\le7/d_i\) of YM-R300 (3). The larger time with the exact weights in that note also works under its own conditions. Formula (2) follows by using its equations (17) and (18) together. In particular the entropy loss for using a first-order Markov reference on the arc is already paid. No claim of a Markov marginal on that arc is needed.

Set \(U_j=z_m+C_j\). Substituting \(I_v=U_v+C_{m-v}\) in (2) gives
\[
          U_v\le q U_u+(1-q)\Gamma_m(\theta_i)
                    -(1-q)C_{m-v}-q\ell g_{m-1}.                   \tag{3}
\]
The same coefficient \(q\) survives at every step. Replacing \(C_{m-v}\) too early by an upper bound in terms of \(I_v\) would weaken it.

### 2. What the change of period actually costs

Let \(P_a^{(m)}\) be the law of \(X_0,X_a\) in the terminal ring. Compare this with \(P_a^{(2a)}\), the opposite pair in the ring of length \(2a\) with the same spatial slices. Let \(Q_a^{(m)}(x)\) and \(Q_a^{(2a)}(x)\) be their conditional second laws given the first \(x\). The quantity
\[
    E_a=\int D\left(Q_a^{(m)}(x)\,\Vert\,Q_a^{(2a)}(x)\right)d\rho_m(x)
\]
is nonnegative. Here \(D(\cdot\Vert\cdot)\) is relative entropy, whereas \(D_j(x)\) denotes a diagonal kernel. In spatial Haar, the two pair densities are
\[
          \frac{A^a(x,y)A^{m-a}(y,x)}{S_m},
                        \qquad
          \frac{A^a(x,y)^2}{S_{2a}} .
\]
All kernels and marginals used in these ratios are continuous and strictly positive at the fixed finite geometry. Dividing them and taking the true expectation gives
\[
 \begin{aligned}
      z_{2a}-z_m
        &=D(P_a^{(m)}\Vert P_a^{(2a)})+C_a-C_{m-a}\\
        &=D(\rho_m\Vert\rho_{2a})+E_a+C_a-C_{m-a},\\
      D(\rho_m\Vert\rho_{2a})&=z_{2a}-z_m-W_a .
 \end{aligned}                                                       \tag{4}
\]
The first identity is the paired-period comparison in YM-R296 (8), and the second is the entropy chain rule. Thus
\[
 \boxed{\qquad
 B_a^*:=U_a-U_r=C_a-C_r
      = W_a-E_a-(C_r-C_{m-a})\in[0,W_a] .
         \qquad}                                                     \tag{5}
\]
Every quantity subtracted is nonnegative since \(a\le r\). One also has
\(I_a-I_r=W_a-E_a-2(C_r-C_{m-a})\).
The diagonal comparison \(D_{2a}\ge D_m\) follows from the spectral order \(A^{2a}\succeq A^m\) and continuity, by testing on normalized indicators shrinking to the point. Finally
\[
    \int\frac{D_{2a}}{D_m}d\rho_m=\frac{S_{2a}}{S_m},
\]
so the bound on \(W_a\) in (1) also follows by Jensen. For any \(\alpha>0\), Jensen also gives \(W_a\le\alpha^{-1}\log\int (D_{2a}/D_m)^\alpha d\rho_m\).

If the shorter law is known only through its role as a reference, the term \(E_a\) can simply be dropped for an upper bound on \(B_a^*\). A rigorous **lower** bound on \(E_a\) improves that upper bound. An upper bound on a change-of-measure cost is not required here. For example, by coarsening both conditional laws under the same kernel, a conditional divergence at the coarser observation gives a lower bound on \(E_a\). The conditional laws must be weighted by the original \(\rho_m\).

One can use \(B_a^*=L_a-L_r\) itself, estimated on the actual ring with normalized transfer powers. Equivalently it is the sum of the \(g_i\) from \(a\) through \(r-1\). This avoids all stochastic observations on a changed period. Normalized powers still involve the top eigenvalue. If the unnormalized powers \(T^j\) are used, the difference of the two expected logs needs the additive term \((r-a)\log\|T\|\). Replacing \(\log\|T\|\) there by \(j^{-1}\log{\rm Tr}\,T^j\) gives a conservative upper bound for every integer \(j\ge2\).

### 3. Keeping the one-step and closing terms through the iteration

Write \(g=g_{m-1}\) and remove the constant part of the \(g_j\) by setting
\[
      F_j=g_j-g=I(X_1:X_{j+1}\mid X_0),\qquad
      \widetilde C_j=C_j-(m-j)g,\qquad
      \widetilde z=z_m+m g .
\]
The \(F_j\) decrease to zero and \(\widetilde C_j=\sum_{i=j}^{m-1}F_i\ge0\). Put \(\widetilde U_j=\widetilde z+\widetilde C_j\). Then \(I_j=\widetilde U_j+\widetilde C_{m-j}\), and (3) becomes
\[
       \widetilde U_v\le q\widetilde U_u+
                        (1-q)(\Gamma_m(\theta_i)-\widetilde C_{m-v}).
                                                                    \tag{6}
\]
Indeed \(\widetilde U_j=U_j+jg\), and the correction \(-q\ell g\) in (3) is exactly what is needed for this change.

Choose \(a=a_0<a_1<\cdots<a_N=r\) and admissible \(q_i,\theta_i\) for the segments in (2), indexed by \(1\le i\le N\). Define
\[
  P=\prod_{i=1}^N q_i,\qquad
  \omega_i=(1-q_i)\prod_{j=i+1}^N q_j,\qquad
  \bar\Gamma=\frac{\sum_i\omega_i\Gamma_m(\theta_i)}{1-P}.
\]
Here \(P\) denotes the product of the contraction coefficients, distinct from the sum of the two parity maxima in the one-arc input. The weights sum to \(1-P\). With
\[
         B_{\rm obs}=\widetilde U_a-\widetilde U_r
                    =B_a^*-(r-a)g
                    =\sum_{j=a}^{r-1} I(X_1:X_{j+1}\mid X_0),
\]
iteration gives
\[
   (1-P)(\widetilde z+\widetilde C_r)
                  +\sum_i\omega_i\widetilde C_{m-a_i}
            \le P B_{\rm obs}+(1-P)\bar\Gamma .                     \tag{7}
\]
This inequality retains the full subtraction in (5) if desired. Since
\(B_{\rm obs}\le B_a^*\le z_{2a}-z_m\), it implies
\[
                    z_m\le P z_{2a}+(1-P)\bar\Gamma .                \tag{8}
\]

For a strictly terminal-ring test write \(k=r-a\). Then
\[
 \begin{aligned}
         I_a-I_r &=B_{\rm obs}-(\widetilde C_r-\widetilde C_{r+k}),\\
         I(X_k:X_r\mid X_0)&=B_{\rm obs}-\widetilde C_{m-k}.
 \end{aligned}                                                       \tag{9}
\]
For the second line divide the conditional transition density of \(X_k\) given \(X_0,X_r\) by that given only \(X_0\). The expected log is \(L_{r-k}-L_r-L_{m-k}+L_m\), as in YM-R296 (7). The two subtractions in (9) are the sums of the first and last \(k\) terms of the decreasing sequence \(F_r,\ldots,F_{m-1}\). The former is at least the latter and is at most both \(B_{\rm obs}\) and \(\widetilde C_r\). This proves the chain in (1), with the further upper bound \(B_{\rm obs}\) on the conditional information.

Use the first line of (9) in (7) to get
\[
 \begin{aligned}
  &(1-P)\widetilde z+(1-2P)\widetilde C_r
       +P\widetilde C_{r+k}+\sum_i\omega_i\widetilde C_{m-a_i}\\
  &\hspace{36mm}\le P(I_a-I_r)+(1-P)\bar\Gamma .                     \tag{10}
 \end{aligned}
\]
When \(P\le1/2\) all terms on the left are nonnegative, so
\[
        z_m+m g_{m-1}\le \bar\Gamma+\frac{P}{1-P}(I_a-I_r).
                                                                    \tag{11}
\]
In fact \(\omega_N=1-q_N\) multiplies \(\widetilde C_r\) in the sum, so \(2P+q_N\le2\) suffices. The upper input \(I_a-I_r\) requires no transfer norm or reference ring. The single conditional information in (9) also works in (11).

To obtain (1), partition \(r-a\) into \(N\) lengths equal to the floor or ceiling of \((r-a)/N\). At \(q_i=1/2\) all are eligible by \(d\ge28\). All \(\theta_i\ge\theta\), so \(\bar\Gamma\le\Gamma_m(\theta)\). Now apply (8) and (11). By \(K_m\le2z_m\), a strict upper bound \(1/40\) on either right side suffices for \(K_m<1/20\).

For comparison to the single step of YM-R388, take \(N=1\). Both subtractions in (7) involving \(\widetilde C_r\) then have weight \(1-q\). This gives
\[
             I_r\le\Gamma_m(\theta_1)+\frac{q}{1-q} B_{\rm obs}.
                                                                    \tag{12}
\]
The affinity quantity \(\Phi_\infty\) there satisfies \(\Phi_\infty\le I_r\), by using the actual pair as trial in YM-R388 (3). For \(q=1/2,\ k\ge29\), (12) holds at \((k-1)^2/(2304t)\), which is at least \(k^2/(1440\sinh(2)t)\) since \(\sinh(2)>3\). Thus at that latter time the coefficient on the bound \(B_{\rm obs}\le z_{m-2k}-z_m\) in (12) is one. The trial method of YM-R388 also treats shorter segments and arbitrary spatial parameter \(n\). Here we use YM-R300 at the matching spatial size and its segment restrictions.

### 4. Precision and heat scales

Take \(a=\lceil r/2\rceil\). On the intended trajectories \(m=LM\) even, \(t\asymp\log M\), first hold the physical multiplier \(L\) fixed and increase the fine index \(M\). Suppose the terminal difference \(I_a-I_r\) is bounded by \(B(L)\ge0\) on the meshes of interest. The same schedule works with a bound on any of the larger quantities in (1). Put
\[
       N_L=\left\lceil\log_2(160(1+B(L)))\right\rceil,\qquad
       \theta_{\rm test}=\frac{m^2}{73728tN_L^2}.
\]
Then \(B(L)/(2^{N_L}-1)<1/80\). At fixed \(L\), the ratio of the available time in (1) to \(m^2/t\) tends to \(1/(36864 N_L^2)\), since \(r-a=\lfloor m/4\rfloor\). Thus for every sufficiently fine mesh with the bound \(B(L)\),
\[
             \Gamma_m(\theta_{\rm test})\le1/80
                         \quad\Longrightarrow\quad K_m<1/20 .
                                                                    \tag{13}
\]
For a family of fine meshes these hypotheses must hold together on that family at the chosen multiplier. No uniform exchange of the fine limit and the multiplier limit is made here. A polynomial bound on \(B(L)\) permits a time at least a constant times \(m^2/(t\log^2(2+L))\). More generally \(\log(1+B(L))=o(L)\) makes \(\theta_{\rm test}/(M^2/t)\) tend to infinity. In that case the same numerical bound on \(\Gamma_m\) at a fixed positive multiple of \(M^2/t\) would suffice at large eligible multipliers.

An absolute reference at a smaller spatial geometry can supply \(B(L)\). Write
\(K(h,n,t)=2z_h-z_{2h}\) with spatial sides \(2n\) and unchanged coupling. If
\(K(b_0 M,b_0 M,t)\le B_0\) at an eligible positive integer \(b_0M\) and \(L\ge2b_0\), then
\[
    W_a\le z_{2a}\le K(2a,m,t)
                           \le (2L/b_0-1)^3 B_0
\]
by YM-R165 (1). This is optional. A bound on the difference of informations may hold even without a bound on \(W_a\).

With no prior information bound, \(I_a-I_r\le I_1\le12(2m)^3\log(1+t)\) by the two-layer observation in YM-R301 Section 1. Briefly the two incident temporal layers give a real Gaussian channel of dimension \(24(2m)^3\) separating \(X_0\) from the other spatial slices. Its signal is \(\sqrt t\) times the sum of two copies of \(X_0\) and the two neighboring spatial fields transported into its frame, with the two summands viewed as ordered pairs. Its squared norm is at most \(24(2m)^3t\). Standard independent noise of variance one cancels the incident interactions when conditioned upon, by expanding the Gaussian square. The information upper bound follows by comparing the output to the centered Gaussian with covariance \((1+t)I\), subtracting the nonnegative output divergence. Thus \(N=\lceil4\log_2 m\rceil\) makes the last price in (1) of order \(\log(1+t)/m\) at the cost of a time of order \(m^2/(t\log^2m)\). This version tests a single earlier time. YM-R301 permits a weighted profile of returns.

### 5. A control on changing the marginal and the localized prices

The following finite transfer comparison tests the period bookkeeping alone. It has no Wilson heat input. Take \(m\) a multiple of four, \(a=m/4\), and \(n=2\lceil e^{3m/4}/2\rceil\) states in two equal clusters. Let the reference probability \(\pi\) have full support, with mass \(1/2\) per cluster. Let \(P_c\) average within each cluster with its conditional probability, and \(\Pi\) average globally. Put
\[
    \epsilon=e^{-m^2},\qquad s=1-\epsilon,\qquad u=s e^{-1},\qquad
    A=s(P_c+e^{-1}(I-P_c))+\epsilon\Pi .
\]
The kernel relative to \(\pi\) is strictly positive by the last term and nonnegative entries of the other summand. The nested orthogonal projections give eigenvalues \(1,s,u\) with multiplicities \(1,1,n-2\), respectively. In particular \(A\) is positive definite as an operator. Directly
\[
 D_j(x)=1+s^j+u^j(\pi_x^{-1}-2),\qquad
 S_j=1+s^j+(n-2)u^j .
\]
Thus \(S_m,S_{m+1},S_{2m}\to2\), \(z_{m/2}\sim m/4\), \(K_m\to\log2\). Yet the next-period slope \(m\log(S_m/S_{m+1})\) of YM-R258 goes to zero since the difference of these two traces is \(O(\epsilon+e^{-m/4})\). That slope test also needs a covariance estimate. The slope alone gives no bounded backward price over a fixed fraction of the time period in this example.

For uniform \(\pi\), \(W_a=z_{m/2}-z_m\sim m/4\). Alternatively put mass \((1-\epsilon)/2\) on one principal atom of each cluster and spread the remaining \(\epsilon\) uniformly among the other atoms. The total \(\rho_m\)-probability of those other atoms is \(O(\epsilon+n e^{-m})\), by the diagonal formula. On the principal atoms \(D_{m/2}/D_m\to1\), and everywhere \(1\le D_{m/2}/D_m\le u^{-m/2}\) by termwise comparison. It follows that \(W_a\to0\). In this second case \(\rho_{m/2}\) gives probability tending to one to the other atoms while the terminal law gives probability tending to zero. Also \(D(\rho_m\Vert\rho_{m/2})\sim m/4\) by (4). Both examples can be realized on the same uniform reference by conjugating with multiplication by the square root of the reference density relative to uniform. Each diagonal acquires the same density factor for every power, so neither the probabilities nor the ratios change.

In fact the information difference tends to zero in **both** examples. Let \(c_x=\pm1\) identify the two clusters and set
\[
       H(x,y)=\mathbf1_{\{x=y\}}/\pi_x-(1+c_xc_y).
\]
Then \(A^j(x,y)=1+s^j c_xc_y+u^j H(x,y)\), and under \(\pi\otimes\pi\),
\(\mathbb E|H|\le2,\ \mathbb E H^2=n-2\). The second identity is the squared Hilbert–Schmidt norm of \(I-P_c\). For \(j=a,r\) expand \(A^j(x,y)A^{m-j}(x,y)/S_m\). In \(L^1(\pi\otimes\pi)\) the terms linear in \(H\) cost \(O(e^{-a})\) and the quadratic term costs \(O(ne^{-m})\). Replacing \(s^j,s^{m-j}\) by one and the denominator by two in the remaining term costs \(O(m\epsilon+ne^{-m})\). The limit comparison density is
\((1+c_xc_y)^2/2=1+c_xc_y\), which has information \(\log 2\). The error in total variation is \(O(e^{-m/4})\). On an alphabet of size at most \(n^2\) a total variation error \(\eta\) changes entropy by at most \(h_2(\eta)+2\eta\log n\), with \(h_2\) the binary entropy. Couple by matching the common mass, then bound either conditional entropy by recording the disagreement bit and, on disagreement, the other value. This proves the bound and permits passing to mutual information since \(\log n=O(m)\). Thus \(I_a-I_r\to0\) even for the uniform reference where \(W_a\) diverges. The small difference is compatible with persistence of the cluster label and large \(K_m\). The heat term in (1) has substantive work to do.

### 6. Optional change of the spatial geometry

Here \(k=r-a,\ m>4k\). As in YM-R366 Section 8, discrete convexity of \(z_j\) by Cauchy on consecutive spectral moments gives
\[
          z_{2m-4k}-z_{2m}\le\frac{4k}{m-4k}z_m .
\]
Indeed the average decrease on the last \(4k\) terms is at most that on the preceding \(m-4k\) terms starting at \(m\). Consequently
\[
 \begin{aligned}
 K(m-2k,m,t)-K_m
   &\ge 2(z_{m-2k}-z_m)-\frac{4k}{m-4k}z_m\\
   &\ge 2\left(\frac{1-P}{P}-\frac{2k}{m-4k}\right)z_m
                           -2\frac{1-P}{P}\bar\Gamma ,
 \end{aligned}
\]
by (8). If \((1-P)/P\ge 2k/(m-4k)\), use \(z_m\ge K_m/2\) and YM-R165 (1) to obtain
\[
 \left(1-\frac{2Pk}{m-4k}\right)K_m
 \le P\left(\frac{2m}{m-2k}-1\right)^3 K(m-2k,m-2k,t)
                           +2(1-P)\bar\Gamma .                       \tag{14}
\]
For instance let \(P=1/2,\ N=1\), \(29\le k\le m/32\). The left coefficient is at least \(27/28\), and the spatial factor is at most \((17/15)^3\). Since \((14/27)(17/15)^3<4/5\),
\[
          K_m\le \tfrac45 K(m-2k,m-2k,t)
                               +\tfrac{28}{27}\bar\Gamma .
\]
The heat input is still at the terminal geometry of this comparison. Iteration of (14) across different spatial geometries would require the corresponding heat hypotheses there. The one-ring comparisons in (1) do not require that iteration.

## Not done / not checked

GAP: The heat hypothesis of (13) is open for the ordinary Wilson law. No mesh-independent bound on the information difference or the pinned conditional information at these lengths has been obtained here. The comparison using a smaller spatial geometry also needs its own actual bare-coupling bound. The finite control tests the additive prices and the role of the correct marginal. It supplies no stochastic-time inequality for Wilson fields. There is no continuum construction or mass-gap proof in this note.

## Resume here

Check the exact correction in (6), the order of the two subtractions in (9), and the sign needed to absorb the \(\widetilde C_r\) term in (10). A useful next input would bound \(I_a-I_r\) at a mesh-independent scale together with a terminal heat estimate at the time in (13).
