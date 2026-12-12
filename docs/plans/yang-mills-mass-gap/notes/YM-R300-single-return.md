# YM-R300 | One unpinned spatial observation on the ordinary ring

## Result

Use the ordinary fundamental \(SU(2)\) Wilson probability \(\mu\) on time period \(m=2r\), spatial sides \(2m\), and coupling \(t>0\). Write \(X_j\) for the spatial field at Euclidean time \(j\), and
\[
       I_j=I(X_0:X_j),\qquad z_m=\log({\rm Tr}\,T^m/\lambda^m),
                       \qquad\lambda=\|T\|_{\rm op},
\]
where \(T\) is the projected positive Wilson transfer at this geometry. Informations are in nats. In this note \(I_j\) uses just **one** field \(X_j\) in its second argument.

Let \(k_\theta\) be the kernel relative to \(\mu\) of the heat for the full energy \(\int |df|^2d\mu\) on all original links in unit round metrics, followed by projection onto site gauge invariants. Write \(\rho\) for the marginal of \(X_0\), and \(\mu_x\) for the probability conditioned on \(X_0=x\). Define one compressed log return
\[
      H(\theta)=\int \log\!\left(
         \iint k_\theta(U,U')\,d\mu_x(U)d\mu_x(U')\right)d\rho(x).
                                                                    \tag{1}
\]
This uses stochastic heat on the **unpinned** field, with a spatial slice observed at its two ends. There is no restriction to functions even under time reflection. All spatial center sectors are retained.

Choose \(1\le a<b\le r\), \(d=b-a-1\ge9\), and \(0<q<1\). With the explicit weights of Section 4 let \(M\ge d^2/12\), \(P\le 7/d\). For \(q>P\), put
\[
          \theta=\frac{q^2 M}{24t(1-q)}\frac{q-P}{1-P}.
\]
Then
\[
 \boxed{\qquad
          (1-q/2)I_b+\tfrac q2 z_m
                \le q I_a+(1-q)H(\theta).
       \qquad}                                                      \tag{2}
\]
One may replace \(H\) here by the single-slice ensemble cost of Section 1. In particular when \(q\ge2P\), one may use the smaller heat time
\[
                       \frac{q^3d^2}{576t(1-q)} .                   \tag{3}
\]
The loss of two endpoints in \(d\) comes from the three-slice observations used in the proof. Repeated uses of (2) need just the function (1) at the corresponding times on the **same ring**.

A one-sided sequence of slices on a ring has a non-Markov marginal. We pay its exact relative entropy against a first-order Markov law. The same cost pays both the gradient estimate at an optimizing ensemble and the reduction to observations of individual slices. The physical input combines that cost with the information of a whole arc by a cancellation of two transfer terms. No angular estimate at a fixed Gaussian amplitude is required.

## Labels

**conjectured**. Paper argument using the entropy comparison of YM-R271, the ensemble method of YM-R283, the one-sided transfer bookkeeping of YM-R296 and the two incident Gaussian observations of YM-R297. All non-Markov error terms and the weight schedule are derived below. No numerical measurements, formal replay, or claim of a physical mass gap.

## Evidence

### 1. The observed entropy cost and the true arc

A finite label \(A\) and a full field \(U\) have a joint law with field marginal \(\mu\). Write \(\pi_\alpha>0\) for the label probabilities and \(h_\alpha\) for the conditional field densities relative to \(\mu\), so \(\sum_\alpha\pi_\alpha h_\alpha=1\) almost everywhere. For a list \(S\) of field variables put \(D(S)=I(A:S)\), and let \(D=I(A:U)\). Use
\[
  \bar E=\sum_\alpha\pi_\alpha\int|d\sqrt{h_\alpha}|^2d\mu,\qquad
  \Gamma(\theta)=\sup\{D(X_0)-\theta\bar E\}
\]
over finite ensembles with smooth positive site-gauge-invariant densities. By time translation and YM-R271 (1),
\[
         D(X_i)\le\theta\bar E+\Gamma(\theta),\qquad
                    0\le\Gamma(\theta)\le H(\theta) .               \tag{4}
\]
In applying that result the two coordinate sets are the spatial slice and its complement. Both are preserved by site gauges acting by product isometries. The smooth strictly positive finite Wilson density satisfies its heat hypotheses. Its fiber term cancels the label dependence by the pointwise ensemble mean, and conditional Jensen gives (1). Averaging the heat over site gauges therefore suffices. We use no invariance of the label under time translation or reflection.

Let \(\ell=b-a=d+1\). For \(0\le i\le d+1\) denote \(X_{a+i}\) by \(x_i\), and for \(0\le i\le d\) the temporal layer joining \(x_i,x_{i+1}\) by \(G_i\). Include these layers in the arc \(W=(x_0,G_0,\ldots,G_d,x_{d+1})\), with all intervening slices. Let \(P_W\) be its true law. Define \(Q_W\) as the stationary Markov path with the true initial slice marginal and the true one-step conditional law of \((G_i,x_{i+1})\) given \(x_i\). For a reverse step use the inverse temporal layer. Under \(Q_W\), revealing any contiguous initial block and then revealing the rest one edge at a time outward uses these forward or reverse one-step kernels. This follows by factoring the line Markov density and using the stationary reverse transition. Time reversal of the Wilson law gives the same kernel in the reversed orientation.

Use the notation of YM-R296 with
\[
 \begin{aligned}
   L_n &= \mathbb E_m\log T^n(X_0,X_n),\qquad X_m=X_0,\\
   g_n &=L_n-L_{n+1}+\log\lambda\quad(1\le n<m),\\
   C_j &=\sum_{n=j}^{m-1}g_n=L_j-L_m+(m-j)\log\lambda
                                            \quad(1\le j\le m).
 \end{aligned}
\]
Here \(T^n\) denotes a kernel power and \(C_m=0\). By YM-R296 (4)–(5), \(g_n\) decreases and is nonnegative. In detail, \(g_n-g_{m-1}=I(X_1:X_{n+1}\mid X_0)\) by the bridge densities. Conditional data processing gives monotonicity, and \(g_{m-1}\) is the mean one-step divergence from the positive top-eigenfunction transition. In particular
\[
 I_j=z_m+C_j+C_{m-j},\qquad I_j\ge I_{j+1}\quad(1\le j<r).
                                                                    \tag{5}
\]
Indeed the two-slice density is \(T^j(x,y)T^{m-j}(y,x)/{\rm Tr}\,T^m\) with marginals \(T^m(x,x)/{\rm Tr}\,T^m\).

Our reference error is
\[
     \mathcal A=D(P_W\Vert Q_W)=C_{m-\ell}-\ell g_{m-1}\ge0 .        \tag{6}
\]
To check this, the conditional temporal layers given neighboring slices are the same in both laws and independent given all the slices. Cancel them. The log true arc density has mean \(\ell L_1+L_{m-\ell}-\log {\rm Tr}\,T^m\). The log Markov density has mean \(L_m-\log {\rm Tr}\,T^m+\ell(L_1+L_{m-1}-L_m)\). Subtraction gives (6). The comparison is always against the true arc. The optimization below keeps \(P_W\) as its marginal.

### 2. Gaussian cuts centered at individual slices

For \(1\le i\le d\) use the triple and its outside variables
\[
   T_i=(x_{i-1},G_{i-1},x_i,G_i,x_{i+1}),\qquad
   O_i=(x_{i-1},G_{i-1},G_i,x_{i+1}).
\]
Here \(T_i\) is a list, distinct from the transfer \(T\). With the spatial site action \((g\cdot x)_{uv}=g_u x_{uv}g_v^{-1}\), set
\[
    V_i=(x_i,x_i),\qquad
    W_i=(G_{i-1}^{-1}\cdot x_{i-1},G_i\cdot x_{i+1}),\qquad
    Z_{i,s}=\sqrt t(e^s V_i+e^{-s} W_i)+N ,
\]
in real quaternion coordinates with standard Gaussian noise \(N\), independent of the field and label. Only one observation is used at a time. The reference interaction between \(x_i\) and its exterior is a constant times \(\exp(t V_i\cdot W_i)\), with the magnetic weights internal to the two parts. Hence the Gaussian cancellation of YM-R297 makes \(x_i\) independent of its whole exterior given \(Z_{i,s}\) under the reference law. This is a statement about the **field marginal** even when the label is present.

For arbitrary finite ensembles, let \(r_{\alpha,i,s}\) be the density of \(Z_{i,s}\) given label \(\alpha\), relative to its reference law. Write
\[
 \begin{aligned}
   d_i(s)&=I(A:Z_{i,s}),\qquad
   J_i(s)=\mathbb E|\nabla_z\log r_{A,i,s}(Z_{i,s})|^2,\\
   L_i^{\rm in}&=D(T_i)-D(x_i),\qquad
   L_i^{\rm out}=D(T_i)-D(O_i).
 \end{aligned}
\]
The two charges are nonnegative. We need both because the label may depend on the entire field. In general it is not separated from one bank.

For completeness define \(A_i(s)=I(A:Z_{i,s},O_i)\), \(B_i(s)=I(A:Z_{i,s},x_i)\). One has
\[
    J_i(s)\le2[A_i'(s)-B_i'(s)],\qquad
    A_i'\ge0,\quad B_i'\le0,\qquad
    \int_{\mathbb R}J_i(s)\,ds\le2(L_i^{\rm in}+L_i^{\rm out}).     \tag{7}
\]
Indeed the score is the sum of the differences in the conditional means of \(V_i,W_i\) with and without the label at fixed observation, with their respective signal multipliers. For the first difference add \(O_i\) to the conditioning. The reference predictor stays unchanged by separation, so conditional Jensen bounds the original squared mean difference by the new one after averaging. Now the second signal is known. Subtract its shift and apply the conditional Gaussian derivative in YM-R297 Section 1. The first squared difference times \(t e^{2s}\), after the additional conditioning, averages to \(A_i'(s)\). Reversing the roles gives \(-B_i'(s)\) for the second term. The squared sum inequality proves the first part of (7). The interval bounds
\[
         D(O_i)\le A_i(s)\le D(T_i),\qquad
         D(x_i)\le B_i(s)\le D(T_i)
\]
give the integral. These bounds require only the Gaussian information derivative at signal-to-noise ratios \(te^{2s},te^{-2s}\). The second endpoint as \(s\to-\infty\) may see only \(W_i,x_i\), so we use the upper bound by \(D(T_i)\) without requiring equality. All amplitudes in compact ranges permit differentiation by Gaussian tails and bounded signals. This proof uses the marginal separation and makes no Markov assumption about the ensemble.

Choose \(s_0=\tfrac14\log 13\) and the density
\[
     w(s)=\frac{\operatorname{sech}^2(s-s_0)}{2\tanh 2}\,
                         {\bf1}_{|s-s_0|\le2}.
\]
For \(z\ge0\) write \(W_0(z)=\int_{s_0+z}^\infty w(s)\,ds\). At the two end centers \(i=1,d\) use \(w_i(s)=4W_0(|s-s_0|)w(s)\), at the others \(w_i=w\). The two end densities have mass one since \(W_0(0)=1/2\) and \(w\) is symmetric about \(s_0\). Put \(\Phi_i=\int w_i(s)d_i(s)\,ds\) and
\[
      c_i=\int (w_i/w)^2 J_i(s)\,ds ,
\]
with ratio zero off the support. For interior indices use (7). At either end we have the separate bound
\[
                    c_i\le16(D(T_i)-\Phi_i).                       \tag{8}
\]
To see it put \(\varphi(s)=2W_0(|s-s_0|)^2\). It vanishes at \(s_0\pm2\), so no boundary terms appear. Its absolute derivative is \(w_i\) almost everywhere and \((w_i/w)^2=8\varphi\). Integrate (7) against \(8\varphi\), using \(\int\varphi A_i'=\int\varphi'(D(T_i)-A_i)\). Retain only the left half, where \(\varphi'\ge0\), and bound \(A_i\) below by \(d_i\). The corresponding estimate for \(-B_i'\) uses only the right half. These two parts give (8).

### 3. Charging either orientation under arbitrary labels

Use \(E_j^+=(G_j,x_{j+1})\) for a forward edge seen from \(x_j\), and \(E_j^-=(x_j,G_j)\) for the same edge seen from \(x_{j+1}\) in reverse. Inversion of the layer on reversal is a bijection and immaterial for information. Define \(f_j\) as the larger of
\[
     I(A:E_j^+\mid x_j),\qquad
     I(A:E_j^+\mid x_j,E_{j-1}^-)
\]
and \(b_j'\) as the larger of
\[
     I(A:E_j^-\mid x_{j+1}),\qquad
     I(A:E_j^-\mid x_{j+1},E_{j+1}^+),
\]
omitting any test with an index outside \(0,\ldots,d\). The prime on \(b_j'\) labels the reverse charge. The chain rule gives
\[
 \begin{aligned}
    L_i^{\rm in}&\le f_i+b_{i-1}',\\
    L_i^{\rm out}&\le\min(f_{i-1}+f_i,\ b_{i-1}'+b_i').
 \end{aligned}                                                     \tag{9}
\]
For example the first bound reveals the left edge first from \(x_i\), then the right with the left in the conditioning. For the second, replace \(D(O_i)\) by \(D(x_{i-1})\) or \(D(x_{i+1})\), and reveal the two edges in that order.

Reveal \(T_i\) first, then the rest of the arc \(W\) one edge at a time outward in either order. The divergence of the true joint law of \((A,W)\) from its label marginal times \(Q_W\) is \(D(W)+\mathcal A\le D+\mathcal A\). The initial cost is \(D(T_i)+D(P_{T_i}\Vert Q_{T_i})\ge D(T_i)\), with the second term the field-only marginal divergence. Each later reveal uses a Markov conditional under \(Q_W\). For example, let \(\mathcal H\) be the already revealed field variables and reveal \(E_j^+\) to the right. The reference transition \(K\) depends only on \(x_j\). For either choice \(S=x_j\) or \(S=(x_j,E_{j-1}^-)\) included in \(\mathcal H\), the divergence term is at least
\[
 \begin{aligned}
    \mathbb E D(\Pr(E_j^+\mid A,S)\Vert K(x_j,\cdot))
       &= I(A:E_j^+\mid S)
          +\mathbb E D(\Pr(E_j^+\mid S)\Vert K(x_j,\cdot))\\
       &\ge I(A:E_j^+\mid S)
 \end{aligned}
\]
by conditional convexity. Both choices are available since the initial triple has two edges. This pays their maximum \(f_j\) at once. The reverse argument is identical. Hence
\[
   D-D(T_i)+\mathcal A
            \ge\sum_{j\ge i+1} f_j+\sum_{j\le i-2} b_j'.            \tag{10}
\]
All sums in (10) run over the arc edges only. In particular the error \(\mathcal A\) is paid once for the reveal order, independently of the number of steps.

Take any positive probabilities \(p_1,\ldots,p_d\), and write
\[
       \Phi=\sum_i p_i\Phi_i,\quad \Delta=D-\Phi,\qquad
       P_i^-=\sum_{h<i}p_h,\qquad P_i^+=\sum_{h>i}p_h
\]
with \(1\le h\le d\) in both sums. Averaging (10) gives
\[
 \boxed{\quad
 \Delta+\mathcal A\ \ge\
   \sum_i p_i(D(T_i)-\Phi_i)
      +\sum_{j=0}^d (P_j^- f_j+P_{j+1}^+ b_j').
 \quad}                                                            \tag{11}
\]
Each term on the right is nonnegative.

### 4. Global weights and the single-slice reduction

Set
\[
 \begin{aligned}
   a_1'&=3/8,\qquad S_l'=\sum_{h=1}^l a_h',\qquad
           a_{l+1}'=\sqrt{S_l'},\qquad n_i=\min(i,d+1-i),\\
   M&=\sum_{i=1}^d a_{n_i}',\qquad p_i=a_{n_i}'/M,\qquad
   P=\max_{i\ {\rm even}}p_i+\max_{i\ {\rm odd}}p_i .
 \end{aligned}
\]
These primed numbers are scalar weights, unrelated to the transfer traces \(S_j\). For \(l\ge1\),
\[
                  l^2/6\le S_l'\le(l+1)^2/4 .
\]
The upper bound follows by induction in \(S_{l+1}'=S_l'+\sqrt{S_l'}\). For the lower bound check \(l=1,2,3\) directly, then use \(l/\sqrt6\ge(2l+1)/6\) for \(l\ge3\). In particular \(S_3'>1\). With \(M=2S_l'\) for \(d=2l\) and \(M=2S_l'+\sqrt{S_l'}\) for \(d=2l+1\), we get \(M\ge d^2/12\) at the stated \(d\). Since \(a_j'\le j/2\), we also have \(P\le(d+1)/(2M)\le7/d\). The weights are symmetric and increase toward the middle.

We claim
\[
                      \sum_i p_i^2 c_i\le
                         \frac6M(\Delta+\mathcal A).                \tag{12}
\]
At either end \(16p_i^2=6p_i/M\), so (8) is covered by the first sum in (11). For interior \(i\),
\[
               M p_i^2=\min(P_i^-,P_i^+).
\]
Thus \(M p_i^2 L_i^{\rm in}\) is paid by the two terms with indices \(f_i,b_{i-1}'\) in (11), with no repetition of either type across \(i\). To cover \(L_i^{\rm out}\), for \(i<(d+1)/2\) use \(b_{i-1}'+b_i'\). The coefficients \(P_i^+,P_{i+1}^+\) are both at least \(M p_i^2\), by symmetry and \(d-i-1\ge i-1\). For \(i>(d+1)/2\) use \(f_{i-1}+f_i\) by reflection. At a single central index \(i=(d+1)/2\) use the mean of those two bounds. The smaller coefficient on each side is \(S_{i-2}'/M\), which is at least \(S_{i-1}'/(2M)=M p_i^2/2\) since \(i\ge5\) and \(S_{i-2}'\ge1\). For a fixed \(j\), the outside charges using either \(f_j\) or \(b_j'\) can only come from centers \(j,j+1\). The inside charge uses \(f_j\) at \(j\) and \(b_j'\) at \(j+1\). Each directed edge charge now occurs at most twice for the outside bound, so (9) and the factor two of (7) cost at most \(2(1+2)/M\) times the second sum in (11). This proves (12).

Next we show that for a probability average \(\bar D_1\) of single-slice quantities \(D(x_i)\), with weights depending only on \(d\),
\[
               \Phi\le P(D+\mathcal A)+(1-P)\bar D_1.              \tag{13}
\]
Separate the centers by parity. In either parity class each nonempty strict superlevel set of the \(p_i\) is a string in steps of two. Consecutive triples in the string meet in exactly one spatial slice. For any such string \(\mathcal I\) we have
\[
              \sum_{i\in\mathcal I}\Phi_i
                      \le D+\mathcal A+
                    \sum_{i,i+2\in\mathcal I}D(x_{i+1}).
\]
Indeed \(\Phi_i\le D(T_i)\). Reveal the first triple, then each new two-edge block from its common spatial slice with the previous triple. Under \(Q_W\) the transition depends only on this common slice. The first block costs at least \(D(T_i)\), each next one at least \(D(T_{i+2})-D(x_{i+1})\) by conditional convexity as in Section 3. The total divergence is at most \(D+\mathcal A\) by projection. Integrating over the two superlevel thresholds gives the coefficient \(P\) on \(D+\mathcal A\). In each string the number of common slices is one less than its length, so their integrated weights sum to \(1-P>0\). Equivalently the weight on \(x_{i+1}\) is \(\min(p_i,p_{i+2})\) before normalization. For each unimodal parity list these minima sum to its total weight minus its maximum. Normalizing gives (13). No new peak at each interior boundary of the segment was needed.

### 5. An input optimizer on the true field

Fix positive label priors. Maximize \(\Phi-qD\) over all ensembles with those priors, site-gauge-invariant likelihoods and field marginal \(\mu\). We detail the optimization because both (11) and (13) use the **true** field marginal. The feasible joint laws are weakly compact on a finite label set times a compact field, and their likelihoods are bounded by \(1/\pi_\alpha\). The output divergences in \(\Phi\) are continuous for weak convergence, since the Gaussian shifts are bounded on the compact amplitude interval and the log ratios have uniform at most linear growth in the observation there. For shifts bounded by \(R_0\), the densities relative to standard Gaussian are between \(e^{-R_0|z|-R_0^2/2}\) and \(e^{R_0|z|}\). This bounds absolute log ratios by \(2R_0|z|+R_0^2/2\) with a common integrable Gaussian majorant after weighting. The entropy penalty is lower semicontinuous before multiplying by \(-q\). There is a maximizer.

For its likelihoods put
\[
   F_\alpha(U)=\sum_i p_i\int w_i(s)\,
                   \mathbb E_N\log r_{\alpha,i,s}(Z_{i,s})\,ds .
\]
The averaging is over the new Gaussian only, with the field fixed. These functions are bounded and smooth on the compact manifold for each fixed problem. This follows by differentiating the shifted Gaussian convolution of the log ratio. They are site-gauge-invariant by equivariance of the observations and isotropy of the noises. The duplicate central signal uses one common transformation on both arms.

Every competing ensemble has benefit at least the expectation of \(F_A\) under that ensemble, with equality for the maximizer. The difference is the averaged divergence between its output laws and the maximizing output laws. Therefore the maximizer also maximizes the linearized benefit minus the same entropy penalty. It has densities
\[
             h_\alpha(U)=\frac{\exp(F_\alpha(U)/q+b_\alpha)}
                      {\sum_\beta\pi_\beta\exp(F_\beta(U)/q+b_\beta)} .
                                                                    \tag{14}
\]
In fact minimize the integral of the log denominator minus \(\sum\pi_\alpha b_\alpha\). On the hyperplane of zero prior mean this is coercive by the largest \(b_\alpha\), and differentiation gives the individual normalizations. The denominator gives the field marginal pointwise. The deficit for any other ensemble in the linearized problem is \(q\) times its averaged input divergence relative to these densities, proving (14). In particular the optimizer has smooth positive invariant densities as required for (4).

We bound gradients on all original links, including temporal ones. For any full tangent \(\xi\),
\[
   \sum_i|dV_i(\xi)|^2\le2|\xi|^2,\qquad
   \sum_i|dW_i(\xi)|^2\le26|\xi|^2 .
\]
Indeed a transported link derivative has norm at most \(a+b+c\) for its spatial variation \(a\) and endpoint temporal variations \(b,c\). The square is at most \(13(a^2+(b^2+c^2)/6)\) by Cauchy. Every temporal site touches six spatial links in a layer. Each temporal layer appears at most twice, once inverted, and each spatial layer at most twice in the transported lists. Multiplication and inversion preserve the unit round norms. Consequently, with the observation noise fixed,
\[
        \sum_i\int w(s)^2 |d Z_{i,s}(\xi)|^2ds
                 \le t Q |\xi|^2,\qquad
        Q=\int 2 w(s)^2(e^s+\sqrt{13}\,e^{-s})^2ds
                     =4\sqrt{13}/\tanh 2<16.
\]
Here the first inequality uses the triangle inequality in the direct sum over centers. The last bound follows from \(e^4>21\), which gives \(\tanh2>10/11>\sqrt{13}/4\).

In the derivative of \(F_\alpha\), put \(w\) on the signal variation and \(p_iw_i/w\) on the Gaussian score. Cauchy and integration over the optimizing label and field yield
\[
           \sum_\alpha\pi_\alpha\int |dF_\alpha|^2 h_\alpha\,d\mu
                        \le tQ\sum_i p_i^2 c_i .
\]
Differentiating (14) subtracts the pointwise posterior mean of \(dF_\alpha\). Dropping that variance improvement and using (12) gives
\[
       \bar E\le\frac{tQ}{4q^2}\sum_i p_i^2 c_i
                        \le\frac{24t}{q^2 M}(\Delta+\mathcal A).
                                                                    \tag{15}
\]
This is the gain of order \(d^2/t\). No regularity of a prescribed physical partition of a slice is used in this bound.

For \(q>P\), simple algebra in (13) gives at the optimizer
\[
   \Phi-qD
       \le (1-q)\bar D_1
             -\frac{q-P}{1-P}(\Delta+\mathcal A)+q\mathcal A .
\]
Indeed \((1-P)(D-\bar D_1)\le\Delta+P\mathcal A\). Substituting (15) and the time in the Result, and using (4) for each term of the single-slice average, proves
\[
                     \max(\Phi-qD)\le
                         (1-q)\Gamma(\theta)+q\mathcal A.           \tag{16}
\]
Both appearances of the Markov error have combined to the **single** coefficient \(q\). When \(q\ge2P\) the bound on \(M\) gives (3) as a lower bound on the displayed time. The supremum \(\Gamma\) is nonincreasing in time, so the same comparison with \(\Gamma\) and then \(H\) holds at the smaller time as well.

### 6. The physical competitor and cancellation of the arc term

Take a finite partition of the site orbit of \(X_0\) in the original Euclidean time coordinates, before the relabeling \(x_i=X_{a+i}\). Let \(A\) be its label. Use its priors in Section 5, ignoring null labels. As a competitor draw the label by its true conditional probabilities given \(W\), keeping the actual field marginal. This is an invariant ensemble. Indeed the conditional probabilities are unchanged by site rotations of the arc, by invariance of the field and label. The temporal kernels are positive and the conditional law can also be written by integrating the two unobserved arms from the endpoints. The competitor has
\[
                       D=I_{\rm phys}(A:W)
                             \le I_m(X_0:W).
\]
The subscript \(m\) denotes information on the true ring. The joint law of \(A\) and each \(Z_{i,s}\) is unchanged from the physical law. In the physical law the two-armed observation separates \(x_i\) from \(X_0\), since \(1\le a<b\le r\) and the centers are strictly interior. Thus
\[
          \Phi_i\ge I_{\rm phys}(A:x_i)
\]
by data processing. This last use of separation is under the physical label law, before resampling. It needs no assumption about arbitrary competitors.

Using (16) and refining the partition gives
\[
     I_b\le \sum_i p_i I_{a+i}
         \le q\{I_m(X_0:W)+\mathcal A\}+(1-q)\Gamma(\theta).
                                                                    \tag{17}
\]
Here monotonicity is (5). For the limit, finite increasing partitions of the compact metric orbit space can generate its Borel sigma algebra. The entropies converge to the full informations by the partition characterization of relative entropy. Equivalently take conditional expectations of the bounded joint likelihoods relative to the product laws at these fixed positive separations and use bounded convergence. The full slice and its orbit have identical information with the distant slices since the joint spatial densities depend only on the separate orbits.

It remains to compute the charge in (17). Only the two endpoints of \(W\) enter the prediction of \(X_0\). From the three projected powers of lengths \(a,\ell,m-b\), the middle power cancels against the arc marginal, and
\[
 \begin{aligned}
    I_m(X_0:W)
        &=L_a+L_{m-b}-L_{m-\ell}-L_m+\log{\rm Tr}\,T^m\\
        &=z_m+C_a+C_{m-b}-C_{m-\ell},\\
    I_m(X_0:W)+\mathcal A
        &=z_m+C_a+C_{m-b}-\ell g_{m-1}\\
        &=I_a+C_{m-b}-C_{m-a}-\ell g_{m-1}.
 \end{aligned}                                                     \tag{18}
\]
In particular \(C_{m-\ell}\) cancels even though the arc was not a Markov path. Since \(b\le r\), \(C_{m-b}\le C_b\), hence \(C_{m-b}\le(I_b-z_m)/2\) by (5). This proves (2), with the further nonnegative subtraction \(q(C_{m-a}+\ell g_{m-1})\) available on its right. The stronger unsimplified estimate (17) also gives
\[
       I_b\le q\left(1+\frac{\ell}{m-2a}\right) I_a+
                                        (1-q)\Gamma(\theta).
\]
Indeed \(C_{m-b}-C_{m-a}\) sums the last \(\ell\) terms of the decreasing sequence on \([a,m-a-1]\). Their mean is no larger than the mean on that whole interval, whose sum is \(C_a-C_{m-a}\le I_a\).

### 7. Scope of the comparison

The loss in (2) is paid using the return of one unpinned spatial observation. The full heat trace can be larger. For instance the kernel under the logarithm in (1) equals the squared norm in \(L^2(\mu)\) of the conditional mean of \(k_{\theta/2}(U,\cdot)\) given the spatial slice. Modes with vanishing conditional projection onto that slice do not contribute. Lack of a cut projection in many modes does not bound the remaining diagonal or its log average. An estimate only on the first nonzero eigenvalue would not by itself control this argument.

For \(d\) proportional to \(m\) and fixed \(q\) the time in (2) is of order \(m^2/t\). One still pays \(q I_a\) and the comparison for \(q\) near one need not be a contraction. At \(b=r\) one has \(I_r\ge z_m\) and the ordinary cost \(K_m=2z_m-\log S_{2m}\le2z_m\). To force a small \(K_m\) through repeated steps one needs a heat-return bound at each used time with a total error that stays small on the required sequence. A small return divided by the spatial volume is insufficient.

## Not done / not checked

GAP: No bound on (1) at physical time scales, finite or limiting, has been proved here. The equilibrium law on the rest of the field enters both conditional copies. Replacing it by an isolated slice law, a deterministic pin, an independently chosen extension or an assumed count of long modes would change the test. No physical seed or mass-gap conclusion is asserted.

## Resume here

Check (10) with either orientation, then the parity superlevel sets in (13) and the cancellation in (18). For further analysis the required observable is the single compressed log diagonal in (1), or the possibly smaller ensemble cost in (4), always at the same bare coupling and on the original full field.
