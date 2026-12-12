# YM-R283 | A nonlinear Gaussian estimate paid by the lost information

## Result

Use one ordinary four-dimensional fundamental \(SU(2)\) Wilson ring of time length \(m=2r\ge4\), spatial sides \(2m\), coupling \(t>0\) and law \(\mu\). Let \(C_i\) be the spatial fields at times \(i,-i\), with a single spatial field at each of \(0,r\). Let \(A\) be a finite label drawn from \(C_0\), independently of the rest given \(C_0\). Define \(I_i(A)=I(A:C_i)\) in nats. Use the gradient energy on **all** original links with product unit round metrics, restricted to the site-gauge-invariant sector even under reflection about zero.

For \(0\le u<v\le r\), write \(d=v-u\), \(0<q<1,\ Q_0=63/25\). There are explicit masses \(M_d\ge d^2/20\) with \(M_d/d^2\to1/8\), defined in Section 3. Let
\[
 \Gamma(\theta)=\sup\{\bar D-\theta\bar E\},\qquad
 \bar D=\sum_a\pi_a{\rm Ent}_\mu h_a,\qquad
 \bar E=\sum_a\pi_a\int |d\sqrt{h_a}|^2d\mu ,
\]
over finite ensembles of smooth positive invariant even probability likelihoods \(h_a\), with positive priors summing to one and pointwise \(\sum_a\pi_a h_a=1\). Then
\[
 \boxed{\quad
  I_v(A)\le q I_u(A)+(1-q)\,
       \Gamma\left(\frac{2q^2 M_d}{(1-q)t Q_0}\right) .
 \quad}                                                             \tag{1}
\]
One may restrict the supremum to the priors of \(A\). For \(u\ge1\) one may replace \(I_i(A)\) by \(I(C_0:C_i)\) using the unrestricted supremum. No positive lower bound on \(qd\) is required.

The factor \(1/(1-q)\) inside the time is important. If the ring satisfies the log-Sobolev inequality \({\rm Ent}(f^2)\le C\int |df|^2d\mu\) on this sector, then (1) gives contraction at **every** finite \(C>0\), with no additive remainder. This is a finite inequality, without a claimed estimate of \(C\). There is also a version using only the return of the full heat compressed to a single middle level when \(q>1/2\), or to a fixed number of interior levels for any fixed \(q\). The full heat, including temporal variations, is unchanged.

## Labels

**conjectured**. Paper argument. The Gaussian separation and derivative comparison use YM-R216 and the simultaneous adjusted tangent norm of YM-R273. Merged levels use the frame choice of YM-R280, recalled below. The pointwise prior mean is as in YM-R227. Compare YM-R275 Section 6 for tapering, and YM-R271 for charging observed variables. Here we bound the full nonlinear energy by the deficit between the cost of an input and the information in a randomized Gaussian cut, even at the two end cuts. No numerical run or formal replay.

## Evidence

### 1. A cut and its two conditional scores

Use probability Haar and face price \(1-\operatorname{ReTr}(U_p)/2\) in the Wilson exponential. Number the \(d\) cuts starting at zero. At cut \(i\) put \(j=u+i\), orient the two temporal layers \(G_j\) outward, and consider the local triple
\((C_j,G_j,C_{j+1})\). Its two lists of \(6V\) unit quaternions, \(V=(2m)^3\), are
\[
 (X_i,Y_i)=
 \begin{cases}
  (G_0^{-1}\cdot C_0,C_1),& j=0,\\
  (C_j,G_j\cdot C_{j+1}),& j>0 .
 \end{cases}
\]
The site action on a spatial link \(x_{ab}\) is \(g_a x_{ab}g_b^{-1}\). Duplicate the spatial list before transport at a merged level. At \(j=0\) include \(G_0\) with the inner variables and otherwise include \(G_j\) with the outer variables. The reference law factors into two internal weights and the single interaction \(\exp(t X_i\cdot Y_i)\) up to a constant, as follows by expanding the temporal faces crossing the cut. With a fresh independent real standard Gaussian \(N\) in the ambient space observe
\[
                Z_{i,s}=\sqrt t(e^s X_i+e^{-s}Y_i)+N .
\]
The Gaussian cancels the interaction. Given \(Z_{i,s}\) the two sides of the cut are independent under the reference law. All observations are used one at a time.

Take any full input law \(\nu\ll\mu\) of finite divergence \(D\). Let \(D_i\) be its divergence on the level \(C_{u+i}\), \(D_{[i]}\) that on the local triple, and \(d_i(s)\) that on the output \(Z_{i,s}\). All divergences are relative to the corresponding reference marginals. Write \(r_{i,s}\) for the output likelihood and
\[
  L_i=D_{[i]}-D_i,\quad R_i=D_{[i]}-D_{i+1},\quad
  J_i(s)=\mathbb E_{\nu,N}|\nabla\log r_{i,s}(Z_{i,s})|^2 .
\]
For the next calculation suppress \(i\). Split the triple into variables \(U,V'\) according to the inner and outer assignment above. Write \(a(s)\) for the divergence of \((Z_s,V')\) and \(b(s)\) for the divergence of \((Z_s,U)\). Then
\[
 \begin{aligned}
  J(s)&\le2(a'(s)-b'(s)),\qquad a'\ge0,\quad b'\le0,\\
  d_i(s)&\le a(s),b(s)\le D_{[i]},\\
  \int_{\mathbb R} J_i(s)\,ds&\le2(L_i+R_i).
 \end{aligned}                                                      \tag{2}
\]
Both \(a,b\) are continuously differentiable in \(s\). After conditioning on the extra variable the signal is bounded uniformly on compact amplitude intervals. The conditional posterior-mean derivatives of the divergences are continuous there by dominated convergence against the Gaussian tails, with bounds independent of the conditioning variable. The marginal divergence of that extra variable is finite and constant. This permits integration by parts below.

Indeed the output score is the sum of the two differences of posterior means of \(X,Y\), multiplied by their respective amplitudes. For the first, condition also on \(V'\) by Jensen. The reference predictor does not change by conditional independence, and the known shift involving \(Y\) can be subtracted. At fixed \(V'\) this is a Gaussian channel with amplitude \(\sqrt t e^s\). Its relative entropy derivative with respect to \(s\) equals the mean squared difference of posterior means times the squared amplitude. This follows by differentiating the translated normal density, integrating by parts against the log ratio, and using the output score formula. In detail for amplitude \(c=e^s c_0\) the derivative of either density \(p\) is \(-{\rm div}(p\,c\,\mathbb E[X\mid Z])\). Substitution into the entropy derivative pairs the score with the difference of the two velocity fields, which here is the score itself. The signal is bounded, so on compact intervals differentiation and integration by parts follow from Gaussian tails, uniformly in the conditioning parameter. The chain rule for the fixed \(V'\) marginal now gives \(a'(s)\). For the second term condition on \(U\) and reverse \(s\), giving \(-b'(s)\). Use the squared sum inequality. The marginal divergences of \(V'\) and \(U\) are at least \(D_{i+1},D_i\), respectively. Integrating (2) first on bounded intervals and using the upper bound \(D_{[i]}\) proves its last line. There is no conditional independence hypothesis on \(\nu\).

### 2. A different amplitude average at an end

Let \(w\) be the even compactly supported probability weight of YM-R273 Section 3. For \(s\ge0\) put \(W(s)=\int_s^\infty w(a)\,da\), and set
\[
  \phi(s)=2W(|s|)^2,\qquad w_b(s)=4W(|s|)w(s).
\]
Thus \(\phi(0)=1/2\), \(|\phi'|=w_b\) almost everywhere, and \(w_b\) integrates to one. For a single cut put \(\Phi_b=\int w_b(s)d_i(s)\,ds\). A second estimate from (2) is
\[
  \boxed{\quad
    \int (w_b/w)^2 J_i(s)\,ds
        =8\int\phi(s) J_i(s)\,ds\le16(D_{[i]}-\Phi_b) .
  \quad}                                                            \tag{3}
\]
Use the multiplier \(4W(|s|)\) for the displayed ratio, also at the zeros of \(w\). For the positive derivative,
\[
 \int\phi a'=\int\phi'(D_{[i]}-a)
            \le\int_{s<0} w_b(s)(D_{[i]}-d_i(s))\,ds .
\]
For \(-b'\) the analogous upper bound uses \(s>0\), with no overlap of the two charges. This proves (3). Dropping all knowledge of the conditional divergence after observing \(Z_s\) would leave only the last line of (2).

Use \(w_i=w_b\) on the first and last cut of the segment, just once for a singleton, and \(w_i=w\) on the others. Put
\[
  \Phi_i=\int w_i(s)d_i(s)\,ds,\qquad \Phi=\sum_i p_i\Phi_i,\qquad
  F_\nu=\sum_i p_i\int w_i(s)\mathbb E_N\log r_{i,s}(Z_{i,s})\,ds
\]
with cut probabilities \(p_i\) specified below. For invariant even input \(\nu\) the tangent adjustment of YM-R273 (3) gives
\[
 \int |dF_\nu|^2d\nu
       \le t Q_0\sum_i p_i^2 c_i,\qquad
 c_i=\begin{cases}
 16(D_{[i]}-\Phi_i),& i=0\text{ or }i=d-1,\\
 2(L_i+R_i),&\text{otherwise}.
 \end{cases}                                                        \tag{4}
\]
Here the differential of an observation in a fixed unit field tangent, adjusted by a simultaneous rotation of both lists in their common frame, has summed squared norm integrated against \(w^2\) at most \(tQ_0\). To apply that estimate, keep \(w\) on the adjusted signal derivative in Cauchy and put \(p_i w_i/w\) on the likelihood score. This accounts for the square in (3). Invariance under independent common site rotations in the two arms follows from the independent frame slices \(C_j\) for \(j>0\), or \(C_1\) at zero. It is the Gaussian **average** whose derivative along a simultaneous rotation vanishes. At zero exchange the lists and replace \(s\) by \(-s\) in the tangent calculation. Temporal inversion preserves lengths. An interior spatial tangent enters only the crossing to its left and that to its right. At a merged endpoint the spatial tangent enters twice in the one incident crossing. The two distinct frames needed by the end adjustments exist since \(r\ge2\). Each temporal tangent enters only once, so the same matrix bounds of YM-R273 (4)–(6) apply. The full-field derivative is used throughout.

### 3. Charging the loss on a path

For \(i=0,\ldots,d-1\), put \(n_i=\min(i+1,d-i)\). Define
\[
 a_1=1/8,\qquad a_{l+1}=\sqrt{\sum_{h=1}^l a_h},\qquad
 M_d=\sum_i a_{n_i},\qquad p_i=a_{n_i}/M_d .
\]
For any input, the Markov reference gives
\[
 D-D_{[i]}\ \ge\ \sum_{h<i} R_h+\sum_{h>i} L_h .                    \tag{5}
\]
Indeed project to the segment with its crossings, reveal the triple at \(i\) first, and add edges successively outward. The reference conditional law of the next edge and new level uses only the preceding level. By convexity, the input's next conditional divergence can only decrease when conditioned on just that level instead of the full past. This also covers the duplicated end lists since the levels themselves use a single field at each merged endpoint.

Write \(\Delta=D-\Phi\). Average (5) with \(p_i\), retaining also \(\sum_i p_i(D_{[i]}-\Phi_i)\). In particular
\[
 \Delta\ \ge\
 \sum_i\left[
     \left(\sum_{h<i}p_h\right)L_i+
     \left(\sum_{h>i}p_h\right)R_i+
                         p_i(D_{[i]}-\Phi_i)\right].
\]
At every interior cut the smaller cumulative probability equals \(a_{n_i}^2/M_d=M_dp_i^2\), including at the center of an odd list. At an end \(16p_i^2=2p_i/M_d\). Thus the two different charges of (4) give
\[
       \sum_i p_i^2 c_i\le \frac{2}{M_d}\Delta,\qquad
       \int |dF_\nu|^2d\nu\le\frac{2tQ_0}{M_d}(D-\Phi).             \tag{6}
\]
The end estimate is material even for very long segments. The corresponding one-sided cumulative probability is zero there.

For the size bounds put \(S_l=\sum_{h=1}^l a_h\). Then \(S_{l+1}=S_l+\sqrt{S_l}\) and \(S_l\ge l^2/10\) by induction since \(l/\sqrt{10}\ge(2l+1)/10\) for \(l\ge1\). Also
\[
      \sqrt{S_{l+1}}-\sqrt{S_l}
           =\big(\sqrt{1+1/\sqrt{S_l}}+1\big)^{-1}\longrightarrow1/2 .
\]
Averaging increments gives \(S_l/l^2\to1/4\). Use \(M_{2l}=2S_l\), \(M_{2l+1}=2S_l+\sqrt{S_l}\) for \(l\ge1\) and \(M_1=1/8\) to obtain the bounds stated in the Result.

### 4. Optimization with the prior mean fixed

Fix the finite positive priors of \(A\), dropping unused labels. Maximize \(\bar\Phi-q\bar D\) over invariant even probability laws with prior mean \(\mu\), with bars denoting the prior mean. Let \(B\) be the maximum. The feasible family is weakly compact and every likelihood is bounded by the reciprocal of its prior. Output divergences are continuous in the input by bounded Gaussian shifts on compact amplitude support, with Gaussian tails and common at most linear bounds on log ratios. The entropy cost is lower semicontinuous. A maximizer thus exists.

For its input laws \(\nu_a\) put \(F_a=F_{\nu_a}\). The benefit at any competing input law \(\zeta\) is at least \(\int F_a\,d\zeta\), with equality at \(\nu_a\). The difference is the mean output divergence relative to that of \(\nu_a\). Thus the maximizing family also maximizes the resulting linear benefit minus the entropy penalty. By strict concavity it is the unique maximizer of that linearized problem, and
\[
       h_a=\frac{d\nu_a}{d\mu}
        =\frac{\exp(F_a/q+b_a)}{\sum_c\pi_c\exp(F_c/q+b_c)} .
\]
To see this minimize the integral of the log denominator minus \(\sum_a\pi_a b_a\) over the constants. On the hyperplane of zero prior mean it is coercive by the largest constant, since the \(F_a\) are bounded at fixed field size. Differentiation gives individual normalization. The linearized deficit of any competitor from this family is \(q\) times its mean input divergence relative to the displayed family. The likelihoods are smooth and strictly positive by Gaussian smoothing and compact amplitude support.

Differentiation subtracts the pointwise posterior mean of the gradients of \(F_a\), so (6) gives
\[
       \bar E\le\frac1{4q^2}\sum_a\pi_a\int|dF_a|^2d\nu_a
                   \le\frac{tQ_0}{2q^2 M_d}\bar\Delta .
                                                                    \tag{7}
\]
Consequently \(B=(1-q)\bar D-\bar\Delta\) is bounded by the additive term of (1). This uses the actual loss at the maximizer. The argument constructs no direct nonlinear extension of each particular endpoint likelihood.

For \(u>0\), use as competitors the pullbacks of the physical label likelihoods on \(C_u\). They are invariant under the independent site rotations of the two slices and symmetric under swapping. This follows by integrating \(C_0\) against its assignment probabilities in the product of the two length-\(u\) projected transfer kernels and the exterior kernel. In the future of \(C_u\) the resulting joint law of the label and the segment agrees with the physical one. At \(u=0\), average the label assignment with probability Haar over the spatial site gauges of \(C_0\). This keeps the original label priors. This preserves its joint law with \(C_v\) by the separate gauge invariance of the projected endpoint transfer, and does not increase its information with \(C_0\). The averaged label is still drawn only from the initial field. For both choices the Gaussian cut separates the label from \(C_v\) conditionally under the competing joint probability, so each output information is at least \(I_v(A)\). The prior mean input divergence is at most \(I_u(A)\). Thus \(I_v(A)-qI_u(A)\le B\), proving (1). For \(u\ge1\) use finite refining partitions of \(C_0\) generating its Borel sigma algebra. Mutual information increases to its full value along these refinements by the partition characterization of relative entropy, and the unrestricted cost is independent of the partition.

### 5. A finite number of spatial observations

For a level \(j\) write \(D(C_j)\) for the divergence there. For a nonempty finite list \(\mathcal J\) put
\[
 \Gamma_{\mathcal J}(\theta)=
 \sup\left\{\frac1{|\mathcal J|}\sum_{j\in\mathcal J}\overline{D(C_j)}
                 -\theta\bar E\right\}
\]
with the same feasible ensembles as before. Suppose the step length is \(d=k l\) with \(k\ge2,\ l\ge1\), and take the \(k-1\) interior levels
\(\mathcal J=\{u+l,\ldots,u+(k-1)l\}\) in increments of \(l\). For \(q>1/k\),
\[
 \boxed{\quad I_v(A)\le q I_u(A)+(1-q)
  \Gamma_{\mathcal J}\left(
        \frac{2 q^2 k M_l}{t Q_0(1-q)}
                          \frac{kq-1}{k-1}\right).
 \quad}                                                             \tag{8}
\]
One measured pair suffices for \(k=2\). The time parameter grows without bound as \(q\uparrow1\) at fixed \(k,l,t\).

To prove this, assign equal mass \(1/k\) to each consecutive block of \(l\) cuts. Use the weights and end amplitudes of Sections 2–3 within each block. For a single input, let \(D^{(h)}\) denote its divergence on block \(h\), including both endpoint levels and every internal temporal crossing, and \(\Phi^{(h)}\) its Gaussian benefit on that block. The new benefit is \(\Phi=k^{-1}\sum_h\Phi^{(h)}\). The energy proof uses the same full tangent bound over all cuts. The squared weights in (4) now give
\[
       \int |dF_\nu|^2 d\nu
          \le\frac{2t Q_0}{k^2 M_l}\sum_h(D^{(h)}-\Phi^{(h)})
          \le\frac{2t Q_0}{k M_l}(D-\Phi).
\]
The first inequality uses (5) in each block relative to its exact reference marginal. Revealing successive blocks in their order also gives
\[
                   \sum_h D^{(h)} \le D+\sum_{j\in\mathcal J} D(C_j),
\]
since the next block shares only its initial level with the preceding variables and the reference is Markov. Projection gives \(\Phi^{(h)}\le D^{(h)}\le D\) for every \(h\), so
\[
 D-\frac1{k-1}\sum_{j\in\mathcal J}D(C_j)
                         \le\frac{k}{k-1}(D-\Phi).
\]
Substitute in \(B=(1-q)\bar D-\bar\Delta\) at the new maximizer. The coefficient still available to pay for energy is \(1-(1-q)k/(k-1)=(kq-1)/(k-1)\), giving (8).

By YM-R271 (1) on the full invariant even ring, one may bound \(\Gamma_{\mathcal J}(\theta)\) by the average over these \(k-1\) levels of the compressed log returns of YM-R273. This does not replace the full heat by the heat of an isolated slice. On a length not divisible by \(k\) one may shorten the step to \(k\lfloor d/k\rfloor\) if it is positive, then apply physical data processing at the far end. No restriction on divisibility is imposed in (1).

### 6. Consequences for entropy contraction and the number of visible labels

If \(\Gamma(C)=0\), let \(a=2M_d/(t Q_0 C)\) and take \(q=2/(1+\sqrt{1+4a})\). Then \(a q^2=1-q\), so (1) gives \(I_v(A)\le q I_u(A)\). In particular any integer length \(d\ge\sqrt{20t Q_0 C}\) gives \(a\ge2\) and permits \(q=1/2\). Iterating on disjoint consecutive segments and using data processing on the remainder gives a factor \(2^{-\lfloor(v-u)/d\rfloor}\). This statement uses a **single** invariant even log-Sobolev inequality on the actual ring. The initial information for a continuous full slice can be unbounded at \(u=0\), which is why the fixed finite label or \(u>0\) qualification matters.

There is a different use of (8) needing just one spatial observation on that ring. Take \(u=0,\ l=\lfloor r/2\rfloor,\ k=2\), so \(v=2l\) and \(I_v(A)\ge I_r(A)\). Write \(H_l(\theta)\) for the compressed average log heat return given \(C_l\), namely
\[
   \mathbb E_\mu\log
      \left\|\mathbb E_\mu[k_{\theta/2}(U,\cdot)\mid C_l]\right\|_{L^2(\mu)}^2
\]
using the invariant even heat. Its monotonicity follows by applying further heat to the conditional vector. This is an observation of two spatial fields, with all other coordinates integrated in their actual conditional law.

Suppose \(L\) is an invariant labeling of the initial slice into \(n\) equal-probability classes. Let \(\epsilon=\Pr(L(C_0)\ne L(C_r))\). Take \(A=L(C_0)\). Revealing the error flag shows that the conditional entropy of \(A\) given \(C_r\) is bounded by \(h_2(\epsilon)+\epsilon\log n\), with \(h_2\) binary entropy in nats. Hence at the time \(\theta\) of (8),
\[
                H_l(\theta)\ \ge\
             \left(1-\frac{\epsilon}{1-q}\right)\log n
                         -\frac{h_2(\epsilon)}{1-q} .               \tag{9}
\]
The same lower bound holds for \(\Gamma_{\{l\}}(\theta)\). For any fixed \(\tau>0\), choose \(q<1\) sufficiently close to one that \(\theta\ge \tau m^2/t\) for all \(m\ge8\). This is possible since \(l\ge m/5\) and \(M_l\ge l^2/20\).

In particular set \(\delta=1-e^{-2D_h}\) with \(D_h=\log(S_m/S_{m+r})\) as in YM-R264. Along any failures \(K_m\ge1/20,\ m\to\infty,\ \delta\to0\), the partition of YM-R277 (1) has \(n\ge2\) eventually, \(\epsilon\to0\) and \(|K_m-\log n|\le6\delta\). It follows that
\[
        \liminf \frac{H_{\lfloor r/2\rfloor}(\tau m^2/t)}{K_m}\ge1
                               \qquad(\tau>0\ \text{fixed}).        \tag{10}
\]
To see uniformity in the number of labels, divide (9) by \(K_m\) **before** taking the lower limit. The term \(\epsilon\log n\) need not tend to zero in absolute units. No upper bound on \(n\) is required.

For a finite version use only the binary conclusion of YM-R275 (11). With \(m\ge8,\ q=997/1000\), the time in (8) at \(k=2\) is at least \(m^2/t\) since
\[
        \frac{q^2(2q-1)}{125(1-q) Q_0}>1 .
\]
These two simultaneous estimates suffice.
\[
 \boxed{\quad
        \delta\le10^{-6},\qquad
        H_{\lfloor r/2\rfloor}(m^2/t)\le1/2
               \quad\Longrightarrow\quad K_m<1/20 .
 \quad}                                                             \tag{11}
\]
Indeed at a failure, \(\delta=0\) is excluded by simplicity of the positive top eigenvalue. For \(0<\delta\le10^{-6}\) the indicated binary label has variance at least \(2/9-33\delta\) and opposite disagreement at most \(23\delta\). Its entropy is at least \(4(\log2)(2/9-33\delta)>0.61\) by the series inequality of YM-R275 Section 2 applied to its sign mean. The binary error flag together with the opposite label determines the initial label. Its conditional entropy is at most \(h_2(23\cdot10^{-6})<276\cdot10^{-6}\) by \(h_2(e)\le e(1+\log(1/e))\) and \(\log(10^6/23)<11\). Thus (8) forces \(H_l(m^2/t)>0.61-0.092>1/2\). As in (9), one may instead impose the upper bound on \(\Gamma_{\{l\}}\) itself. The pressure threshold in (11) is a strong additional assumption.

## Not done / not checked

GAP: the tilted entropy cost or compressed heat return at the physical scale remains unbounded by these calculations. The entropy comparison is a fixed-volume implication. A physical hit would need the pressure and heat estimates along the same arbitrarily fine sequence \(m=LM\) at one fixed multiplier with the prescribed coupling. Neither the contraction at finite \(C\) nor compactness of the lattice fields gives the necessary size dependence of \(C\). No physical mass gap, continuum construction or uniqueness follows.

## Resume here

Seek an estimate for one compressed return at times longer than \(m^2/t\), or for the action of one interior observation on the normalized Gibbs likelihoods alone. Compare (10) with a direct lower bound from the time-averaged class label, keeping the number of classes variable.
