# YM-R268 | A spatial strip with both temporal arms fixed

## Result

Use the untwisted four-dimensional fundamental \(SU(2)\) Wilson law with face prices \(t(1-\operatorname{ReTr}(U_p)/2)\), \(t>0\), product probability Haar and unit round metrics. Time has even period \(m=2l\ge8\). The spatial periods are \(2m\), and \(V=(2m)^3\) is the spatial site count. Write \(I_j\) for the mutual information in nats of time zero with the two spatial slices at \(\pm j\), taking a single slice at \(l\). Fix
\[
                    1\le u<v<l,\qquad d=v-u,\qquad 0<q<1.
\]
There is an explicit law \(\eta_{u,v}\) on just \(6(d+1)V\) spatial links, with both temporal arms fixed and the exact two exterior kernels retained. It has a product round metric in these coordinates. For a normalized finite ensemble on it let \(\mathcal E\) be the prior mean square-root gradient energy, \(D\) the prior mean relative entropy, \(D_j\) the corresponding entropy after projection to level \(j\), and \(D_{j,j+1}\) the entropy on two adjacent levels. Here \(0\le j\le d\) labels distance \(u+j\). Define
\[
 \begin{aligned}
 S&=\frac1d\sum_{j=0}^{d-1}\frac{D_j+D_{j+1}}2,\qquad
 P=\frac1d\sum_{j=0}^{d-1}D_{j,j+1},\\
 J&=d(P-S),\qquad
 \Gamma_A(\theta)=\sup\{A-\theta\mathcal E\},
                        \qquad A\in\{D,S,P,(P+J)/2\}.
 \end{aligned}
\]
The supremum is over smooth positive invariant probability densities with finite positive priors of sum one and pointwise prior mean density one. Invariance uses one simultaneous spatial site action on each entire arm. The two arms have separate actions.

The following are sufficient restarts with no additive error.
\[
 \begin{aligned}
 I_v&\le q I_u+2(1-q)\Gamma_D\left(q^2d^2/(4t)\right),\\
 I_v&\le q I_u+2(1-q)\Gamma_{(P+J)/2}\left(q^2d^2/(4t)\right),\\
 I_v&\le q I_u+\Gamma_P\left(q^3d^2/(2t)\right),\\
 I_v&\le q I_u+\Gamma_S\left((q-1/d)q^2d^2/(2t)\right)
                                         &&(qd>1).
 \end{aligned}                                                       \tag{1}
\]
In the last line the entropy terms involve only individual levels, each a pair of spatial slices. Their gradients are still charged on the whole spatial strip. All the right sides can be tested on one common larger strip strictly between the two merging layers. Section 5 improves the first time in (1) by balancing the separate cuts. The required entropy estimates in the physical regime remain open.

## Labels

**conjectured**. Paper calculation. YM-R180 and YM-R187 use a single unprojected crossing with projected exterior weights. YM-R216 gives the Gaussian information estimate and YM-R227 the fixed-mean optimization, the physical restart and the localization in its Section 6 with crossing temporal links present. YM-R251 uses the spatial factor \((e^s+e^{-s})^2\) in another test. Here we work on the simultaneous spatial lift itself and retain directional conditional entropies of adjacent levels. No measurement or formal replay.

## Evidence

### 1. Exact law and the role of the boundary

Write \(B(x)\) for the magnetic half weight on a spatial field \(x\), the exponential of minus one half the sum of the spatial face prices. With \(x,y\) represented as lists of unit quaternions set
\[
 D_{\rm tem}(x,y)=B(x)e^{t(x\cdot y-3V)}B(y),\qquad
 T(x,y)=\int D_{\rm tem}(x,g\cdot y)\,dg .
\]
The site action on a link is \((g\cdot y)_{ab}=g_a y_{ab}g_b^{-1}\), and \(dg\) is product probability Haar. Simultaneous site invariance of \(D_{\rm tem}\) makes it commute with the orthogonal site projection. In particular \(T\) is invariant in its arguments separately, and
\[
                T D_{\rm tem}=D_{\rm tem}T=T^2 .
\]
The transfer is symmetric and positive semidefinite by the exponential tensor series and the commuting projection. The Wilson normalization is \(Z_m={\rm Tr}\,T^m\).

Let \(X_j=(X_{j,+},X_{j,-})\). Give \(X_0,\ldots,X_d\) density
\[
 \frac1{Z_m}\,T^{2u}(X_{0,+},X_{0,-})
    \prod_{j=0}^{d-1}\prod_{\epsilon=\pm}
      D_{\rm tem}(X_{j,\epsilon},X_{j+1,\epsilon})\,
               T^{m-2v}(X_{d,+},X_{d,-})                             \tag{2}
\]
against product spatial Haar. The factors outside the double product occur once each. The two powers are strictly positive integers. The reference is a Markov chain of **pairs** in \(j\), with the two endpoint weights coupling the arms. This follows by integrating a path beyond any fixed pair. To attach the spatial field \(U\) at time zero, split the initial factor into \(T^u(U,X_{0,+})T^u(U,X_{0,-})\) and include \(dU\). The normalization and the joint law of \(U,X_j\) at each \(j\) follow by integrating the other levels. Indeed the remaining density with \(U\) attached is
\[
          \frac{T^{u+j}(U,X_{j,+})T^{u+j}(U,X_{j,-})
                   T^{m-2(u+j)}(X_{j,+},X_{j,-})}{Z_m}.
\]
Each removed step adds one power to an adjacent projected kernel, by the identity above. This is exactly the corresponding physical marginal, giving \(I(U: X_j)=I_{u+j}\). The joint law across several raw levels uses the unprojected steps in (2).

Equivalently, on each arm orient the temporal links outward and transport each successive spatial field back to the first slice of the arm. At each spatial site the transporting element is the ordered product of the temporal links from that first slice. Conditional on those links, the change of spatial coordinates preserves product Haar. It turns every inner crossing into \(D_{\rm tem}\). The projected kernels left by the complementary paths are invariant separately at each end and therefore unchanged. The two sets of transport paths are disjoint for \(u\ge1,\ v<l\). The exterior weights in (2) contain information about the complement and are essential to this identity. There is no estimate replacing them by constants, a stationary boundary law or separate one-arm weights.

At \(v=l\) the two outer slices would coincide before transport. The two transported copies are then on the same site orbit. A zero-length outer power would be singular relative to product Haar and cannot be used in (2) as a smooth density. For bounds on \(I_l\) one may stop at \(l-1\) or any earlier positive layer and use data processing on the physical ring. Similarly \(u=0\) is excluded. All the steps in YM-R227 (9) satisfy the strict endpoint conditions. No derivative in this argument is taken through a shared endpoint.

### 2. What the Gaussian scores charge

For a cut \(0\le j<d\), regard \(X_j\) and \(X_{j+1}\) as length-\(6V\) lists of quaternions in the same two frames. With independent standard real Gaussian \(G\) in dimension \(24V\), use one observation at a time,
\[
            Z_{j,s}=\sqrt t\,(e^s X_j+e^{-s}X_{j+1})+G .
\]
The conditional density of the Gaussian cancels the factor \(e^{tX_j\cdot X_{j+1}}\) in (2). Hence the portions on each side, including their respective endpoint weights, are conditionally independent given \(Z_{j,s}\). This also holds with \(U\) on the first side. Invariance of (2) is simultaneous on the entire plus arm and simultaneous on the entire minus arm. Under this action the Gaussian is equivariant by orthogonality. One cannot rotate just one end of an unprojected crossing while fixing the other.

For the moment use a single invariant input law \(\nu\) of finite relative entropy with reference \(\eta=\eta_{u,v}\). Use \(D,D_j,D_{j,j+1},P,S,J\) before prior averaging. Let \(r_{j,s}\) be the output likelihood relative to the reference output, and \(F_{j,s}^{\rm out}=\mathbb E_\nu|\nabla\log r_{j,s}(Z_{j,s})|^2\). Then
\[
              \sum_j\int_{\mathbb R} F_{j,s}^{\rm out}\,ds\le4J,
              \qquad 0\le J\le D-\tfrac12(D_0+D_d).                \tag{3}
\]
To verify the first bound, the output score is the sum of the two differences of posterior means of the respective input vectors times their amplitudes. For the first term condition further on \(X_{j+1}\) and apply Jensen. Its reference posterior mean is unchanged by the conditional independence. Subtract the known shift of \(X_{j+1}\). By the Gaussian derivative calculation of YM-R216 Section 3 the integral of the squared first term costs at most \(D_{j,j+1}-D_{j+1}\). In detail, for bounded signal \(W\) observed at amplitude \(a\) with unit noise, differentiating the output relative entropy in \(\log a\) gives \(a^2\) times the mean squared difference of posterior means. This follows by differentiating the translated normal density and integrating by parts. Integration over finite log-amplitude intervals uses at most the input divergence by projection and nonnegativity. Take increasing intervals and average the conditional bounds. In symbols the first integrand is bounded after integration in \(s\) by \(\int D(\nu_{X_j\mid X_{j+1}=y}\Vert\eta_{X_j\mid X_{j+1}=y})\,d\nu_{X_{j+1}}(y)\). Here the fixed conditional reference Gaussian observation is formed after subtracting the known shift. For the second term reverse the endpoints in \(\log(\sqrt t e^{-s})\), conditioning on \(X_j\), at cost at most \(D_{j,j+1}-D_j\). The squared norm of the sum costs twice the sum of these bounds, proving the first part. For the second, the forward chain rule and the reference Markov property give \(\sum_j(D_{j,j+1}-D_j)\le D-D_0\), by conditioning on the entire past before using convexity. Reversing gives the corresponding bound with \(D_d\). This proves (3) including for non-Markov input laws.

### 3. Optimization directly on the strip

Take bounded nonnegative weights \(w_j\) of compact support with \(\sum_j\int w_j(s)\,ds=d\). For a single input put
\[
 \Phi(\nu)=\sum_j\int w_j(s)D(\nu_{Z_{j,s}}\Vert\eta_{Z_{j,s}})\,ds,
 \qquad
 F_\nu(X)=\sum_j\int w_j(s)\mathbb E_G\log r_{j,s}(Z_{j,s})\,ds .
\]
Then \(\Phi(\zeta)\ge\int F_\nu\,d\zeta\), with equality at \(\zeta=\nu\), since the difference is the weighted sum of output divergences from \(\zeta\) to \(\nu\). Invariance of \(\nu\) implies invariance of \(F_\nu\), by the simultaneous actions.

Use the standard coordinate vectors \(e_0,\ldots,e_d\) in \(\mathbb R^{d+1}\), and define
\[
 b_j(s)=e^s e_j+e^{-s}e_{j+1},\qquad
 K=\sum_j\int w_j(s)^2 b_j(s)b_j(s)^* ds,\qquad Q=\|K\| .
\]
For any unit strip tangent \(z=(z_0,\ldots,z_d)\) the sum of \(\int w_j^2|e^s z_j+e^{-s}z_{j+1}|^2\) over the cuts is at most \(Q\). This is the very same matrix bound on each ambient real component, including both arms. Cauchy and Jensen in the observation derivative and (3) now give
\[
          \int|dF_\nu|^2d\nu
                \le tQ\sum_j\int F_{j,s}^{\rm out}ds
                \le4tQJ .                                           \tag{4}
\]
This calculation uses ordinary spatial derivatives on (2) from the start. It neither asserts equality with the full ring gradient nor drops a term in a derivative of an averaged likelihood. No temporal link is a variable in the variational problem. The same spatial field appearing at the two adjacent cuts is counted by \(K\).

At fixed positive priors \(\pi_i\) summing to one and \(\alpha=qd\), maximize \(\sum_i\pi_i\Phi(\nu_i)-\alpha D\) over invariant probability laws with \(\sum_i\pi_i\nu_i=\eta\). Here and below \(D\) and the other entropies include the prior mean. The maximizer exists as in YM-R227 Section 3. The feasible set is weakly compact. Output divergences are continuous because the translated Gaussians on a bounded weight support have common integrable tails and log ratios of at most linear growth at fixed volume. The cost \(D\) is lower semicontinuous, and all feasible densities are bounded by the corresponding \(1/\pi_i\).

At a maximizer write \(F_i=F_{\nu_i}\). The same family maximizes the linearized benefit \(\sum_i\pi_i\int F_i d\nu_i\) minus the entropy penalty. Thus with constants \(a_i\),
\[
            h_i=\frac{d\nu_i}{d\eta}
                =\frac{\exp(F_i/\alpha+a_i)}
                       {\sum_k\pi_k\exp(F_k/\alpha+a_k)} .
\]
Indeed minimize the integral of the log denominator minus \(\sum_i\pi_i a_i\). On the hyperplane \(\sum_i\pi_i a_i=0\) this is coercive, by the maximum of the \(a_i\) minus a fixed constant. Differentiation at the minimum gives individual normalization, and the linearized deficit for any competitor is exactly \(\alpha\) times its prior mean divergence to this family. The linearized maximizer is unique by strict convexity of the entropy cost on the convex feasible set. These likelihoods are smooth and positive. Differentiating subtracts the pointwise posterior mean of the \(dF_i\), so by (4) at this maximizer
\[
            \mathcal E=\sum_i\pi_i\int|d\sqrt{h_i}|^2d\eta
                              \le\frac{tQ}{\alpha^2}J .              \tag{5}
\]
All these inequalities allow arbitrary finite numbers of labels.

### 4. Restart and the single-level charge

Take a finite positive-probability partition of \(U\), with label \(A\). Its likelihoods on the strip are functions of \(X_0\) alone, by the attachment in Section 1. Invariance holds even for label cells that are not invariant, since the initial transfer factors are projected separately in their spatial endpoints. These likelihoods are feasible and their prior mean entropy is \(I(A:X_0)\). The bank independence of Section 2 gives \(A\to Z_{j,s}\to X_d\) under the reference attachment. Thus their prior mean \(\Phi\) is at least \(d I(A:X_d)\).

At fixed priors denote the maximizing value of the penalized objective divided by \(d\) by \(B_*\). We have
\[
                I(A:X_d)\le q I(A:X_0)+B_* .
\]
For all weights, projection gives \(B_*\le(1-q)D\) at the optimizer. For equal cut weights, each of integral one, projection through the input pair gives the stronger \(B_*\le P-qD\), in particular \(B_*\le(1-q)P\). Here \(P\le D\) by projection. Use (5) with \(J\le D\) to get
\[
 \begin{aligned}
 B_*&\le 2(1-q)\Gamma_D\left(\alpha^2/(2tQ)\right),\\
 B_*&\le 2(1-q)\Gamma_{(P+J)/2}\left(\alpha^2/(2tQ)\right),\\
 B_*&\le \Gamma_P\left(q\alpha^2/(tQ)\right),\\
 B_*&\le \Gamma_S\left((q-1/d)\alpha^2/(tQ)\right)
                                           &&(qd>1) .
 \end{aligned}                                                       \tag{6}
\]
The last three lines here use equal cut weights. For the second, subtracting the energy at that time from \((P+J)/2\) leaves at least \(P/2\). For the third use the penalty \(qD\) itself to pay the energy. For the fourth use \(P=S+J/d\), so \(P-qD\le S-(q-1/d)J\). In fact one could subtract the additional nonnegative quantity \(q(D-J)\) in evaluating this last upper bound at the maximizer.

Refine along nested finite partitions of \(U\) with mesh tending to zero, dropping null cells. Since the ratios of the joint densities of \(U,X_j\) to their products of marginals are continuous and strictly positive on compact sets, averaging over partitions of mesh tending to zero gives convergence of these informations. The right sides of (6) are independent of the priors and partition. This gives the stated physical restart once \(Q\le2\) is arranged. The argument may use a new optimizer for each step and partition.

To find a finite truncation set \(w_j(s)=\frac12{\rm sech}^2s\) for the moment on \(\mathbb R\). The matrix \(K\) from these formal weights is a sum of edge blocks
\[
                 \begin{pmatrix}2/3&1/3\\1/3&2/3\end{pmatrix}.
\]
Indeed \(\int w_j^2=1/3\) and \(\int e^{2s}w_j^2=\int e^{-2s}w_j^2=2/3\), by \(z=\tanh s\). Each block is dominated by the identity on its two coordinates, with equality only on equal entries. Summing gives \(K\preceq2I\), and a vector attaining equality would have to vanish at both ends and be constant along the path. Thus \(\|K\|<2\) for every finite \(d\). Truncating to \([-R,R]\) and normalizing each cut by \(1/\tanh R\) gives bounded compactly supported weights with \(Q\le2\) for sufficiently large finite \(R\). The variational argument only needs these finite weights. Since each \(\Gamma\) is nonincreasing, (6) yields (1).

### 5. Balancing the weights and a common marginal

For an improved time in the first line of (1) define
\[
       \mathcal D_d=\min_{\substack{z_0,\ldots,z_d>0\\\sum z_i^2=1}}
                    \sum_{j=0}^{d-1}\frac1{z_j z_{j+1}},
       \qquad d^2<\mathcal D_d\le d(d+1).
\]
Indeed the objective tends to infinity at the boundary, a constant vector gives the upper bound, and Cauchy gives a lower bound \(d^2/\sum_j z_j z_{j+1}\). The denominator is strictly below one at a minimizer by \(2ab\le a^2+b^2\) and the endpoints. Then
\[
           I_v\le q I_u+
               2(1-q)\Gamma_D\left(q^2\mathcal D_d/(4t)\right).        \tag{7}
\]
For example \(\mathcal D_1=2\). This optimization is for the matrix bound of Section 3.

To check (7), at a minimizer \(z\) put
\[
    H(z)=\sum_j\int_{\mathbb R}\frac{ds}{(b_j(s)\cdot z)^2}
                    =\frac12\sum_j\frac1{z_jz_{j+1}}.
\]
Use \(e^{2s}\) as integration variable. Cauchy gives \(d^2\le(z^*Kz)H(z)\) for every admissible weight family. Equality in that direction occurs formally at \(w_j(s)=d/[H(z)(b_j(s)\cdot z)^2]\). Homogeneity and constrained minimization give \(\nabla H=-2H z\). For the formal weights \(Kz=-(d/H)^2\nabla H/2=(d^2/H)z\). Since \(z>0\) and \(K\) has nonnegative entries, conjugation by the diagonal with entries \(z_i\) gives constant row sums \(d^2/H\), proving \(\|K\|=d^2/H\) by the eigenvalue bound for row sums. Joint truncation and renormalization to mass \(d\) gives \(Q\to2d^2/\mathcal D_d\). All integrals converge because the coordinates of \(z\) are positive. The supremum \(\Gamma_D(\theta)\) is convex and finite for \(\theta>0\), hence continuous there. For the weighted Laplacian \(\mathcal L\) of (2) in the product round metric, YM-R227 Section 2 gives \(\Gamma_D(\theta)\le\log{\rm Tr}_{\rm inv}e^{-\theta\mathcal L}<\infty\). The density is smooth and positive on a compact product and both simultaneous arm actions are isometries. Passing to the limit in the first line of (6) proves (7).

For \(1\le a\le u<v\le b<l\), integration of (2) on the extra levels of \(\eta_{a,b}\) gives exactly \(\eta_{u,v}\), by the same transfer identity. The pullback of a strip ensemble to the larger strip by ignoring extra coordinates preserves ordinary spatial energy, the pointwise mean, all the entropies used above and the simultaneous invariances. Thus for \(\Gamma_D\) the larger strip's cost is an upper bound. For the local charges one may take a supremum on the larger strip using just the indicated local marginals in the charge, with the original \(d\) in all averages and the entire larger strip in the energy. This comparison uses the variational definition. We infer no ordering between average log diagonals of different heat kernels.

In particular the list of YM-R227 (9), starting at one, ends at a level \(b\le3m/8<l\). One common law \(\eta_{1,b}\) therefore suffices. It has \(6bV\le 9mV/4\) spatial links. Each individual step uses only \(6(d+1)V\). Both counts precede taking invariant functions. Indeed the list starting at one with \(N\) fine steps and the successive coarser steps reaches at most \(1+m/8+(m/4)(1-1/N)\le3m/8\) for \(m\ge16N\). The temporal-gradient term in the original ring and the effective endpoint weights of (2) describe different aspects of this reduction. Only the former is absent from the new test.

## Not done / not checked

GAP: the required running-coupling entropy estimates have not been proved. In particular the cost in the last line of (1) still uses energy on the strip and the actual conditional law given a level. There is no dimension-free estimate from merely counting the retained links. No physical seed, continuum construction or mass gap follows from this calculation.

## Resume here

Study the energy needed to create likelihoods with prescribed marginal information on one level. An operator on functions of all remaining strip coordinates, obtained by restricting both arguments of the heat kernel to the same observed level, offers a sufficient test. The endpoint kernels must be included even then.
