# YM-R226 | One spectral rank for averaged screening likelihoods

## Result

For the actual screening information in YM-R225 one can replace a bound on the concentration of every low-frequency unit vector by the **dimension** of one invariant spectral subspace. A low eigenfunction may be very concentrated. The new estimate averages over labels of the source and charges the probability of a selection. The main constraint is an upper bound on the average of the selected field densities. It has to be enforced also at the variational optimum.

At time period \(m=LM\), spatial periods \(2m\) and coupling \(t>0\), assume ordinary invariant Poincaré on this one Wilson ring with coefficient \(C_P=A M^2/t\). For a sufficiently large fixed \(c\), take the invariant reversible generator up to eigenvalue \(cL/C_P\). It suffices that the logarithm of its rank be \(o(L^2)\) on the joint hits specified below, together with one bounded physical reference cost. No growth bound on the higher eigenvalues is required. The rank is for the scalar dynamics of the full finite field. It is distinct from a count in the physical transfer.

## Labels

**conjectured**. Paper argument building on the capped entropy comparison in YM-R222 and YM-R225. We keep finite source labels through the optimization and then pass to the actual continuous slice. No measurement or formal replay. All physical inputs are open.

## Evidence

### 1. The field and the test

Use the periodic fundamental \(SU(2)\) Wilson probability \(\mu\), product normalized Haar with plaquette weights \(e^{-t(1-\operatorname{ReTr}U_p/2)}\). Time period \(m=2l\ge8\) is even. The three spatial sides are \(2m\). The complete spatial fields at times \(j,-j\) form \(C_j\) for \(0<j<l\), and \(C_0=X,C_l=Y\) are the two single endpoint fields. Assume for invariant real tests
\[
         \operatorname{Var}_\mu f\le C_P\mathcal E(f),\qquad
                   \mathcal E(f)=\int |df|^2\,d\mu                  \tag{1}
\]
with the product of unit round metrics and \(C_P>0\). Invariance is under all site gauges, including the transformations of the temporal links. The smooth inequality extends by approximation to the invariant form domain.

Let \(\mathcal L\) be the nonnegative self-adjoint generator of the form on invariant functions. At finite volume there is a discrete spectrum since the full generator is elliptic on the compact field space with smooth positive density, and the orthogonal projection onto invariants commutes with it. For \(s\ge2\) set
\[
       \Lambda=s/C_P,\qquad
       \Pi=\mathbf1_{[0,\Lambda]}(\mathcal L),\qquad
       N_\Lambda=\dim {\rm ran}\,\Pi .
\]
Constants are included. Write \(T\) for the projected physical transfer at these spatial sides, \(\lambda_0\) for its top eigenvalue, \(S_j=\operatorname{Tr}(T/\lambda_0)^j\), \(K(j;m)=2\log S_j-\log S_{2j}\) and \(K_m=K(m;m)\).

For an integer \(1\le r<l\) define
\[
 \begin{split}
      K_0&=2\log S_r-\log S_m,\qquad R_0=\max(1,4K_0),\qquad
                           P_0=\lceil\log_2 R_0\rceil,\\
      b_0&=\sqrt{(8\sqrt{28}/\pi)t C_P},\qquad b_*=\max(1,b_0),
      \qquad z_*=32\log(4N_\Lambda).
 \end{split}
\]
The following finite comparison needs no separate assumption about the relaxation of posterior laws.
\[
 \begin{split}
    D_*&=\left\lceil P_0+
           b_0\left(38\sqrt{\min(z_*,R_0)}+96\sqrt{R_0/s}\right)
                                                               \right\rceil,\\
    l-r&\ge D_*+\lceil196 b_*\rceil
                   \quad\Longrightarrow\quad I(X;Y)<1/100,\qquad K_m<1/50 .
 \end{split}                                                       \tag{2}
\]
Any larger \(R_0\) can be used. All information and entropy are in nats.

### 2. Averaging the low-frequency cost

For a finite index set take weights \(\pi_a>0\) of sum one. Let \(h_a\) be invariant densities against \(\mu\) with \(\int h_a\,d\mu=1\) separately, and consider the constraints
\[
    0\le h_a\le e^R,\qquad
    m_h=\sum_a\pi_a h_a\le B,\qquad 1<B<e^R .                      \tag{3}
\]
The average density \(m_h\) is the barycenter of the ensemble. Write
\[
  \overline D(h)=\sum_a\pi_a\int h_a\log h_a\,d\mu,\qquad
  \overline{\mathcal E}(h)=\sum_a\pi_a\mathcal E(\sqrt{h_a}) .
\]
Then
\[
             \overline D(h)\le\log(4 B N_\Lambda)
                              +\frac{4R}{\Lambda}\overline{\mathcal E}(h).
                                                                    \tag{4}
\]
Assume finite energies since otherwise the bound is immediate. In a real orthonormal basis \(\phi_j\) of the low subspace put \(D_\Pi(\omega)=\sum_j\phi_j(\omega)^2\). Thus \(D_\Pi\ge1\) and \(\int D_\Pi\,d\mu=N_\Lambda\). For \(f_a=\sqrt{h_a}\), Cauchy–Schwarz gives
\(|\Pi f_a(\omega)|^2\le D_\Pi(\omega)\), since \(\|f_a\|_2=1\). On \(h_a\le 4D_\Pi\) charge the positive log to \(\log(4D_\Pi)\). On \(h_a>4D_\Pi\) one has \(h_a\le4|(1-\Pi)f_a|^2\), and the log is at most \(R\). Consequently
\[
    \overline D(h)\le
       \int m_h\log(4D_\Pi)\,d\mu
                        +4R\sum_a\pi_a\|(1-\Pi)f_a\|_2^2 .
\]
Jensen under \(m_h\,d\mu\) and \(m_h\le B\) bound the first term by \(\log(4 B N_\Lambda)\). The spectral inequality bounds the second, proving (4). The pointwise diagonal is integrated before its size is estimated. No supremum of it is needed.

There is also a truncated version. When \(R\le R_{\max}\), in the first charge one may use \(\log(4\min(D_\Pi,e^{R_{\max}}))\) since \(\log h_a\le R_{\max}\). Thus throughout (4) we may replace the rank by
\[
                 N_{\rm tr}=\int\min(D_\Pi,e^{R_{\max}})\,d\mu .    \tag{5}
\]
The same diagonal built from the actual low subspace must be used. Below we may take \(R_{\max}=9R_0/4\) and substitute \(N_{\rm tr}\) in \(z_*\) as well. When using a larger value of \(R_0\) for the schedule, including the bound in Section 6, use \(R_{\max}\ge9R_0/4\) with that same enlarged value. A sufficient bound on the ordinary rank avoids estimating any eigenfunction.

### 3. The variational problem with both bounds active

For \(1\le u<v\le l\) let \(d=v-u\). We use the Gaussian observations \(Z_{j,\sigma}\) at the cuts \(u\le j<v\) of YM-R216 and YM-R222. At each cut the lists \(x_j,y_j\) are the old spatial links and the new ones transported by the outward temporal links on the two arms. The observation is
\[
       Z_{j,\sigma}=\sqrt t\,e^\sigma x_j+\sqrt t\,e^{-\sigma}y_j+G
\]
with independent standard Gaussian noise in their real coordinates. Under \(\mu\), conditioning on this observation separates the bank through \(C_j\) from the bank starting with the crossing temporal links and \(C_{j+1}\). The Gaussian cancels the cross term \(t x_j\cdot y_j\), including when the new terminal field is repeated for both transports.

Let \(w(\sigma)\) be a bounded compactly supported probability density. Write \(\Phi_w(h)\) for the sum over the cuts of the weighted output divergences from input \(h\mu\) against the same observations from \(\mu\). The overline denotes the \(\pi_a\)-average. We use the following identities and inequality of YM-R222 (4). For a given density \(h\), form \(F_h\) by summing and integrating with the same weights the pullbacks of the output log likelihoods, taking the conditional Gaussian average at the original field. Then for any other density \(g\),
\[
 \begin{split}
   &\Phi_w(g)\ge\int F_h g\,d\mu,\qquad
                   \Phi_w(h)=\int F_h h\,d\mu,\\
   &\int|dF_h|^2 h\,d\mu\le4t Q_w\int h\log h\,d\mu,\qquad
     Q_w=\int w(\sigma)^2(2e^{2\sigma}+14e^{-2\sigma})\,d\sigma .
 \end{split}                                                       \tag{6}
\]
Here \(F_h\) is bounded and smooth at fixed weight support and volume, and invariant when \(h\) is. The estimate uses the two directional conditional relative entropies and counts the temporal link derivatives on the original ring. It precedes any use of Poincaré or a logarithmic Sobolev assumption.

Fix \(\alpha>0\). Maximize \(\overline\Phi_w(h)-\alpha\overline D(h)\) under (3), the separate normalizations and invariance. The feasible set is nonempty, containing all densities one. In the finite product of spaces of probabilities on the compact field space it is weakly compact. Both dominations in (3) are weakly closed by testing against nonnegative continuous functions. Relative entropy is lower semicontinuous and \(\Phi_w\) is continuous by the bounded-shift Gaussian density bounds on the weight support, as in YM-R222. Thus a maximizer \(h\) exists. Write \(F_a=F_{h_a}\) at this maximizer. By (6) the same \(h\) maximizes
\[
           \sum_a\pi_a\int(g_a F_a/\alpha-g_a\log g_a)\,d\mu
                                                                    \tag{7}
\]
over all admissible \(g\). It is essential here to preserve the upper bound on the barycenter.

We give the multipliers explicitly. Put
\[
   \mathcal K=\{y:0\le y_a\le e^R,\ \sum_a\pi_a y_a\le B\}
\]
and minimize over real vectors \(c\) the function
\[
  J(c)=\sum_a\pi_a c_a+
       \int\max_{y\in\mathcal K}
            \sum_a\pi_a\big[y_a(F_a/\alpha-c_a)-y_a\log y_a\big]\,d\mu .
\]
The integrand maximum is unique by strict concavity, continuous in the parameters by compactness and uniqueness, and invariant as a function of the field. This gives continuity of \(J\). For \(0<\delta<\min(1,e^R-1,B-1)\) the constant vector \(y_a=1-\delta\,\operatorname{sign}c_a\) is feasible. It gives \(J(c)\ge\delta\sum_a\pi_a|c_a|-C\) with a finite constant independent of \(c\). Thus a minimizer exists. The derivative in \(c_a\) is \(\pi_a(1-\int y_a\,d\mu)\), where \(y\) is the pointwise maximizing vector. This follows by bounding the difference quotient with the two pointwise optimizers, using continuity and their common bound. At the minimum all the normalizations hold. The pointwise optimizer is therefore also optimal in (7). Strict concavity of (7) makes it equal to \(h\) almost everywhere.

Specifically write \(u_a=F_a/\alpha-c_a-1\). Then
\[
      h_a(\omega)=\min(e^R,e^{u_a(\omega)-b(\omega)}),\qquad
      b=\inf\left\{b'\ge0:\sum_a\pi_a\min(e^R,e^{u_a-b'})\le B\right\}.
                                                                    \tag{8}
\]
Indeed subtracting \(b\sum_a\pi_a y_a\) in the pointwise maximization gives the separate clipped exponentials. If \(b>0\) the bound on their sum is attained, so the subtraction is valid by complementary slackness. The infimum is finite, and \(b\) is 1-Lipschitz in \(u\) for the maximum norm. Increasing a feasible \(b'\) by \(\|u-\widetilde u\|_\infty\) is feasible at \(\widetilde u\), and conversely. Thus all densities in (8) are positive Lipschitz functions, bounded away from zero on this fixed compact space.

At almost every point let \(S=\{a:h_a<e^R\}\). On its complement the individual differentials \(dh_a\) vanish almost everywhere on their cap sets. On \(S\) we have \(d\log h_a=du_a-db\). Where \(b=0\), \(db=0\) almost everywhere. Where \(b>0\), the constraint is active on an open set and differentiation gives
\[
              db=\frac{\sum_{a\in S}\pi_a h_a\,du_a}
                          {\sum_{a\in S}\pi_a h_a}.
\]
The denominator is positive because \(B<e^R\) and all coordinates are positive. These derivative rules follow from almost-everywhere differentiability of Lipschitz functions and the zero derivative on a constant level set at its density points. In particular possible ties on the clipping boundary create no extra energy. Subtracting the weighted mean on \(S\) can only reduce the weighted sum of squares. Thus
\[
 \begin{split}
   \sum_a\pi_a |d\sqrt{h_a}|^2
              &\le \frac1{4\alpha^2}\sum_a\pi_a h_a |dF_a|^2,\\
   \overline{\mathcal E}(h)&\le\frac{t Q_w}{\alpha^2}\overline D(h)
 \end{split}                                                       \tag{9}
\]
by (6). Inserting this in (4) at
\(\alpha=\sqrt{8R t Q_w/\Lambda}\) gives \(\overline D(h)\le2\log(4 B N_\Lambda)\). Since every observed divergence is bounded by the original one, the maximum is at most \(2d\log(4 B N_\Lambda)\). We have proved, for **every** ensemble \(g\) obeying (3),
\[
        \overline\Phi_w(g)\le
            \sqrt{8R t Q_w/\Lambda}\,\overline D(g)
                              +2d\log(4 B N_\Lambda).             \tag{10}
\]
We did not drop the constraint in (3) to optimize each label separately.

### 4. Selecting high outputs and reweighting the labels

Now start with a finite label set with probabilities \(\rho_a>0\), and invariant input densities \(f_a(C_u)\) of mean one with
\[
                  \sum_a \rho_a f_a(C_u)=1 .
\]
Let \(\nu_a=f_a\mu\), \(g_a(C_v)=\mathbb E_\mu[f_a\mid C_v]\). For
\[
                     z\ge z_*,\qquad d\ge28 b_0\sqrt{z/s}
\]
we prove
\[
 \sum_a\rho_a\nu_a(\log g_a>z)
       \le\sum_a\rho_a\nu_a(\log f_a>2z)+e^{-z/4}+e^{-z/5}.          \tag{11}
\]
There is no individual cap on the \(f_a\).

Use \(D(\zeta)=D_{\rm KL}(\zeta\Vert\mu)\) and \(H_\zeta(W)=D_{\rm KL}(\zeta_W\Vert\mu_W)\). Let \(E_a=\{g_a>e^z,\ f_a\le e^{2z}\}\), \(p_a=\nu_a(E_a)\), and retain labels with \(p_a\ge e^{-z/4}\). The discarded contribution to the average of \(p_a\) is at most \(e^{-z/4}\). If (11) fails, the retained mass \(p=\sum_{\rm retained}\rho_a p_a\) exceeds \(e^{-z/5}\). On the retained list take
\[
         \pi_a=\rho_a p_a/p,\qquad h_a=f_a\mathbf1_{E_a}/p_a,
                 \qquad R=9z/4,\qquad B=e^{z/5}.
\]
The separate densities obey the cap \(e^R\). Crucially,
\[
            \sum_{\rm retained}\pi_a h_a
                 \le p^{-1}\sum_a\rho_a f_a=p^{-1}<B .
\]
Thus (10) applies. The change of weights is what keeps the loss in the barycenter proportional to the reciprocal of the **total** retained mass.

Write \(\zeta_a=h_a\mu\). Since \(\mu(g_a>e^z)\le e^{-z}\), \(H_{\zeta_a}(C_v)\ge z\). Given \(C_u\), the original input tilt \(\nu_a\) and the reference have the same remaining conditional law on the support of \(\zeta_a\). The chain rule therefore gives
\[
       D(\zeta_a)-H_{\zeta_a}(C_u)
                  \le D_{\rm KL}(\zeta_a\Vert\nu_a)
                  =\log(1/p_a)\le z/4 .
\]
For any intermediate observation the conditional product law of the reference endpoints implies
\[
    H_{\zeta_a}(Z_{j,\sigma})
           \ge H_{\zeta_a}(C_u)+H_{\zeta_a}(C_v)-D(\zeta_a)\ge 3z/4 .
\]
Indeed after appending the same observation channel, disintegrate relative entropy first at the observation. The conditional cost of the two ends against a product dominates the sum of the individual conditional costs. Projection gives the displayed inequality. This applies to a selected input even though it depends on both endpoints.

It follows that \(\overline\Phi_w(h)\ge3dz/4\). Meanwhile \(\overline D(h)\le R\) and \(\log(4 B N_\Lambda)\le z/5+z/32<z/4\) by \(z\ge z_*\). By (10),
\[
                 d<9\sqrt{8R t Q_w/\Lambda}.
\]
Use weights proportional to \((2e^{2\sigma}+14e^{-2\sigma})^{-1}\) on growing bounded symmetric intervals. Then \(Q_w\to Q_*=4\sqrt{28}/\pi\) as in YM-R225. Since \(b_0^2=2t C_P Q_*\), the right side tends to \(27 b_0\sqrt{z/s}\), a contradiction. This proves (11). The same proof works with (5) for \(32\log(4N_{\rm tr})\le z\) and \(9z/4\le R_{\max}\).

### 5. The screening pair and the continuous endpoint

Partition the time-zero field \(X\) into finitely many measurable cells and use the cell label \(A\), omitting null cells. Let \(\rho_a=\Pr(A=a)\). For \(j\ge r\) write
\[
       f_{a,j}(C_j)=\frac{dP_{C_j\mid A=a}}{dP_{C_j}}(C_j),
                \qquad \tau_j(z)=\Pr(\log f_{A,j}(C_j)>z) .
\]
The probability in \(\tau_j\) uses the physical joint law. The densities are invariant because site gauges on the screening layers leave \(X\) fixed, and \(\sum_a\rho_a f_{a,j}=1\). The Markov property gives the required output densities for each step. Selection and the changed weights of Section 4 occur only inside the proof of (11). At every restart the original \(\rho_a\) and the actual input likelihoods are used.

As in YM-R222 Section 5, the joint law of \(X,C_r\) is dominated by \(e^{K_0}\) times a product of probabilities. This follows by bounding the two incoming kernels \(T^r(x,c_+)T^r(x,c_-)\) by the geometric means of their diagonals and applying the operator norm to the remaining power \(T^{m-2r}\). Push the first factor forward to the label. Splitting the excess log between the two product-to-marginal density ratios gives
\(\tau_r(z)\le2e^{-(z-K_0)/2}\) for \(z\ge K_0\).

For \(1\le z<R_0\) let \(k\) be minimal with \(2^k z\ge R_0\). Move from \(r\) to \(j=r+D_*\) using successive output thresholds \(2^{k-1}z,\ldots,z\). At a threshold \(y<z_*\) use the individual Poincaré step YM-R222 (8) averaged over the labels, with \(b_0=b(C_P)\) in the notation of YM-R225 and distance \(\lceil11 b_0\sqrt y\rceil\) and error \(e^{-y/2}\). At \(y\ge z_*\) use (11) with distance \(\lceil28 b_0\sqrt{y/s}\rceil\). All output thresholds are strictly below \(R_0\). The total rounding loss is at most \(P_0\), and the square roots of a doubling list below \(U\) sum to at most \(\sqrt{2U}/(\sqrt2-1)\). This yields the bound \(D_*\) in (2). Extra distance may be assigned to the first step.

Here is the full error sum, since the high-threshold error in (11) differs from the one in YM-R225. The initial term is at most \(2e^{-3z/8}\). The low-step errors sum to at most \(3 e^{-z/2}\) by the geometric bound starting at \(z\ge1\). If there are high steps, let \(w\) be their smallest threshold. Their errors sum to at most
\[
          \frac{2e^{-w/5}}{1-e^{-w/5}}\le3e^{-w/5}
                      \le 3e^{-3z_*/40}e^{-z/8},
\]
since \(w\ge z_*\ge32\log4\) and \(w\ge z\). The total is at most \(5e^{-z/8}\), using \(2+3e^{-3/8}+3\cdot4^{-12/5}<5\). For \(z\ge R_0\) projection gives \(\tau_j(z)\le\tau_r(z/2)+e^{-z/2}\le3e^{-z/8}\) by YM-R222 (9). Hence
\[
              \tau_j(z)\le5e^{-z/8}\quad(z\ge1),\qquad
                                  I(A;C_j)\le41 .                 \tag{12}
\]
The information bound follows by integrating the positive part of the log likelihood.

Apply the last step of YM-R222 Section 6 to these finite labels. For each density remove the part above \(e^{160}\) and restore its probability by a constant density. Over at least \(\lceil196 b_*\rceil\) remaining layers the restored densities have contraction factor at most \(e^{-13}\). The total extra cost is at most
\(160\tau_j(160)+\int_{160}^\infty\tau_j(z)\,dz+2h_2(\tau_j(160))\le1050e^{-20}\), where \(h_2\) is binary entropy. Therefore
\[
                     I(A;Y)\le41e^{-13}+1050e^{-20}<1/100 .
\]

All constants in this upper bound are independent of the partition. At fixed coupling and volume the joint density of \(X,Y\) and the two marginal densities are continuous and strictly positive on the compact slice spaces. Their likelihood ratio is uniformly continuous, bounded above and bounded away from zero. For partitions of \(X\) into cells of maximum diameter tending to zero, the likelihood of a cell and \(Y\) is the average of the original likelihood over the cell against the normalized \(X\) marginal there. Evaluated at the original \(X,Y\), the cell likelihoods converge uniformly outside null cells, as do their logs. Integration gives \(I(X;Y)\le41e^{-13}+1050e^{-20}\). Thus no continuous family of dual multipliers was assumed. The opposite-slice affinity comparison \(K_m\le2I(X;Y)\) of YM-R173 (2) proves (2).

### 6. Physical running and a check of the rank scale

Set \(m=LM\) even, \(r=bM\) for positive integer multipliers \(L>2b\), and \(t\sim a_0\log M\) with \(a_0>0\). Fix \(A>0\), \(B_0<\infty\), and let \(c_A=\sqrt{8\sqrt{28}A/\pi}\). Suppose at common hits we have
\[
 \begin{split}
    K_r=K(r;r)&\le B_0,\\
    C_P&=A M^2/t\quad\text{admissible in (1)},\\
    \log N_\Lambda&\le D_L,\qquad
                           \Lambda=s_L/C_P,\qquad D_L=o(L^2).
 \end{split}                                                       \tag{13}
\]
Only \(K_r\) uses the smaller spatial sides \(2r\). The coefficient and spectral count are on the larger ring at the same parameters. The upper bound \(D_L\) is independent of \(M\) along the hits. The last condition may use (5) with \(R_{\max}\ge9R_0/4\) for the value used in the schedule. By YM-R165 (1) and \(1\le S_{2r}\le S_r\),
\[
               R_0\le\max\{1,8(2L/b-1)^3 B_0\}.
\]
Thus \(P_0=O(1+\log L)\), \(b_0=c_A M\), and, writing \(\overline R_L\) for the displayed upper bound, a sufficient strict margin at any fixed \(L\) is
\[
 \frac{c_A}{L}\left(38\sqrt{\min(32(D_L+\log4),\overline R_L)}
                   +96\sqrt{\overline R_L/s_L}+196\right)
                                  <1/2-b/L .
\]
Indeed the remainder from \(P_0\) and integer rounding divided by \(LM\) vanishes along that fixed multiplier as \(M\to\infty\). The first and last terms on the left tend to zero when \(L\) increases. If \(s_L/L\to\infty\), the remaining square-root term divided by \(LM\) also tends to zero. For \(s_L=cL\) it suffices to choose the fixed \(c\) with
\[
                        96\cdot 8\,c_A\sqrt{B_0/(c b^3)}<1/2 .
\]
The left side bounds the limiting fraction of \(LM\) needed by that term. The available fraction \((l-r)/(LM)=1/2-b/L\) tends to \(1/2\) as \(L\) increases. If arbitrarily large fixed integers \(L\) admit arbitrarily fine joint hits of (13) with common \(A,B_0,b\), then at one fixed \(L\) there are arbitrarily fine hits with \(K_m<1/50<\log(53/50)\). This takes the fine-mesh limit first at fixed \(L\). A strict finite margin in (2) also suffices directly.

To check the size of the requested rank, consider the massive scalar Gaussian field on the same lattice with precision \(t(\Delta+\mu_0^2)\), ordinary Euclidean gradients and \(\mu_0\ge c_0/M\), \(c_0>0\). Use \(C_P=M^2/(t c_0^2)\). In real Fourier coordinates the precision eigenvalues \(\lambda_k\), counted with their real multiplicities, obey
\[
      \lambda_k=t\Big(\mu_0^2+4\sum_{i=1}^4\sin^2(\pi k_i/m_i)\Big)
              \ge \frac{t}{M^2}\left(c_0^2+4|k|^2/L^2\right),
\]
where \(m_i\le2LM\) and frequencies are reduced to \(|k_i|\le m_i/2\) with one representative per residue. This uses \(\sin x\ge2x/\pi\) on \([0,\pi/2]\). The Gaussian reversible generator has eigenvalues \(\sum_k a_k\lambda_k\) on products of Hermite polynomials with degrees \(a_k\). This follows by rescaling independent normals and using the one-variable Hermite differential equation. The polynomials are complete since a square-integrable function orthogonal to them gives a Gaussian-weighted signed measure whose entire exponential transform has all derivatives zero at the origin, and hence zero Fourier transform.

Up to \(s/C_P\), the total degree is at most \(\lfloor s\rfloor\) and at most \(d_s\le C_{c_0}(1+L\sqrt s)^4\) coordinates can participate, by the frequency bound. Thus
\[
                N_\Lambda\le {d_s+\lfloor s\rfloor\choose\lfloor s\rfloor},
                  \qquad
                \log N_\Lambda=O_{c_0}\!\left(s\log(2+L+s)\right).
\]
At \(s=cL\) this is \(o(L^2)\) uniformly in \(M\). This checks the scale of the count in a comparison model. No Gaussian spectrum is being assigned to the Wilson generator.

For a different comparison, on a two-point space with one atom of probability \(e^{-h}\), the full space has rank two, but the entropy of the square of a normalized indicator of that atom is \(h\). This shows why the averaging in Section 2 is important. A dimension estimate by itself does not control the largest individual entropy in YM-R225 (13). The finite-dimensional example only checks this distinction.

## Not done / not checked

GAP: the invariant Poincaré bound, the spectral count and the absolute reference cost at physical running have not been obtained. This is an averaged comparison with an explicitly controlled change of source weights. It does not contract every bounded-divergence tilt. The method does not bound the heat trace above the cutoff, and the Gaussian model check establishes no nonlinear Wilson input. There is no unconditional physical seed or continuum mass gap.

## Resume here

Seek an upper count of independent invariant functions below \(\Lambda\), or control the truncated diagonal in (5) at the caps actually visited. These are properties of the unconditioned finite ring. Individual eigenfunction bounds are unnecessary for the rank test.
