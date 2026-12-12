# YM-R230 | A finite spectral profile without a reference strip

## Result

A finite list of low spectral ranks on **one unconditioned Wilson ring** suffices for the six-percent strip test. The starting likelihood is bounded by deleting the kinetic faces incident to one slice. We use a different spectral cutoff as the log likelihood falls. The last step allows nonconstant slow modes if their spectral projection is sufficiently concentrated on rare configurations. There is no separate input on a smaller torus or on the global Poincaré coefficient.

At \(m=LM\), one sufficient scale for the cutoff at a log threshold \(z\) is
\[
               \Lambda(z)=\frac{t}{m^2}\,c z^{1+\delta} g_L(z),
             \qquad c,\delta>0,\qquad g_L(z)\ge1 .
\]
We require \(g_L(z)\to\infty\) at each fixed threshold as \(L\) increases. This extra factor need not grow at the largest thresholds. The allowed log rank is proportional to \(z\), with a separate small allowance at the last cutoff for localized modes. The four-dimensional massive Gaussian comparison admits \(\delta=1/2\). A sparse list of \(O(1+\log\log m)\) distinct cutoffs suffices under the rank hypotheses in Section 5.

## Labels

**conjectured**. Paper argument using the selected finite labels of YM-R226 and the capped problem of YM-R222. The deletion also occurs in YM-R227, which instead tests a heat kernel on the full field. The nonlinear Wilson spectral bounds here are open. No numerical measurement or formal replay.

## Evidence

### 1. Definitions and finite implication

Use the fundamental \(SU(2)\) Wilson probability \(\mu\) with normalized Haar and plaquette factors \(e^{-t(1-\operatorname{ReTr}U_p/2)}\), \(t>0\). Time period \(m=2l\ge8\) is even, spatial periods are \(2m\), and \(V=(2m)^3\). Write \(C_j\) for the spatial fields at times \(j,-j\), with the single spatial fields \(C_0=X\) and \(C_l=Y\). The spatial levels form a Markov chain by integrating the temporal links. Write \(D\) for relative entropy in nats and \(\operatorname{Ent}_\mu h=D(h\mu\Vert\mu)\) for a probability density \(h\). Write \(T\) for the projected physical transfer and
\[
                      K_m=\log\frac{(\operatorname{Tr}T^m)^2}
                                             {\operatorname{Tr}T^{2m}} .
\]

For the entire periodic field, including all temporal links, let \(\mathcal L\) be the nonnegative reversible generator in the site-gauge-invariant space, with form
\[
                    \mathcal E(f)=\int |df|^2d\mu
\]
in unit round link metrics. This operator has discrete spectrum at finite volume by compactness and ellipticity on the product and the commuting gauge projection. Its kernel consists of constants by connectedness and positive density. In a real orthonormal eigenbasis of the invariant space write
\[
 \begin{split}
    N_\Lambda&=\dim {\rm ran}\,\mathbf1_{[0,\Lambda]}(\mathcal L),\\
    D_\Lambda(U)&=\sum_{\lambda_i\le\Lambda}\phi_i(U)^2,\qquad
    N(\Lambda,z)=\int\min\{D_\Lambda(U),e^{9z/4}\}\,d\mu(U).
 \end{split}
\]
Thus \(D_\Lambda\ge1\), \(1\le N(\Lambda,z)\le N_\Lambda\). The diagonal and the eigenfunctions use the true equilibrium measure. The eigenvalues are those of \(\mathcal L\), distinct from the physical transfer spectrum.

Set
\[
     z_j=64\cdot 2^j,\quad
     J=\min\{j\ge1:z_j\ge24tV\},\quad
     Q_*=\frac{4\sqrt{28}}{\pi},\quad \epsilon=10^{-6}.
\]
Choose positive cutoffs \(\Lambda_j\) for \(0\le j<J\). Test the bounds
\[
 \begin{split}
              N(\Lambda_0,z_0)&\le1+\epsilon,\\
       32\log(4N(\Lambda_j,z_j))&\le z_j \qquad(1\le j<J).
 \end{split}                                                       \tag{1}
\]
A sufficient test using only ordinary ranks is \(32\log(4N_{\Lambda_j})\le z_j\) for every \(0\le j<J\). Indeed \(e^2/4<2\) forces rank one at \(j=0\). The first line of (1) can also be used with ordinary ranks in all other lines.

Our finite implication under (1) uses the distances
\[
 \begin{split}
       d_0&=\left\lceil4\sqrt{131\,tQ_*/\Lambda_0}\right\rceil,\\
       d_j&=\left\lceil28\sqrt{2t Q_* z_j/\Lambda_j}\right\rceil
                                                      \quad(1\le j<J),\\
       16d_0+\sum_{j=1}^{J-1}d_j&\le l-1
                  \quad\Longrightarrow\quad
                           I(X;Y)<1/100,\qquad K_m<1/50 .          \tag{2}
 \end{split}
\]
The sum can be empty. The estimates use only spectral projections at finite cutoffs. They do not require estimation of a heat trace.

### 2. A pointwise starting budget and the successive cuts

Delete the \(6V\) plaquettes crossing the two time edges incident to time zero. Under the deleted probability \(\mu^0\), \(X\) is independent of all other spatial fields. The restoring weight \(W\) lies in \([e^{-12tV},1]\), and \(d\mu=W\,d\mu^0/\mathbb E_0W\). Besides the bound \(I(X;C_1)\le12tV\) in YM-R227 (8), this gives
\[
      \frac{dP_{X,C_1}}{d(P_X\otimes P_{C_1})}(x,c)
       =\frac{\mathbb E_0 W\,\mathbb E_0[W\mid X=x,C_1=c]}
              {\mathbb E_0[W\mid X=x]\,\mathbb E_0[W\mid C_1=c]}
       \le e^{24tV}.                                               \tag{3}
\]
Here \(P\) denotes the physical marginals. This uses the normalization of both true marginals. No physical reference cost appears.

Take a finite measurable partition label \(A\) of \(X\), with probabilities \(\rho_a>0\) after null cells are dropped. For \(u\ge1\) set
\[
   f_{a,u}=\frac{dP_{C_u\mid A=a}}{dP_{C_u}},\qquad
   \tau_u(z)=\Pr\{\log f_{A,u}(C_u)>z\}.
\]
The probabilities are in the true joint law. At \(u=1\) the ratios are cell averages of (3), and at every subsequent \(v>u\) they obey
\(f_{a,v}=\mathbb E_\mu[f_{a,u}(C_u)\mid C_v]\).
This follows from the Markov property. Thus the initial cap in (3) persists and \(\tau_u(z_J)=0\) for every \(u\). At \(u\ge1\) take an invariant version by averaging the gauge rotations on the layers. The full-field tilts \(f_{a,u}(C_u)\) are invariant because the gauge rotations of the screening layers fix \(X\). They average to the density one.

For \(1\le j<J\), under (1) we have
\[
             \tau_v(z_j)\le \tau_u(2z_j)+e^{-z_j/4}+e^{-z_j/5}
                            \qquad(v-u\ge d_j,\ v\le l).           \tag{4}
\]
We explain why YM-R226 (11) gives this with no Poincaré assumption. For a threshold \(z=z_j\), failure would allow conditioning each input law on the event of output log likelihood above \(z\) and input log likelihood at most \(2z\), retaining only labels whose individual event probability is at least \(e^{-z/4}\). The total retained mass is then greater than \(e^{-z/5}\). Weighting the retained labels by their event probabilities and normalizing gives input densities capped at \(e^{9z/4}\) and an average density at most \(e^{z/5}\).

The observation at each intervening cut uses the two old spatial fields and both new fields transported by the temporal links. In unit quaternion coordinates, observing their sum with multipliers \(\sqrt t e^\sigma,\sqrt t e^{-\sigma}\) and independent standard Gaussian noise cancels the crossed plaquette terms. The reference banks are conditionally independent, with the temporal links of this cut on the new side. This holds also for the repeated final field. Each selected input has output divergence at least \(3z/4\) at every such observation by the conditional product comparison and the individual selection cost at most \(z/4\).

In YM-R226 Sections 2–4, the optimization enforces both the cap and the average bound at the maximizing ensemble. The spectral step charges the part above the cutoff by its energy divided by \(\Lambda_j\), and the low part by the integral of the truncated diagonal at cap \(9z/4\). Its defect is at most \(\log(4 e^{z/5}N(\Lambda_j,z))<z/4\) by (1). The resulting contradiction would require
\[
                  v-u\le 9\sqrt{8(9z/4)tQ_*/\Lambda_j}
                        =27\sqrt{2ztQ_*/\Lambda_j}.
\]
This is the proof of (4) in the cutoff variable itself. The parameterization \(\Lambda=s/C_P\) in YM-R226 did not enter that selection argument. Poincaré was used there at lower thresholds and at the end. We replace those uses below. In (4), after the conditional argument, the original labels and their weights are restored.

Let \(u_*=1+\sum_{j=1}^{J-1}d_j\). For any \(1\le i<J\), apply (4) at \(j=J-1,J-2,\ldots,i\) with successive lengths \(d_j\), starting from \(1\). Add the unused distances for \(1\le j<i\) to the last applied step. This yields at the common endpoint \(u_*\)
\[
          \tau_{u_*}(z_i)
                   \le \sum_{j=i}^{J-1}(e^{-z_j/4}+e^{-z_j/5})
                   \le 3 e^{-z_i/5}.                               \tag{5}
\]
The last inequality uses \(z_i\ge128\) and the geometric sum with ratio \(e^{-z_i/5}\). Above \(z_J\) the tail is zero. This argument does not assume pointwise monotonicity of a likelihood tail as the layer is moved.

### 3. The last bounded densities and localized slow modes

Write \(D^+=D_{\Lambda_0}-1\) for the diagonal on the **nonconstant** modes at or below \(\Lambda_0\). From (1) and \(9z_0/4=144\),
\[
        \int\min(D^+,e^{129})\,d\mu
           \le \int\min(D^+,e^{144}-1)\,d\mu
            =N(\Lambda_0,z_0)-1\le\epsilon .                       \tag{6}
\]
Only the first integral bound by \(\epsilon\) is needed in the last step, so it can replace the first line of (1).

Take any normalized invariant density \(h\le e^{129}\), \(f=\sqrt h\). For a unit vector \(g\) in the nonconstant low subspace, \(|g|^2\le D^+\) by Cauchy–Schwarz in an orthonormal basis. Put \(E=\{D^+>e^{129}\}\). Splitting the pairing at \(E\),
\[
        |\langle f,g\rangle|
              \le\left(\int_{E^c}D^+\,d\mu\right)^{1/2}
                       +\big(e^{129}\mu(E)\big)^{1/2}
              \le\sqrt{2\epsilon}.
\]
On the first part we used \(\|f\|_2=1\), and on the second \(\|g\|_2=1\). The squared norm of the nonconstant low projection is therefore at most \(2\epsilon\), including the empty case. The remaining nonconstant modes cost at most \(\mathcal E(f)/\Lambda_0\). The scalar inequality \(x\log x-x+1\le131(\sqrt x-1)^2\) for \(0\le x\le e^{129}\) follows by bounding the second derivative in \(\sqrt x\) and using continuity at zero. Since \(\int(f-1)^2\le2\operatorname{Var}_\mu f\), we obtain
\[
          \operatorname{Ent}_\mu h
            \le\frac{2\cdot131}{\Lambda_0}\mathcal E(\sqrt h)
                                      +4\cdot131\,\epsilon .        \tag{7}
\]
The additive term matters. Eigenvalues on the exceptional subspace could be arbitrarily small.

For a capped density \(h(C_u)\) and \(v-u=d\ge d_0\), let \(H_u,H_v\) denote its input and output relative entropies with respect to their reference marginals. We claim
\[
                          H_v\le \tfrac12 H_u+8\cdot131\,\epsilon . \tag{8}
\]
Here is the variational step. Let \(w\) be a compactly supported bounded probability density of \(\sigma\), let \(\Phi_w\) be the sum over these \(d\) cuts of the averaged observation divergences and put \(Q_w=\int w(\sigma)^2(2e^{2\sigma}+14e^{-2\sigma})\,d\sigma\). In the capped problem of YM-R222 Section 2, maximize \(\Phi_w(\xi)-\alpha D(\xi\Vert\mu)\) over invariant full-field inputs with densities bounded by \(e^{129}\). This uses only one input at a time. The weakly compact problem has a clipped exponential maximizer \(\xi=h_*\mu\). Before any use of Poincaré, the integrated score bound and clipping give
\[
       \mathcal E(\sqrt{h_*})
                       \le \frac{t Q_w}{\alpha^2}\,D(\xi\Vert\mu)
\]
as in YM-R225 (8). The clipped square root is Lipschitz and (7) applies in the form domain. Choose \(\alpha=2\sqrt{131\,tQ_w/\Lambda_0}\). At this maximizer (7) forces \(D(\xi\Vert\mu)\le8\cdot131\,\epsilon\). By projection \(\Phi_w(\xi)\le d D(\xi\Vert\mu)\), so the maximum is bounded by \(8d\cdot131\,\epsilon\).

For the original input \(h(C_u)\) the channel from each observation to the right bank is unchanged by the tilt, by conditional independence. Thus \(\Phi_w(h\mu)\ge dH_v\). Consequently \(dH_v\le\alpha H_u+8d\cdot131\,\epsilon\). Use weights proportional to \((2e^{2\sigma}+14e^{-2\sigma})^{-1}\) on growing bounded intervals to pass to \(Q_w\to Q_*\). The left side is fixed. Take this limit in the closed inequality first. Only then use the definition of \(d_0\) to obtain (8). The input cap is preserved by projection to each new layer. Restarting with the output likelihood leaves the law of the future unchanged. Thus after sixteen such steps and any further distance, data processing and the geometric sum give
\[
             H_l\le129\cdot 2^{-16}+16\cdot131\,\epsilon             \tag{9}
\]
for any invariant density capped at \(e^{129}\) at \(u_*\), provided the distance condition in (2) holds.

For the physical labels at \(u_*\), set \(R=128=z_1\). For each label remove the part of \(f_{a,u_*}\) above \(e^R\) and restore the removed probability \(p_a\) as a constant density.
\[
          \widehat f_a=f_{a,u_*}\mathbf1_{\{f_{a,u_*}\le e^R\}}+p_a .
\]
All restored densities are normalized and bounded by \(e^R+1\le e^{129}\). To pass back to the actual labels, split both original and restored densities as mixtures with the same good part. The average divergence of components minus that of their mixture lies between zero and the entropy \(h_2(p_a)\) of the binary mixing label by the chain rule. The bad component's output divergence times \(p_a\) is at most its input cost
\(\int_{\{f_{a,u_*}>e^R\}} f_{a,u_*}\log f_{a,u_*}\,d\mu+p_a\log(1/p_a)\).
This also covers a missing component by the zero-weight convention. As in YM-R222 (12), averaging and concavity of \(h_2\) therefore give
\[
 I(A;Y)\le129\cdot 2^{-16}+16\cdot131\,\epsilon
        +R\tau_{u_*}(R)+\int_R^\infty \tau_{u_*}(v)\,dv
        +2 h_2(\tau_{u_*}(R)).                                     \tag{10}
\]

By (5), \(\tau_{u_*}(R)\le3e^{-25}\). The integrated tail is at most
\(\sum_{i=1}^{J-1}3z_i e^{-z_i/5}\le6R e^{-25}\), by monotonicity in the threshold and a consecutive-term ratio at most \(2e^{-R/5}<1/2\). These bounds also hold for \(J=1\), when the tail is zero. Use \(h_2(p)\le p(1+\log(1/p))\) to bound the three tail charges in (10) by \(1308e^{-25}\). Thus
\[
           I(A;Y)\le129\cdot2^{-16}+16\cdot131\cdot10^{-6}
                                      +1308e^{-25}<1/100 .
\]
The upper bound is independent of the partition, so one can take the supremum over finite partitions of the first variable. Here is the direct compact-space verification. At fixed volume the likelihood of \(X,Y\) against their product of marginals is continuous and bounded away from zero by strict positivity on the compact slices. Its cell averages converge uniformly outside null cells as partition diameters tend to zero. The logs also converge, proving the same bound for \(I(X;Y)\).

Finally, the joint density of \(X,Y\) relative to slice Haar is \(T^l(x,y)^2/\operatorname{Tr}T^m\). The kernel and its powers have nonnegative entries by positivity of the Boltzmann weights and Haar integration. The symmetric kernel is positive semidefinite by the exponential series and the commuting gauge projection. The affinity with the product of the two marginals is at least \(e^{-I(X;Y)/2}\) by Jensen and at most \(\|T\|^l/\sqrt{\operatorname{Tr}T^m}\) by the operator norm. Since \(\operatorname{Tr}T^{2m}\ge\|T\|^{2m}\), this gives \(K_m\le2I(X;Y)\). This proves (2).

### 4. Physical quantifiers and the extra factor at fixed thresholds

Take \(m=LM\) even with integer multiplier \(L\) and \(t\sim a\log M\), \(a>0\). Suppose there are \(c>0,\delta>0\) and functions \(g_L(z_j)\ge1\) independent of the mesh at that multiplier, with \(g_L(z_j)\to\infty\) as \(L\to\infty\) for each fixed \(j\). At common hits assume (1) for cutoffs satisfying
\[
          \Lambda_j\ge c\,\frac{t}{m^2} z_j^{1+\delta}g_L(z_j)
                                    \qquad(0\le j<J).             \tag{11}
\]
We may use equality in (11), since decreasing a cutoff cannot increase either diagonal. The largest tested log threshold is at most \(\max(64,24tV)\). The normalized distance in (2) is at most
\[
 \frac{J+16}{m}
   +64\sqrt{\frac{131Q_*}{c}}\,
          \frac{z_0^{-(1+\delta)/2}}{\sqrt{g_L(z_0)}}
   +28\sqrt{\frac{2Q_*}{c}}
                 \sum_{j\ge1}\frac{z_j^{-\delta/2}}{\sqrt{g_L(z_j)}} .
                                                                    \tag{12}
\]
At each fixed \(L\), \(J=O(1+\log m)\), and the first term tends to zero along the fine meshes. The remaining expression tends to zero with \(L\) by dominated convergence of the dyadic series. In fact it suffices that its limsup be strictly below \(1/2\). The upper bound uses the infinite series only to compare the **finite** lists of distances, without any spectral assumptions for \(j\ge J\).

Thus if arbitrarily large fixed \(L\) admit arbitrarily fine joint hits, meaning all the required bounds on the same ring at each hit with the stated common constants and functions, then some one fixed \(L\) gives arbitrarily fine hits with \(K_m<1/50<\log(53/50)\). This is the six-percent strip test. No limit of \(L\) depending on \(M\) is needed. Even an arbitrarily slowly diverging extra factor at each fixed threshold suffices. A power beyond the first in (11) can also be replaced by \(z_j a_j\) with \(a_j>0\) and \(\sum_{j\ge1}a_j^{-1/2}<\infty\), using the corresponding last two terms in (12).

### 5. Number of cutoffs and comparison with heat

With ordinary ranks one may keep \(j=0\) and use only a sparse list of the higher cutoffs. Fix \(0<\eta<\delta\) and take
\[
            j_1=1,\qquad j_{k+1}=\lceil(1+\eta)j_k\rceil
\]
as long as the tested indices are below \(J\). At each tested \(j_k\) require (11) and \(32\log(4N_{\Lambda_{j_k}})\le z_{j_k}\). Use that same cutoff for \(j_k\le j<\min(j_{k+1},J)\). The rank requirement then holds at \(z_j\) and \(z_j\le z_{j_k}^{1+\eta}\). Thus (11) holds for this filled list with exponent
\((1+\delta)/(1+\eta)-1>0\) in place of \(\delta\) and with the extra factor at \(j_k\) throughout its range. This still diverges for every fixed \(j\). One may retain the truncated version at \(j=0\). If using truncated diagonals on the higher ranges as well, the test at the first index of each range must use the largest truncation height \(e^{9z_j/4}\) visited there, still with the log rank bound at the first index. A smaller truncation height alone does not justify the larger one.

There are \(O(1+\log\log m)\) distinct cutoffs in this sparse version. The proof continues to move through \(O(1+\log m)\) thresholds. YM-R227 instead uses a finite list of times for the average of the log heat diagonal of the full invariant generator, with all eigenvalues contributing to each heat kernel. Here all spectral data stop at the indicated cutoffs. The cost at larger log thresholds can call for higher cutoffs than the physical low frequencies. No comparison of the two sufficient hypotheses in both directions is asserted.

### 6. Massive scalar count

Take the real Gaussian comparison with precision \(t(\Delta+\mu_0^2)\) on this four-dimensional lattice, \(\mu_0\ge c_0/M\), \(c_0>0\). This check concerns only the spectral estimates. The bounded-link deletion in (3) is specific to the compact Wilson action. As in YM-R226 Section 6, the eigenvalues of the reversible Gaussian scalar generator are \(\sum_k n_k\omega_k\) with nonnegative integer Hermite degrees \(n_k\) and precision eigenvalues \(\omega_k\), with real multiplicities. For reduced lattice frequencies,
\[
                  \frac{m^2}{t}\omega_k
                      \ge c_0^2 L^2+4|k|^2.
\]
This uses the sides at most \(2m\) and \(\sin x\ge2x/\pi\) on \([0,\pi/2]\).

Write \(N(E)\) for the number up to scaled energy \(E=m^2\Lambda/t\), including the constant. For every \(y>0\) the geometric series over occupation numbers gives
\[
 \begin{split}
        \log N(E)
           &\le yE+\sum_{h\ge1}\frac{e^{-y h c_0^2 L^2}}h
                          \sum_{k\in\mathbb Z^4}e^{-4yh |k|^2}\\
           &\le yE+C_{c_0} y^{-2}.
 \end{split}                                                       \tag{13}
\]
For the first bound weight each configuration of energy at most \(E\) by at least \(e^{-yE}\), take the product of geometric series and expand the negative logarithms. Extending the frequency set only increases the bound. For the second, comparison with the Gaussian integral in each coordinate gives a lattice sum at most \(C(1+(yh)^{-2})\). The mass factor for \(L\ge1\) makes the product at most \(C_{c_0}(yh)^{-2}\), and \(\sum h^{-3}<\infty\). The term from the zero spatial and temporal frequency is included. Taking \(y=E^{-1/3}\) gives \(\log N(E)\le C'_{c_0} E^{2/3}\) for all \(E>0\).

Choose \(\alpha>0\) so small that \(C'_{c_0}\alpha^{2/3}\le1/128\) and \(\alpha z_0^{3/2}\le c_0^2/2\). Use
\[
        E_j=\max\{\alpha z_j^{3/2},\, c_0^2 L^2/2\},\qquad
        \Lambda_j=(t/m^2)E_j .
\]
When the second term dominates, only the constant occurs. This includes \(j=0\). Otherwise \(\log N(E_j)\le z_j/128\), sufficient for the ordinary rank criterion at \(j\ge1\). These cutoffs give (11) with \(\delta=1/2\) and the extra factor \(\max(1,c_0^2 L^2/(2\alpha z_j^{3/2}))\). For the full dyadic list the normalized distance apart from rounding is \(O(L^{-1/3})\). Indeed the high-step terms are bounded by a constant times \(\min(\sqrt{z_j}/L,z_j^{-1/4})\). Sum the first expression up to \(L^{4/3}\) and the second above it, using geometric series. The last bounded-density step costs \(O(1/L)\). The estimate at every energy in (13) explains why a power \(3/2\) can be used even as the top tested threshold grows with the mesh.

### 7. What the last projection can miss

For a check of the allowance in (6), consider an independent two-state coordinate with rare probability \(p\le1/2\), refreshed at an arbitrarily small positive rate. A normalized centered eigenfunction has squared values \((1-p)/p\) on the rare atom and \(p/(1-p)\) on the common one. If it is the only nonconstant eigenfunction below \(\Lambda_0\), its contribution to \(N(\Lambda_0,z_0)-1\) is at most \(p(e^{144}+1)\). Thus even the stronger first line of (1) can hold while the gap of \(\mathcal L\) tends to zero at any chosen rate.

For example append this coordinate to the Gaussian comparison in Section 6 and take \(p(e^{144}+1)\le10^{-6}\). At the first cutoff the original nonconstant Gaussian modes are absent. Retain the truncated test at \(j=0\), since an ordinary count can now include the rare mode. The additional coordinate is a jump process used for counting alone. At the larger cutoffs the ordinary count increases by at most a factor two, still within the test since \(32\log8+z_j/4\le z_j\) for \(z_j\ge128\). This calculation only tests the spectral conditions. It does not give the augmented model a Wilson crossing or show that such a rare mode occurs in the physical theory. A delocalized slow mode can violate (6). The clipped diagonal is an integral under the original law and does not permit arbitrary deletion of slow eigenvalues.

## Not done / not checked

GAP: neither the Wilson rank profile nor the last projection bound has been proved at physical running. The Gaussian calculation counts excitations of a different generator. A finite list of spectral cutoffs can still entail very large subspaces. The argument does not infer these inputs from transfer positivity or from a few measured modes. There is no unconditional physical strip estimate, continuum construction or mass gap.

## Resume here

Estimate the log count or the capped projection diagonal on the unconditioned Wilson field at the higher thresholds, and test whether the nonconstant low subspace satisfies (6). These tasks have different tolerances for states localized on rare configurations.
