# YM-R248 | Retaining quadratic energy for soft collective modes

## Result

The joint block estimate of YM-R241 allows an ordinary quadratic gradient bound for a family of delocalized directions on the actual Wilson exterior. With \(n\) exterior links and \(p=35/4\), a deterministic projection up to link rotations can have both rank and leverage parameter of order \(n^{1/10}\). More generally the leverage bound below allows any fixed power below \(27/70\). The estimate holds at all the YM-R238 dyadic distances with an additive error tending to zero on its optimizing families. Independent rotations of each link frame, including rotations depending on the field, preserve the conclusion for the specified family.

This gives a split entropy test. A coarse record may retain soft information at a cost measured with quadratic gradients in those directions. Conditional entropy on the remaining modes may be tested with exponent \(q=2p/(p+1)\) at block width \(b_j=\min(M,m/2^j)\). A coefficient of order \(t^{-q/2}b_j^{(2p-4)/(p+1)}\) gives a total weighted hard-mode charge of order \(L^{-2}\) at \(m=LM\). A bound on the soft information and the conditional hard entropy for the Wilson law remains open.

A massless Gaussian field with the constant mode removed shows why a single worst-direction scalar test is inadequate. Bounded binary labels on its low Fourier modes already carry information of order \(16^j\) at the \(j\)-th cost. Their individual link slopes fit the pointwise bound on the tested Wilson families. An unrestricted scalar \(q\)-entropy inequality on a noncompact Gaussian fails even in one dimension.

## Labels

**conjectured**. Paper derivation using the block moments of YM-R241, the actual optimizing families and physical restart of YM-R238, and the mixed-gradient comparison of YM-R246. The Gaussian tests below use standard Euclidean coordinates with the gradient metric stated explicitly. They do not identify Fourier coordinates with physical Wilson observables.

## Evidence

### 1. A high-probability quadratic comparison on the Wilson exterior

Work at the even periodic volumes and coupling of YM-R241. Let \(n\) count exterior links, of order \(m^4\) for the packing of YM-R240. There are at most \(c_0 n\) blocks for a numerical \(c_0\). In product orthonormal frames let \(\Pi_e\) be the projection onto the three tangent coordinates at link \(e\). The inputs of YM-R241 (6)–(7) imply
\[
 W^{-1}\preceq A_0 I+\sum_b R_b D_b,\qquad
 D_b=\sum_e n_{be}\Pi_e,\qquad
 \sum_b n_{be}=6,\qquad \sum_e n_{be}\le108 .
\]
For distinct blocks \(b\) and \(1<p<14013/1600\) they give
\(\mathbb E\prod_{b\in S} R_b^p\le a(t)^{p|S|}\) with \(a(t)\le C_p \exp(-\varsigma_p t)\). Thus \(\mathbb E\prod_{b\in S}R_b\le a(t)^{|S|}\), without any independence assumption. The same comparisons can be used for retained chord coordinates of YM-R245 since its inverse form is bounded above by the retained diagonal and the invariant coefficients have the same joint law. There \(\sum_b n_{be}=6\) still holds for each retained link and each block uses at most 108 retained incidences.

Fix a deterministic orthogonal projection \(P_0\) in these frames. Its maximum squared link projection, or leverage, is required to satisfy
\[
          \max_e\|\Pi_eP_0\|_{\rm op}^2\le \ell/n .
\]
In particular \(r=\operatorname{rank}P_0\le3\ell\), since each link block has real dimension three. For every unit \(w\) in the range of \(P_0\), put \(u_b=\langle w,D_b w\rangle\). Then \(0\le u_b\le v=108\ell/n\) and \(\sum_b u_b\le6\). For \(T>0\) truncate \(Z_b=\min(R_b,T)\). The chord of the exponential function on \([0,1]\) gives
\[
 \mathbb E\exp\!\left(\frac{\sum_b u_b Z_b}{vT}\right)
 \le\mathbb E\prod_b\left(1+\frac{(e-1)u_bR_b}{vT}\right)
 \le\exp\!\left(\frac{6(e-1)a(t)}{vT}\right).
\]
The second inequality uses the joint estimate for distinct blocks after expanding the product. Once \(6(e-1)a(t)\le1/4\), the probability that the truncated sum exceeds \(1/2\) is at most \(\exp(-1/(4vT))\). Take a \(1/4\)-net of the unit sphere of the range, of size at most \(9^r\). For a positive matrix its norm is at most twice the largest quadratic form on this net, by the triangle inequality. Pay once for any block exceeding \(T\) by the union bound. Outside probability
\[
      h_n\le c_0 n(a(t)/T)^p+9^r\exp\!\left(-\frac{n}{432\ell T}\right) ,
                                                                    \tag{1}
\]
one has \(P_0\sum_b R_b D_b P_0\preceq P_0\). For a finite list of deterministic projectors the outlier event is still paid once and the net terms are summed.

The same event works for every \(P=O P_0 O^*\) with \(O\) block-diagonal orthogonal in the three coordinates of each link, even if \(O\) depends measurably on the field. Each \(D_b\) commutes with all such \(O\). Consequently \(P W^{-1}P\preceq(A_0+1)P\) there. For any tangent covector \(z\) the dual Cauchy–Schwarz inequality in the \(W\) metric now yields
\[
                        |Pz|^2\le(A_0+1)\langle z,Wz\rangle .
\]
In particular link rotations induced by site gauge transformations preserve the event and the estimate. This bound allows an arbitrary component of \(z\) perpendicular to \(P\).

Take \(T=n^\beta\) and \(\ell\le C n^\gamma\). For any \(\beta>2/p\) and \(2\gamma+\beta<1\), (1) gives \(n(1+t)^3h_n\to0\) at logarithmic tuning, also for \(O(\log\log m)\) projectors. This yields all \(\gamma<(1-2/p)/2\) when \(p>2\). At \(p=35/4\) this is \(27/70\), and \(\gamma=1/10,\ \beta=1/3\) is an explicit choice. These are asymptotic estimates. The exponential rate available from YM-R241 can be very small when \(p\) is close to its upper endpoint. The chord step may instead use the joint first moment via a smaller exponent in YM-R241, keeping \(p\) in the union bound for outliers. This net bound assumes a deterministic list up to the link rotations just described. For arbitrary field-dependent projectors with the same leverage a weaker simultaneous result follows by bounding \(\|P\sum R_bD_bP\|\le(108\ell/n)\sum_b R_b\). In that case the same truncation works when \(\ell a(t)\) is sufficiently small and \(n/(\ell T)\) grows sufficiently fast. The stronger polynomial rank range has not been derived for that broader class.

For \(F_i=\sqrt{\pi_i g_i}\) and \(G_e^2=\sum_i|d_eF_i|^2\), the actual conditional likelihoods in YM-R246 Section 4 satisfy \(G_e\le S=C(t+t^2)/\alpha\) when \(\alpha\ge2800t\). This uses the full-field optimizing likelihoods followed by the seven-link integration. It also holds on retained chord partials. Write \(\mathcal E_W=\sum_i\int\langle dF_i,WdF_i\rangle\,d\rho\). On the exceptional event use \(\sum_i|P dF_i|^2\le\sum_eG_e^2\le nS^2\), obtaining
\[
       \sum_i\int|P dF_i|^2\,d\rho
                         \le(A_0+1)\mathcal E_W+n S^2 h_n .          \tag{2}
\]
Since \(\theta=\alpha^2/(32t)\), \(\theta n S^2 h_n=O(n(1+t)^3 h_n)\) for \(t\ge1\), uniformly over the admissible strides. No bounded-gradient claim about arbitrary competitors in the exterior entropy supremum is used.

### 2. A test with separate coarse and conditional information

View the \(F_i^2\) as conditional probabilities of a label given the field \(X\). For a deterministic or randomized record \(Y\) of \(X\), whose channel is independent of the label given \(X\), write \(D\) for the full label information and \(D_{\rm soft}\) for the information between the label and \(Y\). Their difference is the mean conditional label information and equals \(\mathbb E_Y\sum_i\operatorname{Ent}_{\rho(\cdot\mid Y)}F_i^2\), using homogeneous entropy. The following two estimates suffice on the actual optimizing families, for a projector as in Section 1 and \(c=A_0+1\),
\[
 \begin{aligned}
      D_{\rm soft}&\le d_s+\frac{\theta}{2c}
                           \sum_i\int|P dF_i|^2\,d\rho ,\\
      D-D_{\rm soft}&\le d_h+\sum_e A_e\|G_e\|_{L^q(\rho)}^q .
 \end{aligned}                                                       \tag{3}
\]
All coefficients in (3) are nonnegative. The first is a bound on the record's actual information or on its effective dimension at a given quadratic energy. The second can follow from conditional scalar \(q\)-entropy inequalities on the fibers, uniform or integrated with the actual weights. For example a tensorization estimate for conditional block entropies followed by block scalar bounds \(M_B\sum_{e\in B}\int|d_e v|^q\) gives \(A_e=(2/q)^q\kappa\sum_{B\ni e}M_B\) for tensorization factor \(\kappa\), with the corresponding defects included in \(d_h\). This requires a proven comparison to these actual ambient coordinate derivatives on the fibers. Conditioning can change both the constants and the directions. In particular an arbitrary choice of Wilson Fourier coordinates supplies neither line of (3).

For \(K_e=(\int B_e^{-p})^{1/p}\), YM-R241 gives \(\|G_e\|_q^2\le K_e\int B_e G_e^2\). Maximizing \(A_e x^q-(\theta/(2K_e))x^2\) and using (2) therefore proves
\[
 D-\theta\mathcal E_W
   \le d_s+d_h+\frac{\theta nS^2 h_n}{2c}
       +2^p c_p\,\theta^{-p}\sum_e A_e^{p+1} K_e^p,\qquad
       c_p=\frac{(p/(p+1))^p}{p+1}.                                \tag{4}
\]
This is a direct bound at the full-field maximizer. In applying YM-R238 (8) use (4) at its conditional averages in place of the supremum bound, paying the same full-field gradient bill and the same block entropy. The argument giving (10) uses precisely this maximizer, so its restart uses the right side of (4) as the cost at that stride. It does not infer (2) on an unrestricted exterior ensemble.

Write \(\delta_0=1/64\) for the restart factor, distinct from \(q\). On its list \(d_j=\lfloor m/(8\cdot2^j)\rfloor\), \(\alpha_j=\delta_0 d_j\), \(\theta_j=\alpha_j^2/(32t)\), \(0\le j\le\lceil\log_2\log_2 m\rceil\). Thus \(t\theta_j\) is bounded above and below by fixed positive constants times \(m^2 4^{-j}\) on sufficiently fine meshes. At fixed \(L\) let \(m=LM\). Choose \(b_j=\min(M,m/2^j)\), with harmless bounded rounding, and \(\kappa_q=(2p-4)/(p+1)\). If the conditional coefficients in (3) satisfy \(A_e\le C t^{-q/2}b_j^{\kappa_q}\) uniformly and the \(K_e\) stay bounded, as follows here from \(K_e\le A_0+6a(t)\) by YM-R241 (8), then the last term of (4) is at most
\[
           C' 16^j \min(1,2^j/L)^{2p-4}.                            \tag{5}
\]
Indeed \(n=O(m^4)\), \(q(p+1)/2=p\), and \(\kappa_q(p+1)=2p-4\). For \(p>3\) the sum with weights \(\delta_0^j\) is \(O(L^{-2})\). Before \(2^j\) reaches \(L\) it is a geometric sum increasing with ratio \(2^{2p-6}\), and afterwards it is a tail of \(4^{-j}\). The repeated shortest stride in YM-R227 (9) has weight at most \(\delta_0^J\) before the fixed numerical prefactor and obeys the same bound. Thus (5) allows the natural borderline block power without assigning the largest block coefficient to every stride. For example \(d_s+d_h\le C16^j\phi(4^{-j}L^2)\) with bounded \(\phi\) tending to zero at infinity has vanishing weighted sum as \(L\to\infty\). The inputs must hold together on arbitrarily fine meshes at the chosen fixed multipliers, with the running and block-coefficient condition of YM-R238 or a valid replacement for that condition.

### 3. Gaussian obstructions with the gradient in site coordinates

Take a real scalar on the four-torus of sides \((m,2m,2m,2m)\), with \(n=8m^4\) sites, constant mode removed and Gaussian density proportional on that subspace to \(\exp(-t\sum|\nabla X|^2/2)\). In this example \(n\) counts sites and the coordinate index \(e\) denotes a site. Gradients use the Euclidean subspace metric embedded in the site coordinates. A normalized nonzero real Fourier vector \(v\) has \(\max_e|v_e|\le\sqrt{2/n}\), and its coefficient in that direction \(\langle X,v\rangle\) has variance \(\lambda=1/(t\omega^2)\), with \(\omega^2=\sum_j4\sin^2(\pi k_j/n_j)\). For a long nonzero mode, \(\lambda\) is of order \(m^2/t\).

For \(Z=\langle X,v\rangle/\sqrt\lambda\) take \(u_\pm=(1\pm\eta\sin Z)/2\) with fixed \(0<\eta<1\). These are positive posterior probabilities with fair priors. They carry a constant \(d>0\) of label information. The \(q\)-energy of either \(u_\pm^{1/q}\), summed over the original coordinates, is at most a constant times \(\lambda^{-q/2} n^{1-q/2}\) because the derivative in \(Z\) is bounded. Its homogeneous entropy is a positive constant. Therefore a scalar \(q\)-entropy coefficient without a defect of this size must obey
\[
              A_m\ge c\,\lambda^{q/2} n^{q/2-1}
                  \ge c' t^{-q/2}m^{3q-4}
                  = c' t^{-q/2}m^{(2p-4)/(p+1)} .                  \tag{6}
\]
This matches the global dimension threshold in the power of \(m\) already for bounded densities. Moreover no finite unrestricted scalar coefficient or fixed additive defect works on even one unbounded Gaussian for \(q<2\). With \(v_s^q=\exp(sZ-s^2/2)\) its entropy is \(s^2/2\), while its \(q\)-energy as a function of \(Z\) is \((|s|/q)^q\). This second obstruction concerns the scalar hypothesis on arbitrary densities. The first obstruction requires only bounded binary labels.

One can see the multiplicity in the entropy cost itself. For each \(j\) take independent real modes with \(1\le k_\nu\le2^j\) for all four coordinates, using one cosine per wave vector. These \(16^j\) vectors are independent under the Gaussian law at the indicated fine meshes, since the negative partners are omitted and \(2^J\ll m\). Their variances satisfy \(\lambda_k\ge m^2/(16\pi^2 t4^j)\). Use the product of the preceding binary channels as the label, with \(\eta=1/2\). The information per mode is \(d\ge\eta^2(1-e^{-2})/4\), using the lower bound by half the squared bias \((2u_+-1)^2/2\) on the divergence from a fair bit. The squared gradient paid per mode is \(b/\lambda_k\) with \(b=\int\sum_\pm|d_Z\sqrt{u_\pm}|^2\le\eta^2/(4(1-\eta^2))\). In the sum over all labels cross terms vanish pointwise by \(\sum_\pm\sqrt{u_\pm}\,d\sqrt{u_\pm}=0\). The mixed energy is bounded above by this ordinary quadratic energy. The registered \(\theta_j\) has \(\theta_j/\lambda_k\le16\pi^2/(32\cdot64^2\cdot64)\), so the cost is at least \(d\,16^j/2\). Already \(j=0\) keeps a positive lower bound as \(L\) increases. The corresponding log derivative in one site coordinate is at most \(C32^j\sqrt t/m^3\), below the link slope allowed at these strides for large \(m\). Admissibility by slope alone does not identify these labels with a specific optimizer. An unpinned noncompact zero mode would have no probability law. None of these conclusions requires that mode.

### 4. What a soft charge can buy in the Gaussian model

For actual independence of soft and hard Gaussian components, the coarse amplitudes \(\widehat F_i=(\mathbb E_{\rm hard}F_i^2)^{1/2}\) satisfy \(\sum_i\int|d\widehat F_i|^2\le\sum_i\int|P dF_i|^2\) by differentiating the independent average and using Cauchy–Schwarz. At a quadratic coefficient \(s>0\), a valid soft price is
\[
              d_s=\tfrac12\sum_{k\ {\rm soft}}[\log(2\lambda_k/s)]_+ .
\]
Indeed add independent Gaussian observations in the soft directions until the posterior variances are \(\min(\lambda_k,s/2)\). Their mutual information with the input is the displayed sum by Gaussian determinant ratios. The posterior Gaussian entropy inequality then bounds the remaining label information by \(s\sum_i\int|d\widehat F_i|^2\). This is the Gaussian observation comparison of YM-R231, now used only on a specified sector. It supplies the first line of (3) for arbitrary labels in this model. It supplies no compact scalar \(q\)-entropy inequality on the other unbounded modes.

With an actual lattice mass \(\mu/M\) for fixed \(\mu>0\), the variances become \(1/[t(\omega_k^2+(\mu/M)^2)]\). Take \(s=\theta_j/(2c)\). The Gaussian price vanishes whenever \(2^j\le c' \mu L\) for a sufficiently small constant \(c'>0\) depending only on the chosen numerical scale. In all cases with \(\mu L\ge1\) it is \(O(16^j)\), even when the soft list contains all contributing modes. To check this, center the wave-vector representatives and use \(\omega_k^2\ge c_1 |k|^2/m^2\). Only \(|k|\le C2^j\) enter. Integrating the count of \(\log(C4^j/(|k|^2+(\mu L)^2))>u\) over \(u\ge0\) gives \(O(16^j)\) by the four-dimensional lattice ball count. For the possible constant mode the positive log is \(O(1+j)\) in this range. Hence the weighted soft charges are \(O((\mu L)^{-2})\) for large \(L\). A Fourier cutoff at wavelength \(b_j\) has rank of order at most \((m/b_j)^4\), up to fixed factors, and a plane-wave subspace has link leverage of order its rank divided by \(n\). This fits Section 1 on all the fine meshes at each fixed \(L\). The mass in this calibration is an input, and the unrestricted Gaussian and the Wilson conditional hard estimates are different questions.

## Not done / not checked

GAP: No suitable soft record, split entropy estimate or conditional block tensorization has been established for the interacting Wilson measure. A field-dependent choice of arbitrary Fourier-like directions cannot use the deterministic net bound solely because its rank is small. The Gaussian diagnostic exhibits real information in massless modes and supplies no spectral conclusion for Yang–Mills theory.

## Resume here

Seek a gauge-invariant coarse record for the Wilson exterior with a controlled information cost after the projected quadratic budget in (3). A compatible conditional estimate needs the block coefficient in (5) at each actual stride and the same coupling and geometry as the record bound.
