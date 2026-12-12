# YM-R213r | Review of the complex propagation estimates

## Result

The corrected YM-R213 recovers an ordinary-correlation exponent arbitrarily close to \(\sqrt{2g/(3t)}\) at small \(g/t\), with constants chosen before the limit. YM-R214 gives a discrete bound at every positive ratio and reaches at least \(\operatorname{arcosh}(1+g/(3t))\) for \(g/t\ge5\). Its universal constant \(50000\) survives the review. The stronger prefactor suggested in the Grok reading drops a necessary exponential factor.

## Labels

**conjectured**. Paper review of the finite-volume implications for the unit-quaternion Wilson law with the stated fixed links and single-time density factors. The scalar spectral hypotheses, the physical reference estimate and the number of transfer modes require separate evidence.

## Evidence

### 1. Complex phases and the spectral poles in YM-R213

Let \(a=d(L+w)^{-1}F\), \(\theta=\arg(w)/2\), \(y=e^v a\) and \(u=e^{i(\tan\theta)v}y\), with inner product linear in its second argument. Then \((\mathcal H+w)a=dF\). For \(x=v_i-v_j\), the Hermitian coefficient of the Hessian after rotating the pairing through \(-\theta\) is \(\cos\theta(\cosh x-i\tan\theta\,\sinh x)\). The comparison term is \(\cos\theta\,e^{-ix\tan\theta}\). The difference divided by \(\cos\theta\) is the convolution of \((1+\tan^2\theta)e^{-ir\tan\theta}\) with \(\sinh(x-r)\) from zero to \(x\) for \(x\ge0\), with conjugation for \(x<0\). Its absolute contribution is at most \(\sec\theta(\cosh x-1)\) times the Hessian block norm. The rough Laplacian and Ricci preserve the link summands. Same-time Hessian blocks commute with the multiplier. The mixed-time Schur row bound is \(3t(\cosh\kappa-1)\). More explicitly a spatial row has two full steps and four half steps, a temporal row has twelve half steps, and the half-step factor is at most one quarter of the full-step factor.

The rotated \(w\) term contributes \(|w|\cos\theta\,\|y\|^2\). It absorbs the row error when \(3t(\cosh\kappa-1)\le(\operatorname{Re}\sqrt w)^2\). The full posterior Hodge energy of \(u\) dominates \(\|d^*u\|^2\), including for this nonexact form. The multiplier equals one on \(dF\) and has absolute value \(e^{\kappa D}\) on \(dG\). This gives \(|\Psi(w)|\le\sec\theta\,e^{-\kappa D}\|F\|\|G\|\), with no spectral assumption on one-forms.

For \(w=g(z^2-1)\), a scalar spectral value \(q=\lambda/g<1\) produces a pole at \(a=\sqrt{1-q}\). Subtract \(e^{Aa}\) from the numerator **after** multiplication by \(e^{Az}\). The divided difference is \(A\int_0^1 e^{A(a+s(z-a))}ds\), and the other factor \(z+a\) has positive real part in the right half-plane. Spectral values \(q\ge1\) have their roots on the imaginary axis. These facts justify local uniform domination and analyticity. Subtracting a low-frequency projection directly from \(F\) would generally destroy its coordinate support.

On the arc \(|z|=H\), \(x=\operatorname{Re}z\ge d_0\), a nonreal \(z\) has \(\operatorname{Im}w=2gx\operatorname{Im}z\ne0\), and at its sole real point \(z=H\) one has \(w>0\). This fixes the branch throughout the arc, resolving Grok's objection. Directly,
\[
 \frac{(\operatorname{Re}\sqrt{z^2-1})^2}{x^2}
       =1-\frac{2}{H^2+1+|z^2-1|}\ge1-H^{-2}.
\]
Thus the stated secant constant and \(A=D\,\operatorname{arcosh}(1+g(H^2-1)/(3t))/H\) are admissible by concavity of \(\operatorname{arcosh}(1+v^2)\) on \(v\ge0\). The high-spectrum cost on the vertical edge is proportional to \(e^{A d_0}\) because the real part of \(z\) is fixed there. Splitting the low terms at \(d_1\) costs \(e^{A d_2}/[d_0(d_2-d_1)]\) and \(2N_A/(d_1^2-d_0^2)\), with \(N_A=\int_{q<1}e^{Aa}\,d|\tau|\). The arc subtraction costs \(N_A/(H^2-1)\) and evaluation at \(z=1\) restores at most \(N_A\). These give both constants in YM-R213 (1). Kimi and Opus correctly retain the whole arc.

### 2. Which spectral and rate claims follow

The remaining low-energy norm has pointwise weight \(\exp[-A(1-\sqrt{1-q})]\). The bound \(1-\sqrt{1-q}\ge q/2\) gives the heat-time comparison at \(A/(2g)\). Completing the square gives \(\sqrt{1-q}-h(1-q)\le1/(4h)\) and the second comparison at \(Ah/g\). The integrated version can be applied directly over the good observations to the vector regressions. Neither test requires a gap for unrelated vectors. Smooth approximation is used for the support-local resolvent estimate before invoking scalar spectral information.

At fixed \(H,d_2\) the relative small-ratio coefficient is \((1-d_2)\sqrt{1-H^{-2}}\). Taking \(H\) large and \(d_2\) small increases the fixed prefactors. For \(D=m/2-O(1)\) and \(g=c t(\log m)^2/m^2\), the exponent **after squaring** exceeds \(3\log m\) when \(c>27/2\) and the constants are suitably chosen. This divides the earlier sufficient coefficient \(54\) by four. YM-R209 had already replaced \(\log m\) by \(\log L\) in the bounded-reference argument. There \(D=(L/2-b)M\), so the additional factor \(1-2b/L\) must be retained until choosing a large fixed \(L\). Prefix exceptions cost \(2\log H_t\sum_i p_i^{\rm bad}\). Screening exceptions cost their integrated information \(\Lambda(E)\), including both precision tails. For the low-spectral alternative YM-R213 (11), the norm of the combined good-set low part must vanish in the stated successive limits. The exceptional charge stays absolute.

The one-link source in YM-R198 (5) is its conditional density at a specified spin given all other links, centered by its mean at that spin. Its dependence is on the incident staples, extending at most one additional time unit. The probability normalization in the entropy bound is applied before integration over that tested spin. For the separate transfer result positivity refers to the excited eigenvalue ratio. Its eigenfunction can change sign. At fixed spatial size divide that eigenfunction by the positive ground function, then center and normalize under each finite ring. An invariant scalar bound along unbounded periods gives the stationary bound at fixed separation. Taking large-distance roots removes the prefactor. This applies to each positive excited eigenvalue in the projected space. It supplies no multiplicity estimate. In the same units the earlier YM-R193 rate squared has leading coefficient \(\pi/(3\sqrt3)\), smaller than \(2/3\).

### 3. Signed temporal faces and the YM-R214 strip

Left-trivializing the four directed face factors in the common initial frame gives the mixed price \(-\operatorname{Re}(u_i u_j P)\) for \(i<j\). Writing \(P=p_0+p\) gives \(u_i\cdot(p_0u_j+u_j\times p)\). The normal matrix \(Bv=p_0v+v\times p\) has eigenvalues \(p_0,p_0\pm i|p|\), of modulus at most one. For a chosen eigenvalue \(\eta\), put \(r=\sinh(v_0-v_2)\), \(u=\sinh(v_0-v_1)\) and \(v=\sinh(v_2-v_1)\). The temporals have equal weights. The upper off-diagonal of the direct spatial block is \(-ir\eta\). That of the product \(NN^*\) of the two temporal routes is \(uv(\eta^2+|\eta|^2)=2uv\eta\operatorname{Re}\eta\). These are orthogonal as complex numbers. Either sign of the face matrix is therefore bounded by diagonal \(b/2\) on its two spatial slots and \(b/6\) on its two temporal slots, where \(b^2=4\sinh^2 k+48\sinh^2(k/2)\). Indeed the spatial Schur complement costs at most \(l+\sqrt{\sinh^2 k+l^2}=b/2\) with \(l=12\sinh^2(k/2)/b\). A spatial link has two temporal faces and a temporal link has six. Scalar diagonal bounds survive the pullback from each face's own frame. No common face eigenbasis is required.

For \(z=x+iy,\ x>0,\ |y|\le\pi/2\), the imaginary part of \(p_a(z)\) has the sign of \(y\) off the real axis. In the estimate for \(R(z)\), use \(x/\sinh x\ge1/\cosh x\), then the residual \((\cosh x-1)(y/\sin y-\cos y/\cosh x)\ge0\). The function \(\cos y+y/\sin y\) decreases to \(\pi/2\). Thus \(w=tp_a(z)-g\) avoids the scalar singularities also on real \(x>0\) since \(w>-g\) there. This is scalar continuation. No continuation of the full Hodge resolvent across its spectrum is needed.

On the horizontal edges the imaginary slack is \(S(a-\nu)^2/a\), with \(S=\sinh x\) and \(\nu^2=1+6/(1+\cosh x)\). The squared zero of \(m_a(z)\) at the tangency pays for the squared denominator and its factor \(q/(q+1+g/t)\) handles the small-\(S\) end. The two factors in YM-R214 (7) are bounded by 12 and 4. With the numerator estimate this gives \(337=1+48\cdot7\) for the horizontally weighted expression. In the Jordan decomposition of the real scalar cross spectral measure, both nonzero positive transforms have imaginary parts of the same sign and are positive on the real line. The principal square roots thus give \(|B(z)|\ge1+|\Psi(w)|\), with \(B(\kappa_a)<6\). This denominator controls the left and damped far-right edges. Grok's suggested prefactor \(120\) ignores \(|e^{Dz}|=e^{Dx}\) on the horizontal edges. The complex weighted resolvent estimate is needed there. The evaluation multiplier is at least \(1/20\), giving \(337\cdot6\cdot20=40440<50000\). The damping is sent to zero only after the right boundary tends to infinity. For real data only \(F\)'s spectral support in \([g,\infty)\) is needed for this denominator. Real and imaginary parts inherit it for complex \(F\).

### 4. Gaussian controls and reading record

The decreasing coefficient ratios for \(R(x)/(\cosh x-1)\) give its supremum \(4/\pi-1\). With \(a=\sqrt{24/\pi-5}\) this gives the relative bound strictly above \(\sqrt{12/13}\) of the target, by concavity of \(\operatorname{arsinh}\). At \(a=3/2\) the ratio falls below \(5/24\) by \(x=\operatorname{arcosh}(8/3)\). Thus \(h=g/t\ge5\) gives at least the target by monotonicity of \(p_a\). For one homogeneous jump length the Gaussian chain has \(\cosh\omega=1+g/J\), saturating the exponential coefficient after the period tends to infinity and then the separation tends to infinity. For the mixed Gaussian face example eliminating the temporal amplitude gives \(\cosh\omega-1=h(h+16)/(2(h+24))\). Its effective coefficient \(2(h+24)/(h+16)\) runs from three to two. These are obstructions for the class containing the Euclidean Gaussian models. The remaining mixed Wilson target at smaller finite \(h\) is open.

The five readings were Grok 4.7, Kimi K3.1 Pro and Opus 5.5 on YM-R213, and Grok 4.7 and Opus 5.5 on YM-R214. The revisions specify the analytic domains, the exceptional charges, the signed half-time paths and the range of the Gaussian sharpness statement. No further change to the displayed constants is indicated.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R213 | Grok 4.7 | 983d2ddac52b637c66c5f2d4fa83be406d6d403980532b0b5a99cf066985b8c4 | e1ff76b5ca03444efcd558ceb1a9aa9ea836e8b415aa641a885706fb49757ff8 |
| R213 | Kimi K3.1 Pro | 983d2ddac52b637c66c5f2d4fa83be406d6d403980532b0b5a99cf066985b8c4 | b83689084bbfa5db7fb51c10fcc7df1f112caea159e607789223f509a16fa265 |
| R213 | Opus 5.5 | 983d2ddac52b637c66c5f2d4fa83be406d6d403980532b0b5a99cf066985b8c4 | f7776c95e1e3314f1488b633b40715dbf10abee7afdbe5f8421e8c93e167c604 |
| R214 | Grok 4.7 | ef6a5b95109243ba00e5bb199b6754db9c026d189569dcac6684440b71e7fa47 | 710b9ccc18c0b8db0f5fa46b821114a4def25982d1dcec6c047c1f9fb4b8a05a |
| R214 | Opus 5.5 | ef6a5b95109243ba00e5bb199b6754db9c026d189569dcac6684440b71e7fa47 | 05d48b19ee1b779fb89b9632b1e5d7a202fa8b002120a5520812fee5e9a0b36b |

## Not done / not checked

GAP: The scalar spectral support or the corresponding heat estimate for the physically weighted Wilson sources is open. A bounded reference at the same coupling and the number of low transfer modes are separate issues. Neither a physical strip hit nor the continuum mass gap has been verified.

## Resume here

Estimate the actual integrated low spectral weight of the screened invariant regressions or the corresponding one-time heat norm. The two signed temporal paths are available for any further finite-ratio propagation estimate.
