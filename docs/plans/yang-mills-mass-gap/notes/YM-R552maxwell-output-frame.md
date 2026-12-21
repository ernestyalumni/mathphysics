# R552 Maxwell output frame — exact gauge Gaussian information calibration

**Status.** A finite-dimensional noncompact Maxwell control for the output-frame and entropy localization argument in R552cs 421bfa597, including its correction 749bcbde4. The proof identifies what local conditional entropy and posterior comparison can already accomplish in a massless gauge model. Nothing here establishes the analogous ordinary compact non-Abelian Wilson conditions.

## 1. Exact one-step conditional precision after integrating gauge directions

Let the discrete spatial torus have three dimensions, all sides at least four, with real oriented cochains \(C^0,C^1,C^2\). Write \(d_0:C^0\to C^1\), \(d_1:C^1\to C^2\) for the coboundaries in the unweighted cell inner products. Thus \(d_1d_0=0\). Let \(P\) be the orthogonal projection onto \(\mathcal H=\ker d_0^*\), including the harmonic cochains. Use noncompact real spatial link fields \(A_t\), scalar time connectors \(\phi_t\), and the quadratic Euclidean action

\[
 \frac{\beta}{2}\sum_t\{\|A_{t+1}-A_t-d_0\phi_t\|^2+\|d_1 A_t\|^2\}.
\]

One can take three independent real colors in this Gaussian control. Fix earlier slice C and adjacent following slice Y with current slice X strictly between. Divide out the interior spatial-gradient gauge directions and the constant parts of the time connectors on the earlier arc only. In a finite conditional bridge this can be done explicitly: integrating each earlier \(\phi_t\) over the mean-zero scalar space gives a Gaussian determinant independent of the endpoints times

\[
 \exp[-\tfrac{\beta}{2}\|P(A_{t+1}-A_t)\|^2].
\]

The pure-gradient directions of unpinned earlier spatial slices then drop out; fix those coordinates to zero when performing the remaining integrations. The harmonic directions have finite Dirichlet bridge integrals at fixed endpoints. This defines the normalized finite conditional control without requiring a translation-invariant probability on noncompact harmonic variables.

The earlier-arc factor as a function of \(PX\) is Gaussian. Write its quadratic part as \(\beta\langle PX,BPX\rangle/2\). Since it is a Schur complement of a positive quadratic form, \(B\succeq0\) on \(\mathcal H\). The endpoint appears only in the last earlier temporal face, whose quadratic block is the identity on \(\mathcal H\); the current spatial potential is excluded from the earlier-arc factor. The Schur-complement subtraction is positive, so \(B\preceq I_\mathcal H\). These arguments include arbitrary positive earlier temporal length. If earlier linear coordinates are additionally pinned, the same conclusion follows by restriction of the positive joint form before taking its Schur complement.

Now retain the one outgoing time connector and choose its output frame, so that \(\phi_{\mathrm{out}}=0\). The actual resulting conditional field X ranges over the **full raw real spatial links**, including gradients; the outgoing face pays \(\|X-Y\|^2\), not its transverse projection. Its precision divided by \(\beta\) is

\[
 A=I+d_1^*d_1+PBP .                                      \tag{1}
\]

In particular \(I\preceq A\), and on each spatial link the diagonal of \(d_1^*d_1\) is four because four distinct spatial plaquettes touch that link. Hence \(A_{ee}\le6\). The corresponding three-color block is \(A_{ee}I_3\). This is a gauge-aware finite-bridge statement, including any transverse and harmonic components; no positive physical mass enters (1). The gradient gauge directions themselves have conditional mass from the fixed outgoing frame.

## 2. Gaussian entropy localization for arbitrary probe densities

Let \(\pi\) be the Gaussian conditional prior (1), with actual precision \(G=\beta A\), or its three-color copy. Partition its coordinate indices into disjoint blocks \(S\), each a link (one or three colors). Whitening \(z=G^{1/2}(X-\bar X)\) gives a standard normal law. Given the outside coordinates, the missing subspace is \(\operatorname{ran}(G^{1/2}E_S)\), where \(E_S\) embeds block coordinates. Its orthogonal projector is

\[
 P_S=G^{1/2}E_S(E_S^*GE_S)^{-1}E_S^*G^{1/2}.
\]

Therefore \(\sum_S P_S\succeq\kappa I\), with
\(\kappa=\lambda_{\min}(G)/\max_S\|E_S^*GE_S\|\ge1/6\).

Here is the Gaussian entropy argument. For a positive smooth density f relative to standard normal, let \(K_S\) be conditional expectation onto the orthogonal complement of \(P_S\). The Gaussian Ornstein--Uhlenbeck semigroup commutes with each orthogonal conditional expectation. The standard entropy dissipation identity

\[
 \operatorname{Ent}_\gamma f=\int_0^\infty
   E_\gamma\frac{|\nabla P_t f|^2}{P_t f}\,dt
\]

follows by differentiating Ent along the OU flow, integrating by parts and letting \(P_t f\) approach its mean. The gradient of \(K_S P_t f\) is the conditional expectation of \((I-P_S)\nabla P_t f\). Cauchy--Schwarz with denominator \(P_t f\) bounds its relative Fisher information by the corresponding projected relative Fisher information of \(P_t f\). Summing and integrating yields

\[
 \sum_S\operatorname{Ent}_\gamma(K_S f)
             \le (m-\kappa)\operatorname{Ent}_\gamma f,
\]
where m is the number of blocks. The conditional entropy chain rule therefore gives the approximate tensorization

\[
 \operatorname{Ent}_\pi f\le6\sum_S E_\pi
           \operatorname{Ent}_{\pi(\cdot|X_{S^c})} f .       \tag{2}
\]

Approximation by smooth densities with truncation and monotone convergence extends the inequality to the entropy-finite posterior laws. Thus, for any probability probe whose joint law has this Gaussian marginal X, application to its posterior densities gives

\[
 I(U;X\mid H)\le6\sum_e I(U;X_e\mid H,X_{\ne e}),            \tag{3}
\]

at the stated fixed Gaussian bridge pins H. The probe need not be a linear function. If earlier raw reveal histories are incorporated as fixed data in (1), the proof applies when they consist of linear Gaussian coordinates of the earlier fields. For arbitrary nonlinear earlier histories additional pin control would be required. For the full probe, (3) only assumes the prior (1).

There is also a useful local comparison for a **Markovized** probe. Take a full earlier Gaussian context Z on the earlier arc (including the backward staple after fixing its gauge, if desired), and condition the base on H and all other current links. With unmodified Gaussian probabilities, the conditional variance of one current link before revealing Z is \((\beta A_{ee})^{-1}\), and after revealing all previous-slice and incoming connector data it is \((6\beta)^{-1}\). Additional gauge variables independent of this local Gaussian bridge can be dropped. The ratio of the conditional covariance matrices is \(A_{ee}/6\ge5/6\), since \(A_{ee}\ge1+4=5\) by (1). In the color-independent model this holds identically in each color.

For the Gaussian channel from X_e to the linear earlier data Z given the base, the largest squared canonical correlation is at most \(1-A_{ee}/6\le1/6\). To see its information implication, whiten the input and output Gaussian laws, perform the singular-value decomposition of their cross covariance, and express the channel as a product of scalar Gaussian-noise channels with correlations at most \(\rho=\sqrt{1-A_{ee}/6}\), plus independent extra output coordinates. Each smaller-correlation channel is an additional degradation of OU at correlation \(\rho\). The OU relative-entropy contraction is by \(\rho^2\), obtained by integrating the Gaussian log-Sobolev inequality along its flow. By data processing the channel from X_e to Z contracts relative entropy to its Gaussian reference by at most this same factor. Thus for any artificial probe \(U^*\) with \(U^* \to X_e\to Z\) conditional on the base, and the true Gaussian input marginal, the information \(I(U^*;Z)\) is at most \((1/6)I(U^*;X_e)\). The remaining information after learning Z is at least \(5/6\) of the local information. In using this control for an actual earlier probe one must construct the Markovized joint law or account for the original probe's dependence on Z. It is not an assertion about arbitrary nonlinear tilted Gaussian priors or about compact Wilson covariances.

## 3. The massless spectral control

These two local Gaussian information estimates coexist with vanishing physical energy at long wavelength. On each nonzero transverse spatial Fourier mode with curl eigenvalue \(\lambda(k)=4\sum_{j=1}^3\sin^2(k_j/2)\), the positive transfer is the scalar discrete Gaussian oscillator with kernel proportional to

\[
 \exp[-\tfrac{\beta}{2}(x-y)^2-\tfrac{\beta\lambda(k)}4(x^2+y^2)].
\]

The normalized successive oscillator eigenvalues have ratio \(\exp(-\omega(k))\), where \(\cosh\omega=1+\lambda/2\); this is the Mehler kernel (equivalently compare its diagonal and cross terms to the Mehler coefficients). Hence \(\omega=2\operatorname{asinh}(\sqrt\lambda/2)\). At physical mesh a and fixed box side L, the smallest nonzero transverse spatial mode has \(\omega/a\sim2\pi/L\) as a goes to zero, and then vanishes as L grows. Harmonic modes may separately be pinned to avoid noncompact zero-mode normalization; the nonzero transverse modes alone give this limiting obstruction.

The output-frame prior maintains its entropy constant in this very same regime. This explains precisely why the actual conditional spatial exposure alone, even with a local Gaussian posterior coefficient bounded away from zero, cannot establish the demanded physical energy decay. A scale-dependent lower amount of cumulative score dissipation per unit physical time, with the correct long-wavelength normalization and return order, remains necessary. The compact Wilson proof must control its own integrated-past covariance and chart removal, as well as that subsequent time accumulation.

