# The massless photon and a low-information two-boundary reference

**Review of a Grok 4.7 proposal.** Its independent calculation concerned the nonzero modes of a free Gaussian field on a periodic box of shape \(n\times(2n)^3\). The massless example does obstruct a low-information reconstruction, including for non-Gaussian reference laws. The proposed numerical floor of \(0.811\) for a fitted product of Gaussian pairs does not establish this value for general reconstructions. The following bound holds without a same-variance, Gaussian or mode-independence assumption on the reference. All quantities here are dimensionless and all logarithms are natural.

## Distance to a law of small mutual information

Let \(p\) be a joint law and suppose that its positive unit amplitude \(\sqrt p\), in product coordinates, has largest Schmidt coefficient \(\sigma\). Equivalently, \(\sigma\) is the largest singular value of the integral operator with kernel \(\sqrt p\). Let \(q\) be any joint law with \(I(q)\le\eta\). Then
\[
 D(p\Vert q)\ \ge\ -2\log\cos
       \bigl[(\arccos\sigma-\arccos e^{-\eta/2})_+\bigr].            \tag{1}
\]
Use a common dominating product measure, for instance the product of sums of the respective marginals when both joint laws have densities with respect to their marginal products. A local change to such coordinates preserves the nonzero singular values. The divergence bound is immediate if the left side is infinite. Otherwise, let \(r=q_Xq_Y\) and write \(F(u,v)=\int\sqrt{uv}\). By Jensen, \(F(q,r)\ge e^{-D(q\Vert r)/2}\ge e^{-\eta/2}\). The unit vector \(\sqrt r\) is a product, so \(F(p,r)\le\sigma\) by the operator norm. The triangle inequality for angles of unit vectors and \(D(p\Vert q)\ge-2\log F(p,q)\) give (1). A side-local stochastic lifting of a reference of mutual information at most \(\eta\) has mutual information at most \(\eta\) by data processing. Formula (1) therefore applies to the lifted law irrespective of the structure of its individual marginals.

The angle to product states and its relation to the largest Schmidt coefficient are classical; the short operator proof above states which version is used. [Wei and Goldbart, *Physical Review A* 68, 042307 (2003)](https://doi.org/10.1103/PhysRevA.68.042307).

## A six-mode lower bound

For a single free oscillator with thermal parameter \(\varepsilon=nE\), the opposite-slice positive amplitude is the normalized half-period Mehler kernel. The squared singular values are the thermal occupation probabilities \((1-e^{-\varepsilon})e^{-k\varepsilon}\), \(k\ge0\). This is the same Gaussian control and transfer normalization as YM-R13. On the zero-mode-removed massless scalar torus, the first spatial shell comprises six real oscillators (three pairs of opposite momenta, cosine and sine). For an even time side \(n\ge2\) their common lattice parameter is
\[
 \varepsilon_1=2n\,\operatorname{arsinh}\sin(\pi/(2n))\le\pi.
\]
The six-mode positive amplitude is a product across the modes; its largest Schmidt coefficient across the **two boundaries** is \((1-e^{-\varepsilon_1})^3\le(1-e^{-\pi})^3\). In the free continuum scalar it equals the latter value. A factorized free Maxwell polarization has the same nonzero-mode control. Project both laws to these six pairs. Relative entropy and mutual information cannot increase in the projection. At \(\eta=1/160\), this proves the cutoff-uniform lower bound
\[
 D(p_{\rm full}\Vert q_{\rm full})\ \ge
 -2\log\cos\big(\arccos[(1-e^{-\pi})^3]-\arccos[e^{-1/320}]\big)
 \ \simeq\ 0.18591.                                                 \tag{2}
\]
In particular the obstruction resides already in finitely many long-wavelength modes. For comparison the largest possible R124 sufficient budget for \(d=1/80\), attained at a pure coarse anchor, is \(-\tfrac12\log[(1+e^{-1/80})/2]<1/160\). An anchor meeting an R124 purity bound need not have low mutual information; (2) addresses the stated low-information family of reconstructions. Neither the Gaussian control nor the entropy inequalities identify the interacting compact U(1) or SU(2) law with a free field.

## Corrections to the proposed argument

1. A relative entropy from a product law to a correlated reference does not, in general, bound the sum of the divergences of its marginals from below. For a point mass on \((1,1)\) and a reference with masses \(\delta,1-\delta\) on \((1,1),(0,0)\), the joint divergence is \(-\log\delta\) and the sum of the marginal divergences is twice that. The reference mutual information can be made arbitrarily small by taking \(\delta\downarrow0\). Thus the proposal's addition of separate marginal lower bounds cannot certify its claimed general floor. Formula (2) uses a single joint projection.
2. Keeping both equal-time marginals fixed while modifying only the opposite-slice Gaussian correlations leaves every observable on either one slice exactly unchanged. The shell's contribution to a one-slice gradient variance is a different calculation. It cannot be counted as the *change* in that variance when only cross-correlations are erased.
3. Isolated flat configurations of a finite gauge group do not imply that the full periodic purity cost tends to zero at weak coupling. For the four-dimensional \(\mathbb Z_2\) Wilson theory on a fixed torus with \(v\) vertices, there are \(2^{v-1}\) flat coboundaries and \(2^4\) holonomy classes. With \(4v\) Haar links and \(6v\) plaquettes, \(Z_v\sim 2^{3-3v}e^{6\beta v}\) for the weight \(e^{\beta\sum_p U_p}\). At fixed box, \(Z_{2v}/Z_v^2\to1/8\), giving \(\kappa\to\log8\). This finite-volume count needs no thermodynamic polymer expansion. An independent product at a special coupling is a different finite-group control.
4. The stiffness scaling of a noncompact Gaussian covariance leaves its Gaussian correlations unchanged. The corresponding assertion about the full compact Wilson measure requires a uniform comparison and treatment of its holonomy sectors. The calculation supplies none. The separate finite-mesh free-mode numerical table was not independently certified here.

**Evidence.** The external run ended at its turn limit after emitting its mathematical reply. The raw transcript has SHA-256 `30893a0e6394701ea52927ea60a8dab21751b4954301ef81df5f9261bd83bc58`. This note records a Codex review of that reply. The dimension-free comparison (1) and the six-mode value (2) are a proposed replacement derivation awaiting review by another family. The physical seed, the uniform interacting boundary-law estimate, and the mass gap remain open.
