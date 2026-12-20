# YM-SUSY2. Pure-theory translation bootstrap, and the soft-transfer power it needs

Status: conditional paper derivation, pending independent cross-family review. Source Kai Xu, arXiv:2612.20720v2, Dec. 17, 2026, Section 7 and Appendix E. Source SUSY1 scope note. No supercharge or chiral-ring claim is made in this packet.

## 1. Ordinary conserved stress tensor test

Assume a continuum local quantum field theory with spectrum in the forward cone, cyclic unique vacuum, symmetric conserved stress tensor and its translation Ward identity on products of compact local smears. Work with metric +---. Let D be the trace-free, three-form-free antisymmetric projection of the first derivative of T, as in Xu (7.1) with J=0. No tracelessness of T is assumed.

For constant translation vector a and smooth step θ(t/R), zero below -R and one above R, define
\[
 V_\mu=x^2a_\mu\theta(t/R)/6,\quad
 B_{\alpha\beta}=\partial_\alpha V_\beta-\partial_\beta V_\alpha,
 \quad w_\beta=\partial^\alpha B_{\alpha\beta},
\]
\[
 C_{\alpha\beta\gamma}
 =\tfrac12(3\partial_\gamma B_{\alpha\beta}
          -g_{\alpha\gamma}w_\beta+g_{\beta\gamma}w_\alpha).
\]
As in Appendix E.1, C has compact time support and is dimensionless in x/R. Indeed in the past B,w,C vanish; in the future B=(xαaβ−xβaα)/3 and w=a, C=0. Its cyclic sum is zero by dB=0 and symmetry of the metric. Its trace is (3-4+1)w/2=0. Its divergence is
\[
 \partial^\alpha C_{\alpha\beta\gamma}
 =\partial_\gamma w_\beta
\]
since ∂·w=0. Thus C pairs with the projected derivative exactly as with the raw derivative. Let χ(x/R) be one on a Euclidean radius 2 and supported in radius 3. The commutator of
\[
 L_R=-\int \chi(x/R)C^{\alpha\beta\gamma}(x)D_{\alpha\beta\gamma}(x)\,d^4x
\]
with any fixed compact local test equals the corresponding stress tensor translation commutator for sufficiently large R. Integration by parts yields the χ ∂γwβ Tβγ term and a boundary term with ∂χ C. The latter is supported where |t|≤R and Euclidean radius≥2R, hence |spatial x|≥√3 R, uniformly spacelike from the test eventually. Replace w by aθ: their difference vanishes outside the time strip, and conservation moves its derivative to a boundary with the same spacelike property. The remaining integral is the usual stress charge with normalized time smear θ'/R and spatial cutoff beyond the causal hull of the test. This proves the Ward identity, up to an overall sign convention. The SUSY current term was never used. It is essential to supply the actual stress tensor on the same continuum theory, locality and the Ward identity.

## 2. General conditional bootstrap

Suppose D and ∂D have energy-compressed field norms with the usual smooth transfer multiplier calculus and a common dense local-product domain. Write
\[
 B(E)=\max_I\|P_E D_I P_E\|,\qquad
 G(E)=\max_{I,\mu}\|P_E\partial_\mu D_I P_E\|.
\]
Require polynomial large-energy growth, and the two small-energy estimates
\[
 B(E)=o(E^5),\qquad
 \|P_E(D_I)_{\le \tau}P_E\|\le C E^{5-\alpha}\tau^\alpha,
 \quad 0<\tau\le E\ll1,\quad \alpha>1 .
\]
The latter uses smooth transfer localization on relative momentum; the support of compressed momentum transfer lies in a fixed multiple of E by the forward-cone spectrum. The first condition is an all-state field bound, not a vacuum norm. Smooth dyadic division away from the origin gives a high-transfer norm at most C G(E)/τ by summing inverse derivative norms O(1/(2^j τ)). With b=B(E)/E^5 and g=G(E)/E^6, this yields
\[
 b\le C(s^\alpha+g/s),\qquad
 b\le C' g^p,\quad p=\alpha/(\alpha+1),\quad s=\tau/E .
\]
For g≥1 use bounded b; for g=0 let s→0. Here 2p>1 exactly when α>1.

Choose small e, E_n=e(1+2^{-n})/2, h_n=E_n-E_{n+1}=e2^{-n-2}, and R_n=L2^{2n}/e, L≥4. Use the translation commutator with D to bound G(E_{n+1}), initially with compact mollification of D and then with the source's uniform energy-multiplier/domain assumptions. Inserting P_{E_n} between the two fields bounds the low term by C R_n^4 B(E_n)^2. On the complement, the energy transfer of the compactly smeared L_R is at least h_n, hence by smooth Fourier tails its block norm is bounded by R_n^4(R_n h_n)^-N times the corresponding field norm on a larger energy cutoff. For energies between E_n and 2e, use B(2e); on dyadic larger bands use B(2^{l+1}e). The assumed low-energy O(E^5) and polynomial global growth give B(Ke)≤C e^5 K^m for K≥1, m≥5 sufficiently large, uniformly e small. Summing with N>2m gives a remainder bounded by C_N R_n^4 (R_n h_n)^-N e^{10}. Thus with b_n=B(E_n)/e^5,
\[
 b_{n+1}\le C L^{4p}2^{8pn} b_n^{2p}
            + C_N L^{(4-N)p} 2^{(8-N)pn}.
\]
Constants may absorb the fixed e/E_{n+1} ratio. Pick \lambda>8p/(2p-1) and \kappa\ge4p/(2p-1), N>2m with (N−8)p>\lambda and (N−4)p>\kappa. The induction target a L^{-κ}2^{-λ n} closes: the nonlinear term divided by the target at n+1 is at most C a^{2p-1} L^{4p−κ(2p-1)} 2^{λ+[8p−λ(2p-1)]n}; choose a small; the tail ratio is at most (C_N/a) L^{(4−N)p+κ}2^{λ+[(8−N)p+λ]n}, choose L large. Then choose e small enough to enter the induction by B(e)=o(e^5). For α=3/2, p=3/5, κ=12 and λ=25 reproduce the source parameters. The monotonicity of B gives P_{e/2}D P_{e/2}=0.

For d<e/2, the low-low matrix elements of L_R vanish; its remaining transfer to energies above e/2 is at least e/2−d. The same Fourier-tail estimate, dyadic summation and polynomial bounds give ||L_R P_d||+||L_R^*P_d||→0. Ward on products of compact local smears A, paired between Ω and P_d, then yields HP_d AΩ=0. Cyclicity and boundedness of HP_d imply HP_d=0. With uniqueness of the translation-invariant state in the sector and the spectrum condition, there is a positive energy interval devoid of excited states. This remains a conditional theorem requiring all hypotheses including the local stress tensor and uniform operator norms. Lorentz invariance then translates a positive energy gap to positive invariant mass.

## 3. A concrete massless obstruction to the initial estimate

Consider the ordinary four-dimensional free massless scalar and canonical symmetric conserved stress tensor. Its vacuum-to-two-particle tensor amplitude is, up to nonzero normalization/sign,
\(t_{\mu\nu}(p,q)=p_\mu q_\nu+q_\mu p_\nu-g_{\mu\nu}(p\cdot q)\).
At p=(ω,ω,0,0), q=(ω,−ω,0,0), k=p+q=(2ω,0,0,0) in the stated signature, t00=t11=0 and t22=t33=2ω². The projected derivative difference D_{022}−D_{011} has nonzero amplitude proportional to ω³: metric trace terms cancel between these two spatial diagonal components, and the three-form term vanishes for repeated indices. This holds on a positive-measure neighborhood of such momenta. The amplitude is homogeneous of degree three. Two massless one-particle measures d³p/(2|p|) each scale by E², so the square norm of the vacuum-to-two-particle compression below total energy E is exactly c E^{10}, c>0, by dilation p=Ep',q=Eq'. The integral is finite by polynomial amplitudes on the compact energy domain and integrability at zero. Consequently B(E)≥c' E^5 at every E. Locality, conservation, spectrum, cyclic vacuum and ordinary Ward identities cannot alone supply the strict little-o hypothesis.

Likewise merely a dimension-four stress bound ||P_E T P_E||≤CE^4 gives a soft-transfer estimate with α=1 by taking the derivative through a smooth small transfer filter. Its interpolation exponent is p=1/2, and this particular nonlinear iteration has no superlinear gain. The supersymmetric charge/anticommutation argument in Xu supplies precisely a stronger input. A pure-YM proof would need another genuine low-transfer suppression mechanism plus strict all-state smallness, perhaps informed by the native conditional-variance program. Neither follows from the finite tensor results.

## 4. Independent review request

Check E.1 support, contractions and trace cancellation; this generalized α iteration including energy and transfer cutoffs; point field domain assumptions; and massless scalar spectral amplitude/control. Search for prior literature on stress tensor Ward bootstrap. Do not infer the two open estimates for pure SU2. Any review must distinguish a conditional analytic implication from evidence for its premise.
