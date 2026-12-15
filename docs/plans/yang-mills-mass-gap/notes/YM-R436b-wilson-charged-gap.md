# YM-R436b. Charged extensions of the finite-step Wilson gap

## Result

Assume the Wilson jump bounds and periodic logarithm of YM-R428c K3a and K3b. The same relative perturbation estimate applies to a sector with fundamental external charges or winding electric flux. If the K3b drift bound is \(\delta<1\), the dimensionless log-transfer cost with two external charges at distance \(R\) is at least \(\kappa(1-\delta)R\). In a winding sector \(\sigma\ne0\) it is at least \(\kappa(1-\delta)L|\sigma|_1\), with \(\kappa=-\log(I_2(t)/I_1(t))\). A single-bond fundamental source sector has cost at most \(\kappa\). The estimates use the stated finite anisotropic Wilson lattice and leave the spatial cutoff in place.

## Labels

**Conjectured**, conditional on source audits of K3a and K3b. The extension, nearest-neighbor comparison, and identification of the loop reading are paper arguments.

## Evidence

### 1. Relative jump bound with a charged operand

Let \(L_i=-\log a_i(t)\) on label \(i\), with \(a_i(t)=I_{i+1}(t)/I_1(t)\), and let \(\mathcal L=\sum_e L_e\). The physical logarithm \(g(\tau)\) in K3b is still gauge invariant and symmetric on the spatial lattice. We claim its derivative satisfies the same bound
\[
        \|\mathcal N'(g(\tau))f\|_{\mathcal A}
                         \le \delta\|\mathcal L f\|_{\mathcal A}
 \tag{1}
\]
on arbitrary scalar graph-domain \(f\). For matrix-valued \(f\) sum over matrix entries.

At degree two, the proof of YM-R436 gives the same weight \(d_l/(d_i d_j)\) for a gauge-invariant first operand and arbitrary second operand. This only uses the partial trace of the edge fusion projector and is independent of whether the multiplier is \(k_i\) or \(L_i\). Thus the K3a two-factor bound carries over with the same constant. For degree at least three, the translated arbitrary coefficient has norm bounded by
\[
 \|\pi_i(U)-I\|_{\rm op}\|C\|_1
 \le i\sqrt{2(1-\operatorname{ReTr}(U)/2)}\|C\|_1 .
\]
In a conjugated angular basis each eigenvalue is \(e^{im\phi}\) with \(|m|\le i\) integer, and the scalar bound follows from \(|1-z^m|\le |m|\,|1-z|\). Since \(L_i\ge i\kappa\), this is the coefficient bound used after replacing individual defect factors by the fundamental defect in K3a. Its estimates for every \(n\ge3\) therefore hold unchanged with one arbitrary operand. The edge sum uses symmetry only for the \(n-1\) copies of \(g(\tau)\). Summing the exponential derivative gives (1) with the same \(\delta\) as K3b.

The mixed product estimate at degree two also preserves the graph domain when one factor is physical and one arbitrary. For finite jump measures of K3a, the quotient generator at \(g\) equals
\[
 -e^{-g}\mathcal L(e^g f)+f e^{-g}\mathcal L(e^g)
   =-\mathcal L f+\sum_{n\ge1}\frac{D_{n+1}(g,\ldots,g,f)}{n!}.
\]
The finite-measure form follows by expanding the weighted jump increment \(e^{g(UV)-g(U)}(f(UV)-f(U))\); use the corresponding finite-measure operators on both sides before taking the limit. The polynomial roots and the mixed graph bound allow coefficientwise passage and graph-norm extension just as in K3a. This uses only the graph-domain exponential of the physical operand. It does not require a Banach algebra exponential for arbitrary nonphysical functions.

### 2. Static and winding costs

Write \(T=e^{sM/2}\exp(-\mathcal L)e^{sM/2}\). The same operator on component functions preserves the external gauge-covariant sector of YM-R436. The surrounding kick and the positive periodic normalizer of K3b are gauge invariant, so applying their normalized flow to a charged eigenfunction gives
\[
 f'=-\mathcal L f+\mathcal N'(g)f,\qquad
 f(1^-)=(\lambda/\lambda_0)f(0^+)
\]
in the charged sector, with the same vacuum eigenvalue \(\lambda_0\). This sector has no constants. Every occupied odd edge costs at least \(\kappa\). The source parity path forces at least \(R\) such edges and the winding seam count forces at least \(L|\sigma|_1\) in the respective cases. Smoothness of the nonzero transfer eigenfunctions is as in K3b and the mixed graph-domain bound handles the positive normalizer. Apply the same Dini estimate directly to \(f\), with \(\|\mathcal L f\|_{\mathcal A}\ge\kappa R\|f\|_{\mathcal A}\) or its winding version, then compare the phase endpoints. This proves the two lower bounds.

With a normalized vacuum \(\psi\) of the symmetric transfer, a shortest line gives the external trial insertion \(U_\gamma\psi\). The zero-temperature \(q\)-step reading of its temporal rectangle is
\[
 \big\langle U_\gamma\psi,(T_{\rm source}/\lambda_0)^q U_\gamma\psi\big\rangle
      \le e^{-q\kappa(1-\delta)R}.
 \tag{2}
\]
For the identity with the Wilson rectangle, integrate the spatial slice kernels with their temporal site variables on the open interval. By successive slice rotations, the temporal links on that interval can be set to identity. The two endpoint open transporters then contain the ordered temporal-link factors at the two source sites. These factors are exactly the vertical sides of the original rectangle. The boundary vacuum is unaffected by the rotations and the gauge average on the interval is the external covariant projection. The normalization uses the ordinary vacuum at the ends and its eigenvalue per step. This argument concerns a ground-state expectation; it makes no corresponding claim for an unprojected finite-period trace.

### 3. A single-bond upper bound

For neighboring sources at the endpoints of one link, differentiate the Wilson convolution weight \(e^{t\chi_1/2}\) on that link. Its normalized kernel after multiplication by \(\chi_1/2\) has label-\(i\) Fourier multiplier
\[
 \frac{\partial_t[c(t)a_i(t)]}{c(t)}
       =a_i(t)a_1(t)+a_i'(t)\ge a_i(t)a_1(t),
 \qquad c(t)=\int e^{t\chi_1(U)/2}\,dU .
\]
The derivative of \(\log c(t)\) is the fundamental average \(a_1(t)\), and each \(a_i(t)\) is increasing by the tilted ratio argument in K3a. The Fourier inequality is in quadratic form order even though the differentiated kernel is signed. For the single-bond transporter \(U_e\), summing the open-line matrix entries in the trial Rayleigh quotient yields exactly this differentiated kernel, with the other electric and magnetic factors unchanged. Indeed \(\frac12\operatorname{ReTr}[U_e(x)^*U_e(y)]\) is the half-trace of the one crossed temporal face in temporal gauge. The covariant trial is normalized and its Rayleigh quotient is therefore at least \(a_1(t)\lambda_0\). This gives the upper cost \(\kappa\). The identity uses a single link and does not factorize for a many-link transporter.

## Not done / not checked

GAP: The two K3 inputs, this charged extension, and the Wilson rectangle attachment require an independent audit. No upper bound for sources at arbitrary separation is proved by the single-bond argument. These strong-electric finite-lattice bounds give no lower bound for the neutral continuum Hamiltonian.

## Resume here

Audit the degree-two partial trace, the arbitrary-operand character difference, and the phase endpoints for the external sector. Verify the trial multiplier in Section 3 at a one-link hand control. Compare a separate reflection-positivity route before attempting a many-link upper bound.
