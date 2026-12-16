# YM-R702r. Audit of the continuum tensor-network route

## Result

**Changes.** The two merged R702 commits are a useful free-scalar
calibration. The literature scope and seed-bound direction needed
correction. A trial ground-state energy gives a lower bound on the
vacuum transfer eigenvalue. A separately certified upper bound on the
complementary heat trace completes the useful finite-box implication.

## Evidence

### Literature and attribution

- Franco-Rubio and Vidal, [Phys. Rev. D 103, 025013](https://doi.org/10.1103/PhysRevD.103.025013), §III and Eq. (71), give gauge-invariant continuum Gaussian cMERA for free massless \(U(1)\) in \(d+1\) dimensions. Their massive finite-scale vector family and their gauge-invariant massless limit have different constraint properties.
- Roose and Zohar, [arXiv:2511.10189v2](https://arxiv.org/html/2511.10189v2), §§2.1 and 2.3, give gauged continuous PEPS, verify Gauss law for the stated ansatz and display the one-dimensional truncated gauged cMPS in Eq. (34). Their illustrated truncation limits accessible electric-field and particle-density states. Their §3 gives a generating-functional and transfer strategy with its own regularization requirements.
- Tilloy, [arXiv:2604.10284](https://arxiv.org/html/2604.10284v1), §§4.2.2–4.2.3, uses positivity and linear programming for scalar RCMPS spectral estimation. Equations (4.2.8)–(4.2.16) distinguish relaxation from spectral grid discretization and describe unknown correlator bias. A fitted slack or stability across bond dimensions is insufficient for a rigorous correlator error bound. Positivity-based spectral reconstruction already has this and [lattice precedents](https://doi.org/10.1103/PhysRevD.99.094508).

### Exact finite-box certificate and counterexample

Let \(T=e^{-a_t H}\) be positive, \(p a_t=L\), and assume the
displayed thermal traces finite. Put \(A=T^p\),
\(\lambda=\|A\|=e^{-LE_0}\), and \(s=\operatorname{Tr}A/\lambda-1\)
for a simple vacuum. For normalized \(\psi\) in the form domain,
the spectral theorem and Jensen give
\[
e^{-L\langle H\rangle_\psi}\le q_\psi:=\langle\psi,A\psi\rangle
 \le\lambda.
\]
If \(B_+\ge\operatorname{Tr}[(1-P_\psi)A]\), then
\(0\le s\le B_+/q_\psi\). Indeed \(\operatorname{Tr}A=q_\psi+B\),
and \((q_\psi+B)/\lambda-1\le B/q_\psi\). Equivalently one can
combine a Rayleigh upper energy \(U\) with a full upper trace \(Z_+\)
to get \(s\le e^{LU}Z_+-1\).
For the normalized purity cost,
\(\kappa=2\log(1+s)-\log(1+\sum_{j>0}e^{-2L(E_j-E_0)})\).
Thus \(B_+/q_\psi\le e^{1/90}-1\) suffices for \(\kappa\le1/45\)
in the same physical volume, time and sector sum.
For the higher-rank transfer version and trace-loss bounds see R411.

An exact vacuum and zero energy variance do not control \(B_+\).
Take \(T=\mathrm{diag}(1,a,\ldots,a)\) with \(M\) repetitions,
\(0<a<1\), and the exact vacuum as the trial. Then \(s=M a^p\).
The multiplicity can become arbitrarily large at fixed \(a\).
Excited Ritz energies upper-bound ordered exact energies and hence
lower-bound their individual unnormalized Boltzmann weights.
Temple-type ground-energy lower estimates require a supplied
excited spectral separator and solve a different part of the problem.

### Scalar calibration

The Gaussian energy square, optimal profile and sign of the
oscillatory \(x^{-2}\) tail agree with the read-only derivation.
With the implemented fixed infrared endpoint \(k_{\rm IR}\),
the frozen profile has a positive energy floor with leading term
\(k_{\rm IR}^5/(30\pi m^3)\) when \(k_{\rm IR}/m\) tends to zero.
The excess integrand can be evaluated as
\(\epsilon_k\sinh^2(f-f_*)\), avoiding cancellation.
Piecewise-constant \(\chi\) yields piecewise-linear \(f\).
Interpolating the exact profile gives an \(O(h^2)\) profile and
\(O(h^4)\) energy upper bound on the resolved band, plus the
fixed infrared floor. The reported ratios check a finite range
of bin sizes. The constant high-\(k\) covariance gives a contact
distribution, and the stated separated-point correlator uses
the distributional or Abel convention.

## Unresolved inputs

Full or residual trace control on the matched interacting Wilson box
remains the numerical gate. A Gauss-law-preserving continuum ansatz is
useful for a trial or a free calibration. Its auxiliary transfer
spectrum, vacuum fidelity and low-rank excited weight each require
their own comparison to the physical Wilson transfer.
The audit read the two merged commits and checked the equations
against the cited sources. It ran no new numerical acquisition.
