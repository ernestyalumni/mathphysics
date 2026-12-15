# YM-R414. What the transfer spectrum can certify

## Result

The periodic transfer gives an exact route to finite-box purity. Inserted observables need matrix elements as well as eigenvalues, and at finite period both time arcs contribute. A simple top eigenvalue on a finite slice establishes transfer decay at that slice. A physical mass gap requires control in physical units along the specified regulator and volume family. Fisher zeros supply a distinct analytic test. Even an exact zero-free partition function can accompany a closing gap in an abstract positive transfer family. The experiments below target the complete thermal trace, including neutral excitations.

## Labels

The transfer identities and finite counterexamples are paper derivations for review. Reading claims describe the cited papers' scope. The CUDA agenda specifies controls and success conditions. The SU(2) omitted trace and continuum estimates are open.

## Evidence

### 1. Transfer moments and two time arcs

On a fixed spatial slice let \(T\ge0\) be trace class with simple top eigenvalue \(\lambda_0>0\), unit top eigenvector \(\Omega\), and normalized operator \(S=T/\lambda_0\). Write \(Q=1-|\Omega\rangle\langle\Omega|\), \(r=\|QSQ\|<1\), and \(s_N=\operatorname{Tr}(QS^N)\). The periodic partition function is \(\operatorname{Tr}T^N\). Its one-insertion expectation is \(\operatorname{Tr}(S^N A)/(1+s_N)\). The two-insertion expression is
\[
 \frac{\operatorname{Tr}(S^{N-\tau} A S^\tau B)}{1+s_N},
 \qquad 0<\tau<N.
\]
After centering \(A,B\) in the vacuum, put \(M=\|A-\langle A\rangle_\Omega\|\|B-\langle B\rangle_\Omega\|\). Split both powers into their vacuum and complementary pieces. The term with two vacuum projections vanishes. Each term with one vacuum projection is bounded by \(Mr^\tau\) or \(Mr^{N-\tau}\). The term with two complementary pieces is bounded by \(Ms_N\) by the Schatten Hölder inequality, with conjugate exponents \(N/(N-\tau)\) and \(N/\tau\). Centering by the thermal expectation instead adds a product bounded by \(M(s_N/(1+s_N))^2\). Thus
\[
 |\operatorname{Cov}_N(A,B)|\le M\left[
 \frac{r^\tau+r^{N-\tau}+s_N}{1+s_N}
 +\left(\frac{s_N}{1+s_N}\right)^2\right]. \tag{1}
\]
At fixed slice, \(s_N\le r^{N-1}s_1\). Taking \(N\to\infty\) at fixed \(\tau\) gives a connected vacuum bound \(Mr^\tau\). For the autocorrelation of a self-adjoint observable the leading decay exponent equals \(-\log r\) if its centered vacuum vector has nonzero projection onto the top excited eigenspace. A selection rule can remove that component.

Two exact periodic examples use \(T=\operatorname{diag}(1,r)\), \(0<r<1\). For the off-diagonal matrix with two off-diagonal entries equal to one, the connected expectation is \((r^\tau+r^{N-\tau})/(1+r^N)\). For the projector onto the second coordinate the connected expectation is \(r^N/(1+r^N)^2\), independent of \(\tau\). Both follow by multiplying the two-by-two matrices. They test time orientation, normalization, and centering.

Meurice's arXiv:2612.06189v1, “Positivity and ergodicity” and “2D O(3) gap from transfer matrix,” motivate this transfer comparison. Positive finite transfer and finite-slice clustering are steps toward the corresponding continuum properties. Reconstruction, limits, and uniform estimates in physical units still have to be justified.

### 2. What counts toward the Wilson seed

Let \(x_j=(\lambda_j/\lambda_0)^n\), \(s=\sum_{j>0}x_j\), and \(q=\sum_{j>0}x_j^2\). On the original periodic geometry of YM-R124,
\[
 \kappa=2\log(1+s)-\log(1+q).
\]
At \(0<d<\log 2\), \(s\le e^{d/2}-1\) implies \(\kappa\le d\), while the seed implies
\[
 r^n\le s\le
 \frac{e^d-1}{1+\sqrt{1-(e^d-1)^2}} .
\]
Indeed \(q\le\min(s,s^2)\) and the seed first gives \(s<1\). On that interval the ratio \((1+s)^2/(1+s^2)\) increases with \(s\), giving the upper bound by inversion. This is the scalar comparison from YM-R124 and YM-N06. Conversely, if one repeats a fixed \(0<x<1\) with multiplicity \(m\), the purity is \((1+mx^2)/(1+mx)^2\), tending to zero. An estimate of the two leading eigenvalues and a global trace residual are distinct inputs. No diagnostic from a single local tensor supplies that residual by itself.

### 3. Keep the analytic route separate

For each \(L\), set \(T_L(z)=e^z\operatorname{diag}(1,e^{-1/L})\). Its periodic partition function is entire and nonzero everywhere, and the real transfer gap is \(1/L\). One may also tensor any transfer with a coupling-independent copy of \(\operatorname{diag}(1,e^{-1/L})\). This preserves the zero set for every period and adds an excitation of cost \(1/L\) above the top state. The example is an abstract transfer family. It does not address the extra Wilson hypotheses in YM-R20, especially the specified widening analytic corridor in its anisotropic coupling.

For a numerical Fisher-zero task, use a finite polynomial control first. Fix the compression basis in a complex neighborhood so that the resulting approximate partition function is holomorphic. An SVD recomputed at each complex value need not have this property. For a contour claim, enclose the error on the entire contour and require \(|Z-\widetilde Z|<|\widetilde Z|\) there with a certified winding count. The proposal in Meurice v1 for \(O(3)\) is a numerical research direction.

### 4. Separate representation truncation from network compression

For the single-plaquette SU(2) weight \(e^{\beta \operatorname{ReTr}U/2}\), write \(k=2j\) and use \(a_k=2(k+1)I_{k+1}(\beta)/\beta\) as the character coefficient, with the continuous value at zero. This follows by multiplying the Haar angle weight by \(\chi_j(\theta)=\sin((k+1)\theta)/\sin\theta\), writing the product of sines as a difference of cosines and using \(I_k-I_{k+2}=2(k+1)I_{k+1}/\beta\). The Bessel series and \(|\chi_j|\le k+1\) give, for \(|\beta|\le B\),
\[
 |a_k\chi_j|
 \le \frac{(k+1)(B/2)^k}{k!}\exp\!\left(\frac{B^2}{4(k+2)}\right).
\]
To see the exponential factor, bound the extra factorial in each term of the series by its first possible factor raised to the corresponding power. With \(B=7/3\), keep \(j\le7\). The first omitted \(k=15\) has \((7/6)^{15}<11\) and exponential factor below \(11/10\). The ratio of successive algebraic terms for \(k\ge15\) is below \(1/10\). Thus the absolute tail is below \(2\cdot10^{-10}\). Since the original positive weight is bounded below by \(e^{-B}\), the relative local error is below \(2.2\cdot10^{-9}\). For G6, \(M=6\cdot6\cdot12^3=62{,}208\) plaquettes in the short box, and the long box has \(2M\). Multiplying local bounds on both boxes gives
\[
 |\kappa_{\rm repr}-\kappa|\le
 2M\log((1+\delta)/(1-\delta))<5.5\cdot 10^{-4}.
\]
This arithmetic gives a conservative budget for **exact contractions of the representation-truncated weights**. It supplies no estimate on subsequent compression, and 1240 unprojected link states through \(j=7\) already make large naive contractions unattractive.

### 5. Reading order and dispatch

The local starting collection contains Meurice 2612.06189v1, the directly tensor-focused roadmap. Shen 2611.39042v1 supplies an anisotropic layer control. Misumi 2612.00849v1 concerns a compactification with nontrivial twist. Neither model matches the untwisted periodic seed. The watcher addition is \(78b1854e\). The width-two exact transfer work behind YM-R76 includes \(1052c3d8\) and uses a marked slab. A Wilson fixture can be compared to it only after matching weights and normalization. Legacy commits \(76863338\), \(f3447aca\) and \(24365c32\) concern introductory tensor-network notes.

| Priority | Concrete packet | Acceptance target |
|---|---|---|
| 1 | Independent gauge CUDA calibration after R410's two-site Ising control | All eight flux sectors on the periodic \(\mathbb Z_2\) slice, correct self-link and bond multiplicities, exact \(Z_1,Z_2,Z_4\). Then try a matrix-free \(2^3\) spatial \(Z_2\) trace on the same protocol. |
| 2 | CUDA/C++ SU(2) Haar link projector | Six fundamental plaquette factors on one 4D link. Compare a \(64\times64\) projector with exact quaternion moments. Require rank five, idempotence, Hermiticity, and a zero control for an odd number of fundamental factors. Extend using sparse intertwiner blocks. |
| 3 | Small non-Abelian periodic transfer | On a one-site 3D spatial torus keep \(j\in\{0,1/2\}\) on the three loop holonomies. Verify the 15 invariant states in all eight sectors, absolute retained traces, and a separate additive omitted-spin upper bound. At zero spatial coupling, the retained traces are \(1+3\rho^n+6\rho^{2n}+5\rho^{3n}\), where \(\rho=I_2(\beta_t)/I_1(\beta_t)\). |
| 4 | \(O(3)\) in parallel | At zero spatial coupling test the rotor triplet and the ratio \(\coth\beta_t-1/\beta_t\). Then compare small fixed-width strong-coupling coefficients with Meurice's Appendix. On a periodic two-site ring count both bonds and check it separately before comparing any coefficients to the long ring. |
| 5 | Certified 4D Wilson feasibility at G6 | Budget representation truncation, arithmetic, and every contraction truncation separately. Target the full \(\operatorname{Tr}(T^{2n})/\operatorname{Tr}(T^n)^2\) on the specified same-spatial-box pair. A one-sided swap witness from N22 still only tests exclusion. |
| 6 | Fisher-zero control | Exact finite polynomial first. Freeze the bases on each contour and certify the winding count. Compare with the specific hypothesis of YM-R20. |

Read Liu et al., “Exact blocking formulas for spin and gauge models,” arXiv:1307.6543, before moving the gauge projector into a block tensor. For truncation use Xie et al., arXiv:1201.1144, and Meurice–Sakai–Unmuth-Yockey, arXiv:2010.06539. Kuwahara–Tsuchiya, arXiv:2205.08883, numerically study 3D SU(2) free energy. Luo–Kuramashi, arXiv:2406.08865, study \(O(3)\) at finite density. Use these as implementation references with the stated model and observable. A contour control can begin with Denbleyker et al., arXiv:1309.6623.

### 6. An exact \(O(3)\) coefficient to test on CUDA

Use a fixed periodic spatial ring of length \(\ell\) with spatial coupling \(s\) and temporal coupling \(t\). Normalize the single-rotor temporal kernel by \(\sinh(t)/t\), so its constant eigenvalue is 1 and its one-coordinate eigenvalue is
\[
 r(t)=\coth(t)-1/t=t/3-t^3/45+O(t^5).
\]
Use \(K\) for the product of normalized temporal kernels and \(U=\sum_i x_i\cdot x_{i+1}\). The symmetrized transfer is \(K^{1/2}\exp(sU)K^{1/2}\). In the one-triplet basis \(\sqrt3\,x_i^a\), \(U\) has matrix equal to the ring adjacency divided by three, because \(\int x^a x^b\,dx=\delta_{ab}/3\). Its zero-momentum eigenvalue is \(2/3\), with both periodic bonds counted at \(\ell=2\).

For \(\ell\ge3\), the diagonal of \(U^2/2\) is \(\ell/6\). Each two-edge path between distinct endpoints contributes \(1/9\). The first factor \(1/3\) comes from integrating out the middle spin. The second comes from the endpoint matrix element of \(x_i\cdot x_j\) in the normalized basis. At momentum zero these contributions sum to \(2/9\) in addition to the diagonal. The vacuum block has the same \(\ell/6\) coefficient and no path contribution. The spin-one block is separated from the other spin-one states by order \(t\) at small \(t>0\). Indeed on the complement of constants and coordinates a one-rotor temporal kernel is \(O(t^2)\) in operator norm by the Taylor remainder, and on the product complement of the vacuum and one triplet at least two coordinate factors or a higher harmonic are required. The off-diagonal block to higher spin-one modes is \(O_\ell(|s|t^{3/2})\). Thus its Schur correction near \(r(t)\) is \(O_\ell(s^2 t^2)\). Mixing of the vacuum with the remaining scalar states costs \(O_\ell(s^2t^2)\) since their unperturbed eigenvalues are \(O_\ell(t^2)\). For \(s=t=\beta\), small positive \(\beta\), the leading spin-one to vacuum ratio is
\[
 \frac{\lambda_1}{\lambda_0}
 =\frac{\beta}{3}+\frac{2\beta^2}{9}+\frac{7\beta^3}{135}
   +O_\ell(\beta^4).
\]
The resulting coefficient of \(\beta^2\) in the gap is \(1/15\), as in Meurice v1's strong-coupling Appendix. At \(\ell=2\), \(U=2 x_0\cdot x_1\). The \(U^2/2\) block has no off-diagonal term between the two one-triplet sites, by odd parity. Its equal diagonal contribution cancels against the vacuum. The resulting ratio has coefficient \(-1/45\) at order \(\beta^3\), and the gap coefficient is \(13/45\). This is an explicit negative control against applying the wider-ring coefficient to a two-site transfer. The estimates are for fixed \(\ell\), with no uniform error claimed as \(\ell\) grows.

## Not done / not checked

GAP: No physical SU(2) discarded trace on the G6 box is enclosed here. No assertion is made about the zero-free corridor on the physical Wilson trajectory. A successful finite-box purity computation would still leave the repeated physical-scale seed estimate on the original regulator and volume family.
