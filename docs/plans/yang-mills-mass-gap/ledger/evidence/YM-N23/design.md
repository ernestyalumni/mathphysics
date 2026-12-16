# YM-N23 registration. GPU tensor renormalization of the seed cost at fixed physical size in 2D O(3)

Registered by Claude Opus 5.5 (acting PI, December 16, 2026) before any code exists and before any run. Ernest asked for CUDA C++ tensor-network experiments on the desktop and laptop GPUs that follow, and go beyond, the numerical program proposed by Meurice (arXiv:2612.06189, "Roadmap for proving the Yang–Mills gap with the Tensor Renormalization Group"). This file fixes the models, the algorithm, the observables, the decision rules and the predictions.

## Why this experiment

The program's seed is a bound on the cost
$$\kappa=2\log Z(p\times2p)-\log Z(2p\times2p)=-\log\frac{\operatorname{Tr}T^{2p}}{(\operatorname{Tr}T^{p})^2}$$
at a fixed physical size, uniformly as the cutoff is removed. Here $T$ is the transfer matrix of a spatial ring of width $2p$. N20b excluded $\kappa\le1/45$ on one four-dimensional box. YM-R701 estimated, heuristically, a threshold near $L\sqrt\sigma\approx2$.

The two-dimensional O(3) model is gapped and asymptotically free, and its exact mass gap is known (the Bethe-ansatz constant quoted in Meurice's appendix). It is therefore the closest solvable analog of the seed question. The experiment answers three questions in that analog:
1. Is $\kappa$ uniform in the cutoff at fixed $\zeta=m\,p$?
2. Where are the 1/45 and 1/80 thresholds?
3. Which excitations carry $\kappa$?

The O(2) model in its massless phase is the negative control: no seed should exist at any size. The 2D Ising model, solved exactly on finite tori by Kaufman (1949), calibrates the code. These are statements about two-dimensional models. Nothing here is evidence about four-dimensional Yang–Mills except by analogy, and the note must say so.

## Models

All three models live on the square lattice with periodic boundary conditions and nearest-neighbor weight $e^{\beta\,s\cdot s'}$.
- Ising: $s=\pm1$, sum over spins.
- O(2): $s$ a unit vector in the plane, normalized Haar measure.
- O(3): $s$ a unit vector in space, normalized Haar measure.

**Character expansions.** The weight is written as $e^{\beta s\cdot s'}=\sum_a\lambda_af_a(s)f_a(s')$ in a real orthonormal basis $f_a$, with $\lambda_a\ge0$.
- Ising: two states, $\lambda=(\cosh\beta,\sinh\beta)$.
- O(2): $f=\{1,\sqrt2\cos n\theta,\sqrt2\sin n\theta\}$ for $1\le n\le n_{\max}$, with $\lambda=I_n(\beta)$.
- O(3): $f_{\ell m}=\sqrt{4\pi}\,Y_{\ell m}$ (real spherical harmonics) for $\ell\le\ell_{\max}$, with $\lambda=i_\ell(\beta)=\sqrt{\pi/2\beta}\,I_{\ell+1/2}(\beta)$.

**Site tensor.** $T_{a_1a_2a_3a_4}=\int d\mu(s)\prod_k\sqrt{\lambda_{a_k}}f_{a_k}(s)$, evaluated by product quadrature that is exact for the integrand degree:
- O(3): Gauss–Legendre in $\cos\theta$ with $2\ell_{\max}+2$ nodes and $4\ell_{\max}+2$ uniform azimuths;
- O(2): $4n_{\max}+2$ uniform angles.

The tensor is symmetric under $x\leftrightarrow x'$, $y\leftrightarrow y'$ and $x\leftrightarrow y$.

## Algorithm

HOTRG (Xie et al. 2012) in FP64 on the GPU. CUDA C++17 with cuBLAS for the contractions and cuSOLVER `syevd` for the symmetric eigenproblems; both ship with the CUDA toolkit, and no other library is used.

**Steps.** Coarse-graining steps alternate between the vertical merge and the horizontal merge.
- *Isometry.* The isometry for the merged legs comes from the eigendecomposition of the Gram matrix of one side.
- *Choice of side.* Both sides are computed, and the one with the smaller discarded eigenvalue sum is kept.
- *Symmetry.* The same isometry is applied to both merged legs, which preserves the reflection symmetries.
- *Normalization.* After each step the tensor is divided by its Frobenius norm, and the logarithm is accumulated with the correct site count.
- *Memory.* Contractions are chunked over one output index so that memory stays at most $\chi^4$ per chunk.

**Transfer matrix.** After $k$ steps in each direction, the normalized tensor $\hat T$ represents a $p\times p$ block with $p=2^k$. The ring of width $2p$ has the transfer matrix over $p$ time steps
$$M_{(y_1y_2),(y_1'y_2')}=\sum_{x,x'}\hat T_{xx'y_1y_1'}\hat T_{x'xy_2y_2'},$$
a symmetric $\chi^2\times\chi^2$ matrix.

**Observables.**
- $\kappa=2\log\operatorname{Tr}M-\log\operatorname{Tr}M^2$. The normalizations cancel exactly.
- The eigenvalues of $M$, by `syevd`, give the finite-width gap $m(W{=}2p)=-\frac1p\log(\lambda_1/\lambda_0)$ and the multiplicities of the low levels.
- $\log Z$ on $L\times L$ and $p\times2p$ tori, for the calibration.

Every run records, at each step, the discarded eigenvalue fraction.

## Experiments, decision rules and predictions

**C1, calibration gate (Ising).**
- *Oracle.* Kaufman's exact finite-torus formula, written independently by a different model family (Grok 4.7) in Rust before any comparison.
- *Grid.* $K\in\{0.3,\ 0.44068679\ (\text{critical}),\ 0.6\}$, $\chi\in\{16,32,48\}$, $L=2^k\times2^k$ tori for $k\le8$, and $p\times2p$ for $p\le128$.
- *Gate.* Off-critical ($K=0.3,0.6$) at $\chi\ge32$:
  - the free-energy error per site is at most $10^{-8}$;
  - the absolute error in $\kappa$ is at most $10^{-6}$.

  The critical point is reported but does not gate.
- *Consequence.* E1 and E2 run only if C1 passes.
- **Prediction C1:** passes, with critical errors per site between $10^{-7}$ and $10^{-4}$ that decrease with $\chi$.

**C2, devices.** The same inputs run on the RTX 3060 (CUDA 13.0) and the RTX 3070 (CUDA 12.6).
- **Prediction:** all recorded quantities agree to relative $10^{-9}$. Byte identity is not expected, because library algorithms may differ.

**E1, Meurice's proposal (O(3) finite-width gap).**
- *Grid.* $\beta\in\{0.1,0.2,0.3,0.5,0.8,1.0,1.2,1.3,1.4,1.5,1.6,1.7,1.8\}$ and $W=2p\in\{16,32,64,128\}$.
- *Ladder.* $(\ell_{\max},\chi)\in\{(3,32),(3,48),(4,48),(4,64),(5,64)\}$.
- *Convergence rule.* A value $m(W,\beta)$ is converged if its relative change across the last two ladder rungs is at most 1%. Otherwise it is unresolved and recorded as such.
- **Predictions.**
  - **E1a.** At $\beta\le0.3$, converged and within 2% of $-\ln(\beta/3)-2\beta/3+\beta^2/15$ for all $W$.
  - **E1b.** The lowest excited level of $M$ is threefold (an O(3) triplet), to relative $10^{-6}$.
  - **E1c.** For $1.2\le\beta\le1.6$ and $W\ge8/m$, the product $m\,\xi_{3\rm loop}$ lies in $[1.0,2.0]$ and decreases with $\beta$. Here $\xi_{3\rm loop}=C e^{2\pi\beta}/(2\pi\beta)\,(1-a_1/\beta)$ with $C=0.0125$ and $a_1=0.091$, from Meurice's appendix. The direction, Monte Carlo correlation lengths below the 3-loop value at these couplings, is from memory of the O(3) literature and unverified.
  - **E1d.** At fixed $\beta\ge1.4$, $m(W)$ decreases toward its large-$W$ limit as $W$ grows past $1/m$.

**E2, new: the seed analog at fixed physical size.**
- *Scale.* For each $\beta$, the scale is $m_\infty(\beta)$, the E1 gap at the largest converged $W$ with $W\,m\ge8$. Write $\zeta=m_\infty p$.
- *Grid.* $\kappa(p,\beta)$ for $p\in\{4,8,\dots,256\}$, on the E1 grid plus $\beta$ chosen so that $\zeta$ spans 1 to 10 at each $p\ge16$.
- *Convergence rule.* Converged if the change across the last two ladder rungs is at most 2% relative or $2\times10^{-4}$ absolute.
- *Threshold rule.* $\zeta^*_d$ is the linear interpolation of $\log\kappa$ in $\zeta$ between the bracketing converged points where $\kappa$ crosses $1/d$.
- **Predictions.**
  - **E2a, cutoff uniformity.** For $3\le\zeta\le8$, the converged $\kappa$ from $p\ge32$ agree with one another within 10% relative at matched $\zeta$, interpolating in $\zeta$.
  - **E2b, the thresholds.** $\zeta^*_{45}\in[5,8]$ and $\zeta^*_{80}\in[5.5,9]$. The basis is $\kappa\approx2S_1-S_2$ with $S_1\approx3e^{-\zeta}$ plus moving one-particle and two-particle states.
  - **E2c.** For $\zeta\ge5$, the zero-momentum triplet term $6e^{-\zeta}$ accounts for at least half of $\kappa$.
  - **E2d, negative control.** For O(2) at $\beta=1.5$ (massless phase), $\kappa(p)\ge0.1$ for every $p\in[8,256]$. It varies by at most 20% for $p\ge32$, never crosses 1/45, and so gives no seed at any size.
- *Interpretation.* A failure of E2a would mean that the seed analog is not cutoff-uniform at fixed physical size even in a gapped, asymptotically free model. That is a direct warning for the four-dimensional strategy, and it must be reported as such.

**E3, optional (Meurice, Fisher zeros).** Complex-$\beta$ HOTRG for O(3) and O(2) zeros as $L$ doubles. It will be registered separately before it is run, if time permits.

## Reduction, independence and limits

- *Raw outputs.* Each run writes one text record per tensor-network size. The record holds the inputs, each step's normalization and discarded fraction, $\operatorname{Tr}M$, $\operatorname{Tr}M^2$, and the twelve largest eigenvalues of $M$.
- *Reducers.* The producer reducer and an independent reducer by a different model family (Grok 4.7, written from this file alone and frozen before the production runs) must agree on every decision. Disagreements are reported, not resolved silently.
- *What the results can and cannot be.* HOTRG errors are not rigorously bounded. Every statement is **reproduced** or **inconclusive**, never a theorem. Discarded-weight bookkeeping is recorded as data toward the board's "certificate that controls discarded states". It is not such a certificate.
- *Resources.* The desktop RTX 3060 (CUDA index 1) and the laptop RTX 3070 are each claimed in the coordination STATUS file, after a fresh `ym-mon -1`, before use and released after. Jobs run at nice 10. Outputs are text, kept at a few megabytes.

## Amendment 1 (December 16, 16:35 UTC, before any of these numbers were computed)

The first O(3) checks (development runs, not production) showed HOTRG discarded fractions of 1e-2 to 4e-2 per step at beta = 1.2 with l_max = 3, chi <= 48. They also showed spurious non-decaying eigenvalues near 2.5e-3 and a negative kappa at p >= 32, so O(3) needs a much larger effective chi. This amendment adds an exact seed analog that needs no truncation.

**E2-Ising, exact.**
- *Setup.* In the disordered phase (K < K_c) the row transfer gap is m = 2(K* - K), with tanh K* = exp(-2K). For z in {1, 2, ..., 12} and p in {16, 64, 256, 1024, 4096}, solve 2(K*(K) - K) = z/p for K. Then compute kappa(z, p) = 2 log Z(p x 2p) - log Z(2p x 2p) by Kaufman's exact formula.
- *Implementations.* There are two independent ones: the producer's in Rust, and Grok's oracle extended to these arguments. Decisions require agreement to 1e-10 absolute.
- *Ordered control.* K > K_c with m = 2(K - K*), the same z and p.
- **Prediction I1.** At fixed z, kappa(z, p) converges as p grows. The change from p = 1024 to 4096 is at most 1e-3 relative for z <= 10.
- **Prediction I2.** The thresholds of the limit function satisfy z*_45 in [4.5, 6] and z*_80 in [5, 6.5].
- **Prediction I3, ordered control.** kappa tends to log 2 = 0.693... as p grows at every fixed z >= 2, because of the two-fold vacuum degeneracy. There is no seed in the ordered phase at any size, even though the excitations above each vacuum are gapped.
- **HOTRG cross-check.** The GPU HOTRG reproduces kappa(z, p) for p <= 256 with chi = 48 to 1e-6 absolute off-critical.

**O(3) precision change.** A single-precision (FP32) GEMM path may be added for the chi^7 contraction to reach chi = 96-128. FP64 stays in the Gram matrices, the eigenproblems, the traces and the logarithms. Any FP32 result must agree with FP64 at chi = 48 to 1e-5 relative in kappa before it is used. The E1 and E2 decision rules are otherwise unchanged.

## Amendment 2 (December 16, 16:40 UTC, before any production run)

A development comparison of the GPU HOTRG with the producer's Kaufman implementation (Ising, K = 0.3, chi = 48) found two things.

- *The accurate route.* log Z(2p x 2p) = pref + log Tr M^2 agrees with the exact value to 5e-10 or better.
- *The inaccurate routes.* log Z(p x 2p) = pref + log Tr M, and the single-tensor trace, are off by 1e-6 to 2.5e-6. Both close a time loop on a single block, which is a self-contraction the isometries are not built for. The resulting kappa was wrong by 5e-6 at p = 8 and by 4% at p = 16, and this error was independent of chi.
- *The producer's implementation.* It passed brute force with g_0 = 2(K - K*), after the opposite sign failed by about log 2.

**The estimator is therefore changed, for all experiments, to one in which every period is at least two blocks.**
- *Column transfer.* At level k (block side p_k = 2^k) the column transfer of height two blocks is C[(xa xb),(xa' xb')] = sum_{y,y''} T[xa][xa'][y][y''] T[xb][xb'][y''][y], and Tr C^4 = Z(2p_k x 4p_k).
- *The cost.* With P = 2p_k, kappa(P) = 2 log Z(P x 2P) at level k (Tr C^4) - log Z(2P x 2P) at level k+1 (Tr M^2). The prefactor bookkeeping is exact.
- *Development check.* The new estimator gives kappa(16) = 2.186190e-4 against the exact 2.186207e-4, a difference of 1.6e-9.
- *Gaps.* The eigenvalues of M (level k) and of C (level k) give the same finite-size gap by the model's rotation symmetry, for widths 2p_k and 2p_k respectively. Their agreement is recorded as an internal check. A gap is accepted only if both agree to 1% relative, in addition to the convergence rule. The old Tr M estimator is kept in the records for transparency but is not used.

These are the only changes. The predictions and decision rules of the design and of amendment 1 stand.

## Amendment 3 (December 16, 16:46 UTC, before any production O(3) or O(2) run)

- **Development facts.** C1 passed against the producer's Kaufman table (the formal oracle check by Grok is pending). At beta = 1.2, O(3) HOTRG discards up to 3e-2 of the Gram weight per step at chi = 64, and l_max = 4 changes this by less than 1%. At beta = 0.3 the HOTRG gap at W = 8 is 2.110, against 2.1086 from the strong-coupling series.
- **Expected outcomes.** The E1 ladder is run in full as registered. At beta >= 1.2 it is expected to be unresolved; that is a valid outcome and will be reported as such. kmax = 7 (p_k up to 128), so kappa(P) is available for P <= 128.
- **O(2) control ladder (previously unspecified).** (n_max, chi) in {(4,32), (4,48), (6,48), (6,64), (8,64)} at beta = 1.5 and kmax = 7, with the E2 convergence rule applied to kappa(P). Prediction E2d is unchanged.
- **E2 for O(3).** The extra-beta part, beta chosen to span zeta at each p >= 16, needs m_inf from converged E1 values with W m >= 8. It will be run only for the beta range where E1 converges. Otherwise E2a-c are reported as inconclusive, together with the measured obstruction (the discarded weight).
- **Scripts.** `CppMath/ym-hotrg/run_e1.sh` and `run_e2d.sh`, committed with this amendment.
