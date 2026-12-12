# YM-R221r | Review of the Gaussian dispersion and fixed-box comparison

## Result

The Grok and Opus readings support the Gaussian obstruction in YM-R221. One fixed local rule at each coupling has the required time-direction entropy estimates and the stated axis symmetries, yet \(K_{bM}\) has order \(M\) for every fixed positive integer \(b\). The general family gives \(K_{bM}\asymp_b MW e^{-bW}\). The positive matrix interpolation in Section 7 supplies a separate sufficient condition on its stipulated Gaussian class. The elementary fixed-width Wilson calculation supplies only the small-box premise at fixed width.

## Labels

**conjectured**. Paper review of real Gaussian scalar and vector models and one finite-volume Haar estimate. The norm and pressure comparisons refer to the corresponding formulas of YM-R215, YM-R217 and YM-R218. The readings used a56e8ef2. The checks below include the clarifications at 194d953a. No measurements, formal replay or claim of a Wilson dispersion law.

## Evidence

### 1. A volume-independent choice of action at fixed coupling

At \(t=a_0\log M\), put \(\mu=1/M\) and \(c=1/64\). For the variant with \(v=W^2/M^2\), splitting off any time coordinate gives the precision divided by \(t\) as
\[
 A+\lambda_{\rm time} B,\qquad
 A=\mu^2+cvS+cE_2,\qquad B=c(v+S).
\]
Here \(S\) and \(E_2\) are the sums of the three spatial prices and of their pairwise products. The original model uses \(v=16\mu^2\). The mixed difference term is the squared norm of a first difference in each of two directions, so the rule has fixed range and respects reflections and permutations of the axes on the corresponding rectangles. The choice \(W_M\) must be common to all volumes at this coupling. The partition function rescaling from the normalized Gaussian reference cancels because twice the smaller volume equals the larger one.

In one real spatial mode the kernel against \(dy/\sqrt{2\pi}\) is
\(\exp[-d(x^2+y^2)/2+jxy]\), with \(d=t(B+A/2)\), \(j=tB\). Writing \(\theta=\sqrt{d^2-j^2}\), the normalized ground function in that reference is \((2\theta)^{1/4}e^{-\theta x^2/2}\) and its eigenvalue is \((d+\theta)^{-1/2}\). Completing the square gives transition mean \(rx\), \(r=j/(d+\theta)\), and variance \(1/(d+\theta)\). The stationary variance is \(1/(2\theta)\). The ground transformation and then standardization of the stationary coordinate are unitary identifications of the respective \(L^2\) spaces after division by the top eigenvalue. Thus the Hermite eigenvalues \(r^k\) apply to the normalized transition. The two conventions singled out by Grok are consistent.

For \(B>0\), \(-\log r=2\,{\rm arsinh}(\sqrt{A/B}/2)=\omega\). For \(B=0\) the transition draws a fresh stationary sample, so only the constant has nonzero eigenvalue. Real coordinates count both members of a nonreal conjugate Fourier pair, each with its multiplicity. Multiplying the mode traces verifies YM-R221 (5), including the cancellation of the ground factors. The cyclic two-site integral has two crossings, as required by the symbol at time length two.

### 2. Entropy estimates and unbounded input pairs

The original periodic precision is at least \(t\mu^2 I\), and stationary covariances on finite blocks are limits of periodic submatrices at fixed spatial size. Standard Gaussian entropy dissipation gives logarithmic Sobolev coefficient at most \(C=M^2/t\) in the original Euclidean coordinates. A linear Gaussian observation adds a positive semidefinite precision. For the standardized pair the covariance \(\Sigma\) has diagonal blocks \(I\) and off-diagonal blocks \(R={\rm diag}(r)\). The two row blocks of \(\Sigma^{1/2}\) each have orthonormal rows and the sum of their two Gram matrices is \(\Sigma\le(1+\rho)I\), with \(\rho=\|R\|\). Project the smoothed Gaussian density onto each row space. Conditional Cauchy–Schwarz bounds the sum of the two marginal Fisher informations by \((1+\rho)\) times the full value. Integration and the stated truncation, smoothing and lower semicontinuity argument give (6).

At separation \(n\) the exponent in the pairing bound is \(p=1+\rho^n\). Interpolating a probability row between its first and second norms gives weight \(2(1-1/p)=2\rho^n/(1+\rho^n)\) on its second norm. Pair the row with itself across \(n\) steps and use concavity on integrating the diagonal. This yields the stated log trace contraction. With \(I=\pi/(6\sqrt3)<1/2\), one has
\[
 \rho^n\le(1+n\mu)^{-1}\le b_*/(2n+b_*),
           \qquad b_*=\sqrt{2/I}/\mu ,
\]
so the exponent in YM-R217 (3) and the weaker admissible exponents in YM-R215 (1) are covered. The inequality comes from \(A/B\ge\mu^2\), hence \(1/\rho\ge1+\mu\). It uses no bound on the number of spatial modes.

The pressure calculation uses an arbitrary symmetric probability \(\nu\) as input to the noisy logarithm. In standardized pair coordinates \(z\), with \(Z_s=J_s z+G\), its output density is bounded above by the maximum noise density. A ball with positive input probability gives a lower bound with a Gaussian exponent, uniformly on \(|s|\le1\). These bounds do not require a second moment of \(\nu\). For \(\Gamma_s=I+J_s\Sigma J_s^\top\), the inequality \(J_s^\top\Gamma_s^{-1}J_s\le\Sigma^{-1}\) follows by bounding the singular values of \(\Gamma_s^{-1/2}J_s\Sigma^{1/2}\) by one. Thus
\[
 -C_\nu(1+|z|^2)\le \alpha b_\nu(z)
                         \le C'+z^\top\Sigma^{-1}z/2 .
\]
Exchange of the two coordinates sends \(s\) to \(-s\) and preserves the integrated perturbation. The raw kernel exponent has precision \(\Sigma^{-1}-I/2\ge(1-\rho)\Sigma^{-1}/2\) in these coordinates, with \(I\) here the identity matrix. The strict margin \(\alpha>2/(1-\rho)\) ensures an integrable Gaussian upper envelope for the tilted kernel and its square. Coupled with the lower bound this gives a simple strictly dominant positive ground state with two Gaussian bounds. The pressure is the log ratio of top eigenvalues. The entropies used next concern the tilted stationary law \(\xi_b\), which has finite quadratic moments and log integrals.

Let \(H\) denote its marginal divergence and \(e\) its conditional transition divergence as in YM-R221. Equal marginals cancel the ground-function coboundary. The output log ratio identity, data processing and (6) give
\[
  \alpha\left(e+p(b_\nu)\right)
    =\alpha\int b_\nu\,d\xi_b
    \le D_{\rm KL}(\xi_b\Vert\xi)=H+e\le\frac{2e}{1-\rho}.
\]
The first inequality subtracts the divergence of the tilted output to \(\nu_s\) before using data processing. Thus the pressure increase is nonpositive. Because \(1-\rho>\mu/2\), \(\alpha=4M\) is admissible. For the family (3) use \(W/M\) in place of \(\mu\) by (8). A null direction of \(B\) gives pure independent noise in the observation. Its density cancels in the likelihood ratio, so observing just the range of \(B\) is equivalent.

The strict margin persists near multiplier one. Gaussian convolution and the quadratic growth bounds give polynomial bounds on derivatives at fixed parameters. They justify the Hilbert–Schmidt differentiation and the periodic logarithmic Sobolev argument for (10). For the normalized square root of the tilted density, differentiation contributes \(1/2\) and squaring yields \(1/4\). The coefficient \(2C\) therefore becomes \(C/2\). The two incident gradients are added by the \(L^2\) triangle inequality in unstandardized coordinates. The inserted kernels are Hilbert–Schmidt and the remaining normalized power converges to the ground projection. This proves the derivative estimate with \(C=M^2/t\). The improved pressure parameter \(4M/W\) gives no automatic improvement of \(C\). The bounded per-link gradient of the compact Wilson observation in YM-R218 is a separate property. In one coupled Gaussian coordinate, take the symmetric input concentrated at \((u,u)\). Its output mean is \(\sqrt{tB}(e^s+e^{-s})u\) and its noise variance is one. At zero field the averaged derivative in the first input variable is therefore \((tB/\alpha)u\int w(s)e^s(e^s+e^{-s})\,ds\), unbounded in \(u\). The pressure comparison here does not use a uniform derivative cap.

### 3. Counting the spatial momenta

At \(m=bM\) with fixed \(b\), take \(1\le W\le M^{1/4}\) and sufficiently large \(M\). The original \(W=4\) belongs to this range from \(M=256\) onward. The coefficient questioned in one reading is exactly \(c^{-1}\mu^2=64/M^2\), so
\[
 \frac AB=v+\frac{64/M^2-v^2+E_2}{v+S},\qquad v^2\le M^{-3}.
\]
For \(f(r)=2\,{\rm arsinh}(\sqrt r/2)\) we have \(m f(v)=bW+O_b(W^3/M^2)\). The error is \(O_b(M^{-5/4})\). Each cost \(\log\coth(m\omega/2)\) is uniformly comparable to \(e^{-m\omega}\) since \(m\omega\) is bounded below away from zero.

Order \(\lambda_1\ge\lambda_2\ge\lambda_3\) with at most six choices. When \(\lambda_1\ge v\), \(E_2/(v+S)\ge(\lambda_2+\lambda_3)/4\). The lower derivative bound for \(2\,{\rm arsinh}(x/2)\) on the required bounded interval and rationalization give
\[
 m\omega\ge bW-O_b(W^3/M^2)+c_b\min(R^2/W,R),
                        \qquad R^2=k_2^2+k_3^2.
\]
The two transverse sums cost \(O_b(W)\) by a two-dimensional Gaussian sum up to \(R=W\) and exponential decay beyond. The axial label has at most \(2m\) values. When \(\lambda_1<v\) the ratio is at least \(63/(4W^2)\), so the cost summed over even the whole grid is bounded by \(C_b M^3 e^{-c_b M/W}\) for this part. Relative to \(MW e^{-bW}\) it vanishes uniformly because \(M/W\ge M^{3/4}\) and \(W\le M^{1/4}\).

Conversely \(\lambda_1\ge1\) and \(|k_2|,|k_3|\le\lfloor\sqrt W\rfloor\) supply at least \(c_b MW\) labels with \(A/B\le v+C_b W/M^2\). Thus \(m\omega\le bW+C'_b\), giving the matching order. In particular \(W=(\log M+\log\log M)/b\) gives order one. In the link variant the temporal component decouples between times, contributing just a canceling scalar per step. For each spatial component one frequency is free with \(2m\) choices. The other two give a bounded sum and a fixed positive contribution at their origin. This checks the order \(M\) even with the identity kinetic matrix on the spatial components.

### 4. Stiffness, zero crossings and the cold box

A lower bound on the slope at zero gives \(A\ge M^{-2}+c_*\lambda_{\max}\) by monotonicity and restriction to a single axis. The alternative scalar corner condition gives \(4B\le L A+\sigma_1\), using \(\sigma_1-\sigma_0\le\sigma_1\) at the omitted corner with \(\sigma_0\ge M^{-2}\). With \(A\ge \sigma_1\lambda_{\max}/4\) this yields \(A/B\ge\lambda_{\max}/(1+L)\) for positive crossing and \(\lambda_{\max}>0\). Also \(A/B\ge M^{-2}\) as \(B\le1\). These inputs give a summable three-dimensional exponential envelope. The original example has \(\sigma_1=2\mu^2\) and \(\sigma_2=3\mu^2+1/4\), violating the uniform corner comparison.

In the matrix class the transformation \(x=A^{-1/2}Ou\) is repeated on every time slice. Its Jacobian cancels from \(K\). For \(\beta>0\) an eigenvalue of \(A^{-1/2}BA^{-1/2}\), the price is \(\omega=2\,{\rm arsinh}(1/(2\sqrt\beta))\). Every spatial corner occurs on the even \(2n\) grid. All costs are nonnegative, so \(K_n\le D_*\) gives \(\tanh(n\omega/2)\ge e^{-D_*}\) at each corner. A zero eigenvalue gives an independent transition with cost zero and automatically satisfies the resulting upper bound on \(\beta\). There is no need to invert \(B\).

Consequently \(A/(4\sinh^2(e^{-D_*}/n))-B\) is positive semidefinite at the corners. Its entries are affine in each frequency variable separately. Interpolating with the same Bernoulli corner weights for both matrices preserves positivity everywhere, irrespective of changing eigenvectors. This yields (11) for a common symbol in every volume and fixed component count. The argument requires no entropy hypothesis. A bound \(D_*=O(\log t)\) uniform for a choice of \(2\le n\le t^p\) would make the argument of \(\log\coth\) grow at least like \(M\) divided by a fixed power of \(t\), beating the spatial volume at logarithmic tuning.

For the original scalar example one can sharpen the fixed-width contrast from Opus. At fixed \(n\) the \(3(2n-1)\) modes with exactly one nonzero spatial frequency satisfy \(A/B\sim(16+64/\lambda_i)/M^2\). At zero frequency \(A/B=4\), and with at least two nonzero labels \(A/B\to E_2/S>0\). It follows that
\[
                 K_n=3(2n-1)\log M+O_n(1).
\]
This grows on the scale of \(t\) at fixed \(n\), exceeding the desired logarithmic bound in \(t\).

For fundamental \(SU(2)\) Wilson weights with normalized Haar, a unit-sphere ball of radius \(t^{-1/2}\) has probability at least \(8t^{-3/2}/(3\pi^3)\) for \(t\ge1\). Restrict every link to this ball. The unmultiplied price \(1-\operatorname{ReTr}U_p/2\) is at most \(8/t\) by the triangle inequality and \(1-\cos r\le r^2/2\). The corresponding action is at most eight per face. There are \(4(2n)^4\) links and \(6(2n)^4\) faces in the larger cube. The smaller integral is at most one, giving
\[
       K_n\le(2n)^4\left[48+6\log t+4\log(3\pi^3/8)\right].
\]
This is \(O_n(\log t)\) at fixed \(n\). The growth in \(n\) precludes interpreting this estimate as a common logarithmic bound for all polynomially growing widths.

### 5. Reading record

The table records SHA-256 identifiers for the two direct readings of YM-R221.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R221 | Grok 4.7 | 781c8163ea1add86b4f00f0d1a07cf8e8d273289e10a8260b9f309e320f5cccf | 5799e898f861aae38d6155e404ea05a751a00cf960ea733e45b11feaf38bbc21 |
| R221 | Opus 5.5 | 781c8163ea1add86b4f00f0d1a07cf8e8d273289e10a8260b9f309e320f5cccf | ec56b1a26a48b4476c62675f53c7807df2c2e715bcc8c048f57026f2bd9dbe91 |

## Not done / not checked

GAP: The examples lack compact link variables, site-gauge projection and the Wilson interaction. The fixed-width Wilson estimate gives no comparison of transverse momenta on different tori. No interpolation of a positive Gaussian matrix symbol has been derived for that field. No Wilson reference bound, continuum limit or physical mass gap follows.

## Resume here

A proposed use of axis symmetry should account for the full family of low-cost modes along an axis. Check the comparison at one small width and at a growing width at the same coupling, with the dimensional and volume factors retained.
