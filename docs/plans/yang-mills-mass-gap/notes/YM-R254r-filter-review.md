# YM-R254r | Temporal harmonics, propagation and trace comparison

## Result

Both readers and the checks below support the conditional finite-volume estimates of YM-R254. The cubic error for the single time average and the exponential estimate for a growing list of even harmonics have different hypotheses. The cubic obstruction is for the stated Fourier and absolute-error method. It does not give a lower bound for the errors of the Wilson heat semigroup itself.

## Labels

**conjectured**. Paper review of b4dd83b7 with the coefficient, metric and scope clarifications at ac65c8ff. The conditional implications use the physical transfer properties and the smooth finite Wilson law. No physical bound on the required inputs, measurement or formal replay.

## Evidence

SHA-256 of the public mathematical input and each independent report follow.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R254 | Kimi K3.1 Pro | 8bb42d759ac95c7ad76fbcfc8d423327aceaed11cdf872f3858f24931b2dde80 | 67a43db1516be3bfcb28c839d032fc613b5303044b3a05c6cd46562ff47b222f |
| R254 | Opus 5.5 | 8bb42d759ac95c7ad76fbcfc8d423327aceaed11cdf872f3858f24931b2dde80 | ebac5f581d7e1041e55bedbfbe8747106c532c73908758c7b7a17da922f6dace |

### 1. Which normalization enters the trace

At a fixed spatial box the marginal of a slice is \(\mu=\mathbb P_m\) and the ordinary opposite pair has density \(A(y,v)^2\) in \(\mu^{\otimes2}\), by composing the transfer along both arcs of length \(r\). This is a pointwise square and a positive Gram kernel of unit row sums. In contrast, \({\rm Tr}\,A^4=Z_{2m}/Z_m^2\) uses operator powers. The physical projected transfer has the required positivity because the electric interaction \(e^{t y\cdot v}\) is a sum of positive tensor kernels, the magnetic factors enter at both ends and the commuting site average is an orthogonal projection. The full-field integration over each independent time-link layer yields that projected transfer.

For \(b=d/\tau\), \(d=A(y,y)\), the weight \(\mathbf1_E/\sqrt b\) on both ends converts the pairing with \(A\) to \(\tau M_E\) exactly. The operator norm bound on \(A\) tested on \(\sqrt b\,\mathbf1_E\) gives \(\lambda\mathbb P_r(E)\). Thus (2) has \(Q_E=(S_r/S_m)\mathbb P_r(E)\), and the retained target mass is \(\mu(E)\). In the residual decomposition, minimizing
\[
        (g-pc)^2/(p\lambda^3)+2g^2/(\lambda p)
\]
gives \(2pc^2/(\lambda(1+2\lambda^2))\). The weighted Hölder estimate uses \(u^{2/3}\ge u^2\) and at most \(\varepsilon\) lost from its second moment. This checks (3) including the power of \(\lambda\) absorbed in \(Q_E\). At \(\mu(E)\ge127/128\), \(Q_E M_E\le1/128\) the lower bound on \(\lambda\) exceeds \(9/10\). Then \(\lambda^2-\varepsilon>4/5\), yielding \(p\le375/16384<1/41\) and \(K_m\le2p/(1-p)<1/20\).

### 2. Signs and the generator

The same-component covariance on the transfer ring is minimized at lag \(r\) by pairing the two orders of any two nonnegative eigenvalues. This works also for \(j=0\) with the zeroth power interpreted as identity. The features can be truncated to a finite orthonormal list, then passed to the limit in second norm. In the separate full-field Hilbert space, a positive spectral multiplier gives a positive contribution at each Fourier mode before applying the signed coefficients. The positive coefficients of the normalized power of \(2-2\cos\) are exactly at the even harmonics, with no collisions for \(2s<m\). Odd terms can be dropped for an upper bound. At \(s=1\) the only remaining one is the zero time harmonic. Centering removes the kernel of the field generator. Spatial center symmetry is not part of this restriction.

To verify (6), use weighted one-forms with block multiplier \(Q=\sinh v\). The rough Laplacian and Ricci terms commute with this multiplier because the metric is a product and the weights are constant on the configuration space. The difference after symmetrizing the Hessian terms is \(-\tfrac12\sum_{ij}(Q_i-Q_j)^2\langle a_i,V_{ij}a_j\rangle\). The elementary bound follows from \(\cosh v_i\cosh v_j\ge\cosh^2((v_i+v_j)/2)\). Each mixed derivative of a normalized trace at unit quaternion velocities costs at most \(t\). The spatial row has two terms at distance one and four at distance one half. The temporal row has at most twelve at distance one half. This gives the symmetric bound \(3t(\cosh\kappa-1)\), written \(b\) here. Full Hodge nonnegativity gives control of \(d^*(Q a)\) even though \(Q a\) need not be exact. After the integrating factor, Cauchy–Schwarz yields
\[
 \sqrt{b/2}\sqrt{(e^{2ba}-1)/(2b)}
                         \le e^{ba}/2
\]
before division by \(\sinh(\kappa d)\) at positive distance \(d\). No term in this calculation needs a scalar gap. Slice approximation in second norm is allowed for the integrated estimate, including when \(E\) has a rough boundary.

### 3. The filter and its limitation

The cutoff has \(2s+4\) continuous periodic derivatives in the angular variable. Hence \(\sum_{n\ge1}|c_n|n^{2s+1}<\infty\). For the shifted Chebyshev polynomial the absolute coefficient sums obey \(L_{n+1}\le6L_n+L_{n-1}\) with \(L_0=1,\ L_1=3\). At separations above \(12n\ell_\Lambda\) one absorbs the resulting \(7^n e^{3n}\) by half the spatial exponential. Below that separation the operator norm is at most two and the weight sum costs order \((n\ell_\Lambda/m)^{2s+1}\). Summing proves (7) with the stated finite series. For (8), the distant contribution uses \(3x/64-x/4=-13x/64\), the near part costs at most \((2s+1)2^{-s}\), and the high-energy remainder costs \(e^{-x/64}\). The latter is absent only for a truly compact spectral cutoff.

The signed-weight obstruction uses necessary sign conditions tested against the individual cosines. The fourth power of the geometric sum has Fourier coefficients \(q*q\), with \(q_j=(n-|j|)_+\). Its second difference has maximum absolute value at most \(4n\). Together with \(1-\cos(2\pi/m)\le2\pi^2/m^2\) this gives the \(7n\) bound. Pairing with the signed weights has positive contribution at zero and nonnegative contributions elsewhere, giving (9), including \(R_*=1\). Time block averaging multiplies Fourier coefficients by squared magnitudes and must still meet the effective sign restriction. A bound on the transfer covariance by the combined lags is an additional requirement if the effective weights are signed.

For the two-chain control the geometric covariance has transform \((1-v^2)/(1-2v\cos\theta+v^2)\). The perturbation at nonzero frequencies subtracts at most \(n/[16(1+u^2)]\), versus a base value at least \(n/[8(1+u^2)]\). At zero its mass is chosen equal to that of the additional slow covariance. This verifies the positive contraction and the zero harmonic cancellation. The extra covariance at lag \(r\) is bounded below by a constant times \(n^3/m^3\) despite the error envelope. This is a check on the method with one harmonic, without a construction of a Wilson generator giving this example.

### 4. Localization and limit order

The Gaussian pairing argument uses all unit vectors in the selected span, as in YM-R251r, and gives \(D_s\le\pi\alpha_s^2/2\). A common exceptional set and a uniform estimate on its complement suffice. Separate localization statements for different basis vectors do not give that uniform estimate. For \(\Lambda=c t/M^2\), \(x=\sqrt c L\) eventually at fixed \(L\), including the integer harmonic choice in (8). With the full slice, \(\exp(D(L))=o(L^{2s+1})\) suffices for the error at fixed \(s\), while \(D(L)=o(L)\) suffices for the growing list. Both still need the low contribution at the same multipliers and meshes, or directly (10) with the indicated strict trace consequence.

## Not done / not checked

GAP: No control of the physical low projection or the relative pressure follows from this calculation. In particular the correction from the spatial comparison alone can grow cubically in \(L\) in the **logarithm** of the reference. The numerical size needed for \(L\) with the series constant was not evaluated. No seed, continuum limit or mass gap has been shown.

## Resume here

Test the selected projection by a variational expression on the true periodic law, and look for a less expensive relative pressure comparison that preserves the normalization of the feature.
