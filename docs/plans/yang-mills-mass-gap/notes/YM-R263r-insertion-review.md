# YM-R263r | Check of the local insertion and the period sums

## Result

Both independent readings reconstruct the normalized length comparison, mirrored derivative, endpoint charge and the two secant arguments. They support the stated sufficient conditions. The direct trace criterion has a much longer tail to control than the adjacent-period bound. A finite tail can be estimated without an external gap hypothesis, at a poor cost in the size of the required periods.

## Labels

**conjectured**. Audit of YM-R263 at 9d10767f and of the clarifications at e6122868 against the reports. Paper mathematics using the stated ordinary plaquette estimate. No measurement or formal verification.

## Evidence

### 1. Kernel path and endpoint cost

At fixed spatial volume and bare coupling the two ordinary laws have square roots \(T^{n/2}/\sqrt{Z_n}\) and \(T^{n/2+h}/\sqrt{Z_{n+2h}}\) against slice-pair Haar. Thus the affinity is \(\exp(-B/2)\) by multiplication of the powers. Writing the posterior difference as \(a\), the derivative of its entropy relative to the fair prior is \(\operatorname{arctanh}a\). Comparison of derivatives from zero gives (4). For the sharper lower estimate on entropy divided by \(1-\sqrt{1-a^2}\), the derivative of the difference with coefficient \(\log2\) changes sign exactly once. Indeed \(u/\sinh u\) decreases from one to zero for \(a=\tanh u\), by \(u\cosh u-\sinh u>0\). The two endpoint values of the difference are zero.

For the insertion at zero parameter merge the temporal rotations \(u,v\) into \(uv\) and rotate the extra layer by \(u\). Haar invariance and the one-link integral then give \(j(t)^{3V}T\). At parameter one the internal magnetic halves restore the full spatial weight, giving \(T^2\). For the second half the adjoint is essential even though the endpoints are symmetric. With both marks read from \(X\) to \(Y\), the two conditional expectations coincide. Their covariance is the squared speed \(C_s\) of the normalized half kernel. Differentiating the joint mean gives minus the variance of one mark minus that covariance, because the derivative of the joint log weight before normalization is \(-S-S'\).

In the old field four independent link noises multiply the expected magnetic trace by \(\alpha^4\). The rectangle subtraction leaves the old electric price with sign \(-(1-\alpha)\). Thus the old mean costs at most \(15C_J+3C_P\) per marked site and step. At the new endpoint the chord triangle inequality on each rectangle gives a lower bound \(-12C_P\). This proves the charge \(15(C_J+C_P)\). The revised one-link estimate works at all positive couplings. Integrating the derivative of \(e^{-tw}w^{3/2}(2-w)^{1/2}\) gives \(t\mathbb Ew=3/2-\mathbb E[w/(2(2-w))]\le3/2\). The singular last term is integrable. No special-function inequality is needed. The ordinary bound can use a spatial period \(2m\) for the volume estimate regardless of the enlarged time length. No deformed plaquette estimate was supplied or used.

### 2. Secants and stopping

The second numerator in (12) is \(2f(n)-3f(n+q)+f(n+3q)\). The next starting length is \(n+q\). In (13) the linear ground term cancels and the remaining term is bounded by \(24mtV/Q\), using \(Z_2\le1\) and the constant trial function. The dyadic subdivision has even \(h\) except for the separate \((m,1)\) test, \(d=q/h\le H\), and the double difference uses \(2d-1\) distinct starting points. The two geometric sums at \(\theta=1\) give \((12+1/m)A+\eta\le13A+\eta\). In the shorter-period variant \(q_0\) is at least \(\rho m/2\) and a multiple of \(2H\), so the shifted starting arguments stay even and at least \(m/2\).

For (18), \(K_q-K_{2q}=2B(q,q)+B(2q,q)\) and the limit of \(K_q\) vanishes at fixed transfer. Products of the lower affinity bounds give the upper information criterion including multiplicity two on the first term. For (2) the sixteen subdivisions cost at most \((16+4\cdot2^{-\gamma})A(m/q)^\gamma\). At squared length at most \(1/4\), using \(B\le(8/7){\cal L}^2\) improves the coefficient \(20\) to \(80/7\).

A fixed list without any control of its remainder is insufficient in general. A two-level transfer with an excited ratio arbitrarily close to one retains an order-one \(K_Q\). For the Wilson kernel, however, setting \(b=e^{-12tV}\) gives \(\psi\le1/\lambda_0\) for the positive normalized ground function. Its reversible transition minorizes its stationary probability by \(b\lambda_0\ge b^2\). On mean-zero functions its norm is at most \(1-b^2\). With \(S_2\le b^{-2}\) this proves the exponential tail in the revised text. It is a finite-volume estimate and may require exponentially large periods. It does not assume a physical seed.

The table records both readings before clarification.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R263 | Kimi K3.1 Pro | d04c49a61445869ef897f948885332c23be1fdd961cb184609f90877f89335e3 | 780e35974cd87b9e392fc686c5abb5f3fac085865bd00192541f1bf2e4e7c2e1 |
| R263 | Opus 5.5 | d04c49a61445869ef897f948885332c23be1fdd961cb184609f90877f89335e3 | f92a3f91e8670f8856e057b9ad154c34af8cd3f9d9bd3d4aa14aecda4db13c1e |

## Not done / not checked

GAP: no uniform information or insertion response bound has been proved along a fine sequence. The finite slope test needs a further observable estimate to control the trace. No existence, uniqueness or physical mass gap follows.

## Resume here

Compare the insertion test with the shorter list for a half-period pressure change in YM-R264. Test the joint use of the pressure and motion estimates on the same boxes.
