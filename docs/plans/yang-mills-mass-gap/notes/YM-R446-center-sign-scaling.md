# YM-R446. The near-center scaling of the transverse sign obstruction

## Result

In the period-two single-square fixture of YM-R442b, let the scalar magnitude of the four x-holonomies be \(b(t)=\sqrt{1-c^2/t^2}\) with fixed \(c\ge0\) and mixed coupling \(t\to\infty\). Let \(\mathscr W_t(c)\) be the adjacent-pair Walsh coefficient of the complete \(u^2\) term of the log holonomy weight, where u multiplies the transverse fundamental plaquette at both layers. Then
\[
 \lim_{t\to\infty}\mathscr W_t(c)
      =\frac{1-d(c)^4-2D(c)^4}{32},
 \quad
 d(c)=\frac{2 I_2(2c)}{I_0(2c)-1}-1,\qquad
 D(c)=\frac{I_1(2c)}{I_0(2c)-1}-\frac1c .                       \tag{1}
\]
At zero both functions have the continuous value zero. Both strictly increase from zero to one. Hence the limit changes sign exactly once, from positive to negative. A positive-coefficient neighborhood of the center in this test cannot have radius larger than a constant times \(1/t\) in the imaginary-holonomy coordinate. This is a quantitative limitation on extending the R442 central configuration argument at increasing mixed coupling.

## Labels

**Conjectured** under the program's review convention until independently audited. This is a finite geometry, period-two asymptotic for one Taylor coefficient.

## Evidence

### 1. Reduction to two sign patterns

Use signs at the four corners and conjugate their representatives independently to
\(H_+=b+i y,\ H_-=-b+i y\) with \(y=c/t\). This just rotates the imaginary component of the negative center choice, as in R442b. Conjugation also changes the incident link coordinates by Haar-preserving operations, leaving the plaquette observables intact. Independent rotations and reflections of the square and simultaneous center reversal preserve the true conditional weight. The single-flip class and the two adjacent-up/two adjacent-down class each cancel in the adjacent-pair Walsh average. Only the two all-equal configurations and the two checkerboard configurations contribute. If their order-two log coefficients are \(F_{\rm same}\) and \(F_{\rm check}\), respectively, then
\[
                \mathscr W_t(c)=(F_{\rm same}-F_{\rm check})/8.
                                                                  \tag{2}
\]
The first derivative with respect to u is zero by the individual cylinder sign reversal in R442. By time translation, \(F=\mathbb E[F_0^2]+\mathbb E[F_0 F_1]\), where \(F_j=\operatorname{Tr}(V_j^p)/2\) is the transverse plaquette half trace. This includes both transverse layer terms and their exact quadratic Taylor factor.

### 2. All-equal signs and checkerboard signs

Use \(V=\bigl(\begin{smallmatrix}a&b'\\-\overline{b'}&\bar a\end{smallmatrix}\bigr)\) for the earlier transverse link and \(W\) for the later one. Given V the exact conditional density of W is proportional to \(\exp[t\,q(W)\cdot(q(V)+q(H_r V H_s^{-1}))]\). With \(R=\|V+H_r V H_s^{-1}\|\), the conditional mean is
\[
           \mathbb E[W\mid V]
                        =a_1(tR)\,(V+H_r V H_s^{-1})/R .
\]
The marginal earlier-link density is proportional to \(Z_1(tR)\), where \(Z_1(v)=\int e^{v\operatorname{Re}U}dU=2I_1(v)/v\). These identities use normalization before averaging over V.

For an all-equal pattern, \(R=2+O(y^2)\) uniformly on one link because the conjugations agree and differ from identity by \(O(y)\) as rotations. The derivative of \(\log Z_1\) has absolute value at most one. Hence \(t(R-2)\to0\) uniformly and the earlier link distribution tends to Haar. The conditional later link concentrates at its density pole, which tends uniformly to V. The earlier four links are independent Haar in the limit, so both \(\mathbb E F_0^2\) and \(\mathbb E F_0 F_1\) tend to \(1/4\). Thus \(F_{\rm same}\to1/2\).

For a checkerboard edge, write \(\Delta=\theta_r-\theta_s\) in the above diagonal gauge. Then \(\theta_r+\theta_s=\pi\) and \(\cos(\Delta/2)=y\). The off-diagonal part of \(V+H_r V H_s^{-1}\) vanishes. Its top-left component is \(2y\,e^{i\Delta/2}a\). Consequently \(R=2y|a|\) and \(tR=2c|a|\). The earlier link marginal biases only \(v=|a|\in[0,1]\); its normalized density is proportional to \(2v\,Z_1(2cv)\). Both independent diagonal phases remain uniform.

For equal-layer squares, \((\chi_1/2)^2=(1+\chi_2)/4\). The average spin-one matrix of a checkerboard edge is zero outside its weight-zero line by the two independent phase symmetries. The entry there is \(\mathbb E(2v^2-1)=d(c)\). For a distinct-layer pair, the conditional mean of W is diagonal, and the only nonzero entries in \(\mathbb E(V\otimes W)\) lie on the weight-zero pair subspace. Its diagonal entries are \(e^{\mp i\Delta/2} D(c)\), with \(D(c)=\mathbb E[v a_1(2cv)]\). Reversing the edge uses the adjoint tensor and reverses the phase. Around the square the four \(\Delta\)'s add to zero. Thus
\[
           F_{\rm check}=\tfrac14(1+d(c)^4)+\tfrac12 D(c)^4.
\]
For this scaling the checkerboard formula is exact whenever \(t>c>0\). At c=0 the checkerboard's two layers are independent Haar, so the same formula continues to \(F_{\rm check}=1/4\). This proves (1) together with (2).

### 3. Bessel form, sign and uniqueness

The normalizing integral of \(2v\,Z_1(2cv)\) is \(H(c)=[I_0(2c)-1]/c^2\). The second moment follows by integrating \(v^2 I_1(2cv)\), and \(D(c)=H'(c)/(2H(c))\). These give the two Bessel quotients in (1). The derivative identities are DLMF §10.29 and the positive series is DLMF equation 10.25.2.

The scalar mean \(a_1(s)\) is strictly increasing in s by the variance formula under the tilted Haar law, and is positive for \(s>0\). If \(c_2>c_1\ge0\), the ratio \(Z_1(2c_2v)/Z_1(2c_1v)\) is strictly increasing in \(v>0\) since \(s a_1(s)\) is strictly increasing. Thus this family of densities strictly increases the mean of every strictly increasing function of v. This proves strict increase of \(d(c)\); for \(D(c)\) use both the stochastic ordering and the increasing integrand \(v a_1(2cv)\). At c→∞ the law concentrates at one and \(a_1(2cv)\to1\) uniformly away from v=0. At zero the law is \(2v\,dv\), giving \(d(0)=D(0)=0\). There is a unique positive crossing \(c_*\) defined by \(d(c_*)^4+2D(c_*)^4=1\).

For each fixed \(c>c_*\), the adjacent coefficient is eventually negative at imaginary-holonomy magnitude \(y=c/t\). The actual central family \(c=0\) retains positive sign. This explains why fixed-coupling continuity does not provide a fixed neighborhood valid as \(t\to\infty\). The result gives no bound for the full conditional holonomy action with all transverse couplings active and no neutral-sector mass gap.
