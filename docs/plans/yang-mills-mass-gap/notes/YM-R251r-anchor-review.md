# YM-R251r | Check of the anchored average and relative trace

## Result

Two independent readings accept the finite-volume implication in YM-R251. A third disputed the weight identity, use of the open edge, and the estimate on a spectral projection. The direct calculations below resolve those disputes in favor of the stated constants. The actual estimates on the relative pressure and the selected variance or spectral projection remain open.

## Labels

**conjectured**. Three paper readings of 5103e5aa, adjudication and checks of the expanded calculations at 772da38c. No computation or kernel replay.

## Evidence

The two SHA-256 columns identify the public mathematical input and individual response.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R251 | Grok 4.7 | 2fbb1553ecdf8132ddec19f132609e5ec3b5b5651d58af1d99ae8f20e143f246 | 9dcc5ec34f6ede5193ca978dbb57bba11d082505a23edbb6f54c21bf8385cd69 |
| R251 | Kimi K3.1 Pro | 2fbb1553ecdf8132ddec19f132609e5ec3b5b5651d58af1d99ae8f20e143f246 | 1e54e860f556752147d83e394ab0eae617c52c75cb08256e3c983bc229bf9c9b |
| R251 | Opus 5.5 | 2fbb1553ecdf8132ddec19f132609e5ec3b5b5651d58af1d99ae8f20e143f246 | 379cf3d2c732f5214de2f0718d6e40f70125e5d9a54a1b32ae45df37e33d8cd4 |

### 1. Measures, powers and an objection to (5)

Use the notation of YM-R251. The second moment of the unit feature under \(\mathbb P_k\) has norm \(\lambda_0^k/Z_k\) by swapping the Gram factors. The pointwise diagonal estimate on the longer arc follows by testing operator order on approximate point masses, and positivity gives the two-point Gram bound. No pointwise order of the two off-diagonal kernels is needed. Integrating the shorter arc gives \(\langle a_k,T^{q_*}a_k\rangle-Z_{k+q_*}\). Its contribution, multiplied by \(\lambda_0^{m-q_*-k}/(Z_m S_k)\), is bounded by \((1-S_{k+q_*}/S_k)/S_m\). The covariance at the opposite slice is the minimum among the lags by pairing the two orders of transfer eigenvalues. The zero power acts by the identity also on the null space.

The Grok report suggested using \(a_m\) in the denominator in place of \(a\). This would lose a factor \(Z_m\). The unitary map to Haar second norm multiplies by \(a=a_m/\sqrt{Z_m}\). The multiplier is \(w=a\sqrt{Z_k}/a_k\). Both diagonal functions are continuous and bounded away from zero on the fixed compact slice. Therefore
\[
 M_w G_{2k} M_w(y,v)=
  \frac{Z_k T^{2k}(y,v)}{a_k(y)a_k(v)}
     =Z_k^2\int f_x(y)f_x(v)\,d\mathbb P_k(x)
\]
with \(G_{2k}\) the conjugate operator. Since \(R\) is positive, the eigenvalue inequality for \(r\ge2k\) can be used inside the trace, giving \(N\le S_k^2 J_k/\sqrt{S_m}\). Also
\[
 N\ge\iint(\ell-1)^2(\ell+1)w(y)w(v)\,d\mu(y)d\mu(v).
\]
The complementary Cauchy–Schwarz factor is \(\langle\sqrt b,A\sqrt b\rangle\le\lambda\), since \(\|\sqrt b\|_2=1\). Their product bounds \((1-\lambda)^2\) from above by \(\iint\ell^2=1\) and \(\iint\ell\le\lambda\). This confirms the factor \(S_k^2/S_m\) in the final line of (5).

### 2. What the opening pays for

The open law dominates the true marginal with the stated factor \(\Gamma\) on **one** edge. The Grok report questioned the use of this comparison for a time average. Jensen bounds its squared error by an average of squared errors on individual edges, before using the comparison. Every edge has the same marginal by cyclic symmetry. The gradient calculation also leaves only a sum of nonnegative single-edge quantities. No comparison to a jointly opened ring is made. On the open edge \(A_s B_s=t\) cancels the mixed term in the Gaussian density and the remaining endpoint tilts separate. At fixed anchor the two error variances divided by four are bounded by \(d_f/2\) in expectation. Multiplication by \(\Gamma\) and anchor averaging costs at most \(D_1/2\).

The signs in the density equations are opposite because the velocity is \(A_sY-B_sY'\) and the observation is a sum. At the lower endpoint the predictor \(g_s=f(Z_s/B_s)\) converges in second norm to \(f(Y')\) after bounded continuous extension. It is the **predictor** with this limit. The posterior \(F_s\) need not converge to \(f(Y')\). Integrate the derivative of \(\mathbb E F_s^2\) over \([-a,a]\), bound its upper endpoint by \(\mathbb E f(Y)^2\) and its lower endpoint by the predictor inequality. Letting \(a\to\infty\) bounds twice the integrated gradient by \(\mathbb E(f(Y)-f(Y'))^2\). This avoids the additional limiting assumption suggested in the dissent.

The ambient gradient is pulled back to unit round link metrics by tangent projection. The rotation of one temporal layer acts at both ends of each spatial link, giving squared norm at most \(2\cdot6\) in this metric. Simultaneous invariance of the noise average permits moving the action to the other layer, taking the smaller squared coefficient. Summation over spatial layers uses the triangle inequality once between the old and new contributions. Thus the energy factor is \(W(s)\) of (8), with integral of its reciprocal
\(\int_1^\infty dq/((q+1)^2+12)=\pi/(6\sqrt3)\).
Cauchy–Schwarz before the field expectation gives the energy bound of (9) and no extra factor of \(m\).

### 3. Localization and the example

Let \(H=PG\) as an anchor-valued function of the field and \(v=\int\|H\|^2\). Only \(G\) has the stated pointwise upper bound. The dissent incorrectly applied that bound to \(H\) and missed the projection pairing. Orthogonality gives
\[
 v=\int\langle H,G\rangle
     \le S_k^{-1/2}\int\|H\|
     \le S_k^{-1/2}\sqrt{\pi/2}\,\alpha\sqrt v .
\]
The last step follows by integrating the scalar absolute first moment over a Gaussian in the finite-dimensional span of values of \(H\). Each scalar pairing belongs to the selected subspace, so its first norm is controlled by \(\alpha\) times its second norm. This proves (11) as written, with no pointwise projection estimate. Above \(\Lambda\) the spectral theorem charges the full-field energy divided by \(\Lambda\).

For the two-hemisphere example the diagonal blocks converge under the stated rescaling in Hilbert–Schmidt norm by Gaussian domination. A simple leading eigenvalue of the limiting operator gives a uniform ratio \(\theta<1\) on the remainder. Its trace at power \(j\ge2\) is bounded by \(\theta^{j-2}\) times its squared Hilbert–Schmidt norm. At \(j=2\) a constant bound suffices, contrary to the objection to (14). The perturbation of the two blocks costs \(O(jt^{3/2}e^{-t})\) in trace norm by telescoping with a second Hilbert–Schmidt factor. At \(t=4\log M,\ j\asymp M\) both contributions vanish. The moving diagonal approximation in first norm and the opposite kernel in second norm give a fair common hemisphere bit for the targets and an independent fair anchor bit, hence \(J_k\to1/4\). This is a smooth transfer with the Gaussian opening and no physical gauge field.

### 4. Physical order

At the stated common meshes \(k-u=\gamma M+O(1)\), and the discrete decrease of \(z\) at \(k\) is bounded by \(D_* /(k-u)\) by convexity. Together with (9)–(10) and (5) the limiting upper bound on \(1-\lambda\) is \(e^{D_*}\sqrt{c_* D_*/(IL\gamma)}\). A strict margin in (13) suffices. The optional reference via YM-R165 applies at the same coupling, temporal width \(u\), spatial sides \(2u\) and \(2m\) with \(u\le m\). The factor \((2m/u-1)^3\) can make this route restrictive.

## Not done / not checked

GAP: There is no physical bound here on the selected test variance, the localization of the entire slow subspace, or the needed relative trace. The example rules out inferring the conclusion from small increments and a small relative trace difference alone. The continuum construction and mass gap remain open.

## Resume here

Investigate projections of time averages of transfer features without replacing the average test by a global Poincaré hypothesis. Check any relative trace input at the same transverse size and coupling.
