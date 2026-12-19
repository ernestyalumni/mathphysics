# YM-N24C — Positive paired-transfer compression with sector-resolved error

## Proposed result and scope

At fixed finite spatial regulator, a repeated temporal squaring algorithm can compress the factor of a positive transfer and recover an explicit error for each ordered vacuum/excitation ratio. The error uses global transfer moments of the actual factor residual and can be certified with closed tensor contractions. It is a separate sufficient condition from the local Gram truncation criteria tested in N24A and N24B.

The underlying singular-value perturbation inequality, Schatten Hölder inequality, and tensor product rules are standard. This packet proposes their use in a particular recursive tensor-network approximation. It makes no uniqueness or novelty claim. It assumes a positive compact transfer and exact commuting projections onto the physical space and any selected sectors. All finite-dimensional statements below apply directly to a finite spin cutoff. Exact starting-kernel and regulator errors must be accounted for separately. A physical gap on the tuned 4D continuum trajectory would require uniform estimates for the resulting ratios and the continuum reconstruction.

R428b controls fixed projections of an entire O(3) spatial slice and shows how the vacuum bias can compound when the period grows. R428c K5b and K9b (20003d0b and ff1d90c90) adapt physical spectral trial spaces using analytic small-coupling hypotheses. This packet instead compresses auxiliary tensor bonds of an evolving factor and retains the full physical boundary space. It uses a posteriori global residual bounds, so no analytic trial-state formula or prior first-band isolation is assumed.

## 1. Squaring and ordered spectral ratios

Let \(A_0=T\ge0\) be a finite-dimensional physical transfer on \(\mathcal H\), and let \(Q\) range over exact orthogonal commuting sector projections. The full physical identity may be used as a sector. Write \(\lambda_i(A;Q)\) in decreasing order including multiplicities, for positive \(A\) restricted to \(Q\mathcal H\).

At depth \(j\) construct any square operator \(B_j\) approximating the current \(A_j\) by tensor compression. Require \(B_jQ=QB_j\) for sectors used in the certificate and define

\[
 A_{j+1}=B_j^*B_j,\qquad E_j=A_j-B_j.                 \tag{1}
\]

Every \(A_j\) is positive independently of the sign of \(B_j\). A truncation may discard even a whole sector, so sector lower bounds below are essential. For exact equality \(B_j=A_j\) the construction gives \(A_j=T^{2^j}\).

For any index \(i\) in the chosen sector let \(b_{j,Q,i}>0\) be a certified lower bound on its ordered singular value \(\sigma_i(B_j;Q)\). Let \(d_{j,Q}\) be a certified upper bound on \(\|QE_jQ\|_\infty\). If \(\eta_{j,Q,i} = d_{j,Q}/b_{j,Q,i}<1\), the min-max characterization of singular values gives

\[
 (1-\eta_{j,Q,i})\sigma_i(B_j;Q)
 \le\lambda_i(A_j;Q)
 \le(1+\eta_{j,Q,i})\sigma_i(B_j;Q).                 \tag{2}
\]

Indeed, singular values of \(A_j\) equal its ordered eigenvalues because \(A_j\ge0\). For square matrices the inequality \(|\sigma_i(A)-\sigma_i(B)|\le\|A-B\|_\infty\) follows directly from the min-max formula. No labeling of eigenvectors across steps is needed. The singular values of \(B_j\) are the square roots of the eigenvalues of \(A_{j+1}\).

Use subscript \(v\) for the selected vacuum index and \(e\) for an index of excitation, within their respective sectors. For a fixed pair of ordered indices define
\[
 g_j = 2^{-j}\log\frac{\lambda_v(A_j)}{\lambda_e(A_j)}.
\]
By dividing both instances of (2), using (1), one has the asymmetric interval
\[
 \begin{split}
 2^{-j}\log\frac{1-\eta_{j,v}}{1+\eta_{j,e}}
 &\le g_j-g_{j+1}\\
 &\le 2^{-j}\log\frac{1+\eta_{j,v}}{1-\eta_{j,e}} .
 \end{split}                                                    \tag{3}
\]
Add these bounds from \(j=0\) to \(J-1\) to any certified terminal interval for \(g_J\). This encloses \(g_0\) directly. All factors are positive under the explicit hypotheses. A nonzero terminal lower bound on \(g_J\) alone cannot replace the accumulated errors.

If the wanted gap is the first ordered physical gap, use indices 0 and 1 of the full physical operator, including all multiplicities. If the wanted odd gap is measured against index 0 of the full operator, take the numerator index 0 of the full operator and the denominator index 0 of the odd sector. A comparison against the even top instead requires establishing that it is the global vacuum. Sector-specific estimates below let one use an error much smaller than the full absolute residual. Global rescalings of \(A_j\) and \(B_j\) by a common positive scalar leave (2) and (3) unchanged, with scale factors restored between recurrences.

## 2. Transfer moment certificates, including the neutral second state

Without finding any eigenvector, define the exact moments of the factor and residual in each sector:
\[
 m_{Q,k}=\operatorname{Tr}_{Q}(B_j^*B_j)^k,\qquad
 h_{Q,k}=\operatorname{Tr}_{Q}(E_j^*E_j)^k,\qquad k\ge1.          \tag{4}
\]
If \(m_{Q,k}>0\), then
\[
 \sqrt{m_{Q,k+1}/m_{Q,k}}\ \le\sigma_0(B_j;Q)
 \le m_{Q,k}^{1/(2k)},\qquad
 \|E_j\|_{\infty,Q}\le h_{Q,k}^{1/(2k)}.                         \tag{5}
\]
The first bound is the weighted mean of the squared singular values and the second follows from the largest summand. The same argument applied to the exterior square resolves a second state in a sector that includes the vacuum. Set
\[
 x_{Q,k}=\frac{m_{Q,k}^2-m_{Q,2k}}2
        =\sum_{a<b}(\sigma_a(B_j;Q)\sigma_b(B_j;Q))^{2k}.
\]
If \(x_{Q,k}>0\), then
\[
 \sqrt{x_{Q,k+1}/x_{Q,k}}\le \sigma_0(B_j;Q)\sigma_1(B_j;Q)
 \le x_{Q,k}^{1/(2k)}.                                         \tag{6}
\]
For any positive lower/upper bounds \(l_0,u_0\) on \(\sigma_0\), divide the lower product certificate by \(u_0\) to get \(b_{j,Q,1}>0\), and divide the upper product certificate by \(l_0\) to upper-bound \(\sigma_1\). Degenerate top levels are permitted. An exterior trace that cannot be distinguished from zero gives no positive lower certificate. This avoids subtracting a guessed vacuum weight from the spectrum. The difference in the definition of \(x_{Q,k}\) must itself use rigorously enclosing arithmetic.

The finite \(k\) certificates use only global scalar contractions. Taking the minimum valid upper bound and maximum valid lower bound over registered moment orders can sharpen the interval. It can be very expensive to contract higher moments, or to resolve the difference defining \(x\), as volume or Euclidean time grows. No efficient contraction bound follows from (4)–(6).

For a directed calculation with each moment in \([m^-,m^+]\), use \(m_{k+1}^-/m_k^+\) for the lower ratio. Use \(\max(0,((m_k^-)^2-m_{2k}^+)/2)\) and \(((m_k^+)^2-m_{2k}^-)/2\) for lower and upper exterior moments. If no lower singular value bound is positive, or \(\eta\ge1\), return unresolved. A floating-point estimate of a trace at cancellation scale does not supply a directed certificate.

At the terminal depth one may use these moment ratios on \(B_{J-1}\), whose squared singular values are exactly the spectrum of \(A_J\). No independent clipping or modification of an approximate signed transfer is used.

## 3. Full trace and thermal stability

For a positive integer \(P=2^J\), put \(p_j=2^{J-j}\). For any step \(j<J\), let
\[
 \epsilon_j=\frac{\|E_j\|_{p_j}}{\|B_j\|_{p_j}}
 =\left(\frac{h_{\mathbf 1,p_j/2}}{m_{\mathbf 1,p_j/2}}\right)^{1/p_j}.
\]
Here the Schatten norms are on the physical space and a denominator certificate is required. The same formula applies sectorwise. For \(\epsilon_j<1\), the triangle inequality gives
\[
 p_j\log(1-\epsilon_j)
 \le \log\operatorname{Tr}A_j^{p_j}
       -\log\operatorname{Tr}A_{j+1}^{p_j/2}
 \le p_j\log(1+\epsilon_j).                                     \tag{7}
\]
Thus summing (7) bounds \(\log\operatorname{Tr}T^P\) relative to \(\log\operatorname{Tr}A_J\). Replacing \(p_j\) by \(2p_j\) bounds \(\log\operatorname{Tr}T^{2P}\) relative to \(\log\operatorname{Tr}A_J^2\). Combining the two intervals with coefficients 2 and -1 encloses the unnormalized transfer purity cost \(2\log Z_P-\log Z_{2P}\), with both scale factors included. This controls the full trace and is compatible with a separate certificate (3) of an excitation.

There is also a direct normalized trace-norm statement. Put \(p=p_j\), \(r=p/2\), \(\epsilon=\epsilon_j\), \(b=\|B_j\|_p>0\), and abbreviate \(A=A_j,\ B=B_j\). Since \(A=A^*\), one has
\[
 A^2-B^*B=A^*(A-B)+(A^*-B^*)B.
\]
Schatten Hölder and the triangle inequality give
\[
 \|A^2-B^*B\|_r\le(2+\epsilon)\epsilon b^2.
\]
Expand the difference of \(r\)-th powers as a noncommutative telescoping sum. Hölder gives
\[
 \|A^{p}-(B^*B)^r\|_1
 \le r(2+\epsilon)\epsilon(1+\epsilon)^{p-2}b^p.
\]
For any positive \(X,Y\) with positive traces,
\(\|X/\operatorname{Tr}X-Y/\operatorname{Tr}Y\|_1
\le 2\|X-Y\|_1/\operatorname{Tr}Y\), by inserting \(X/\operatorname{Tr}Y\) and using the trace norm on positive \(X\). Consequently
\[
 \left\|\frac{T^P}{\operatorname{Tr}T^P}
      -\frac{A_J}{\operatorname{Tr}A_J}\right\|_1
 \le \sum_{j=0}^{J-1}
 p_j(2+\epsilon_j)\epsilon_j(1+\epsilon_j)^{p_j-2}.              \tag{8}
\]
The sum may exceed the trivial bound 2. A useful certificate requires a correspondingly stringent residual budget at long periods. This is an absolute normalized spectral-weight error.

For a sharp warning, on two one-dimensional symmetry sectors let \(A=\operatorname{diag}(1,a)\), \(B=\operatorname{diag}(1,0)\), \(0<a<1\). Each full trace and normalized thermal trace estimate can become arbitrarily good as \(a\to0\) at a fixed period, and \(B^*B\) is positive. The excitation in the odd sector is nonetheless erased, and the lower bound required in (2) is zero. No full-trace success qualifies as a sector success. The same control with \(B=a\operatorname{diag}(0,1)\) shows that a small error in an excited-only comparison does not establish the vacuum comparison.

## 4. Paired tensor implementation

For a periodic finite spatial chain let a real or complex local tensor \(b\) with left/right auxiliary labels \(\alpha,\beta\) and physical output/input labels \(u,v\) represent the factor
\[
 B_{u_1\ldots u_L,v_1\ldots v_L}
 =\sum_{\alpha_1,\ldots,\alpha_L}\prod_{i=1}^L
 b_{\alpha_i,\alpha_{i+1};u_i,v_i}.
\]
For a non-translation-invariant chain use site-specific tensors. The exact local tensor for \(B^*B\) pairs two auxiliary labels on each face and sums a single physical intermediate index:
\[
 a_{(\alpha,\gamma),(\beta,\delta);u,v}
 =\sum_z\overline{b_{\alpha,\beta;z,u}}\,
                    b_{\gamma,\delta;z,v}.                    \tag{9}
\]
The adjoint operation affects the physical indices and scalar conjugation. No spatial reversal of the periodic contraction is required.

Compress the paired auxiliary faces of \(a\) by isometries to obtain the next factor \(b'\). On real O(3) multiplets, retain an intertwiner under both rotation and inversion, with the complete \(2J+1\) magnetic indices on each retained copy. The initial N24A/N24B CG basis and rank-weight selection are suitable starting arithmetic. Formula (9) requires the two different single-tensor reductions for its Gram, with the order of the adjoint explicit. A streamed projection may use the same contraction as N24B with the left tensor replaced by the adjoint tensor and the right tensor left unchanged. The physical indices are never merged spatially or projected in this algorithm. The intermediate factor \(b'\) may produce an indefinite \(B'\), whereas its paired transfer \(B'^*B'\) is positive by (9).

Represent \(E=A-B\) with block direct-sum auxiliary indices, inserting the minus sign on the \(B\) block at exactly one site in the trace. Its physical matrix is then precisely the residual. Alternatively expand the contractions in (4) as signed sums of products, retaining the order of the factors. Either procedure may suffer cancellation, which must be enclosed. For spatial inversion parity \(Q_\pm=(I\pm R)/2\) with local parity action \(R=\bigotimes_i R_i\), each moment is one half the untwisted trace plus or minus one half the trace with the local parity sign inserted on each physical site on one temporal closure. The same construction for center flux uses the exact group/twist projector, e.g. Walsh sums when the center is binary. A gauge-invariant physical projection is a separate requirement for the SU(2) application. A computation on an unprojected link space cannot silently stand in for it.

Exact commutation in the mathematical construction follows if every local compression is an exact symmetry intertwiner. For numerical O(3) parity, one can enforce the exact structural zeros and preserve all parity labels even when the rotational coefficients are only approximate. An interval proof for an approximate tensor requires enclosing its actual entries and maintaining the sector correspondence, not merely accepting a small symmetry residual.

## 5. Review requirements

Review the singular value and trace error telescoping for the same physical space and projection. Try the rank-two erased-excitation control and a nearly degenerate second level. Check that the exterior moment uses ordered multiplicities. Confirm that the moment certificate does not assume positivity of the factor \(B\) or commute \(B\) with \(A\). In the tensor realization, check the adjoint placement, the single-site minus sign in the residual MPO, and parity twist placement. Check the exact full-space positivity of the initial transfer, before applying any certificate. The numerical task is separate in YM-N24C.

Status: paper proposal awaiting independent-family review. No finite-size measurement or new physics inference is included here.
