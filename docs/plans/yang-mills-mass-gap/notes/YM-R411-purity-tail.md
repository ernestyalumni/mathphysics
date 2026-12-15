# YM-R411. Purity bounds from retained transfer moments

## Result

Let \(K=T^{n/2}\) be the positive half-period Wilson transfer on the full physical slice, and let \(P\) be a finite-rank orthogonal projection. A lower bound on the numerator of the purity can be computed from two compressed moments. An upper bound on the omitted Hilbert–Schmidt mass of \(K\) then gives a sufficient finite-box seed test. If only the first compressed moment is available, a pure retained block allows relative omitted mass at most \(e^{1/90}-1 \simeq 0.01117\) for the \(1/45\) seed. A uniform bound on individual omitted singular values cannot supply this mass bound without multiplicity control. Equation (6) gives an alternative certificate for a positive additive truncation of the one-step transfer.

## Labels

The inequalities and both controls below are **conjectured** under the program's review convention. The derivations are finite-volume operator algebra with exact hand calculations. The proposed Wilson input bounds are open. There was no sampling or code execution for the controls.

## Evidence

### 1. Two compressed moments

Take any nonzero positive Hilbert–Schmidt \(K\) and set \(Q=1-P\). Write \(B=PKP\), \(F=QKP\), \(C=QKQ\), and \(G=F^*F\). On \(P\mathcal H\),
\[
G=PK^2P-B^2.
\]
In particular the second compressed moment supplies \(G\) even if individual matrix elements of \(F\) are unavailable. Orthogonality of the blocks gives
\[
a=\operatorname{Tr}B^2,\quad
R=2\operatorname{Tr}G+\operatorname{Tr}C^2,\quad
\operatorname{Tr}K^2=a+R. \tag{1}
\]
The off-diagonal and diagonal blocks of \(K^2\) give the identity
\[
\operatorname{Tr}K^4
=\|B^2+G\|_{\rm HS}^2+2\|FB+CF\|_{\rm HS}^2+
 \|C^2+FF^*\|_{\rm HS}^2 .
\]
In the middle term the cross term is twice \(\operatorname{Tr}(B F^* C F)\), nonnegative by positivity of \(B\) and \(F^*CF\). The cross terms in the other two squares are nonnegative by the same trace argument. The first square and the \(\|FB\|_{\rm HS}^2\) term each supply \(2\operatorname{Tr}(B^2G)\) after counting the factor two on the middle square. The first and last squares each supply \(\operatorname{Tr}G^2\). Hence
\[
e^{-\kappa}=\frac{\operatorname{Tr}K^4}{(\operatorname{Tr}K^2)^2}\ \ge\
\frac{\operatorname{Tr}B^4+4\operatorname{Tr}(B^2G)+2\operatorname{Tr}G^2}{(a+R)^2}. \tag{2}
\]
All traces in this derivation are well defined because \(K\) is Hilbert–Schmidt. The trace-to-purity identification for the Wilson geometry is in YM-R124, “A sufficient estimate on conditional boundary laws,” and YM-N19, equation (1) and the affinity identity above it. Equation (2) is invariant under scalar rescaling of the transfer.

If only \(B\) is available, use its compressed purity \(p_B=\operatorname{Tr}B^4/a^2\) for \(a>0\). Dropping the nonnegative terms gives the sufficient test
\[
\frac{R}{a}\le \sqrt{p_B e^d}-1
\quad\Longrightarrow\quad \kappa\le d. \tag{3}
\]
The right-hand side is largest at \(p_B=1\) because \(B\) is positive and \(\operatorname{Tr}B^4\le(\operatorname{Tr}B^2)^2\). At \(d=1/45\) this yields the stated maximum. The rational budget \(R/a\le 1/90\) suffices at \(p_B=1\) by \(e^x\ge1+x\). More generally, let \(U>0\) enclose \(a+R\) from above and \(N\ge0\) enclose the numerator of (2) from below. Comparing \((1+d)N\ge U^2\) is a conservative rational acceptance rule, since \(1+d\le e^d\). Intervals must cover contraction, truncation, and rounding errors. A certified lower trace gives no substitute for the upper bound \(U\).

### 2. A mixed block and a multiplicity control

Take \(K=\begin{pmatrix}1&1/4\\1/4&1/4\end{pmatrix}\) and retain the first coordinate. Its determinant is \(3/16\), so it is positive. Then \(B=1,\ G=1/16,\ a=1,\ R=3/16\). The numerator in (2) is \(322/256\), while the exact numerator is
\[
(\operatorname{Tr}K^2)^2-2(\det K)^2
=(361-18)/256.
\]
Thus the lower purity \(322/361\) is below the exact \(343/361\) and above the first-moment bound \(256/361\). Counting the off-diagonal mass only once would give the wrong denominator \(18/16\) in this example.

For \(K=\operatorname{diag}(1,m^{-1/2}I_m)\) with the same retained coordinate, the residual operator norm is \(m^{-1/2}\) and \(p_B=1\), while \(R=1\) at every \(m\). Its exact purity is \((1+1/m)/4\). This example can be placed wholly inside the neutral sector. It shows why a spectral error bound for each eigenvalue of a tensor approximation cannot certify the thermal trace.

### 3. What a Wilson computation would have to enclose

Choose \(P\) blockwise over the eight electric-flux sectors, keeping every sector in the full trace even when its retained projection is zero. The matrices \(PKP\) and \(PK^2P\) use the same spatial side, gauge projection, and time-transfer normalization. A contraction that reports bounds on these matrices and on \(\operatorname{Tr}[(QKQ)^2]=\|C\|_{\rm HS}^2\) supplies (2). One sufficient pair of complementary inputs is
\[
 \|QKQ\|\le\eta,\qquad
 \operatorname{Tr}(QKQ)\le H,\qquad
 \operatorname{Tr}C^2\le \eta H. \tag{4}
\]
The last inequality is the termwise bound \(c_i^2\le\eta c_i\) on the nonnegative eigenvalues. Use it only with a finite \(H\) and the same normalization as \(B,F\). If proved by sector, sum the sector products \(\eta_\xi H_\xi\). The operator norm and Hilbert–Schmidt norm of \(QKQ\) refer to the full omitted block, including multiplicities in each sector.

There is also a certificate using a positive additive approximation of the one-step operator. Suppose \(T=S+E\), \(S,E\ge0\), with \(S\) of finite rank \(k\), and \(\mu_1,\ldots,\mu_k\) its nonzero eigenvalues in decreasing order. Assume \(\|E\|\le\eta_1\) and \(\operatorname{Tr}E^n\le H_n\). The first \(k\) eigenvalues are between \(\mu_i\) and \(\mu_i+\eta_1\) by min–max. For the rest,
\[
 \lambda_{k+j}(T)\le \lambda_j(E).
 \tag{5}
\]
Indeed one may exclude the span of \(\operatorname{Ran}S\) and the first \(j-1\) eigenvectors of \(E\). The dimension excluded is at most \(k+j-1\). On the resulting subspace the \(S\) form vanishes and the \(E\) form is at most \(\lambda_j(E)\) on unit vectors. Therefore
\[
 e^{-\kappa}\ge
 \frac{\displaystyle\sum_{i=1}^k\mu_i^{2n}}
      {\displaystyle\left(\sum_{i=1}^k(\mu_i+\eta_1)^n+H_n\right)^2}.
 \tag{6}
\]
This argument allows the two operators to fail to commute. It can be applied separately by sector, summing numerator estimates and summing denominator trace estimates before squaring.

For a concrete positive truncation of this kind, use YM-R129, “Rank one on the full physical slice.” Write \(T=h\Pi D\Pi h\), with \(D\) the positive product electric convolution and \(\Pi\) the gauge projection. Select the finite spectral subspace of the electric convolution given by a representation cutoff on each spatial link. Its projection commutes with the convolution and the gauge action. Separate \(D=D_{\rm lo}+D_{\rm hi}\) by this projection. This leaves \(S=h\Pi D_{\rm lo}\Pi h\) of finite rank and \(E=h\Pi D_{\rm hi}\Pi h\ge0\). The full \(D_{\rm hi}\) can give an absolute bound via
\[
 \|E\|\le \|h\|_\infty^2\|D_{\rm hi}\|,\qquad
 \operatorname{Tr}E^n\le\|h\|_\infty^{2n}\operatorname{Tr}D_{\rm hi}^n .
\]
For the second inequality, the nonzero eigenvalues of \(E\) equal those of \(D_{\rm hi}^{1/2}\Pi h^2\Pi D_{\rm hi}^{1/2}\). The latter operator is bounded in the quadratic form order by \(\|h\|_\infty^2 D_{\rm hi}\); apply min–max before taking powers of the eigenvalues. This bound omits the magnetic suppression and can be too large. YM-R130 shows a related extensive loss for an electric reference missing the vacuum contribution. It does not by itself give a quantitative lower bound on the error of (6).

### 4. Volume loss in the electric and rank-one comparisons

Before gauge projection, set \(L_E=|E|\) for the number of spatial links, and write
\[
 t_n=\sum_{j\ge0}(2j+1)^2 r_j^n,\qquad
 t_{n,J}=\sum_{j\le J}(2j+1)^2 r_j^n,\qquad
 r_j=I_{2j+1}(\beta)/I_1(\beta).
\]
For a product electric cutoff the ratio of omitted to retained electric trace is exactly \((t_n/t_{n,J})^{L_E}-1\). This follows by factoring each trace over links. At fixed finite \(J\), \(t_n>t_{n,J}\) for positive \(\beta\); increasing the number of links while holding \(\beta,n\) fixed makes the ratio grow exponentially. In the G6 geometry \(L_E=5184\), \(n=6\) and \(\beta=2.3235\). The independent YM-R411r comparison estimates the unprojected ratios as roughly \(1.8\) at \(J=1/2\) and \(10^{-3}\) at \(J=1\). Its per-link sums use the positive Bessel series. Even the latter cutoff has \(1^2+2^2+3^2=14\) basis states per link before projection. These figures explain the size of the candidate computation. They give no lower bound on the necessary gauge-invariant rank, and the interaction and vacuum normalization can still defeat this upper comparison.

For a rank-one \(P=|\chi\rangle\langle\chi|\) at half-time \(L/2\), write \(K=e^{-LH/2}\) with vacuum energy \(E_0\). If \(\chi\) has finite energy, Jensen gives the sufficient bound
\[
 \kappa\le 2\log(1+s)+2L\bigl(\langle\chi,H\chi\rangle-E_0\bigr),
 \qquad s=\operatorname{Tr}e^{-L(H-E_0)}-1 .
\]
A trial state with a positive energy excess per site makes this Jensen bound extensive. This conditional statement does not estimate the actual purity or assert an energy excess for every product ansatz. The obstruction concerns the proposed certificate.

For (4), \(H\) bounds the omitted trace **at half-period**. It is an open Wilson input. The product \(\eta H\), where \(\eta\) also comes from the omitted block, must control the discarded full-period mass. This is closely related to the full-period spectral target in YM-R701. A half-period trace bound alone is a different quantity.

## Not done / not checked

GAP: On N22's G6 box, no contraction has supplied the retained moments and an omitted trace small enough for (2) or (6). A passing Ising calibration in YM-R410 would check a different operator. A passing N22 statistical gate would validate its statistical procedure and would leave a purity lower bound to be supplied independently.

GAP: The physical application in YM-R56 needs a fixed physical length and the required frequent estimate on the original mesh–volume filter. A finite-box certificate supplies one evaluation. Bounds on projected moments and the omitted trace would have to stay in budget at the same physical length as the cutoff is removed.

## Resume here

Have an independent reader check the four block terms in (2) and the counting index in (5). For a first computational design, try the certification inputs on a small exactly enumerable gauge transfer with an omitted collection of neutral excitations. Estimate the neutral and charged trace budgets at the same half period before selecting a representation cutoff for G6.
