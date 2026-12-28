# YM-SEED66. Keep the parallel band in the signed prediction

## Result

Use the SEED65 notation on the same ordinary SU(2) torus and put
\[
 \begin{split}
 M&=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad s\ge L,\quad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad R_0\le R\le M^{1/4},\\
 &\lfloor M^{71/64}\rfloor\le\ell\le\lfloor M^{5/4}\rfloor,\qquad
                              \ell\le d\le s,\\
 P_*&=\min\left(\sqrt T,\frac{\ell^4}{T},
                              \frac{\ell^{16}}{\beta T R^{11}}\right),
                       \qquad 2\le p\le C_0P_* .
 \end{split}
\]
Use \(O_p\) for exterior norm and \(O_*\) for mixed norms as in SEED62c, with this range and any fixed \(C_0\). Keep \(\delta=\beta^{-1/2}, b=\delta R^4,\tau=\delta^2R^5/T,\sigma=\tau/R\). For the signed scalar \(H=n\cdot V\) or the three-color probe V of SEED63, write \(k=1,3\) respectively, \(G_k=N(0,c I_k)\), \(c=c_R\) and \(j_k(x)=(|x|^2-kc)/(2c^2)\). Write \(\lambda_k,\mu_k\) for the true conditional and ordinary laws, using the raw exterior \(\mathcal H_d\).

Let \(W_n=F_n(e_D)\) be the real outer-band term in the probe decomposition at \(D=\lfloor 2^{-18}\ell\rfloor\) and \(\mathcal C_d=E_d-E\). Define
\[
 \Xi_d=\mathcal C_d W_n^2,\qquad
 \Gamma_d=Z_d^\ell+\Xi_d,\qquad
                  Z_d^\ell=\delta^2\mathcal C_d\mathcal U_n^\ell .
\]
The first part of \(\Gamma_d\) uses the two colors perpendicular to n and the second uses the parallel color. For sufficiently large coupling I obtain
\[
 \boxed{\begin{split}
  \Gamma_d&=O_p(\tau),\\
  \left(\int\frac{(d\lambda_k-d\mu_k-\Gamma_d j_k\,d\mu_k)^2}
                         {d\lambda_k+d\mu_k}\right)^{1/2}
                                                        &=O_p(\sigma),\\
  D_{\rm KL}(\lambda_k\Vert\mu_k)&=
                         \frac{k\Gamma_d^2}{4c^2}+O_p(\tau\sigma).
 \end{split}}                                                       \tag{1}
\]
In the numerator \(j_k\) is a function of the probe value. Both terms of the predictor are defined in the same original field, and their covariance is retained on squaring. This improves the separation in the information estimate by changing which terms are retained.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED61–65 as cited. The PI proposed keeping the conditional band square and supplied the derivative identity. An author-side reader checked the coefficients and the three mixed costs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED61b-tilted-response SEED62-even-tests SEED62c-information SEED63-vector SEED64-spacing SEED65-band
do
    git show 1d9397e89:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Sizes and support

Use the time-zero 12-face cochain h of SEED51, time-first frame and all of SEED64's smaller cutoffs. In particular \(v_D,v'=v_{D'}\), \(D'=\lfloor D/8\rfloor\), are in parallel color n, and \(\alpha=v_D-v'\). The point cochains have radius \(\lfloor2^{-20}\ell\rfloor\). All variations in the signed conditional identities are interior to d. Write
\[
 W=W_n,\quad W'=W+Z_{\alpha,n},\quad w_0=R^8/\ell^6 .
\]
Take first the ordinary estimate SEED65 (5),
\[
          \|W\|_p\le C w_0
       \left[\frac{\ell\log(2L)}{L\sqrt T}+\frac{\sqrt p}{\ell^2}\right].
\]
The proof of that estimate uses the larger lift, the vanishing sums of \(e_D\) by orientation and the curl projection, before applying any lower gate on \(\ell\). The two ratios to \(\sqrt\tau\) are bounded by
\[
  C\frac{R^{11/2}\log(2L)}{\delta L\ell^5}
           \le C' M^{-11/64}\log(2M),\qquad
                 C\frac{R^{11/2}\sqrt{pT}}{\delta\ell^8}.
\]
The second is bounded by the last gate in \(P_*\). All three entries of \(P_*\) are bounded below by a positive constant. Thus conditional Jensen at \(\max(k',p)\) for every fixed inner order \(k'\) and SEED64 (7) give
\[
      W,W'=O_*(\sqrt\tau),\qquad
      Z_{\alpha,n}=O_*(w_0/\ell^2+\delta w_0)=O_*(\sqrt\tau).
                                                                    \tag{2}
\]
The local point residual still costs \(O_*(T^{-1/2})\) by SEED65 (6), now using \(pT\le C\ell^4\) explicitly. This proves the first line of (1). By the interior root rotation, \(\Xi_d=\frac13\mathcal C_d\sum_i W_i^2\) over three orthonormal colors, independently of n. The same symmetry applies to \(Z_d^\ell\) by SEED63 §1.

### 2. Recover the parallel square with its coefficient

Use the operators of SEED62, with \(P=\partial_{v',n}\), \(P_0=\partial_{v_D,n}\). The notation \(D_X(g)\) is \((E_d-E)[Xg(H)]\), with g held fixed in the two integrals. Use the common test estimate \(O_f(a)\) of SEED63 §1 in either dimension. Its bound is \(Y_1\|f\|_{2,G_k}+Y_2\), with \(Y_1=O_p(a)\), \(Y_2=O_p(ab^8)\), simultaneously on a fixed polynomial envelope. In dimension three f may be taken radial, using its even radial profile as a scalar test. Write \(\mathscr S\) for the scalar Gaussian Stein solution of SEED62.

The three even tests needed on \(WW'\) are
\[
       g=\mathscr S^2 f\quad(k=1),\qquad
       g=\mathscr S^2(x^2 f)\ \text{or}\ \mathscr S(x f)\quad(k=3).
\]
Their scalar Gaussian second norms are at most \(C\|f\|_{2,G_k}\) by SEED62c (3) and SEED63 (2). The required tests and first derivatives of their Stein solutions have the polynomial envelopes and \(4/3\) bounds of those notes. In particular the preliminary even bound \(D_1(g)=O_f(b^2)\) is still available. Indeed \(\sqrt\tau/b=1/(R^{3/2}\sqrt T)\) so (2) suffices in both preliminary equations before pricing individual second-order terms.

The variation \(\partial_{\alpha,n}\) misses the raw probe faces and fixes the parallel component H, including its frame. Therefore
\[
        D_{WW'}(g)=D_{W^2}(g)+D_{\partial_{\alpha,n}W}(g) .         \tag{3}
\]
There is no derivative of g. The second term uses
\[
     \partial_{\alpha,n}W
      =\langle e_D,d_1\alpha\rangle+O_*(\delta^2 w_0^2/\ell),
      \qquad |\langle e_D,d_1\alpha\rangle|\le Cw_0^2/\ell^4 .      \tag{4}
\]
Indeed SEED51 (2) on the annulus and cutoff differences give
\(\|\alpha\|_\infty\le Cw_0/\ell^3,\ \|d_1\alpha\|_\infty\le Cw_0/\ell^4\).
The path motion rotates about n. In each direct face insertion on the parallel component the identity value gives the signed coefficient and the first imaginary link correction vanishes. One n generator and one imaginary deviation have product with zero imaginary n projection in either order. The real deviations and all terms with at least two deviations cost \(O_*(\delta^2\ell^2)\) by SEED61 (8). Sum with \(\|e_D\|_{\ell^1}\le Cw_0\), proving (4). Multiply the deterministic part by the preliminary even estimate. The integrated price is
\[
   O_f\big(b^2 w_0^2/\ell^4+\delta^2 w_0^2/\ell\big)=O_f(\sigma)
\]
since the ratios to \(\sigma\) are \(R^{20}T/\ell^{16}\) and \(R^{12}T/\ell^{13}\).

Use SEED62 (9) on the first term of (3). The smaller variation fixes W, because the raw band faces start at \(D-O(1)\) while the smaller cutoff ends at \(2D'\), and the remaining frame motion is parallel. Thus
\[
 D_{W^2}(g)-(G_1g)\Xi_d
     =D_{W^2(H-Z_P)}(\mathscr Sg)
                 +D_{W^2\Omega'}((\mathscr Sg)')=O_f(\tau b),
\]
where \(\Omega'=PH-c\), \(H-Z_P=O_*(b)\), and \(\Omega'=O_*(\delta^2R^4)\). This fits \(\sigma\) by \(Rb\le C\). In particular
\[
                 D_{WW'}(g)=(G_1g)\Xi_d+O_f(\sigma).              \tag{5}
\]
The sign is positive in the expectation against g. The coefficient changes sign on those input tests for which the corresponding Gaussian variance derivative is negative.

### 3. Check the other sources and the transfer to three colors

For the mixed perpendicular terms in SEED64 (8)–(9), the derivative costs still use \(w_0\). Undifferentiated W and \(W'\) now use (2). Their total cost is
\[
 O_f\left(b\left[\sqrt\tau/T+\delta\ell w_0+
                       \sqrt\tau\,\delta(\ell+R^3)\right]\right).
\]
The ratios to \(\sigma\) are bounded by constants times
\[
    R^{5/2}/\sqrt T\le C M^{-3/8},\qquad
    T R^8/\ell^5\le C M^{-35/64},\qquad
    \delta R^{5/2}\sqrt T(\ell+R^3)\le C M^{-21/8}.
\]
No derivative order on g beyond the first is needed. The local translation price of SEED64 (6) holds since
\(\sqrt T\log(2\ell)/\ell^2+\delta\ell^2\sqrt T\log(2\ell)\le C\).
The contraction ratios of its §4 are bounded by
\[
 C\left[\delta R^5T+b^2T/R+
  R^6/(\ell^2T)+R^{12}/(\ell^8 T)+R^4/\ell^4+
                                 R^4/\ell^2+R^{5/2}/\ell\right]\le C' .
\]
The derivative and cubic terms retain their bounds by \(\delta\ell R^2T+\delta R^4T+bRT\le C\). Thus (5) is the only extra term at the retained order in the changed proof.

In dimension one, SEED62 (4) has \(A=WW'+(W+W')Q+Q^2+J\mathcal D+PQ\) on g. The \(Q^2\) term gives \((G_1g)Z_d^\ell\) from the two perpendicular contractions. By (5) this becomes \((G_1g)\Gamma_d\) after adding the band term. The Gaussian coefficient for \(g=\mathscr S^2 f\) is \(G_1[j_1 f]\). The conditional scalar contrast is consequently
\[
                  D_1(f)=\Gamma_d G_1[j_1 f]+O_f(\sigma).         \tag{6}
\]

For the vector, SEED63 (6) needs both \(D_1(x^2 f)\) and \(D_J(xf)\). The first uses the second g choice above, with the transfer of the radial Gaussian test norm in SEED63 §1. The second uses the third choice by SEED63 (7). It contains exactly the same A term with its positive sign. The other radial terms in SEED63 (6) cost \(O_f(\sigma)\) with the bounds just verified, including the tangential product rule on the odd cubic. Combining the two signed contributions gives
\[
 \begin{split}
  (\lambda_3-\mu_3)[f(|\cdot|)]
    &=\frac{\Gamma_d}{c}\big(G_1[j_1 x^2 f]-G_1[\mathscr S(x f)]\big)
                                                       +O_f(\sigma)\\
    &=\Gamma_d G_3[j_3 f(|\cdot|)]+O_f(\sigma).
 \end{split}
\]
Here \(G_1[\mathscr S(x f)]=G_1[x^2 f]/c\). This checks the multiplicity of the single parallel square, even after reconstruction of the vector law. In particular there is no second copy from differentiating the band.

The original positive event comparisons in SEED62c §1 and SEED63 §4 use only the \(O_*(b)\) control of the untouched remainder of H and of the symmetric derivative error. They still have error \(O_p(b^{32})\). With \(\Gamma_d=O_p(\tau)\), equations (6) and the vector contrast above have the hypotheses of the relative-square test and entropy calculation in those sections. The raw list inside d has the same log-ratio bound \(C\beta R^3\); \(b^8\le C\sigma,\ Rb+R\tau\le C\). This proves (1). The fixed-pair label formula becomes
\[
    G_{\rm pair}=\frac{k(\Gamma_{d,0}-\Gamma_{d,1})^2}{8c^2}
                                                    +O_p(\tau\sigma)
\]
for two independent exterior readings, by the same good-density calculation as SEED63 §5.

### 4. Scope of the improved spacing

If \(p\le C_0\min(P_*,\ell^4/(R^2T))\), the ordinary comparison SEED65 (7) permits \(Z_d^L\) in place of \(Z_d^\ell\) in (1). The term \(\Xi_d\) stays. At \(R\asymp M^{1/4}, T\asymp M^3,\ell\asymp M^a\), the new sufficient exponent for \(P_*\) is
\[
                       \min(3/2,4a-3,16a-71/4).
\]
The full growing range is permitted at \(a=77/64\), and each fixed p at \(a=71/64\). At the latter endpoint the extra gate for returning the perpendicular square alone to L also permits all fixed p. The previous SEED65 conclusion without \(\Xi_d\) still applies on its own smaller moment range and wider spacing.

For a translated list take \(d_i\ge\lfloor M^{71/64}\rfloor\) through s, with the joint past and target reading measurable in the i-th raw exterior as in SEED64 §5. The unselected bound \(I(V_i;\mathcal H_{d_i}^{(i)})\le C\tau^2\) still sums by the chain rule. The list placement with \(M^9\) sites per side now fits at spacing \(2\lfloor M^{71/64}\rfloor\) and \(s\asymp M^{647/64}\) with a sufficient fixed multiplier. As before its information price is \(O(M^{-1/2})\) in this example.

## Not done / not checked

**GAP:** There is no separate lower bound on \(\Xi_d\) or on its covariance with the perpendicular square. Dropping it at the closer separation is unproved. A full physical interface need not fit the information budget. The joint exterior condition can fail with overlapping probes. The other interface directions, corners, approximation costs and both trace tails remain open. Keep the issued cutoff first at fixed outer index followed by the same outer returns. No continuum gap statement follows.

## Resume here

Apply the polynomial contrast to \(x^2\) and \(|x|^2/3\) to identify the leading prediction under a smaller exterior sigma-field. Price the information in newly revealed data by the difference of the two predictions before squaring.
