# YM-R167 | An enlarged cold window and a spatial count of low transfer levels

## Result

For the fundamental periodic \(SU(2)\) Wilson action of YM-R162 we propose the same two absolute formulas (1) and (2) there, with the same \(\gamma_N,\Phi_b(2b)\) and \(\epsilon=1/128\), for
\[
  b\le N_i\le 2b,\qquad
              2\le b\le t^{1/15}\log t,\qquad t\ge t_0 .             \tag{1}
\]
This includes \(t\ge b^{15}\) for large \(t\). The changes concern the growing-dimensional comparison only. In particular the error in the **centered action insertion** is controlled without differentiating a remainder.

For \(m=\lfloor t^{1/15}\log t\rfloor\), \(n\ge m\), and any short time \(h\ge m\), the unconditional finite comparison of YM-R165 would then give
\[
            \frac{K(h;n,t)}{(2n)^3}
              \le \frac{C}{t^{1/5}(\log t)^2}.                      \tag{2}
\]
At \(t\sim a\log M,\ n=LM\), the same order bounds the log number of normalized transfer levels up to \(E_0/M\) and the Euclidean thermal entropy, each divided by the number of spatial sites. For the count and entropy statement we take \(n\ge2m\), automatic eventually on this trajectory. This order still allows a growing total. The threshold \(t_0\) is unspecified. The logarithmic losses can make convergence extremely slow. This is an asymptotic statement with no numerical applicability threshold established.

## Labels

**conjectured**. Paper argument. The extension uses the Fourier and angular results of YM-R162 sections 1–3 and 6–7, and the finite comparison of YM-R165. A parallel Codex investigation developed the noncommuting-root estimate, the mean-zero local coordinates and the odd correction cancellation. The analytic inputs are separate from the Lean proof of the finite comparison. No numerical or formal run for this extension.

## Evidence

Use exactly the Haar, price, determinant and twist conventions of YM-R162. In this proof \(W=\prod_i N_i\), \(q=9(W-1)\), and
\[
       l=\frac{\log t}{t},\quad s=A W l,\qquad R=C_* b\sqrt s
                                                 \le C_A b^3\sqrt l .
\]
Choose the fixed absolute \(0<c_0<1/2\) of section 5 first, then \(C_*\) large using the uniform Hessian lower bound at the commuting field with a fixed safety factor. This choice is independent of \(A\) since \(R\) already contains \(\sqrt s\). Choose \(A\) large enough for all tail estimates with these fixed fractions of \(s\), and only then \(t_0\) sufficiently large for all perturbations. Constants in the estimates may depend on these fixed choices. In particular \(b^7\sqrt l=o(1)\), \(b^3 l^{1/4}=o(1)\), and \(b^{14}/t=o(1)\) under (1). All estimates concern comparison as \(t\to\infty\) uniformly over this range. We give the changes needed in place of the earlier chart and error bounds that use the power 48.

### 1. Separating the pin from the inverse estimate

Use the sign weight \(w=\prod_i\chi(H_i)\) and chart
\[
      U_{x,i}=g_x B_{x,i}g_{x+i}^{-1},\quad
      B_{x,i}=\exp(v_{x,i})\exp(a_i),\qquad g_0=1,\quad
      |N_i a_i|<0.55\pi .
\]
The \(v\)'s have zero sum in each direction and are orthogonal to the ordinary vertex gradients, as in YM-R162 (3). All discrete norms are Euclidean sums of squares except for the scaled constant block \(\sqrt W\,|da|\). We use \(\|\cdot\|\) for operator norm on maps and Euclidean norm on vectors, with the separate subscript for Hilbert–Schmidt norms.

Around a based reference \(g^*\), use \(g_x^*\exp\zeta_x\) subject to \(\sum_x\zeta_x=0\) **locally** to find a preimage. At \(\zeta=0\), after removing endpoint gauges and translating the output on the right, the derivative is
\[
 D_m(\zeta,da,dv)_e
    =\zeta_x-\operatorname{Ad}(B_e)\zeta_{x+i}
       +L_{v_e}dv_e+\operatorname{Ad}(\exp v_e)L_{a_i}da_i ,          \tag{3}
\]
where \(L_z\) is the right-translated differential of \(\exp\) at \(z\). The subscript on \(D_m\) denotes the mean-zero tangent space, unrelated to any chosen test width. At \(v=0\) and commuting \(a\), in an ordinary nonzero Fourier block of YM-R162 (5) solve
\[
          \zeta=\frac{z^*Y}{z^*w_k},\qquad dv=Y-w_k\zeta
\]
with \(w_k\) the shifted gradient vector in that formula. In the constant Fourier block the mean-zero gauge tangent and each zero-sum transverse component vanish, so invert \(L_{a_i}\). Consequently
\[
 \|D_m^{-1}\|\le Cb,\qquad
 \|D_m^{-1}\|_{\rm HS}\le C\sqrt W,\qquad
 \|\operatorname{pr}_{v,a}D_m^{-1}\|\le C .                          \tag{4}
\]
The second estimate uses \(\sum_{k\ne0}|z|^{-2}\le CW\) from \(|z|\ge c|k|/b\) on centered representatives and the sum of inverse squares in four dimensions. The third uses \(|w_k|\le C|z|\). All three persist under a perturbation of size \(o(b^{-1})\) in operator norm by factoring the inverse as \(D_m^{-1}(I+E D_m^{-1})^{-1}\) using the original map and the perturbation \(E\).

To re-pin multiply every gauge on the right by \(\exp(-\zeta_0)\) and conjugate all \(a_i,v_e\) by \(\exp\zeta_0\). This is an exact identity on the output, preserves the constraints, and is available because \(g_0^*=1\). Its tangent map from the mean-zero coordinates to pinned ones is triangular, with \(\zeta\mapsto\zeta-\zeta_0\) and identity diagonal blocks on the constant and transverse parts. At the identity increment the dependence of the constant and transverse coordinates on \(\zeta_0\) enters only in the off-diagonal blocks. The gauge block has determinant in absolute value \(W^{3/2}\) by the inverse of the projection in YM-R162 section 2. Thus at **every** \((a,v)\) in the region in use, the original scaled pinned Jacobian is
\[
                    J(a,v)=W^{-3/2}|\det D_m(a,v)| .                \tag{5}
\]
This computes a tangent determinant at \(\zeta=0\) for each base gauge. The integrated gauge variables still have the original pinned Haar law.

### 2. Coverage with four actual handle roots

The \(S>s\) part, even with insertion \(tS-q/2-3\), is negligible by the tail bound of YM-R162 section 4. The argument uses only \(D_N\le16^{W-1}\) and an exponential \(e^{-AW\log t}\). Work on \(S\le s\) in the sign support, so each based handle has angle at most \(0.53\pi\). Use the genuine roots
\[
     a_i^0=N_i^{-1}\log H_i,\qquad A_i=\exp a_i^0 .
\]
These may fail to commute. In the coordinate-ordered tree gauge of YM-R162, put \(P_x=A_1^{x_1}\cdots A_4^{x_4}\) and use \(P_x A_i P_{x+i}^{-1}\) for the trial link, with the head taken periodically.

First compare the actual tree-gauge links to one for ordinary edges and to \(H_i\) for wrapping edges. Sort the appended \(i\)-step to the left through later runs. On a wrap also move the entire \(i\)-run through the earlier runs. For a given other direction \(j\), this sweeps a grid of size \(1\times x_j\) or \(N_i\times x_j\). Each such grid uses distinct elementary faces even after taking periods, and different \(j\)'s have different orientations. The error of a swap is the chord distance of the corresponding plaquette to one since remaining factors are isometries. Cauchy–Schwarz bounds the total for each link by \(Cb\sqrt S\). Interchanging the two full based runs in the \(ij\)-plane likewise gives \(|H_iH_j-H_jH_i|\le C b\sqrt S\).

For the trial links the same word comparison applies. With \(\theta_i\) the handle angle, \(\sin(\theta_i/N_i)/\sin\theta_i\le C/b\) on the support, with the continuous ratio at zero. Since a difference of quaternion products in opposite orders is twice the cross product of their imaginary parts, each root swap costs at most \(C b^{-1}\sqrt S\). There are at most \(Cb^2\) swaps for a link. After undoing the tree gauge, combine these errors in the Euclidean product metric. Each of the \(4W\) link errors is at most \(C b\sqrt S\), so their sum of squares is at most \(C W b^2 S\). The total distance satisfies
\[
                  E\le C\sqrt W b\sqrt S\le C b^3\sqrt S\le C_A b^5\sqrt l=o(b^{-2}) .   \tag{6}
\]
The trial gauge is based. The actual roots are within \(C b^{-1/2} S^{1/4}\le C_A b^{1/2}l^{1/4}=o(b^{-2})\) in **unscaled** constant coordinates of a commuting quadruple. Indeed the largest-vector argument of YM-R162 applied to the handles costs \(C b^{1/2}S^{1/4}\), followed by the Lipschitz logarithm and division by \(N_i\). Bounded incidence in (3) bounds the change of the derivative by \(C|a^0-\tilde a|\) in operator norm. Hence (4) holds at the trial point.

We distinguish the **output** displacement \(y\) from the **parameter** displacement \(u=(\zeta,a-a^0,v)\). Center each link chart at its trial value. Undoing the tree gauge is an isometry and the componentwise logarithms on small balls are uniformly Lipschitz in the sum-of-squares norm. Consequently \(\|y\|\le C E=o(b^{-2})\) by (6), with no inverse factor. The parameter norm is \((\|\zeta\|^2+W|a-a^0|^2+\|v\|^2)^{1/2}\).

In exponential coordinates the derivative has a uniform Lipschitz bound in these scaled metrics by YM-R162 section 2. The equation is \(y=D_m u+N(u)\), with \(N(0)=0\) and \(\|N'(u)\|\le C\|u\|\). On the parameter ball of radius \(c/b\), the map
\[
          u\longmapsto D_m^{-1}y-D_m^{-1}N(u)
\]
has Lipschitz constant \(C c<1/2\) for fixed small \(c\) and value of norm \(O(bE)=o(1/b)\) at zero. It maps the ball to itself. Thus the image contains the target and the resulting **parameter** displacement satisfies \(\|u\|\le2\|D_m^{-1}y\|=O(bE)\). The image ball of radius \(c'/b^2\) applies to \(y\), whereas \(u\) is in the parameter ball of radius \(c/b\). Use the last bound in (4) in \(u=D_m^{-1}(y-N(u))\) to obtain
\[
       \|v\|+\sqrt W\,|a-a^0|\le C(E+\|u\|^2)=O(E)=o(b^{-2}).
\]
Here \(b^2E=o(1)\) by the strict slack in (6). In particular the angular buffer suffices. The \(v\)-Hessian stays above \(c b^{-2}I\) along the segment from \(0\) to \(v\), by the commuting lower bound and the uniform Lipschitz estimate. Translation invariance at \(v=0\) makes the first variation vanish on the zero-sum subspace even for noncommuting \(a\). Thus, writing \(S_0=S(a,0)\), we get \(S\ge S_0+c b^{-2}\|v\|^2\). The Hessian inequality now gives \(\|v\|\le C b\sqrt{S-S_0}\le C b\sqrt S\le R\) and \(S_0\le s\). The preliminary estimate \(O(E)\) alone would not imply membership in this smaller ball. Re-pinning preserves these inequalities by simultaneous color invariance.

### 3. Injectivity in the weighted region

Use the original angle cap of the chart, \(S_0\le2s\), and \(\|v\|\le R\). The preceding action lower bound puts the preimages of all required configurations in this domain. Within this domain, \(S_0=2W\sum_{i<j}|\operatorname{Im}\exp a_i\times\operatorname{Im}\exp a_j|^2\). Project each \(a_i\) onto the direction of a largest one, breaking ties in order. If all vanish take any fixed direction. Denote the projections by \(\bar a_i\) and the differences by \(d_i\). Then \(|d|\le C_A l^{1/4}\), by the cross-product bound and uniform comparability of the imaginary and angle lengths on the caps. Indeed if the largest length is \(O_A(l^{1/4})\) this is immediate. Otherwise divide each \(O_A(\sqrt l)\) cross product by the largest length. The segment \(\bar a+\tau d\), \(0\le\tau\le1\), stays within the caps since \(|\bar a_i+\tau d_i|\le|a_i|\). The \(v\)-Hessian lower bound persists throughout the domain. The pinned inverse at \((g,a,0)\) is bounded in norm by \(Cb^3\), since it is a perturbation of the commuting pinned derivative of norm difference \(O(l^{1/4})=o(b^{-3})\).

If two representations give the same field, their four straight transports differ from their corresponding \(\exp(N_i a_i)\) by \(O(\sqrt b R)\) by Cauchy along each path. The cap logarithm gives \(|a-a'|\le C b^{-1/2}R\). Comparing transports along the tree to each site from the common pin then gives \(d(g_x,g'_x)\le C\sqrt b R\) at **each** site.

In fixed exponential charts about \((g,a,0)\) and its output, take the segment between the two parameter vectors. Every link output stays within its chart by the pointwise bounds. By bounded incidence, the derivative along the segment differs from that at the center by at most \(C\sqrt b R\) in operator norm. For the common constant columns use the \(\sqrt W\) scaling, so repeating the same change on all sites has no additional cost. Vertex and link columns have bounded row and column incidence before restriction to the transverse subspace. Multiplication by the pinned inverse costs \(O(b^{7/2}R)=O(b^{13/2}\sqrt l)=o(1)\). The fundamental theorem of calculus on this segment therefore gives equality of the parameter vectors when the outputs are equal. This comparison uses the pointwise smallness of the displacement to estimate the derivative. Requiring the full scaled displacement to be \(o(b^{-3})\) would lose the range in (1). The separate sign charts retain the exact partition of unity of YM-R162.

### 4. Compare the exact transverse Hessian only after Gaussian integration

Keep \(Q_a=S_{vv}(a,0)\) itself, for \(S_0\le 2s\). Along the segment from \(\bar a\) to \(a\), the form \(Q\) satisfies
\[
       Q\ge Q_{\bar a}/2,\qquad \|Q^{-1}\|\le Cb^2,\qquad
                            \operatorname{tr}Q^{-1}\le CW.           \tag{7}
\]
The perturbation is \(O(l^{1/4})=o(b^{-2})\). The trace at the commuting point follows from the three transverse eigenvalues in YM-R162 section 2 and the Fourier sum used for (4). The order of positive inverses gives the last bound throughout the segment.

The first derivative at \(\bar a\) of
\(\log J(a,0)-\frac12\log\det Q_a\)
in the direction \(d\) vanishes. A simultaneous color rotation by \(\pi\) about the common axis fixes \(\bar a\) and takes \(d\) to \(-d\). It preserves all the subspaces and absolute determinants. For the second derivative in any unit **unscaled** constant direction, local face formulas give \(\|Q'\|+\|Q''\|\le C\). Thus
\[
 |\operatorname{tr}(Q^{-1}Q'')|+
 |\operatorname{tr}(Q^{-1}Q'Q^{-1}Q')|
                         \le C W(1+b^2)
\]
by (7). Indeed \(|\operatorname{tr}(Q^{-1}M)|\le\|M\|\operatorname{tr}Q^{-1}\) follows by using an eigenbasis of the positive \(Q\). For the log Jacobian use (5). The analogous trace terms for the possibly nonsymmetric matrix in (3) are \(O(W)\), by \(\|D_m^{-1}\|_{\rm HS}\le C\sqrt W\), bounded operator derivatives, \(\|D_m^{-1}D_m'\|_{\rm HS}\le C\sqrt W\), dimension \(O(W)\) and the Hilbert–Schmidt trace inequality. These derivative bounds also hold in unit Euclidean \(v\) directions throughout \(\|v\|\le R\), since (4) persists and the local derivative tensors are bounded using maximum entries. It follows that at \(v=0\) the change of the log ratio away from \(\bar a\) is \(O(W b^2 |d|^2)=O(b^6\sqrt l)\).

Apply YM-R162 (6) at \(\bar a\) and replace signed projected lengths by \(|a_i|\) in that formula. The shifted product is even in each shift, and the derivative estimate (7) of that note bounds the change of its logarithm by \(C b^2\sum_i(|a_i|^2-|\bar a_i|^2)=C b^2 |d|^2\). The smooth even log sinc factors have the corresponding bound without \(b^2\). The sign weight stays at the **original** \(a\). This recovers the angular amplitude of YM-R162 (13) up to a uniform relative \(O(b^6\sqrt l)\) in the determinant factor. The full action \(S_0\) of the constant block is retained exactly, including the noncommutativity.

### 5. An even cutoff and the signed insertion

For each such \(a\) put
\[
 V=t v^{\mathsf T}Q_a v/2,\quad T=t\|v\|^2,\quad S_*=S_0+V/t,\quad
 X=tS_0+V-q/2-3,\quad A_v=t(S-S_*),\quad D_v=\log(J(a,v)/J(a,0)).
\]
On the domain in section 3, \(|A_v|\le C\max_e|v_e|T\le CRT\) by stationarity, bounded incidence and bounded third derivatives, and \(T\le Cb^2 V\) by (7). Since \(b^2R=o(1)\), \(S=S_0+(1+o(1))V/t\) uniformly. Restrict first to \(S_*\le c_0s\) for a sufficiently small fixed \(c_0>0\) and the original angle bounds. Since \(S\le(1+o(1))S_*\) on the chosen region, the condition \(c_0<1/2\) puts this set inside \(S\le s\) for large enough \(t\). This gives a set symmetric in \(v\), contained in the chart domain with the fixed \(C_*\). Every omitted portion with positive sign weight has actual action at least \(c_0s/2\) or lies in the original \(S>s\) tail. The raw Haar bound already used applies to these omissions as well after choosing \(A\) large enough from the outset.

Taylor expansion at \(v=0\) gives
\[
 \begin{split}
      A_v &= A_3+O(T\|v\|^2),&\qquad |A_v|+|A_3|&\le CT\|v\|,\\
      D_v &= D_1+O(W\|v\|^2),& |D_v|+|D_1|&\le CW\|v\|,\\
      w &= w_0+w_1+O(b\|v\|^2),& |w_1|&\le C\sqrt b\,\|v\|.
 \end{split}                                                        \tag{8}
\]
Here \(A_3\) is cubic, \(D_1,w_1\) are linear, and \(w_0=\prod_i\chi(\exp(N_i a_i))\). For the action use bounded fourth derivatives per face, summing with bounded incidence and bounding the two extra powers by \(\|v\|^2\). For the logarithm of the Jacobian the bounds are those of section 4. For the sign weight use the product rule on each handle and Cauchy along the axis, giving first and second derivative norms at most \(C\sqrt b,Cb\), respectively. The expansion is additive and never divides by a sign weight.

After extracting \(e^{-t S_*}J(a,0)\), the actual signed expression is \(w e^{D_v-A_v}(X+A_v)\). The first corrections to \(w_0 X\) are
\[
                 w_1 X+w_0[D_1 X+(1-X)A_3].
\]
They are odd and integrate to zero on the chosen set. For the partition the corresponding odd terms are \(w_1+w_0(D_1-A_3)\). In both cases the remaining absolute error is bounded by
\[
          C(1+|X|)(1+W+T)^2\|v\|^2\, e^{C R T}.                    \tag{9}
\]
Indeed use \(|e^z-1-z|\le C z^2 e^{|z|}\) on the actual exponent and \(|e^z-1|\le |z| e^{|z|}\) on cross terms. The factor \(e^{C W R}\) is bounded since \(W R=O(b^7\sqrt l)=o(1)\). For the term \(A_v\) outside the exponential it suffices to subtract \(w_0 A_3\) and use the first difference of the other factors. No uniform pointwise bound on \(e^{C R T}\) is assumed.

Take expectation under the normalized Gaussian on \(v\) with precision \(t Q_a\). For each fixed positive integer \(j\),
\[
 \mathbb E T^j\le C_j W^j,\qquad
 \mathbb E (V-q/2)^2=q/2,\qquad \mathbb E e^{4 C R T}\le C'.
\]
In eigen-coordinates \(T\) is a sum of squares of independent standard normals weighted by the eigenvalues of \(Q_a^{-1}\), and \(2V\) is the sum of their unweighted squares. Use the triangle inequality in \(L^j\) and (7). For the exponential moment, \(R\|Q_a^{-1}\|=o(1)\) and the log of the product of the one-dimensional moments is bounded by \(C R\operatorname{tr} Q_a^{-1}=o(1)\). Using \(\|v\|^2=T/t\), Hölder with exponents \(2,4,4\) on (9) gives
\[
    \frac{C}{t} W^3\big(1+\sqrt W+|tS_0-3|\big).
\]
The last factor involving \(S_0\) is absorbed in the constant integral using \((1+|tS_0-3|)e^{-tS_0}\le C e^{-tS_0/2}\).

We may extend the **comparison** Gaussian to the whole transverse space at \(S_0\le2s\). For the symmetric complement \(S_*>c_0s\), reserve half the exponent for \(e^{-c_0ts/2}\). A fixed fraction pays for the linear insertion, and integration costs at most \(C^W(1+W)\) times the Gaussian scale. By the determinant comparison and bounded angular domain this is negligible relative to the normalization of YM-R162 (14). On the extended Gaussian the average of \(X\) is exactly \(tS_0-3\). Only after this step do we replace \(J(a,0)/\sqrt{\det Q_a}\) as in section 4. Its relative error multiplies this centered mean, with no factor of order \(W\). Extend the resulting scalar integral to \(S_0>2s\) by the same exponential tail estimate. Positivity of a noncommuting Hessian outside \(S_0\le2s\) is never needed.

### 6. The error after restoring normalization

Keep the factor sixteen from the exact sign partition, the pinned determinant in (5), and the \(W^6\) from the scaled constant columns. The change \(y_i=W^{1/4}\operatorname{Im}\exp a_i\) gives \(S_0=2f(y)\) and the same scalar integrals as YM-R162 (13)–(14). With the constant metric densities restored, the common factor is
\[
       P_N=16 h_0^{3W+1}W^{3/2}(2\pi/t)^{q/2}D_N^{-3}.
\]
Under either angular exponent the unweighted compact integral is \(O(t^{-3}\log t)\) by YM-R162 section 6. The determinant and metric factors left in this integral are bounded by section 4 above and YM-R162 (7). Thus, up to the negligible tails, the errors in the two lines of YM-R162 (14), after division by \(P_N\), are at most
\[
            C t^{-3}\log t\left(\frac{b^{14}}{t}
                                      + b^6\sqrt l\right).           \tag{10}
\]
Here \(W^{7/2}/t\) came from (9). The remaining angular argument is unchanged, including its \(O(t^{-1/4})\) relative-to-\(t^{-3}\) error. The normalization with \(j(t)^{3W}\) still costs \(O((W/t)\log t)\) in the bracket.

For an explicit check, put \(H=\log t\). The following bounds permit the additional \(H\) in the maximum side in (1).

| Quantity | Upper order |
|---|---|
| \(b^2 E\) in coverage and \(W R\) in the exponential | \(t^{-1/30} H^{15/2}\) |
| \(b^2\) times the reference commuting displacement | \(t^{-1/12}H^{11/4}\) |
| \(b^3 l^{1/4}\) in the pinned inverse | \(t^{-1/20}H^{13/4}\) |
| \(b^{7/2}R\) in injectivity | \(t^{-1/15}H^7\) |
| \(H b^{14}/t\) in the centered fluctuation | \(t^{-1/15}H^{15}\) |
| \(H b^6\sqrt l\) in the constant comparison | \(t^{-1/10}H^{15/2}\) |

The last two errors are \(O(t^{-1/128})\). This proves the asserted paper extension of both lines, including the inserted mean and hence the signed cost slope via the exact derivative of the finite integrals.

### 7. What reaches physical tuning

Using YM-R162 (2) in the extended window gives \(K_m(t)\le C\log t\) at \(m=\lfloor t^{1/15}\log t\rfloor\). Hence YM-R165 (1) at the **same** \(t\) gives (2) here, since \(m^3\asymp t^{1/5}(\log t)^3\). For the positive normalized transfer levels on the \(2n\) spatial torus write \(d_i=-\log r_i\) and \(p_i=r_i^n/\sum_j r_j^n\). The log count in YM-R165 section 4 needs \(n\ge m\). The Euclidean entropy there needs \(n\ge2m\). With the respective restrictions,
\[
 \frac{\log\#\{i:d_i\le E_0/M\}}{(2n)^3}
   \le\frac{m E_0}{M(2n)^3}+\frac{K(m;n,t)}{(2n)^3},\qquad
 \frac{H(p)}{(2n)^3}\le\frac{K(m;n,t)}{(2n)^3}.
\]
For \(t\sim a\log M\) and \(n=LM\) the common bound is of order
\(1/((\log M)^{1/5}(\log\log M)^2)\). Here \(a,L,E_0\) are fixed positive numbers and the sides are integers. The count includes the top level. It is its **logarithm per spatial site** that the argument bounds.

## Not done / not checked

GAP: the smaller box is still in the regime of small **total** action. The comparison loses a cubic factor on increasing the transverse lengths, as permitted by the abstract moment bound. Neither (2) nor the spectral count implies a small cost, bounded multiplicity at physical energy, nontriviality, uniqueness or a physical mass gap. The power-15 variant of the control in YM-R166 is designed to test this exact distinction.

## Resume here

Test the coverage at wrapping links, the mean-zero inverse blocks, the masked sign integral, and the second derivative of the noncommuting determinant. A physical advance would need control of the absolute number or weight of near-top states, beyond a density bound.
