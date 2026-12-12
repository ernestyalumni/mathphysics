# YM-R374 | A local moment comparison on the stationary Wilson torus

## Result

Use the ordinary four-dimensional periodic fundamental \(SU(2)\) Wilson law \(\mu_N\) at one common coupling \(t\), product probability Haar, elementary price \(1-\operatorname{Re}U_p\) and unit quaternions. Take \(L=\log t\), a fixed \(A>0\) and
\[
                  \sqrt L\le b\le c_A\sqrt t,\qquad N_i\ge4b        \tag{1}
\]
for integers \(b,N_i\), \(t\) sufficiently large and \(c_A>0\) sufficiently small. No parity or divisibility is imposed on \(N_i\). Let \(f\) be a nonnegative measurable function of the links in the closed lifted cube of edge length \(b\), invariant under site gauges on that cube, with \(f\le t^A\). Allow dependence on \(t,b\). Include all internal links, also the tangential links on its faces.

The small box for the weighted comparison is \(D=(2b,2b,2b,2b)\). In its ordinary fifth-norm chart of YM-R351 set \(z=tS_a(0)\) and let \(\mathbb E_a\) refer to the transverse probability at fixed \(a\), without a handle cutoff. For each placement \(f'\) by translation and coordinate reflections on \(D\), suppose
\[
              \left(\mathbb E_a[(f')^{32}]\right)^{1/32}
                         \le C_1 e^{z/128}\quad(a\in\mathcal A),     \tag{2}
\]
with \(C_1\) fixed. The value at a chart field is computed from \(e^{v_{x,i}}e^{a_i}\), by gauge invariance. Under the pressure and chart inputs below, we propose
\[
                     \boxed{\displaystyle \mathbb E_{\mu_N}f
                                                   \le C_{A,C_1}.}  \tag{3}
\]
The bound is independent of all the large periods. It compares an actual moment on the stationary torus with conditional moments on a single small torus.

For instance take a straight coordinate rectangle of integer sides \(p,q\ge1\), \(s=\max(p,q)\le b\), and chord \(d=|U_{\partial\mathcal R}-1|\). There is a fixed \(c>0\) such that for any fixed \(M>0\), under (1) with \(c_A\) sufficiently small depending on \(M\),
\[
 \boxed{\displaystyle
         \mathbb E_{\mu_N}\exp\!\left(c\min\{t d^2/s,M\log t\}\right)
                                             \ \le\ C_M .}          \tag{4}
\]
In particular, for any fixed \(j\ge1\), at sufficiently small fixed width constant depending on \(j\),
\[
            \|d\|_{L^j(\mu_N)}\le C_j\sqrt{s/t}.                    \tag{5}
\]
The tail in (4) is cut off at the stated multiple of \(\log t\). No untruncated exponential moment is claimed. By using a sufficiently large fixed \(M\), (4) also allows a polynomial list of these rectangles with a simultaneous loss \(C\sqrt{\log t}\) on their respective moment scales.

## Labels

**conjectured**. Paper argument for independent review. It uses the following inputs, all on the same coupling.

* For the **ordinary unweighted** integrals \(I_N\), put \(g(N)=\log I_N\), \(T_0=\tfrac32 L+\log L\). Assume the consequence of YM-R370 (3), (11)
\[
              \big|g(N)-p_\infty(t)|N|-T_0\big|\le C |N|/b^4
                         \qquad(N_i\ge b),                          \tag{6}
\]
where \(|N|=\prod_i N_i\) and \(p_\infty\) is the limit of \(g(N)/|N|\). The term subtracted from the log integral is \(p_\infty(t)\prod_i N_i+T_0\).
* On \(D\) use the injective chart of YM-R351, its Hessian bounds and the angular determinant comparison of YM-R326. Assume the bounded oscillation \(\Delta_D=\mathop{\rm osc}_{a\in\mathcal A}\log(Y_D(a)/G_D(a))\le C\) in the notation of YM-R365. Use the uniform weighted angular estimates (14) justified below and the fixed-\(a\) estimates of YM-R365 Sections 2–6 (failure \(O(t^{-32})\) and tag tail at order 256), applicable to these spatial periods by YM-R370 Section 4.1. By YM-R355 take coverage by the sixteen translates on \(D\) with failure probability at most \(t^{-16A-40}\), decreasing \(c_A\) if necessary. Sufficient short-box transverse estimates for both pressure inputs are specified in YM-R370 (12) with YM-R360.

No comparison of partition functions at different couplings is made. These inputs and the new argument require independent review. No numerical work or formal replay.

## Evidence

### 1. A weighted slab and adjacent reflection on a ring of any length

An oriented reflection of links in a coordinate reverses the order of layers in that direction. Links in that direction are reversed and inverted. The other links are relocated with orientation retained. This preserves Haar factors and every face price, since face products change at most by conjugation or reversal after relocation.

Fix any of the four axes and all its transverse periods. On a closed slab of length \(l\ge1\) along this axis, integrate the Wilson weights with full crossing prices and with half the tangential magnetic price on each of its two end layers. The interior magnetic prices are full. Insert any bounded nonnegative weight \(w\) supported on this closed slab. Holding the spatial fields on its two ends fixed gives an integral kernel \(B\) on the transverse fields relative to product probability Haar. With no insertion this is \(T^l\) for the positive symmetric transfer \(T\). With the insertion it is bounded pointwise by \(\|w\|_\infty T^l\) and hence Hilbert–Schmidt. Reflection of the whole weighted slab gives the real adjoint \(B^*\). There is no assumption that \(B\) is self-adjoint or positive in operator order.

Composition at a shared layer integrates its tangential links once, with the two magnetic halves giving its full contribution. Every plaquette using this axis crosses exactly one unit interval, so it belongs to one of the two slabs. If neighboring weights both depend on links in their common end layer, both factors use the very same entries. There is no extra integration or division of a weight. These rules also hold for the first and last layers of a cyclic product. They justify all kernel formulas below including weights on the physical interfaces.

Take \(T^0=I\) throughout, with no extra layer when the gap is zero. Suppose \(2l\le n\), where \(n\) is the actual length of this axis. Then
\[
     \big({\rm Tr}(B T^{n-l})\big)^2
                 \le {\rm Tr}(T^n)\,{\rm Tr}(B B^* T^{n-2l}).       \tag{7}
\]
Apply Hilbert–Schmidt Cauchy to \(T^{(n-2l)/2} B\) and \(T^{n/2}\), using the identity for exponent zero. The operators have real kernels or preserve real functions, and \({\rm Tr}(B^*T^{n-l})={\rm Tr}(BT^{n-l})\). The fractional powers are used solely in the inequality, via the spectral theorem. For odd \(n\) the right side retains an ordinary integral number of crossings in the unweighted gap, including the possible single remaining crossing. All three traces in (7) thus have the stated physical kernel interpretation without a fractional-layer model. Dividing by \(({\rm Tr}\,T^n)^2\) bounds the square of the mean by the mean with an adjacent reflected copy of the entire occupied slab.

For each axis \(i\) put
\[
        n_i=2^{\lfloor\log_2(N_i/(2b))\rfloor},\qquad
         N_i/(4b)< n_i\le N_i/(2b),\qquad n_i\ge2 .
\]
Apply (7) successively doubling the occupied interval of length \(b\) up to \(n_i b\) in that axis, then proceed to the next axis. The product of the earlier weights is still supported in a closed interval of length \(b\) in every unused direction. We obtain
\[
              (\mathbb E_{\mu_N} f)^{n_*}
                         \le \frac{I_N[w]}{I_N},\qquad
                    n_*=\prod_i n_i ,                              \tag{8}
\]
where \(w\) is the product on the occupied rectangular array of \(n_*\) cubes, each carrying a translated or reflected copy of \(f\). Here \(I_N[w]\) includes all original prices with the indicated weight. The remaining arcs have no insertions, even when their lengths are odd.

### 2. A reduction to repeated reflections of just one tile

Partition each remaining arc, of integer length \(R_i=N_i-n_i b\ge2b\), into an even number of intervals of lengths in \([b,2b]\). Indeed with \(k_i=\lfloor R_i/(2b)\rfloor\ge1\), one has \(2k_i b\le R_i\le4k_i b\). Use \(2k_i\) intervals and distribute the remainder. Let \(m_i=n_i+2k_i\) be the number of intervals on that axis, \(m_*=\prod_i m_i\), and \(h_{i,j}\) their lengths. Each \(m_i\) is even and \(n_i\le m_i\le N_i/b<4n_i\). Hence \(m_*\le4^4 n_*\). The full product consists of tiles \(J=(j_1,j_2,j_3,j_4)\). An occupied tile has all lengths \(b\). Every other tile carries weight one. Membership refers to the intervals, and a weight may still depend on the closed tile's boundary.

In one direction with \(m_i\) intervals, call the weighted slab kernels \(B_j\), with all other periods unchanged. Schatten Hölder gives
\[
       {\rm Tr}\left(\prod_{j=1}^{m_i}B_j\right)
             \le \prod_{j=1}^{m_i}
                   \big({\rm Tr}[(B_j B_j^*)^{m_i/2}]\big)^{1/m_i}.  \tag{9}
\]
The traces inside parentheses mean the trace of the indicated operator power. They are cyclic integrals formed by repeating the selected slab with alternating reflections, on length \(m_i h_{i,j}\). This uses the integer \(m_i/2\). Each factor in (9) contains all weights of that slab repeated in this one direction. The old lengths and support intervals in any direction still to be treated remain unchanged. Apply (9) in the other three directions, one at a time. Coordinate reflections commute, including the inversions of oriented links. After all four steps
\[
                 I_N[w]\le \prod_{J}
                         I_{N(J)}[w_J^{\rm rep}]^{1/m_*},\qquad
                   N(J)_i=m_i h_{i,j_i}.                            \tag{10}
\]
Here \(w_J^{\rm rep}\) is the periodic pattern obtained by reflecting the weight of tile \(J\) alternately in each direction. It is identically one if \(J\) was unoccupied. Thus an interface assignment in an earlier use of (9) is preserved at subsequent reflections. The selected tori have possibly different volumes. Their exact arithmetic mean satisfies
\[
                 m_*^{-1}\sum_J |N(J)|
                       =\prod_i\left(\sum_{j=1}^{m_i}h_{i,j}\right)=|N|.
                                                                         \tag{11}
\]

### 3. The short weighted transfer bound

It suffices to take \(f\ge1\) by replacing it by \(1+f\) in the argument, changing the constants in (2) and using the bound \(2t^A\) on the supremum. This avoids zero partition functions. On the small torus \(D\) form the product \(w_*\) of sixteen reflected copies of a single oriented cube weight, two intervals in each direction. Write \(Z=I_D\). Fix any axis as time. The first slab of length \(b\) has a kernel \(B\) with its eight weights, and the other slab gives \(B^*\). We claim
\[
            {\rm Tr}(B B^*)=I_D[w_*]\le C Z,\qquad
                            \|B\|^2\le C Z e^{-T_0}.              \tag{12}
\]
The constants are uniform over the initial orientation. The second inequality is the source of the saving in the extension to large tori.

On \(D\) the actual opposite-pair subintegral with weight \(w_*\), divided by \(Z\), has density
\[
                             p_w(X,Y)= B(X,Y)^2/Z
\]
relative to product spatial Haar. This is the integral with the weight before renormalizing it. In particular \(\int p_w={\rm Tr}(B B^*)/Z\) and the squared operator norm of its pointwise square root is \(\|B\|^2/Z\), even if \(B\) is nonsymmetric. Positivity of the scalar kernel is essential in this identification.

A wrapping sign multiplies a seam of links by \(-1\). The restriction of each such sign field to each individual lifted cube is a site change by central signs. Indeed the cube has edge length \(b<2b\) in every axis and every sign plaquette is one. Transport from a fixed corner defines site signs consistently, or one may take the product of the one-dimensional cumulative signs over the four coordinates. This is true also for a cube touching the seam, after choosing its lift. Thus \(w_*\) is unchanged by every wrapping sign. An arbitrary prescribed change of site frame on the cube boundary also preserves such a weight, by choosing arbitrary site gauges at the interior sites. There is no assertion for a nontrivial twist of the action or a weight depending on a winding holonomy.

As in YM-R365 Section 1, the density is dominated by the sum on sixteen translates of the unweighted chart domain with the insertion retained, and an exceptional subdensity. The latter has mass at most \((2t^A)^{16}t^{-16A-40}\le C t^{-40}\). For the others use the normalized probability on the unweighted chart, since its original mass is at most one. A sign translate acts by fixed bijections on both endpoints or leaves them unchanged. The pointwise square roots are bounded in operator norm by summing the separate bounds, using positivity and subadditivity. Thus it suffices to work on this one chart. Given \(a\), Hölder gives
\[
                  \left(\mathbb E_a w_*^2\right)^{1/2}
                               \le C e^{z/8}.                      \tag{13}
\]
There are sixteen factors at exponent 32 before taking the square root, each costing at most \(C e^{z/128}\) in that norm. Gauge variables can be removed since each weight is gauge invariant. No independence is used.

We detail the angular integration and tag comparison of YM-R365 with (13). Write \(\mathfrak a\) for the angular probability of this normalized, unweighted chart. It has density proportional to \(e^{-z} L_a Y_D(a)/G_D(a)\) in the notation of that note. Let \(z_{\rm sp}\) be the triple of spatial entries of \(y_i=|D|^{1/4}\operatorname{Im} e^{a_i}\), considered modulo common rotations in \(SO(3)\), and put \(r=t^{-1/2}\). Then
\[
      \int e^{z/8}d\mathfrak a\le C,\qquad
      \sup_{z_*}\int_{{\rm dist}(z_{\rm sp},z_*)\le r}
                        e^{z/8}d\mathfrak a
                                 \le C t^{-3/2}/L .                \tag{14}
\]
In this distance one minimizes Euclidean distance over common rotations on the triple. To verify the change of angular weight, the original angular denominator for \(e^{-z}L_a\,da\) is at least \(c|D|^{-3}t^{-3}L\) by YM-R326 (10) and the bounded oscillation controls the ratio of the remaining factors. The determinant error retains \(e^{-7z/8} L_a\le C e^{-z/2}\) since \(\log^2(2b)/t\) is bounded. Also \(|D|^3 da\le C\,dy\), with \(z=2t\sum_{i<j}|y_i\times y_j|^2\). The first bound now follows from the same radial integral as YM-R360 Section 6. For the second, integration of the time vector costs at most \(C\prod_j(1+\sigma_j/r)^{-1}\), where \(\sigma_j\) are the singular values of \(u\mapsto(u\times y_i)_{i\ {\rm spatial}}\). The orbit tube of radius \(r\) has volume at most \(C r^9\prod_j(1+\sigma_j/r)\), with the singular values comparable in this expression throughout the tube, by the rotation cover in YM-R365 (6). This proves (14) including singular orbits. From (13) and (14) the first inequality in (12) follows.

For the second, take the tags in YM-R365 Section 6 on each of the opposite spatial layers. They refer only to the spatial field of that layer. Use the first index within \(r\) of the orbit of a scaled mean imaginary field after absolute spatial Coulomb minimization, allowing any minimizer. The reference orbits \(z_i\) are \(r\)-separated and form an \(r\)-net on the required bounded set. The number at distance at most \(Rr\) from any one point is at most \(C(1+R)^9\). At fixed \(a\), the conditional probability of a failure on either slice is at most \(C t^{-32}\) by YM-R365 (17). By (13) the inserted failure mass, averaged using (14), is at most \(C t^{-16}\). Its square-root kernel costs at most \(C t^{-8}\) by Hilbert–Schmidt.

Let \(d_i={\rm dist}(z_i,z_{\rm sp})/r\), \(D_{ij}={\rm dist}(z_i,z_j)/r\). On success at the specified layer the unweighted conditional probability of tag \(i\) is at most \(C(1+d_i)^{-256}\), by YM-R365 (22) at order 256. Use Cauchy first between the two endpoint events and then with (13). The resulting weighted pair mass with both successes at fixed \(a\) is at most
\[
   C e^{z/8}(1+d_i)^{-64}(1+d_j)^{-64}
       \le C e^{z/8}(1+D_{ij})^{-32}(1+d_i)^{-32}.
\]
Since a quotient ball of radius \(Rr\) can be covered by \(C(1+R)^9\) balls of radius \(r\), (14) gives an integrated upper bound \(C(t^{-3/2}/L)(1+D_{ij})^{-32}\) by summing distance shells around \(z_i\). For the matrix of positive square roots the row and column sums are now bounded by \(C t^{-3/4} L^{-1/2}\) by the same packing estimate. The block Hilbert–Schmidt estimate YM-R365 (4) and the Schur bound give this operator norm bound, including the smaller exceptional parts and all sixteen signs after adjusting the constant. Squaring proves (12), since \(t^{-3/2}/L=e^{-T_0}\).

### 4. Extend the weighted pressure and finish the comparison

For an occupied tile in (10), write \(u_i=m_i/2\). Consider more generally the integral \(e^{G(u)}\) of the alternating reflected pattern with lengths \(2b u_i\) for arbitrary integers \(u_i\ge1\) in each coordinate. The weights use the same relative orientation on the first tile, then alternate in every axis. For fixed other repetition counts and every axis \(i\) the integral is
\[
                  e^{G(u)}={\rm Tr}\big[(B_i B_i^*)^{u_i}\big].
\]
The first slab of length \(b\) integrates its complete set of weights over the other coordinates at their current periods, and successive slabs alternate with its adjoint. Thus the operator \(B_i B_i^*\) is positive trace class, nonzero since \(f\ge1\). The log divided by \(u_i\) is nonincreasing down to repetition count one, with limit \(p_i(u_{-i})=\log\|B_i\|^2\). Each increment in that direction is at most this limiting slope, by \({\rm Tr}\,Q^{j+1}\le\|Q\|\,{\rm Tr}\,Q^j\) for \(Q=B_iB_i^*\). By taking the limit after the ratio bound in each other direction, exactly as in YM-R370 (6),
\[
                      p_i(u_{-i})\le
                         \left(\prod_{j\ne i}u_j\right)p_i({\bf1}).
\]
The base slopes from (12), in all four directions, satisfy
\[
             p_i({\bf1})\le g(D)-T_0+C\le p_\infty(t)|D|+C'
\]
by (6). Also \(G({\bf1})\le g(D)+C\le p_\infty(t)|D|+T_0+C'\). Therefore \(G(u)-(p_\infty(t)|D|+C')\prod_i u_i\) is nonincreasing in each coordinate with a sufficiently large common \(C'\). We conclude
\[
             G(u)\le p_\infty(t)|D|\prod_i u_i
                                      + T_0 + C'\prod_i u_i .       \tag{15}
\]
This uses the small weighted bound only at repetition counts all one. The single \(T_0\) remains even when the number of periods is large.

At \(u_i=m_i/2\), (15) bounds \(\log I_{N(J)}[w_J^{\rm rep}]\) by \(p_\infty(t)|N(J)|+T_0+C m_*\) on an occupied tile. For an unoccupied tile the same bound follows directly from (6) since \(h_{i,j_i}\le2b\). Insert these bounds in (10) and use (11), then subtract the lower bound of (6) for the original unweighted torus. By (8),
\[
          n_* \log\mathbb E_{\mu_N} f
               \le C(m_*+|N|/b^4)\le C' n_* .
\]
This proves (3), undoing the possible enlargement of \(f\) by one. All tiling arguments used the ordinary stationary probability before inserting a weight. They supply no bound conditional on an exterior, a prescribed field on an interface or a twist of the transfer.

### 5. A perimeter estimate on a local Wilson rectangle

We verify (2) for the score in (4). It suffices to consider one placement in \(D\), in any orientation, since the estimates below are uniform in the placement. At fixed \(a\) and on the actual normalized fifth-norm slice of YM-R351, the negative log transverse density has Hessian at least \(c_2 t D_{\rm lat}\), where \(D_{\rm lat}\) is the ordinary positive lattice Laplacian on the transverse slice. This is the variance hypothesis of YM-R365 Section 4, using \(t/b^2\) large. The mean of \(v\) is zero entrywise by translation invariance and removal of constants. With the linear metric change by \(D_{\rm lat}^{1/2}\), the convex-domain log-Sobolev estimate of YM-R318 (20) gives, for a scalar observable \(F\) with
\(\sup\|D_{\rm lat}^{-1/2}\nabla F\|^2\le R\),
\[
          \log\mathbb E_a e^{\lambda(F-\mathbb E_a F)}
                                   \le C\lambda^2 R/t .             \tag{16}
\]
Indeed the normalized tilt by \(e^{\lambda F}\) has relative Fisher information at most \(\lambda^2 R\) in that metric. With \(\psi(\lambda)=\log\mathbb E_a e^{\lambda F}\), the entropy bound is \(\lambda\psi'(\lambda)-\psi(\lambda)\le C\lambda^2 R/t\). Integrate the derivative of \(\psi(\lambda)/\lambda\) and use both signs. For the smooth-domain approximation in the convex inequality one can take the sublevels of \(\sum_e (|v_e|^2+\delta^2)^{5/2}\) at the original unnormalized fifth-power threshold and let \(\delta\downarrow0\). They are bounded convex domains with regular boundary on the linear slice, since the minimum is strictly smaller. The metric change is fixed and invertible on this slice.

For the links of a **single straight line** in one coordinate direction the restriction of the scalar inverse Laplacian with the full constant omitted has uniformly bounded second-norm operator bound. Indeed, write \(\rho_k^2=4\sum_j\sin^2(k_j/2)\) for the indicated dimensions. In the longitudinal Fourier variable \(k\) on the line the restricted inverse has multiplier
\[
                 (2b)^{-3}\sum_{\substack{p\ {\rm transverse}\\
                                         (k,p)\ne(0,0)}}
                         \frac1{\rho_k^2+\rho_p^2}\le C .
\]
For \(p\ne0\) use the inverse-square sum in the three transverse dimensions. The \(p=0,\ k\ne0\) term is \(O(1/b)\). The slice projection commutes with the scalar inverse and only decreases the quadratic form. Thus for a function of such a line it suffices to bound by \(C\) times its squared Euclidean derivative norm on the ambient line entries in (16).

Let \(H_l\) be the ordered product of a positive straight run of length \(l\le b\) along direction \(i\), in the field \(e^v A\), \(A_i=e^{a_i}\). All its links are distinct. Each real component has squared derivative at most \(C l\), since the exponential differential on imaginary quaternions is bounded and all other factors act isometrically. Therefore
\[
      \Pr_a\{|H_l-\mathbb E_a H_l|>u\sqrt{l/t}\}
                                                 \le C e^{-c_3 u^2}
\]
by (16) and the four components. In particular each prefix has total variance at most \(C l/t\), and one entry of \(v\) has second moment \(O(1/t)\).

There is also a uniform bound on the bias from the constant path. With \(v_j\) the link variable at step \(j\) on this run and \(H_0=1\), telescope
\[
                 \mathbb E_a H_l-A_i^l
                 =\sum_{j=1}^l
                   \mathbb E_a[H_{j-1}(e^{v_j}-1)]\, A_i^{l-j+1}.
\]
Replacing \(e^{v_j}-1\) by \(v_j\) costs \(C/t\) per step by the Taylor bound on the chart. Since \(v_j\) has zero mean, the remaining expectation equals \(\mathbb E_a[(H_{j-1}-\mathbb E_a H_{j-1})v_j]\) and has norm at most \(C\sqrt{j-1}/t\) by Cauchy. Thus the bias is \(O(l^{3/2}/t)=O(\sqrt{l/t})\) by \(l\le b\le\sqrt t\). For a reversed run take the inverse of its positive counterpart, preserving the chord difference. These estimates do not use independence along the run.

For the four sides of the rectangle, telescope the unit products to compare with the constant field. At that field the chord \(d_0\) satisfies
\[
     d_0=2|\operatorname{Im} A_i^p\times\operatorname{Im} A_j^q|
          \le2p q\,|\operatorname{Im} A_i\times\operatorname{Im} A_j|
          \le C(p q/b^2)\sqrt{S_a(0)} .
\]
Use the sine multiple bound and \(S_a(0)=2|D|\sum_{i<j}|\operatorname{Im}A_i\times\operatorname{Im}A_j|^2\). Reversal and moving the base preserve the chord. In particular \(p q/(b^2\sqrt s)\le s^{3/2}/b^2\le b^{-1/2}\), whence \(\sqrt{t/s}\,d_0\le C b^{-1/2}\sqrt z\) uniformly in shape. Thus at fixed \(a\)
\[
            \sqrt{t/s}\,d\le C(1+\sqrt z)+R_0,\qquad
                      \Pr_a\{R_0>u\}\le C e^{-c_4 u^2}             \tag{17}
\]
for a nonnegative random error, by a union over four runs. The observable is gauge invariant, so it is evaluated in this chart representative without any choice of the ambient gauge.

Take \(f=\exp(c\min\{t d^2/s,M\log t\})\). By (17) and integration of the tail, for fixed sufficiently small \(c>0\) independent of \(M\) one has \((\mathbb E_a f^{32})^{1/32}\le C e^{z/128}\). Also \(f\le t^{c M}\). This verifies (2) and proves (4) by (3) with \(A\ge cM\). For (5) put \(U=\sqrt{t/s}\,d\). Below \(U=\sqrt{M\log t}\) use the exponential bound for the truncated variable. Above it the probability is at most \(C_M t^{-cM}\) while \(U\le2\sqrt t\). Taking \(cM>j/2\) bounds \(\mathbb E_{\mu_N} U^j\) uniformly. The list assertion follows in the same way from the tail bound at the cutoff and a union bound.

## Not done / not checked

GAP: The reflection, repeated transfer and angular steps need independent review, as do the pressure and chart hypotheses in (6) and (12). The local statement concerns stationary expectations with the original positive periodic law. A prescribed exterior or a changed boundary action is not covered. Neither the perimeter upper estimate at these lengths nor the weight comparison gives a large-loop asymptotic, continuum construction or physical mass gap.

## Resume here

Check (7) for odd periods, the interface rule in (9)–(10) and the exact volume mean (11). In the weighted short box, check every factor of 16 in (13)–(14) and the use of the same unweighted conditioned law in the tail bounds for both tags. For applications to block observations the proposed score must be local and satisfy (2) before (3) can be used.
