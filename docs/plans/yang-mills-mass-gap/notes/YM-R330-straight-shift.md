# YM-R330 | A Gaussian shift bound for straight Wilson rectangles

## Result

Take the ordinary fundamental \(SU(2)\) Wilson probability on a periodic four-dimensional lattice of arbitrary positive integer periods. Use probability Haar on every positive link and price \(1-\operatorname{Re}U_p=|U_p-1|^2/2\) per plaquette, at coupling \(t>0\), with \(\operatorname{Re}\) the real quaternion part. In short periods keep the standard positively based cell list, one square per base site and pair of positive axes.

Choose distinct coordinate axes, a base site and a straight rectangle of width one and length \(1\le\ell\le n\), where \(n\) is the period along the long direction. Endpoints are deterministic. Write \(d_\ell=|U_{\partial\mathcal R}-1|\) for its boundary chord. For an absolute constant \(C\ge1\) the proposed bound is
\[
       \boxed{\displaystyle
          \Pr\{d_\ell>u\}\le C(1+t)^3
                         \exp\!\left(-\frac{t u^2}{8\ell}\right)
               \quad (u\ge0).}                                      \tag{1}
\]
It includes \(\ell=n\). In particular for \(q\ge1\),
\[
             \|\sqrt t\,d_\ell\|_{L^q}
                   \le C\sqrt{\ell\,(\log(2+t)+q)} .                \tag{2}
\]
For any fixed list of \(M\ge1\) such rectangles with arbitrary placements, lengths and axes on the same torus, with probability at least \(1-\delta\), \(0<\delta<1\), all satisfy
\[
               d_{\ell_i}\le
               \sqrt{\frac{8\ell_i}{t}\log\frac{CM(1+t)^3}{\delta}} .
                                                                         \tag{3}
\]
Thus a list of cardinality polynomial in \(t\) can be treated simultaneously with failure smaller than any prescribed inverse power by changing the constant in front of \(\sqrt{\ell_i\log(2+t)/t}\). The estimate is for the original periodic measure. There is no assumption on an exterior field, no restriction on the other periods, and no smallness requirement on \(\ell^3/t\).

## Labels

**conjectured**. Paper argument for independent review. It uses an ambient Gaussian Fourier representation of the Wilson kinetic kernel, a partially projected transfer and a one-site integration estimate. There is no use of a pressure or chart comparison, simulation, formal replay or mass-gap assertion.

## Evidence

### 1. Trivialize an open chain, retaining the entire closing transport

Call the long axis time. Use orientation and translation symmetry to start at time zero with a positive transverse edge \(e=(x,y)\), \(x,y\) sites of the transverse three-torus. Negative directions can also be handled by reversing the boundary product and shifting the base vertex, which preserve its chord. Let \(X_j\) list all transverse links at layer \(j\), \(G_j\) all forward time links on crossing \(j\) to \(j+1\), and \(X_n=X_0\). Write \(\mathcal X\) for the product of the transverse link groups, \(dX\) for its probability Haar and \(E\) for the number of positive transverse edges. A transverse site field \(g\) acts by
\[
                    (g\cdot X)_{uv}=g_u X_{uv}g_v^{-1}.
\]
In this notation the electric part of the Wilson action is
\[
                \tfrac12\sum_{j=0}^{n-1}
                     \|X_j-G_j\cdot X_{j+1}\|^2
\]
in the real ambient space \(\mathbb R^{4E}\). The coupling \(t\) multiplies both parts in the exponential. The magnetic part is \(\sum_j M(X_j)\), where \(M\) is the sum of transverse face prices, invariant under the transverse site action.

Define \(P_0=1,\ P_{j+1}=P_j G_j\) by pointwise group multiplication. For \(0\le j<n\) let \(Y_j=P_j\cdot X_j\), and set
\[
                Q=P_n,\qquad Y_n=Q\cdot Y_0 .
\]
The change from the \(G_j\)'s to \(P_1,\ldots,P_{n-1},Q\) preserves product Haar by triangular multiplication. At fixed time links the change from \(X_j\) to \(Y_j\), \(0\le j<n\), also preserves product Haar. The electric action is now \(\frac12\sum_j\|Y_j-Y_{j+1}\|^2\). All intermediate \(P_j\)'s have disappeared and integrate to one. The variable \(Q\) is integrated with reference probability Haar at the closing crossing. Its **posterior** need not be Haar.

The boundary loop consists of the starting transverse edge, the long path at \(y\), the reversed terminal edge and the reversed long path at \(x\). Thus
\[
         Z_\ell=Y_{0,e}-Y_{\ell,e}\in\mathbb R^4,\qquad
                             |Z_\ell|=d_\ell .                       \tag{4}
\]
In particular \(Z_n=Y_{0,e}-(Q\cdot Y_0)_e\), which generally is nonzero. In particular the based boundary is \(Y_{0,e} Q_y Y_{0,e}^{-1}Q_x^{-1}\) at full length. The vector in (4) transforms by the rotations at \(x,y\) of the time-zero frame. When \(x=y\) this is conjugation. Its length is invariant. The sum of the electric differences themselves telescopes through the closing edge with exactly the convention of (4). Both formulas remain true for a transverse edge beginning and ending at the same site.

### 2. The shifted kernels are contractions between two square roots

Work on the complex Hilbert space \(\mathscr H=L^2(\mathcal X,dX)\). For \(h\in\mathbb R^4\) write \(h_e\) for its extension by zero to the other edges. Define
\[
 K_h(X,Y)=\exp\!\left[-\tfrac t2(M(X)+M(Y))
                       -\tfrac t2\|X-Y-h_e\|^2\right],
                           \qquad K=K_0 .
\]
Let \(P\) denote the orthogonal projection by averaging the whole transverse site group. The symbols \(P_j\) in Section 1 are partial temporal products and have no role as operators. Put \(J=\{x,y\}\), a set of at most two sites. Let \(P_*\) average only those site rotations **outside** \(J\), taking identities at \(J\). These operations are orthogonal projections because the actions preserve Haar. They satisfy
\[
                P=P_*P=PP_*,\qquad [K,P]=0,\qquad [K_h,P_*]=0.
                                                                         \tag{5}
\]
Indeed simultaneous gauge rotations of the two fields are coordinatewise real orthogonal transformations. For the last commutation the chosen subgroup fixes \(h_e\). We do not require \(K_h\) to commute with \(P\) or to be positive semidefinite.

Let \(\gamma_t\) be the centered Gaussian on \(\mathbb R^{4E}\) of covariance \(t I\), and define
\[
   (F f)(p)=\int e^{\mathrm i p\cdot X}e^{-tM(X)/2} f(X)\,dX,\qquad
               (B_h\psi)(p)=e^{\mathrm i p\cdot h_e}\psi(p).
\]
Here \(F\) maps to \(L^2(\gamma_t)\) and is Hilbert–Schmidt since the kernel has modulus at most one. The operator \(B_h\) is unitary. The Gaussian characteristic function gives exactly
\[
                         K_h=F^*B_h F,\qquad K=F^* F.
\]
Thus all kernels are trace class, and \(K\) is positive semidefinite.

On \(\mathscr H_*=P_*\mathscr H\) denote the restrictions by bars. By (5), \(\overline K_h=F_*^*B_h F_*\) with \(F_*=F|_{\mathscr H_*}\) and \(\overline K=F_*^* F_*\). Polar decomposition of \(F_*\) gives
\[
          \overline K_h=\overline K^{1/2} C_h\overline K^{1/2},
                          \qquad\|C_h\|_{\rm op}\le1 .              \tag{6}
\]
Indeed for \(F_*=\mathcal U\overline K^{1/2}\) take \(C_h=\mathcal U^* B_h\mathcal U\). No inverse at zero spectral values is needed.

### 3. The trace bound and the cost of the two omitted rotations

Let \(Z\) be the partition function. Let \(Z(h)\) shift the chosen transverse edge by the same \(h\) in the electric difference on each of the first \(\ell\) crossings, using the \(Y\) coordinates of Section 1. Direct kernel composition gives
\[
 \begin{aligned}
          Z&={\rm Tr}(K^n P),\\
          Z(h)&={\rm Tr}(K_h^\ell K^{n-\ell} P)
               ={\rm Tr}_{\mathscr H_*}
                   (\overline K_h^\ell \overline K^{n-\ell}\overline P).
 \end{aligned}                                                       \tag{7}
\]
Indeed the kernel of \(K_hP\) at \(X,Y\) is \(\int K_h(X,g\cdot Y)\,dg\) by Haar invariance. This formula applies on the final crossing also when \(\ell=n\). For \(n\ge2\) the product trace is the cyclic kernel integral by the Hilbert–Schmidt product identity and bounded kernels. For \(n=1\) the identity follows directly from the Hilbert–Schmidt factors \(F^*B_h\) and \(F P\), integrating the two kernels against \(dX\,d\gamma_t\). The same argument works for \(P_*\). The reduction to \(\mathscr H_*\) in (7) uses that the other summand is annihilated by \(P\).

By (6) and Schatten Hölder, since there are \(2n\) copies of \(\overline K^{1/2}\) separated by operators of norm at most one,
\[
           0< Z(h)\le
           \|\overline K^{1/2}\|_{2n}^{\,2n}
                 ={\rm Tr}_{\mathscr H_*}\overline K^n
                 ={\rm Tr}(K^n P_*)=:Z_* .                         \tag{8}
\]
The subscript \(2n\) denotes the Schatten norm. Positivity on the left is the positivity of the scalar integrand. No commutation of any of the contractions in (6) with \(\overline K\) or \(\overline P\) is used.

To compare \(Z_*\) to \(Z\), return to the **unshifted** cyclic kernel integral. Only the final crossing changes. It keeps \(Q_z=1\) at \(z\in J\) instead of integrating them, and integrates the other rotations as before. For any \(z\in J\) with fixed fields and all other rotations fixed, the log of the integrand as a function of \(Q_z\) is a constant plus the relevant terms of
\[
                      t\sum_{(u,v)}
                  Y_{n-1,uv}\cdot(Q_u Y_{0,uv} Q_v^{-1}).           \tag{9}
\]
There is no dependence from \(M(Q\cdot Y_0)\) by gauge invariance. At most six transverse edge incidences involve \(z\), counting a loop twice. On any unit-speed great circle of \(Q_z\), the absolute second derivative of the log is at most \(24t\). Each unit quaternion factor and its inverse have norm one and first and second derivatives of norm one, and even a summand involving two such factors costs at most \(4t\) by the product rule.

At a maximum the first derivative vanishes, so the log drops by at most \(12t r^2\) on the geodesic ball of radius \(r=(1+12t)^{-1/2}\) there. This ball has probability Haar at least \(c r^3\) since the group is the unit three-sphere. Consequently each value of the integrand, including its value at identity, is at most \(C_1(1+t)^{3/2}\) times its one-rotation integral for an absolute \(C_1\ge1\). Apply this pointwise at each omitted site in turn, leaving every previously restored variable integrated. It follows that
\[
                      Z_*\le C_1^{|J|}(1+t)^{3|J|/2} Z.             \tag{10}
\]
This argument permits interaction between the two omitted rotations. Their number is independent of the number of shifted crossings. If \(x=y\), only one is omitted. Formula (9) allows the nonlinear conjugation in that case and also allows \(Y_{n-1}=Y_0\) for \(n=1\).

### 4. The tail and deterministic families

Expanding the shifted squares from Section 3 and using (4) gives
\[
      \frac{Z(h)}{Z}=\mathbb E_\mu
          \exp\!\left(t h\cdot Z_\ell-\frac{t\ell}2|h|^2\right).
\]
For any deterministic \(s\in\mathbb R^4\), set \(h=s/t\) and use (8)–(10). Then
\[
       \mathbb E_\mu e^{s\cdot Z_\ell}
              \le C_1^2(1+t)^3
                              \exp\!\left(\frac{\ell|s|^2}{2t}\right). \tag{11}
\]
For any unit coordinate vector or its negative, Chernoff with multiplier \(t u/(2\ell)\) gives an upper tail at \(u/2\) bounded by \(C_1^2(1+t)^3 e^{-tu^2/(8\ell)}\). A vector of length greater than \(u\) has some coordinate of absolute value greater than \(u/2\). Sum over eight signs and coordinates to get (1).

In particular the positive part of \(t d_\ell^2/(8\ell)-\log(C(1+t)^3)\) has upper tail at \(s\ge0\) bounded by \(e^{-s}\). Taking its square root and integrating the tail gives \(L^q\) norm at most \(C'\sqrt q\), proving (2). Equation (3) follows by summing (1) over the specified list. If this includes all translates the count \(M\) includes those locations. No volume-free maximum bound is asserted. The tail in (1) only needs to be informative for \(u<2\), which requires \(\ell\log(2+t)\lesssim t\) for large \(t\). Random selection within a deterministic list is covered on that joint event, at the cost for the full list.

For example on a patch of a fixed number of dimensions with ordered paths from its lower corner, append one neighboring link and sort it into its own coordinate run. Passing through each later run costs the chord of a straight rectangle of width one, by cancellation and bi-invariance. Suppose each run length is at most \(B\), no longer than its respective period, and all candidate paths and incidences together use at most a fixed polynomial in \(t\) such rectangles. Applying (3) gives simultaneously
\[
                   |T_v U_{v,i}T_{v+i}^{-1}-1|
                            \le C_D \sqrt{B\log(2+t)/t}
\]
with probability at least \(1-(2+t)^{-D}\), for every fixed \(D>0\), where \(T_v\) denotes the ordered transport. Here the sorted path after appending the edge must equal the chosen path to \(v+i\), for example within a box of consistent lifts. Each comparison uses at most three rectangles in four dimensions. Longer runs bounded by a fixed multiple of a period can be split into a bounded number of such rectangles. A path that differs from its intended endpoint path by a winding requires its corresponding handle to be retained.

### 5. A simultaneous source form

The same proof gives a possibly useful generalization. Choose a deterministic list of real ambient sources \(s_j\in\mathbb R^{4E}\) on the crossings \(0\le j<n\). Let \(J\) be the union of endpoints of all transverse edges on which any \(s_j\) is nonzero. The sources are deterministic in the time-zero temporal coordinates of Section 1. The restoration price below grows exponentially with \(|J|\). In these coordinates,
\[
 \mathbb E_\mu\exp\!\left(\sum_j s_j\cdot(Y_j-Y_{j+1})\right)
    \le [C_1(1+t)^{3/2}]^{|J|}
                         \exp\!\left(\frac1{2t}\sum_j\|s_j\|^2\right).
                                                                         \tag{12}
\]
Use the multiplier \(\exp(\mathrm i p\cdot s_j/t)\) in the corresponding factor of (6). All shifts are fixed by the subgroup outside \(J\), there is just one closing projection, and (10) charges each omitted rotation once. This controls specified linear combinations of parallel-transported differences. It does not justify replacing the sources by functions of the observed field inside the exponential.

## Not done / not checked

GAP: The contour chosen here is a straight rectangle of width one for the ordinary periodic Wilson law. The estimate does not directly apply to the modified joins or open arms of YM-R312. A probability condition on fine exterior data could alter the transfer, and a simultaneous assertion for exponentially many locations would incur the logarithm of that count in (3). No chart coverage, physical continuum construction or mass gap is proved.

## Resume here

Check the residual transport in (4), the order of the last projection in (7), and the one-site comparison (10), including coincident endpoints. The estimate suggests the chart scale \(B^3\log t\lesssim t\) when the target is link errors of order \(1/B\). Deriving a coercive conditional entropy inequality on that scale or controlling the resulting partition integrals requires additional work.
