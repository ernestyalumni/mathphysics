# YM-R334 | An area bound for the squared chord of a Wilson rectangle

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson law at coupling \(t>0\) with link probability Haar and each elementary price \(p_F=1-{\rm Re}\,U_F\) counted once. Periods are integers at least three. Let \(1\le a\le n_i,\ 1\le b\le n_j\) for distinct directions \(i,j\). Use a straight \(a\)-by-\(b\) rectangle on the periodic lift, including the case that one or both runs close around the torus. Let
\[
          W(a,b)=\mathbb E_t {\rm Re}\,U_{\partial(a,b)},
           \qquad d(a,b)=|1-U_{\partial(a,b)}|
\]
with real part the normalized fundamental trace and absolute value the quaternion chord. Then
\[
 \boxed{\qquad 1\ge W(a,b)\ge W(1,1)^{ab}\ge0,\qquad
    \mathbb E_t d(a,b)^2\le ab\,\mathbb E_t d(1,1)^2 .\qquad}        \tag{1}
\]
The expectation \(W(1,1)\) is taken with **the same two axes, torus and coupling**. If \(n_*=\min n_i\), for \(t\ge2\) this gives
\[
          \mathbb E_t d(a,b)^2\le
                     C\frac{ab}{t}\left(1+\frac{\log t}{n_*}\right).
                                                                         \tag{2}
\]
The argument is the usual reflection-positivity convexity of rectangular loop expectations, stated here with a periodic endpoint check and an explicit use at growing sizes. We give the direct transfer calculation. The result is about the second moment only.

Here is one conditional use for dyadic gauges. Take sides between \(l\) and \(2l\), \(l=\lfloor t^\alpha\rfloor\) at any fixed \(0<\alpha<5/14\), and fix \(p\ge0\) and \(\varepsilon>0\). At every dyadic \(r=2^j\) from 1 through \(2l\) take any deterministic list of at most \(C_0(l/r)^4\) rectangles, each side at most \(C_0r\) and at most its corresponding period. Under (3) of YM-R330, with probability tending to one,
\[
                  d(a,b)\le\frac{\varepsilon r}{l(\log t)^p}
             \quad\text{on the entire list at every scale.}         \tag{3}
\]
The placements and sizes can vary with \(t\). No independence among these loops is used. We give a failure bound in Section 3. No construction of a periodic gauge is implicit in this statement.

## Labels

**conjectured**. Paper argument using a positive transfer, moment convexity, a one-cell price bound and, for (3), the straight-strip estimate of YM-R330. No numerical experiment, formal check or physical mass-gap claim.

## Evidence

### 1. Convexity up to a full winding

Use direction \(i\) as time of period \(n=n_i\). With \(X\) the transverse link list and \(M(X)\) its magnetic action, the unprojected kernel is
\[
      K(X,Y)=
       \exp[-t(M(X)+M(Y))/2-t\|X-Y\|^2/2]
\]
in the ambient real quaternion coordinates against transverse Haar. It is positive semidefinite by the Gaussian characteristic function and trace class since this representation factors it through a Hilbert–Schmidt map with kernel \(e^{{\rm i}\omega\cdot X}e^{-tM(X)/2}\) and frequency probability of covariance \(tI\). It commutes with the site average projection \(P\) by simultaneous orthogonal invariance. Let \(F(X)\) be the product along the prescribed \(b\)-link straight run in the transverse slice. Use its four real components as multiplication operators \(B_\nu\), so \(\sum_\nu B_\nu^2=I\).

Trivialize the \(n-1\) first time crossings by successive products of the time links. The remaining crossing is a site rotation \(G\) integrated against probability Haar. As in YM-R330 Section 1, in these frames the Wilson ring integral is \(Z={\rm Tr}(K^n P)\). The rectangular real part is the Euclidean inner product of \(F\) at the two endpoint frames, with the last field \(X_n=G\cdot X_0\) when \(a=n\). Thus with \(W(0,b)=1\)
\[
      Z W(a,b)=\sum_{\nu=1}^4
             {\rm Tr}\!\left(B_\nu K^a B_\nu K^{n-a}P\right)
                              \qquad (0\le a\le n).                 \tag{4}
\]
For \(0<a<n\) this follows from kernel composition. At \(a=n\), expand the final \(B_\nu P\) on a test function. The factor \(B_\nu\) is evaluated at the argument **before** averaging that function over its orbit. Equivalently, in the trace of \(B_\nu K^n B_\nu P\) the two \(B_\nu\)'s are evaluated at \(X_0\) and \(G\cdot X_0\). To justify this trace use the two Hilbert–Schmidt factors \(B_\nu K\) and \(K^{n-1}B_\nu P\) and change the last Haar variable by the rotation. There is no commutation of \(B_\nu\) with \(P\). At zero the sum of squares gives the identity.

Choose a common orthonormal basis for \(K\) and \(P\) with eigenvalues \(s_l\ge0\), \(e_l\in\{0,1\}\), including null spaces. Equation (4) becomes
\[
     Z W(a,b)=\sum_{\nu,l,h} e_l\, s_l^{n-a}s_h^a
                                    |\langle l,B_\nu h\rangle|^2 .
\]
Use \(s^0=1\) even at zero. The trace expansions have nonnegative terms and finite sums by (4) and trace class, using absolute summability of the diagonal of each trace-class product. The geometric sequences here are log convex also when \(s_l\) or \(s_h\) vanishes. Cauchy–Schwarz therefore gives
\[
             0\le W(a,b),\qquad
             W(a,b)^2\le W(a-1,b)W(a+1,b)
                                     \quad(1\le a<n).
\]
This yields \(W(a,b)\ge W(1,b)^a\) by consecutive ratios if \(W(1,b)>0\). For zero the bound follows by nonnegativity. Repeating with the axes interchanged gives (1), since \(1-u^k\le k(1-u)\) on \(0\le u\le1\) and \(d^2=2(1-{\rm Re}\,U)\). Reversal of the orientation does not change the real part.

### 2. The elementary price

Take the shortest direction as time and write \(W_4\) for the site count. Temporal gauge leaves \((3n_*+1)W_4/n_*\) links. Restrict them to distance \(t^{-1/2}\) of identity for the lower bound on \(Z(t)\). For \(Z(t/2)\) retain only electric faces on the open crossings. Each open link chain contributes \(j(t/2)^{n_*-1}\) with \(j(t/2)\le Ct^{-3/2}\) by the three-dimensional Haar ball volume. Exactly as in YM-R320 (5) this gives
\[
   (t/2)\,\mathbb E_t\sum_F p_F
             \le\log (Z(t/2)/Z(t))\le C W_4+6W_4(\log t)/n_* .
\]
The first inequality is Jensen. Every orientation has \(W_4\) translates with equal mean. Nonnegativity gives (2), without comparing different orientations by a permutation of unequal periods.

### 3. Joining a strip tail to the second moment

Put \(L=\log t\). By YM-R330 (3), except on an event of probability \(O_D(t^{-D})\) for any fixed \(D>0\), the list of width-one strips formed by splitting the rectangles of each scale has
\[
                        d(1,b)\le C_D\sqrt{rL/t}
\]
simultaneously. Its total size is polynomial in \(t\) since the count at each scale is at most \(C(l/r)^4 r\). Concatenation of the strips is a product of transports of the strip boundaries, with cancellation of the shared runs, including along a full period on the lift. Bi-invariance gives \(d(a,b)\le C_D' r^{3/2}\sqrt{L/t}\). This proves (3) at all \(r\le r_0=c_{\varepsilon,D}t/(l^2 L^{2p+1})\) for a sufficiently small positive constant.

At larger scales Markov and (2) give failure probability for each individual rectangle at most \(C_\varepsilon l^2 L^{2p}/t\) for large \(t\), because \(L/l\to0\). The counts over dyadic \(r>r_0\) sum to at most \(C(l/r_0)^4\). Thus the probability of any failure is at most
\[
            O_D(t^{-D})+C_{\varepsilon,D}
                   \frac{l^{14} L^{10p+4}}{t^5},
\]
which tends to zero in the stated range. Constants may also depend on \(C_0,p,\alpha\). The estimate gives no simultaneous control on a list of all translations at every scale without charging for that larger list.

## Not done / not checked

GAP: No uniform higher-moment inequality with the area in place of the strip length is established. The dyadic list has to be realized by a separate deterministic gauge construction before it can be used to increase the periodic chart width. The absolute trace cost, continuum construction and physical mass gap remain open.

## Resume here

Check the factor order at the last temporal crossing and the power \(14\) in (3). For a stronger moment bound a product of conditional forward increments cannot be treated as a free Markov sample on the periodic field.
