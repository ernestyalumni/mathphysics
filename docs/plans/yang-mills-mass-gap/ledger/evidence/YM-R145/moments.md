# YM-R145 | Recovering more than the top overlap with cut-torus moments

This appendix proves (8) of `notes/YM-R145-layer-angle.md`. It applies when \(a,b\) are even. Use the identical pair of gaps to compute \(F\) in the main note and \(C\) below. Integer flanking lengths \(a/2,b/2\) are needed for this physical cut-slice construction. Their period \(2(a/2)+2(b/2)+2\) is even. The operator formula with half-integer powers alone does not supply a physical cut law. It includes \(m=2\) by \(a=b=0\).

## 1. Which observables and which laws?

Start at a spatial slice \(x\), traverse \(a/2\) ordinary steps, the layer of strength \(s\), then \(b/2\) ordinary steps to slice \(y\). The other arc traverses \(b/2\) ordinary steps, the layer of strength \(t\), then \(a/2\) ordinary steps back to \(x\). Throughout this appendix a step of strength \(s\) means that the electric coupling equals \(s\beta\), with both magnetic half weights unchanged. Thus the integrated weight on \(x,y\) is exactly
\[
             X_s(x,y)X_t(x,y)\,d\nu(x)d\nu(y).
\]
Self-adjointness of each step reverses the second arc. There is no open-boundary normalization to be supplied separately.

Write \(n_0(x,y)=u(x)v(y)\) with \(u,v\) positive and normalized in \(L^2(\nu)\). These are the normalized versions of \(T^{a/2}w\) and \(T^{b/2}w\). In the law with both couplings removed, the two cut slices are independent with laws
\[
                  d\mu_x=u^2d\nu,\qquad d\mu_y=v^2d\nu .
\]
The two spatial actions at \(m=2\) occur once each, even when the two time layers have zero strength. Unused time links integrate to one.

Choose finite real families \((f_i)\), \((g_j)\) orthonormal with respect to \(\mu_x,\mu_y\), respectively, including the constant \(1\) first in each. These are the marginals at \((0,0)\) even though the moment matrix is evaluated at \((0,1)\). The families may be obtained by orthonormalizing bounded trial observables under these same laws, removing exact linear dependencies. Define the rectangular moment matrix
\[
                         C_{ij}=\mathbb E_{0,1} f_i(x)g_j(y).
 \tag{M1}
\]
Here **only one** coupling is removed, on the arc from \(x\) to \(y\) above. These moments require no normalization by a ratio of different partition integrals. They of course require genuine normalized expectations, including those used for orthonormalization.

## 2. Proof of the bound

Let \(r=\langle n_0,n_1\rangle_2\). The density of \(x,y\) under the law of (M1) against \(\nu\otimes\nu\) is \(u(x)v(y)n_1(x,y)/r\). Hence the matrix entries of the compression of \(n_1\) to the orthonormal families \(u f_i\) and \(v g_j\) in \(L^2(\nu)\) are \(rC_{ij}\).

If \(P,Q\) are the two orthogonal projections, each singular value of \(P n_1 Q\) is at most the corresponding singular value of \(n_1\). Indeed compress a best rank-\((k-1)\) operator-norm approximation from the singular expansion. The rank cannot increase, and the operator-norm error cannot increase. For the lower bound on any such approximation error, restrict to the span of the first \(k\) right singular vectors, where an operator of rank less than \(k\) has a nontrivial kernel. Summing fourth powers therefore gives
\[
        e^{-K_m}=\operatorname{Tr}((n_1 n_1^*)^2)
          \ \ge\ r^4\operatorname{Tr}((CC^\top)^2).
 \tag{M2}
\]
This proves (8) using \(r=e^{-F/2}\). One can also replace \(r\) in the lower bound by \(\cos\ell\) when \(\ell\le\pi/2\). The first constant entry \(C_{11}=1\) gives \(\operatorname{Tr}((CC^\top)^2)\ge1\). More generally
\[
 \operatorname{Tr}((CC^\top)^2)
    =\sum_{i,i'}\left(\sum_j C_{ij}C_{i'j}\right)^2
    \ge\sum_{ij} C_{ij}^4 .
\]
In particular two centered, unit-variance trial functions, one on each side, with correlation moment \(c=\mathbb E_{0,1} f(x)g(y)\) give at least the multiplier \(1+c^4\), even if their means change under \(\mathbb E_{0,1}\).

Increasing nested trial families can only improve the multiplier by the singular-value comparison. Complete families recover the exact purity in the limit. For positive \(u,v\), multiplication by them identifies the two weighted \(L^2\) spaces unitarily with \(L^2(\nu)\). Hence the matrix truncations of \(n_1\) for complete families converge in Hilbert–Schmidt norm by Parseval. This also gives convergence of the sum of fourth powers, since the fourth-power norm is at most the Hilbert–Schmidt norm. Completeness can be restricted to the gauge-invariant subspaces here, because each integrated layer kernel is invariant under separate gauges at its two ends. For the full-space statement one may take the usual compact matrix group, with separable \(L^2(\nu)\).

## 3. Sharpness and limitations

If \(u,v\) align with the first left and right singular vectors of \(n_1\), a second aligned pair gives \(c=\sqrt{p_2/p_1}\) up to sign. Then \(r^4(1+c^4)=p_1^2+p_2^2\), exact for rank two. In the two-state example of §5 of the main note the constant and alternating functions give these pairs. For a general Wilson field, rank two and alignment are both unproved. Neither is required to use (M2).

This test can only improve an available overlap estimate through information actually captured by the chosen finite families. A trial family with trivial nonconstant moments gives no extra contribution. A failed lower test does not imply the full purity is small.
