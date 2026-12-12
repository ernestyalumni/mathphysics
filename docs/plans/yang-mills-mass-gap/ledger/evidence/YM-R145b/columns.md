# YM-R145b | A two-state family where removing rotations changes the result

This analytic control shows that the observable in `notes/YM-R145b-cut-rotations.md` can succeed when the original angle and exact rank-one overlap tests both fail. It is a product of one-dimensional spin chains. It has no spatial Wilson interaction.

## 1. Positive electric interaction and a site field

Take \(m=4k+2\) with \(k\to\infty\), \(M=(2m)^3\) independent spatial columns, and \(a=b=2k\). On one column fix \(p\in(1/2,1)\), \(q=1-p\), \(\phi=(\sqrt p,\sqrt q)^\top\), \(\psi=(-\sqrt q,\sqrt p)^\top\). Use counting measure. Put
\[
   r=M^{-1/(3k)}\in(0,1),\qquad
   T=\phi\phi^\top+r\psi\psi^\top
    =\begin{pmatrix}p+rq&(1-r)\sqrt{pq}\\(1-r)\sqrt{pq}&q+rp\end{pmatrix}.
\]
Thus \(r\to1,\ r^{2k}=M^{-2/3}\). This sequence is chosen for a separation of scales. Both periods use exactly the same matrix at each \(k\).

Let \(w_i=\sqrt{T_{ii}}\) and \(z=T_{01}/(w_0w_1)\in(0,1)\), the last inequality following from \(\det T=r>0\). At a marked step set
\[
                  (T_s)_{ij}=w_i w_j z^{s\mathbf1_{i\ne j}},
                       \qquad 0\le s\le1 .
\]
This is a ferromagnetic electric cost with zero diagonal and a fixed site field split into two half weights, with \(T_0=ww^\top,\ T_1=T\). For the single column put \(X_s=T^k T_s T^k\) and \(n_s=X_s/\|X_s\|_2\). The full normalized operator path is \(n_s^{\otimes M}\).

## 2. The raw overlap fails while the cost goes to zero

Define \(\tau=r^{2k+1}=r^{m/2}\). At \(s=1\) the two singular values are \(1/\sqrt{1+\tau^2}\) and \(\tau/\sqrt{1+\tau^2}\), so the full cost is exactly
\[
     K_m=M\big(2\log(1+\tau^2)-\log(1+\tau^4)\big)
                     \sim2M\tau^2\longrightarrow0.                 \tag{C1}
\]
In particular \(M\tau^2=r^2 M^{-1/3}\). At \(s=0\) the leading vector is in the direction \(\phi+\rho\psi\) with
\[
            \rho=r^k\frac{\psi^\top w}{\phi^\top w}.
\]
Since \(w\to(1,1)^\top\) and \(p\ne q\), the ratio after \(r^k\) tends to a nonzero constant. The single-column inner product is
\[
      R=\langle n_0,n_1\rangle_2
            =\frac{1+\tau\rho^2}{(1+\rho^2)\sqrt{1+\tau^2}} .
\]
Thus \(1-R\ge(1-\tau)\rho^2/(1+\rho^2)\), so \(M(1-R)\to\infty\) since \(M r^{2k}=M^{1/3}\). The full overlap \(R^M\le e^{-M(1-R)}\to0\). Its angle approaches \(\pi/2\), and the raw length is at least that angle. Both uncorrected rank-one tests in YM-R145 fail eventually for every fixed finite cost target. This observation does not address the separate moment tests.

## 3. One common rotation coefficient gives an asymptotically sharp bound

The positive \(2\)-by-\(2\) matrix \(X_s\) is symmetric, with strictly positive off-diagonal entry and distinct eigenvalues \(\mu_+(s)>\mu_-(s)\ge0\). Its leading unit eigenvector can be chosen positive and smooth, for instance by normalizing \((X_{01},\mu_+-X_{00})\). Choosing its oriented perpendicular as second vector gives a smooth orthogonal change of basis \(U_s\) with determinant one and \(U_s X_s U_s^\top\) diagonal. A fixed initial rotation can be removed by left multiplication by \(U_0^\top\), which leaves all speeds unchanged.

The determinant \(r^{2k}w_0^2w_1^2(1-z^{2s})\) is increasing. All entries of \(X_s\) are nonincreasing since those of \(T_s\) are, and \(T^k\) has nonnegative entries. Its largest eigenvalue is nonincreasing by evaluating Rayleigh quotients on positive unit vectors. Thus \(\mu_-/\mu_+=\det X_s/\mu_+^2\) increases from zero to \(\tau\). On normalizing the diagonal matrix, the resulting unit vector traverses precisely the angle \(\arctan\tau\) in the plane of diagonal entries. The rotation generator \(U_s^\top U_s'\) is a scalar multiple of the fixed skew matrix
\[
                       J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
It acts on both cuts with the same coefficient, as in (1). The signs are opposite on the two sides of the matrix product because the right action is by the adjoint. This choice removes the tangent from the rotation of the basis and leaves just the diagonal angular speed.

For the full system use the same generator on every spatial column, with one shared coefficient. The tensor-product derivative of a unit vector path has squared norm \(M\) times the one-column squared speed. Terms differentiating distinct factors are orthogonal since the single-factor tangent is orthogonal to its vector. Thus the rotated length is
\[
              \ell_*=\sqrt{M}\arctan\tau\longrightarrow0 .
\]
This rotation belongs to the one-dimensional trial list with generator the sum of the \(J\)'s on both cuts. The pointwise minimum in (6) of the main note is therefore at most this squared speed. Since \(\arctan\tau\sim\tau\) and \(-\log\cos t\sim t^2/2\) at zero, (C1) gives
\[
                       \frac{-4\log\cos\ell_*}{K_m}\to1 .
\]
The pointwise minimum integrated as in (6) yields the same asymptotic ratio by squeezing between the actual cost and this upper bound. No transfer ratio was supplied as an extra hypothesis. The gain comes entirely from rotating the endpoint basis. This example makes no prediction that the Wilson residual will be small.
