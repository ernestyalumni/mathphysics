# YM-SEED71o. Gaussian low frequencies with an actual neighboring-plane mean

## Result

In a translation-invariant calibration of the partially observed top plane of SEED71n, the centered bottom curl has normalized spectral mass \(O_H(u^{5/2})\) below squared frequency u. With the pins drawn from the ordinary four-dimensional free Maxwell field, the mean contribution is of order \(u^2\) instead. Both statements are uniform over all positive walk truncations. The weighted integral charging the remaining square-root multiplier has expectation \(O_H((R+1)^{-3/2})\) per site, with a variance estimate below.

This calculation uses one free tangential direction, two pinned directions and the measured outward detour. It is a planar Gaussian benchmark. It does not replace the open bottom cube, its Dirichlet operator, or the actual Wilson posterior by a translation-invariant law.

## Labels

**Conjectured** pending independent review. **Source-claims** for the collar and multiplier definitions. The PI independently pointed out the \(u^2\) mean term for a fully pinned plane and suggested concentrating the integrated price. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71m-collar SEED71n-compensation SEED71nb-fixed-orders
do
    git show 3b87b6f72:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Law and partial pins

Use one real color with unit Gaussian precision scale, so the linear curl models \(\sqrt\beta\,\operatorname{Im}U_f\) in that color. Take the periodic spatial grid of side s and infinite normal direction. Use unitary Fourier normalization and real fields with conjugate modes. For each nonzero spatial frequency k put
\[
 q_i=e^{ik_i}-1,\quad \lambda=|q|^2,\quad
 P=I-qq^*/\lambda,\quad 2\cosh\theta=2+\lambda,\quad
 \alpha=e^{-\theta}.
\]
The zero mode carries no curl and is omitted. In normal axial gauge the transverse potential \(p_l\) has precision given by the sum of squared normal differences plus \(\lambda\sum |p_l|^2\). The longitudinal differences are independent standard Gaussian in the parallel direction, independent of the transverse field. Fix the longitudinal value at the top plane zero by the residual gauge. In these formulas index 1 means the outer neighbor of the top, and the inward depth will be denoted by h. The ordinary stationary transverse covariance is
\[
 E p_l p_m^*=\alpha^{|l-m|}P/\sqrt{\lambda(\lambda+4)} .
\]
The second difference equation off the diagonal and the unit jump on it verify this directly.

Let \(A_0,A_1\) be the full top and outer potentials. With j the longitudinal shell direction in the top plane, take as observed data the other two components of \(A_0\) and the detour component \(A_{1,j}\). Here shell direction j is a spatial axis, distinct from the Fourier parallel direction q. Write
\[
 B=A_0+e_j(A_{1,j}-A_{0,j}),\qquad
 Z=PB=p_0+P e_j(A_{1,j}-A_{0,j}).
\]
Only B is needed as data. Additional common spatial gradient shifts cancel from Z. The increment has second moment bounded uniformly in k since \(2(1-\alpha)/\sqrt{\lambda(\lambda+4)}\le 1\) on each transverse direction, and the parallel increment has variance one. Consequently
\[
 E|Z|^2=\frac{2}{\sqrt{\lambda(\lambda+4)}}+O(1+\lambda^{-1/4}).     \tag{1}
\]
The correlation between the increment and \(p_0\) is allowed here. In particular, resampling the free j component does not erase the soft transverse mean.

### 2. Conditional propagation

In the trial use the inward stack of depth \(H\ge1\), top spatial curl and outward tether on the free component, and the bottom quadratic coefficient \(g=f_R\) from SEED71n (4), allowing also \(g=f\). At each frequency the minimizing transverse profile with prescribed transverse top value v has bottom value \(b v\), with \(\alpha^H\le b\le1\). Indeed increasing the last onsite price from zero to \(\lambda f=1-\alpha\) decreases the positive scalar profile, by the difference equation with unit initial value and the discrete minimum principle. At the upper price it is exactly \(\alpha^h\). The minimized inward and top tangential squared energy has coefficient \(c\in[\lambda,\lambda+1-\alpha]\) on \(|v|^2\). Gaussian integration gives this same coefficient since the Hessian of the eliminated stack is independent of the top value.

Write the top potential as \(B+z e_j\). Its variable squared energy is
\[
          |z|^2+c|Z+P e_j z|^2 .
\]
Thus the bottom transverse mean equals
\[
          b\left(I-\frac{c(P e_j)(P e_j)^*}{1+c|P e_j|^2}\right)Z. \tag{2}
\]
The conditional variance of z is at most one. The centered inward field with top prescribed has covariance norm bounded by \(C_H\) by the column telescope in SEED71m. Adding back the variance propagated from z preserves this bound.

Let \(m_k\) be the conditional expected squared norm of the bottom spatial curl at frequency k, and write \(m_k=v_k+Y_k\) for the centered variance and the squared curl of (2), respectively. Then
\[
    0\le v_k\le C_H\lambda,\qquad
    E Y_k=\sqrt\lambda+O_H(\lambda^{3/4})\quad(\lambda\downarrow0),
           \qquad E Y_k^2\le C_H\lambda.                          \tag{3}
\]
Indeed curl squared on transverse vectors multiplies by \(\lambda\), and (2) differs from Z by a map of norm \(O_H(\sqrt\lambda)\) applied to Z. Use (1) and Gaussian fourth moments. The different frequency pairs \(\{k,-k\}\) are independent, including the separate real self-conjugate modes. A finite number of colors changes constants only.

### 3. Which bounds concentrate

For \(0<u\le1\) the number of nonzero grid modes with \(\lambda\le u\) is at most \(C s^3 u^{3/2}\) by \(\lambda\asymp |k|^2\) on the principal cube and the grid spacing. From (3),
\[
 \begin{split}
  s^{-3}\sum_{\lambda\le u}v_k &\le C_H u^{5/2},\\
  s^{-3}\sum_{\lambda\le u}E Y_k &\le C_H u^2,\qquad
  \operatorname{Var}\left(s^{-3}\sum_{\lambda\le u}Y_k\right)
                                \le C_H s^{-3}u^{5/2}.
 \end{split}                                                       \tag{4}
\]
The mean sum has a matching lower bound for small u with \(s\sqrt u\) sufficiently large, by counting grid points on a fixed fractional annulus. The normalized sum concentrates relative to \(u^2\) when \(s^3u^{3/2}\to\infty\). At the first nonzero band there are only finitely many modes and no fixed upper multiple of \(u^2\) has probability tending to one. In fact (2)–(3) after division by the natural scale leave a nondegenerate Gaussian square with unbounded support.

For the integrated omitted price define
\[
   L_R=s^{-3}\sum_{k\ne0}(f-f_R)(\lambda)\,m_k .
\]
A factor \(1/2\) converts squared energy to action. Equations (3) and SEED71n (5) imply
\[
            E L_R\le C_H (1+R)^{-3/2},\qquad
        \operatorname{Var} L_R\le C_H s^{-3}(1+R)^{-3/2}.           \tag{5}
\]
Indeed each weighted first and second moment is bounded by \(C_H e^{-c(1+R)\lambda}\). Sum the Gaussian envelope on the grid excluding zero. For \((1+R)\le s^2\) compare with a three-dimensional Gaussian integral. For larger R the first nonzero frequency gives an exponentially decreasing bound in \((1+R)/s^2\) for the unnormalized sum. In particular at fixed R this price concentrates even though the individual lowest-band coefficient need not.

## Not done / not checked

**GAP:** No nonlinear low-frequency bound at the random covariant projector follows from the fixed Fourier modes. Even in the calibration, a bound that charges only the centered field misses the leading term. Keep the cutoff first at the issued index and then the original outer returns in Wilson applications. There is no sign or gap inference.

## Resume here

Use the actual detour templates and the random bottom connection together. A projected vertical curl difference can be priced by the covariant gradient of a low-mode test. The template curvature itself still needs cancellation over many sites.
