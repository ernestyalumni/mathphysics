### (a) Field strengths

With \(F=dA+A\wedge A\),
\[
F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu+[A_\mu,A_\nu].
\]
Since \(A_1=0\) and \(A_\mu=sA_{0\mu}\),
\[
F_{1\mu}=s'A_{0\mu}.
\]
Also, \(F[A_0]=0\) gives
\[
\partial_\mu A_{0\nu}-\partial_\nu A_{0\mu}
=-[A_{0\mu},A_{0\nu}].
\]
Consequently, for \(\mu,\nu\in\{2,3,4\}\),
\[
F_{\mu\nu}
=-s[A_{0\mu},A_{0\nu}]+s^2[A_{0\mu},A_{0\nu}]
=(s^2-s)[A_{0\mu},A_{0\nu}].
\]
Thus \(F_{\mu\nu}=-s(1-s)[A_{0\mu},A_{0\nu}]\), confirming the sign.

### (b) Pointwise norms

Write \(n_j=\partial_jn\). Differentiating
\(\Omega=\cos\theta+i\sin\theta\,n\cdot\sigma\) gives
\[
A_{02}=i\theta'\,n\cdot\sigma,\qquad
A_{0j}=i\bigl(\sin\theta\cos\theta\,n_j
+\sin^2\theta\,n\times n_j\bigr)\cdot\sigma .
\]
The vectors \(n,n_j,n\times n_j\) are orthogonal, and
\(|n\times n_j|=|n_j|\). Hence
\[
|A_{02}|^2=\theta'^2,\qquad
|A_{0j}|^2=\sin^2\theta\,|n_j|^2,
\]
so
\[
|A_{03}|^2+|A_{04}|^2=\sin^2\theta\,|\nabla n|^2.
\]
Using
\[
[i a\cdot\sigma,i b\cdot\sigma]=-2i(a\times b)\cdot\sigma,
\qquad |i c\cdot\sigma|^2=|c|^2,
\]
one obtains
\[
|[A_{02},A_{0j}]|^2
=4\theta'^2\sin^2\theta\,|n_j|^2,
\]
and
\[
|[A_{03},A_{04}]|^2
=4\sin^4\theta\,|n_3\times n_4|^2.
\]

### (c) Integration

The required one-dimensional integrals are
\[
\int s'^2dx_1=\frac1v,\qquad
\int(s^2-s)^2dx_1=v\int_0^1s^2(1-s)^2ds=\frac v{30},
\]
\[
\int\theta'^2dx_2=\frac{\pi^2}{w},\qquad
\int\sin^2\theta\,dx_2=\frac w2,\qquad
\int\sin^4\theta\,dx_2=\frac{3w}{8},
\]
and \(\int\theta'^2\sin^2\theta\,dx_2=\pi^2/(2w)\).
Including the factor \(1/2\) in each plane therefore gives
\[
\boxed{
S(v,w)=\frac{\pi^2}{2vw}
+\frac{Dw}{4v}
+\frac{\pi^2D}{30}\frac vw
+\frac{Q}{40}vw .}
\]

### (d) Numerical minimization

For \(D=4\pi\), \(Q=51.25\),
\[
S=\frac{4.934802}{vw}+3.141593\frac wv
+4.134170\frac vw+1.28125\,vw .
\]
Put \(p=vw\), \(r=v/w\). The terms depending separately on \(p\) and \(r\) are minimized at
\[
p=\sqrt{\frac{\pi^2/2}{1.28125}}=1.962537,\qquad
r=\sqrt{\frac{3.141593}{4.134170}}=0.871728 .
\]
Thus
\[
(v,w)=(\sqrt{pr},\sqrt{p/r})\approx(1.307975,1.500440),
\]
and
\[
\boxed{S_{\min}
=\frac{\pi\sqrt{41}}4+2\pi^2\sqrt{\frac2{15}}
\approx12.236742.}
\]
At \(v=w=1.25\),
\[
S=3.158273+3.141593+4.134170+2.001953
=\boxed{12.435989}.
\]
Both exceed \(\pi^2=9.869604\), by \(2.367138\) and \(2.566385\), respectively.

### (e) 't Hooft twists

On closing the \((1,2)\)-directions, the pure-gauge transition involves \(\Omega\). Its values at the two \(x_2\)-boundaries are \(I\) and \(-I\). These project to the same element of \(SU(2)/\mathbb Z_2\), but the lifted cocycle around the boundary rectangle differs by \(-I\). Hence
\[
k_{12}=1\pmod 2.
\]
There is also a twist in the \((3,4)\)-plane. Lifts of the two orthogonal \(\pi\)-rotations can be chosen as \(g_1=i\sigma_1\), \(g_2=i\sigma_2\), and
\[
g_1g_2=-g_2g_1.
\]
Thus their \(SU(2)\) cocycle is again \(-I\), although \(R_1,R_2\) commute in \(SO(3)\). Therefore
\[
\boxed{k_{34}=1\pmod2}
\]
as well.
