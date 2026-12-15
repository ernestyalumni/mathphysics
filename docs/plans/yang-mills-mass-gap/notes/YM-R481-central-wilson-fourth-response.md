# YM-R481. Fourth variation of a gauge-invariant Wilson center source

Use the square circulation of the actual side-two Wilson block
in R479. Its four connectors are varied by angles
\(\theta\sigma\tau\) in one fixed unit imaginary direction
\(J\), through the indicated boundary links. Work with the
central action \(F=-\log Z\). The boundary-only curvature
cost for the specified first-edge insertion is added separately.

Put \(X=S_a\cdot S_b\) and \(Y=\langle D_aJ,D_b\rangle\).
At flat connectors, the trace formula for the four varied
edges gives exactly
\[
 \frac{Z(\theta)}{Z(0)}=
   \mathbb E_0\exp\{\beta[(\cos\theta-1)X+\sin\theta\,Y]\}.
                                                               \tag{1}
\]
Interchanging the spins in one of the axis pairs sends
\(Y\) to \(-Y\) and leaves \(X\) fixed. Thus
\[
 \begin{split}
 F''(0)&=\beta\mathbb E X-\beta^2\mathbb E Y^2,\\
 F^{(4)}(0)&=-\beta\mathbb E X+4\beta^2\mathbb E Y^2
      -3\beta^2\operatorname{Var}(X)
      +6\beta^3\operatorname{Cov}(X,Y^2)\\
 &\hspace{14mm}-\beta^4[\mathbb E Y^4-3(\mathbb E Y^2)^2].
 \end{split}                                                   \tag{2}
\]
This is a derivative of the exact gauge-invariant connector
integral. The central-star source does not require a linear
covariant coboundary or a Wilson link perturbation on the
entire torus.

## Wire interpretation

At identity, express each normalized loop trace in the
positive wire ensemble as a cosine. Attach independent
fair orientations to the loops. The ratio in (1) is the
characteristic function of
\(\sum_{\ell}\varepsilon_\ell\phi_\ell\), where
\(\phi_\ell\) is the oriented sum of the square source
along that loop. Therefore
\[
 F^{(4)}(0)=2\mathbb E\sum_\ell\phi_\ell^4
       -3\operatorname{Var}\left(\sum_\ell\phi_\ell^2\right).
                                                               \tag{3}
\]
The formula is the conditional fourth-cumulant identity for
independent signed loop contributions. There is no fixed
sign from positivity of the wire weights alone. For example
one deterministic loop with circulation \(1\) gives derivative
\(2\) for \(-\log\cos\theta\).

For this Wilson source, the leading nonzero simple-loop
terms give
\[
 F^{(4)}(0)=
 \begin{cases}
   -4\beta^4+O(\beta^5),&d=2,\\
   -(d-2)\beta^3/2+O_d(\beta^4),&d\ge3 .
 \end{cases}
\]
In \(d=2\) the sole square has circulation four. In
\(d\ge3\) there are \(8(d-2)\) triangles with a single
source edge, each with fourth circulation power one.

## Conditional angular moments

In the Gaussian pair reduction of R479, given \(S_a=rn\)
and \(S_b=r'm\), set \(d_a^2=4-r^2\) and \(d_b^2=4-r'^2\).
Use \(s=n^TJm\). Conditionally the fourth moment of a
uniform vector on a three-dimensional sphere is the usual
sum over three pairings with denominator \(3\cdot5\).
The squared singular values of \(P_n J P_m\) on the relevant
three-dimensional subspace are \(1,1,s^2\). Hence
\[
 \begin{split}
 \mathbb E[Y^2\mid S_a,S_b]&=\frac{d_a^2 d_b^2}{9}(2+s^2),\\
 \mathbb E[Y^4\mid S_a,S_b]&=\frac{d_a^4 d_b^4}{75}
                                             (8+4s^2+3s^4).
 \end{split}
\]
Write \(x=n\cdot v,\ y=m\cdot v,\ A=1-x^2,\ B=1-y^2\),
where \(v\) is the Gaussian direction, and let \(t=n\cdot m\).
The independent transverse angles are uniform on \(S^2\). They give
\[
 \begin{split}
 \mathbb E[t\mid x,y]&=xy,\qquad
 \mathbb E[t^2\mid x,y]=x^2y^2+AB/3,\\
 \mathbb E[s^2\mid x,y]&=(x^2B+y^2A)/3+2AB/9,\\
 \mathbb E[t s^2\mid x,y]&=xy(y^2A+x^2B)/3,\\
 \mathbb E[s^4\mid x,y]&=y^4A^2/5+
       2y^2 B A(x^2/3+2A/15)
       +B^2(x^4/5+4x^2A/15+8A^2/75).
 \end{split}                                                   \tag{4}
\]
For example condition on \(n\), write
\(s=y L+\sqrt B\,M\cdot\eta\), where
\(L=n^TJv\), \(|M|^2=1-L^2\), and
\(\mathbb E L^2=A/3,\ \mathbb E L^4=A^2/5\).
The transverse factor of \(t\) has inner product \(-xL\)
with \(M\), yielding the mixed moment in (4).
Together with \(X=rr't\), these formulas reduce
(2) to radial and polar one-pair moments.

## Large coupling

The constant spin remains a stationary point at each small
\(\theta\), since the positive and negative source angles
cancel at every affected node. In the anchored spin chart
this is the global minimum for small \(\theta\), by the
uniform argument of R479b. Its energy increment is
\(4(1-\cos\theta)\).
Put \(u=\cos\theta-1\), \(a=1/(d-1)\).
The determinant of the spin Hessian factors in the axis-even
and axis-odd coordinates of R479c. One even axis-difference
mode has shifted eigenvalue \(2d+4u\) in three colors.
The two affected axis-odd modes have common diagonal
\(2(d-1)+2u\). The direction parallel to \(J\) is uncoupled.
The two perpendicular colors couple by the skew source
of magnitude \(2\sin\theta\). Thus the nonconstant
half-log determinant is
\[
  \frac32\log[1+(2/d)u]
     +\log(1+a u)
     +\log[(1+a u)^2-a^2\sin^2\theta].
\]
The same centered Laplace expansion used in R479c holds
with four source derivatives, since the centered energy
and its source derivatives vanish to second order in
spin displacements. The resulting asymptotic is
\[
 F^{(4)}(0)=-4\beta+3/d-18/d^2+
             3a-a^2-24a^3-12a^4+O_d(\beta^{-1}).
\]
The constants are \(-37\) at \(d=2\) and \(-113/216\)
at \(d=4\). The deterministic boundary-only contribution
for the specified realization is \(-8(d-2)\beta\).
Neither term includes an exterior torus action.

**Status.** Author derivation on one fixed block. The
intermediate-coupling sign is an open numerical and
analytic test. There is no cutoff-uniform estimate here.

## Registered comparison

R481a certifies a negative response at all 16 prescribed
dimension/coupling pairs. The exact-width intervals and
the paired RTX/independent ARM checks are recorded in
`../ledger/evidence/YM-R481a/result.md`. The four-dimensional
value at beta 1 is approximately -4.06302616130. The
full fourth variation needs the signed covariance and
cumulant terms in (2).
