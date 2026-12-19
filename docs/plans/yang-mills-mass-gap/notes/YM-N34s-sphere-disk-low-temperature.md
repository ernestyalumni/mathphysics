# YM-N34s. Low-temperature limit of the actual open-cube face-sum quotient

## Result and scope

For the exact SU(2) open 3D unit-cube disk formula of
N34b (8191897d2) and its audit N34r, the all-face
Rayleigh quotient of the outgoing-link vertex
generator has limit
\[
                 \lim_{\beta\to\infty}R(\beta)=11/5.            \tag{1}
\]
In the same Wilson convention as N34,
\[
 \beta^2\operatorname{Var}(F)\to15/2,\qquad
 \beta^2 D_2(\beta)\to3/2,\qquad
 \beta^2 D_3(\beta)\to3.                                      \tag{2}
\]
This is an all-positive-center **sphere** calculation
with the ordinary actual boundary distribution of the
conditional disks. The proof controls the conditional
variances uniformly on bounded rescaled boundaries and
their remaining tails under that distribution. It
does not replace the actual fixed-boundary denominator
with an unconditioned one. This finite scalar upper Ritz
bound concerns the auxiliary block generator, not its
full spectrum or a continuum mass gap. No numerical run.

## 1. Shifted convolution and a sphere probability law

For a unit quaternion define
\(h(g)=1-\frac12\Re\operatorname{Tr}g=1-\cos|\log g|\).
Let \(w_\beta^{\rm rel}(g)=e^{-\beta h(g)}\) and
\[
   B_m(\beta,U)=(w_\beta^{\rm rel})^{*m}(U)
                         =e^{-m\beta} A_m(\beta,U).
\]
The shift is a constant per plaquette and preserves
all original probabilities and variances. In
particular
\[
 B_m(\beta,U)=\int \prod_{i=1}^{m-1}
                  w_\beta^{\rm rel}(g_i)\,
       w_\beta^{\rm rel}((g_1\cdots g_{m-1})^{-1}U)
                     \prod_{i=1}^{m-1} dg_i                  \tag{3}
\]
with probability Haar. In this expression let
\(g_m=(g_1\cdots g_{m-1})^{-1}U\).

The exact shifted sphere partition is
\(Z_{\rm rel}(\beta)=B_6(\beta,1)\).
Represent its ordinary normalized law by five
independent Haar integration variables, with
\(g_6=(g_1\cdots g_5)^{-1}\), weighted by
\(e^{-\beta\sum_{i=1}^6 h(g_i)}\).
The total energy and each disk energy in this
representation have the same moments as the
original lattice observables. To justify this
without choosing an artificial configuration-wise
identification of plaquette matrices in the two
gauges, apply the exact disk convolution at
arbitrary common couplings separately on the two
disks. Differentiating their shifted partitions
at fixed boundary gives every relevant conditional
energy moment, just as in N34b. Their partition
normalization gives the joint energy law.
Equivalently conditional moment-generating
functions are shifted convolution ratios with
that same boundary. Thus the sphere representation
is an exact probability-integral representation
for the observables being used.

For an \(m\)-face disk, set \(U=g_1\cdots g_m\)
in this representation. Haar convolution gives
the **actual** boundary marginal
\[
       \pi_{\partial,m,\beta}(dU)
       =\frac{B_m(\beta,U)B_{6-m}(\beta,U^{-1})}
                          {B_6(\beta,1)}\,dU .                \tag{4}
\]
At each such fixed \(U\), the conditional law of
the disk energy has the representation (3)
normalized by \(B_m(\beta,U)\). The other disk
has no influence on that conditioned law.
This is the same statement obtained by performing
the internal Haar integrations of both actual
cube disks and then disintegrating their common
boundary holonomy.

Write
\[
 T_\beta=\beta\sum_{i=1}^6 h(g_i),\qquad
 T_{\beta,m}=\beta\sum_{i=1}^m h(g_i).
\]
Then exactly, under this sphere representation,
\[
 \beta^2\operatorname{Var}(F)=\operatorname{Var}(T_\beta),
 \qquad
 \beta^2D_m(\beta)=
    \mathbb E_{\pi_{\partial,m,\beta}}
                         \operatorname{Var}(T_{\beta,m}\mid U).
                                                               \tag{5}
\]
The minus sign and additive number of faces
between the trace sum and the energy cancel
in each variance.

## 2. Global Gaussian limit with energy bounds

Use the principal quaternion logarithm
\(|\log g|=\theta\in[0,\pi)\), which is defined
Haar almost everywhere. Its Haar density
relative to three-dimensional Lebesgue
measure on that ball is
\[
             J(X)=\frac1{2\pi^2}
                        \left(\frac{\sin|X|}{|X|}\right)^2 ,
\]
with \(J(0)=1/(2\pi^2)\) and \(J\le1/(2\pi^2)\).
For \(0\le\theta\le\pi\) we have the elementary
two-sided inequality
\[
            2\theta^2/\pi^2\le1-\cos\theta\le\theta^2/2,
                                                               \tag{6}
\]
by concavity of sine on \([0,\pi/2]\) and the
upper bound \(|\sin t|\le |t|\).

Put \(x_i=\sqrt\beta\log g_i\) for \(i=1,\ldots,5\).
For every fixed vector of these coordinates,
the product expansion near identity gives
\[
 \sqrt\beta\log g_6\longrightarrow
                                -\sum_{i=1}^5x_i=:\ x_6,
 \qquad
 T_\beta\longrightarrow \frac12\sum_{i=1}^6|x_i|^2=:T.
                                                               \tag{7}
\]
The convergence is uniform on compact \(x\)-sets:
first-order multiplication of exponentials is
addition in Lie algebra coordinates and the
principal log is smooth near identity.

For the global dominated convergence, extend
the joint integrand by zero outside the balls
\(|x_i|<\pi\sqrt\beta\). The first five
nonnegative energies in the exponent give
the integrable bound \(C e^{-c\sum_{i=1}^5|x_i|^2}\)
by (6), regardless of the last group product.
Moreover the geodesic angle norm on SU(2)
satisfies the triangle inequality under
multiplication, because it is the distance
to identity for the bi-invariant spherical
metric. Hence
\[
 \sqrt\beta|\log g_6|\le\sum_{i=1}^5|x_i|,
 \qquad
 T_\beta\le \tfrac12\sum_{i=1}^5|x_i|^2
                 +\tfrac12\left(\sum_{i=1}^5|x_i|\right)^2
            \le 3\sum_{i=1}^5|x_i|^2 .                         \tag{8}
\]
Thus the same Gaussian majorant times any
fixed polynomial controls all moments of
\(T_\beta\).

The five-coordinate scaled partition integral
converges to the positive finite constant
\[
 \begin{split}
  \beta^{15/2} Z_{\rm rel}(\beta)&\longrightarrow
    (2\pi^2)^{-5}
       \int_{\mathbb R^{15}}
          e^{-\frac12(\sum_{i=1}^5|x_i|^2+
                                     |\sum_{i=1}^5x_i|^2)}\,dx\\
     &=(2\pi^2)^{-5}(2\pi)^{15/2}6^{-3/2}
       =\frac{2}{3^{3/2}\pi^{5/2}}.                            \tag{9}
 \end{split}
\]
The quadratic coefficient in each color is
\(I_5+\mathbf1\mathbf1^T\), of determinant 6.
The transformed normalized density therefore
converges, including the energy moments
by (8), to the standard Gaussian in the
15-dimensional linear subspace of six
three-vectors whose sum is zero.
To see the normalization of this statement,
the linear parametrization by the first
five vectors has a fixed positive volume
Jacobian relative to Euclidean volume on
that subspace; it cancels in the probability
normalization. The exponent is exactly the
Euclidean squared norm divided by two.

It follows that \(T\) has the gamma law
with shape \(15/2\) and unit rate. By the
dominated moment convergence in (7)--(9),
\[
                    \operatorname{Var}(T_\beta)\longrightarrow15/2.
                                                               \tag{10}
\]
This calculation supplies the global
denominator variance without differentiation
of an uncontrolled asymptotic series.

## 3. The actual rescaled boundary law

For \(m=2,3\), let
\(Y_\beta=\sqrt\beta\log U\), with
\(U=g_1\cdots g_m\) as in (4).
In the global representation,
\(Y_\beta\to Y=\sum_{i=1}^m x_i\) on
every fixed scaled coordinate set.
The product angle bound also gives
\(|Y_\beta|\le\sum_{i=1}^m|x_i|\),
so its polynomial moments converge
by the same domination.
The covariance of one color of the
six-vector Gaussian in Section 2
is the orthogonal projector
\(I_6-\mathbf1\mathbf1^T/6\).
Consequently the limiting actual
boundary law is
\[
             Y\sim\mathcal N(0,\sigma_m^2 I_3),\qquad
                         \sigma_m^2=m(6-m)/6 .                \tag{11}
\]
In particular the actual boundary
holonomy concentrates at the identity
at scale \(\beta^{-1/2}\), with the
specific variance depending on both
disks. This is the marginal of the
sphere law, not the law of an isolated
unconditioned \(m\)-fold product.

A direct density confirmation follows
from the disk limit below:
\[
 \beta^{3(m-1)/2}B_m(\beta,\exp(y/\sqrt\beta))
       \longrightarrow
       \left(\sqrt{2/\pi}\right)^{m-1}
                 m^{-3/2} e^{-|y|^2/(2m)}                     \tag{12}
\]
locally uniformly in \(y\).
The analogous limit for the complement
and the scaled Haar factor, divided
by (9), give the same Gaussian in
(11).

## 4. Conditional disk variance, uniformly on bounded boundaries

Fix a radius \(R<\infty\) and write
\(U=\exp(y/\sqrt\beta)\) for \(|y|\le R\)
at sufficiently large \(\beta\).
In the conditional integration (3),
scale \(x_i=\sqrt\beta\log g_i\)
for \(i=1,\ldots,m-1\).
The last group element has scaled
logarithm tending to
\(y-\sum_{i=1}^{m-1}x_i=:x_m\),
uniformly for \(|y|\le R\) and \(x\)
in compact sets. The limiting exponent
is
\[
       \frac12\left(\sum_{i=1}^{m-1}|x_i|^2+
                                   |y-\sum_{i=1}^{m-1}x_i|^2\right).
\]
For all \(|y|\le R\), the same lower
bound (6) on the first \(m-1\) energies
gives an integrable Gaussian majorant,
and the geodesic norm bounds the last
energy by
\(\tfrac12(R+\sum_{i<m}|x_i|)^2\).
Thus the scaled partition integral and
its first two energy-moment integrals
converge **uniformly** over \(|y|\le R\):
truncate the \(x\)-coordinates to a
common large compact ball using the
uniform Gaussian and polynomial tail,
then use uniform convergence of the
integrands there.

The limiting conditional partition
is a continuous strictly positive
function of \(y\), with a positive
minimum on \(|y|\le R\).
In fact completing the square on
\(\sum_{i=1}^m x_i=y\) gives its
explicit form (12), since the
quadratic coefficient of the first
\(m-1\) vectors is \(I+\mathbf1\mathbf1^T\)
of determinant \(m\) in each color.
This uniform positive lower bound
permits the normalization by the
actual boundary-dependent partition
in each conditional moment.

Under the resulting limiting law
on that affine subspace write
\[
          x_i=y/m+\xi_i,\qquad \sum_{i=1}^m \xi_i=0.
\]
The limiting conditional energy is
\[
            T_m=\frac{|y|^2}{2m}
                            +\frac12\sum_{i=1}^m|\xi_i|^2 .
\]
The \(\xi\)'s form a standard Gaussian
on a \(3(m-1)\)-dimensional linear
subspace, with no dependency of that
Gaussian law on \(y\). The conditional
variance is therefore exactly
\(3(m-1)/2\). By the uniform normalized
first/second conditional-moment
convergence proved above,
\[
 \sup_{|y|\le R}
  \left|
   \operatorname{Var}(T_{\beta,m}\mid
                        U=\exp(y/\sqrt\beta))
            -\frac{3(m-1)}2
  \right|\longrightarrow0 .                                  \tag{13}
\]
The actual conditional partition has
been retained in every step of this
argument.

## 5. Removing the boundary truncation

Uniformity in (13) is only asserted
on bounded rescaled observation
sets. To remove that restriction,
under the exact actual marginal
(4)--(5) use
\[
 \begin{split}
  \mathbb E\big[
     \operatorname{Var}(T_{\beta,m}\mid U)
                        \mathbf1_{\{|Y_\beta|>R\}}\big]
     &\le
       \mathbb E[T_{\beta,m}^2
                         \mathbf1_{\{|Y_\beta|>R\}}]\\
     &\le
       \mathbb E[T_\beta^2
                         \mathbf1_{\{|Y_\beta|>R\}}].
 \end{split}
\]
Here \(0\le T_{\beta,m}\le T_\beta\),
and the event depends only on \(U\).
The right side tends to zero uniformly
as \(R\to\infty\) for all sufficiently
large \(\beta\). Indeed (8) is a
polynomial bound on the energy, while
\(|Y_\beta|>R\) implies
\(\sum_{i=1}^5|x_i|^2>R^2/m\) by the
product norm bound. The normalized
scaled global density is bounded by
a fixed Gaussian majorant, because
its partition tends to the positive
constant in (9). That Gaussian tail
with a polynomial factor is integrable
uniformly. The tail probability
itself also tends to zero uniformly.

Taking first \(\beta\to\infty\) at
fixed \(R\) in (13), and then
\(R\to\infty\), proves
\[
    \beta^2D_m(\beta)
     =\mathbb E\operatorname{Var}(T_{\beta,m}\mid U)
                         \longrightarrow3(m-1)/2 .
\]
With \(m=2,3\) and (10) this is (2).
Substitute into the exact generator
ratio of N34b:
\[
            R(\beta)
                \longrightarrow
                 \frac{4\cdot3+3\cdot(3/2)}{15/2}
                =\frac{11}{5}.
\]
The order of limits above only
involves a fixed open cube and
low temperature. It supplies an
independent analytic limiting control
for the finite scalar tensor
contraction. It does not establish
a full invariant spectral gap, a
periodic-volume estimate, or any
continuum conclusion.

## Review targets

Check the equality of the sphere integral
representation with the actual energy
and conditional boundary observables
(using the common and separate disk
coupling derivatives), the Haar and
geodesic estimates (6)--(8), the
normalization/determinant in (9),
the uniform conditional moment
convergence (12)--(13), and the
boundary-tail estimate under the
actual joint law. The proof makes
no replacement of the boundary
marginal by a single isolated disk
law.
