# YM-R158s | An interior divergence bound for the Wilson response

## Result

Use the same neutral periodic \(SU(2)\) Wilson strip, time cuts and
notation \(V=(2b)^3,\ W=bV,\ S=\sum_p(1-\tau_p),\
g=24b^4\sqrt{C_b^{\rm opt}}\) as in YM-R158s. All expectations below
are in the ordinary strip law tilted by \(e^{-tS}\). In this note
\(I\) consists of **all** links except the spatial links on the two
cuts at times \(0,b/2\). Put
\[
 n=|I|=4W-6V,\qquad m_p=|\{\ell\in I:\ell\text{ is in }p\}|,\qquad
 u=\frac1{6n}\sum_p m_p\,\mathbb E_t\tau_p .
\]
Every link lies in six plaquettes, so \(\sum_p m_p=6n\).
For \(t>0\) there is a finite estimate
\[
 \boxed{\quad
   4g^2\le\operatorname{Var}_t S-
                 \frac{n^2}{n-2V/3}\,\frac{u^2}{t^2}.
 \quad}                                                               \tag{1}
\]
The coefficient of \(W/t^2\) in this subtraction tends to four
whenever \(t\to\infty\) and \(b\to\infty\), with no relation
between their rates. This concerns the explicit lower bound on
hidden variance. No asymptotic for the full action variance is used.

## Labels

**conjectured**. Paper calculation pending independent review. This is a
different lower bound on the same conditional variance as the
matching argument. These separate arguments justify subtracting their maximum. Adding the two estimates would require controlling their overlap.

## 1. A centered score

On each link use the round unit \(S^3\) metric. For differentiation
in the variables in \(I\) only, put
\[
   D=\nabla S,\qquad H=\nabla^2 S,\qquad \Delta=\operatorname{div}\nabla,
   \qquad R=t|D|^2-\Delta S .
\]
Here \(H\) can also act as the associated symmetric endomorphism
of the tangent space. All derivatives are intrinsic on the product
of spheres. Product Haar is its normalized Riemannian volume.
Integration by parts for smooth \(F\) gives
\[
 \mathbb E_t[FR\mid\mathcal X]=
              \mathbb E_t[\langle\nabla F,D\rangle\mid\mathcal X],
 \qquad \mathcal X=(X_0,X_{b/2}).
\]
In particular \(\mathbb E_t[R\mid\mathcal X]=0\) and
\(\mathbb E_t[SR]=\mathbb E_t |D|^2\). Hence
\[
 \mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
     \ge \frac{(\mathbb E_t|D|^2)^2}{\mathbb E_t R^2} .                \tag{2}
\]
This is Cauchy–Schwarz with \(S-\mathbb E_t[S\mid\mathcal X]\).
The numerator is positive because the Wilson action depends
nontrivially on an interior link and the density has full support.
Thus the denominator is positive. The cut inequality
\(4g^2\le\operatorname{Var}_t(\mathbb E_t[S\mid\mathcal X])\)
from YM-R158s section 1 permits subtracting (2).

## 2. Exact second moment

For each smooth vector field \(Y\) on the interior variables,
\(\mathbb E_t\operatorname{div}Y=t\mathbb E_t\langle Y,D\rangle\).
Taking \(F=R\) in the score identity yields
\[
  \mathbb E_t R^2 =
   2t\mathbb E_t H(D,D)-\mathbb E_t\langle\nabla\Delta S,D\rangle.
\]
The differential identity
\[
  \operatorname{div}(HD)
   =\|H\|_{\rm HS}^2+\langle\nabla\Delta S,D\rangle+2|D|^2
\]
is the scalar Bochner formula with Ricci tensor twice the metric on
the product of unit three-spheres. Indeed, differentiating \(HD\)
in an orthonormal frame normal at the point gives the squared Hessian
and the contraction of \(\operatorname{div}H\) with \(D\). Commuting
the covariant derivatives gives
\(\operatorname{div}H=\nabla\Delta S+\operatorname{Ric}(D,\cdot)\).
Thus integrating the identity and then using \(Y=\nabla\Delta S\)
and \(Y=D\) gives
\[
 \mathbb E_t R^2 =
 2\mathbb E_t\|H\|_{\rm HS}^2+
      t^{-1}\mathbb E_t[\Delta^2 S+4\Delta S].
\]
A plaquette trace is linear on any one of its unit quaternion links
when the other three links are fixed. Its Laplacian on that sphere
is \(-3\tau_p\). Consequently for \(t>0\)
\[
 \begin{split}
  \mathbb E_t |D|^2
    &=\frac3t\sum_p m_p\,\mathbb E_t\tau_p
      =\frac{18n}{t}u,\\
  \mathbb E_t R^2
    &=2\mathbb E_t\|H\|_{\rm HS}^2+
            \frac1t\sum_p(12m_p-9m_p^2)\mathbb E_t\tau_p .            \tag{3}
 \end{split}
\]
The score identity and (2) also hold at zero. Formulas divided by
\(t\) in this note are asserted for positive \(t\) only.

## 3. The sign and the face count

All periods here are at least three. This ensures distinct parallel sides of each face and prevents sharing two faces between the same pair of different links in section 4. For each orientation \(ij\) vary the coefficient of
\(\sum_{p\parallel ij}\tau_p\) in the log weight while holding all
other orientations at their original couplings. When this coefficient
is zero, multiply by \(-1\) all positive \(i\)-links at a fixed
\(j\)-coordinate. Haar is preserved. Any face using direction \(i\)
and a third direction \(k\ne j\) has either both its \(i\)-links
changed or neither. A chosen \(ij\)-face with one \(i\)-link at the
specified coordinate changes sign, since the two \(j\)-coordinates
are distinct. Thus each \(ij\)-trace has mean zero at that coefficient.
The derivative of the mean sum in its coefficient is its variance.
Translation invariance within the orientation therefore gives
\(\mathbb E_t\tau_p\ge0\) for every face at the original coupling.

There are \(3W\) purely spatial faces, of which \(6V\) lie on the
cuts and have \(m_p=0\). The other spatial faces have \(m_p=4\).
Every time-space face has both temporal links in \(I\). Exactly four
layers of these faces touch one of the cuts, the steps adjacent to
\(0\) and to \(b/2\), so \(12V\) faces have \(m_p=3\). The remaining
time-space faces have \(m_p=4\). Thus the counts for \(m_p=0,3,4\)
are \(6V,12V,6W-18V\), respectively. The coefficients
\(12m_p-9m_p^2\) are \(0,-45,-96\) and the second term in (3)
is nonpositive after averaging.

## 4. An exact local expression for the Hessian

The single-link diagonal block of \(H\) is the scalar
\(\sum_{p\ni\ell}\tau_p\) times the three-dimensional identity,
since the sphere Hessian of a linear coordinate is minus that
coordinate times the metric. Two distinct links share at most one
plaquette in these extents. When they share one, fix the other
two links and write its trace as \(x\cdot Qy\) with \(Q\) orthogonal
on \(\mathbb R^4\). The mixed block for \(1-\tau_p\) is minus \(Q\)
between the tangent spaces, with orthogonal projection at the output.
Its squared Hilbert–Schmidt norm is
\[
  \operatorname{Tr}[(1-xx^{\mathsf T})Q(1-yy^{\mathsf T})Q^{\mathsf T}]
        =2+\tau_p^2 .
\]
Counting ordered pairs of distinct links gives, pointwise,
\[
 \begin{split}
  \|H\|_{\rm HS}^2
    &=3\sum_{\ell\in I}\left(\sum_{p\ni\ell}\tau_p\right)^2
          +\sum_p m_p(m_p-1)(2+\tau_p^2)\\
    &\le108n+3(18n-36V)=162n-108V .
 \end{split}                                                          \tag{4}
\]
Here \(\sum_p m_p(m_p-1)=6(12V)+12(6W-18V)=18n-36V\).
By (3), \(\mathbb E_t R^2\le324n-216V\). Substitution in (2)
proves (1). Keeping the actual expectations in (3) and (4)
can improve this bound without changing the geometry.

## 5. Uniform control of the explicit coefficient

A crude cap argument suffices to control \(u\). For \(t\ge1\)
restrict every link to the geodesic ball of radius \(t^{-1/2}\)
about the identity. The Haar mass of one such ball is at least
\(c\,t^{-3/2}\) with \(c=8/(3\pi^3)\), by \(\sin r\ge 2r/\pi\) for \(0\le r\le1\) and the radial density
\((2/\pi)\sin^2 r\) on \([0,\pi]\). Each plaquette is at distance
at most \(4t^{-1/2}\) from the identity by bi-invariance, so
\(1-\tau_p\le8/t\). There are \(4W\) links. Thus the probability
Haar partition satisfies
\[
 Z_b(t)\ge e^{-48W}(c\,t^{-3/2})^{4W}.
\]
Convexity of \(\log Z_b\) and \(Z_b(0)=1\) give
\[
   0\le p_S(t)\le\frac{-\log Z_b(t)}{6Wt}
        \le \frac{8+\log t-(2/3)\log c}{t}.
\]
In particular \(0\le1-u\le(4W/n)p_S(t)\) since \(m_p\le4\).
This proves the asserted simultaneous limit of
\(n^2 u^2/[W(n-2V/3)]\). Only mean prices enter this argument.
There is no differentiated large-volume asymptotic here.

The remainder on the right of (1) could still be large. No upper
estimate of order one for the integrated response of YM-R155b,
physical seed, or spectral threshold is proved by this subtraction.

## Not done / not checked

GAP: no uniform physical bound on the remaining response. The reference to the cut inequality in YM-R158s is to notes/YM-R158s-cut-variance.md §1. The other calculations in this packet are alternatives, each applied to the same underlying variance. This packet originated in a parallel Codex calculation. It has no new lattice measurements or formal replays.
