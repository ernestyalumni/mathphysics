# YM-R495. Chebyshev shell upper bounds at a fixed separation window

Use a positive measure \(\nu\) of energy differences and
the ordinary same-insertion readings of R494. Fix a
positive shell \(a<b\) and a tentative outer support edge
\(m>b\). Let \(h=\delta/n\) with fixed admissible half-window
\(\delta>0\), \(z=e^{-h\Delta}\),
\(z_g=e^{-hm}\), and \([r,s]=[e^{-hb},e^{-ha}]\).
In a finite rational check one can choose rational outer
enclosures of this interval and a rational \(z_g\) as a
design parameter. Require \(0<z_g<r\le s\).

## A dual certificate without a support premise

Let \(T_n\) be the Chebyshev polynomial of the first kind.
Then
\[
 p_n(z)=s^n\frac{T_n(2z/z_g-1)^2}{T_n(2r/z_g-1)^2}
                                                        \tag{27}
\]
is nonnegative everywhere and majorizes \(z^n\) on
\([r,s]\) by monotonicity of \(T_n\) on \([1,\infty)\).
It is therefore an unconditional upper certificate of the
R494 type when evaluated against verified \(m_j\).
In particular proposing \(z_g\) amounts to choosing a
filter. The finite-measure inequality itself allows
spectral weight with \(z>z_g\), including negative
thermal differences with \(z>1\).

### Rate on an already gapped control

For a measure supported on \(\Delta\ge m\), the tilted
measure \(\lambda=z^{-n}\nu\) is supported on
\([0,z_g]\). There \(|T_n|\le1\). The expectation of
(27) is at most
\(s^n m_0/T_n(2r/z_g-1)^2\), where \(m_0\) is the
shorter reference reading in (25). At fixed positive
\(\delta\), \(2r/z_g-1=1+2\delta(m-b)/n+O(n^{-2})\).
Using \(T_n(\cosh\theta)=\cosh(n\theta)\),
\[
 \int p_n\,d\lambda
 \le 4s^n m_0
      \exp[-4\sqrt{\delta(m-b)n}+O(n^{-1/2})].          \tag{28}
\]
The bound tends to zero at root-exponential rate
on such a control with bounded \(m_0\).
If a returned unselected Wilson calculation actually
gives a vanishing upper bound on the fixed shell, R486
then transfers the gap. The gapped-control rate does
not establish the required Wilson estimate.

### Exact coefficient loss

The polynomial \(T_n(2z/z_g-1)\) has all its simple
roots in \((0,z_g)\) and positive leading coefficient.
Its coefficients alternate in sign. Its square also
has alternating signs, so its coefficient absolute sum
is its value at \(z=-1\). Thus exactly
\[
 \|p_n\|_{\ell^1\ {\rm coeff}}
   =s^n\frac{T_n(1+2/z_g)^2}{T_n(2r/z_g-1)^2}.          \tag{29}
\]
In particular for common absolute moment interval radius
\(\eta_n\) the contribution to the upper bound is
\(\eta_n\|p_n\|_{\ell^1}\). For the fixed separation
window this coefficient sum has exponential growth
\((3+2\sqrt2)^{2n}\) tempered by the root-exponential
factor in (28), up to bounded prefactors.
This precision cost applies to treating each scalar
reading as an independent interval. Contracting the
positive filter with correlated error accounting can
use a different certificate.

For an increasing mesh of real separations the formulas
use the same insertion, with time arguments
\(d_0+(j-n)h\), all admissible. The finite lattice
progression can be chosen by integer shifts approaching
each specified \(h\), with the fixed-period native
return preceding the outer limit. A difference present
at either sign of thermal energy is retained by the
positive half-line formulation.
