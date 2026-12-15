# YM-R498b. Filtered transfer vectors and calibration limits

## Result and labels

The following derivations are **conjectured** pending independent
review. A finite transfer matrix realizes the polynomial shell bound
as a norm squared of one filtered operator. It can be bounded by
a tensor contraction with controlled error on that filtered operator.
The R498 fixtures also have different asymptotic responses. In the
gapless fixture the upper bound diverges while the actual shell mass
has a positive limit. In the shifted fixture the bound approaches
one half of the support ceiling.

## Finite transfer realization

Let \(T>0\) be a finite positive transfer matrix, \(O\) an insertion,
and \(0<t<P\). Set
\[
 C(t)=Z^{-1}\operatorname{Tr}(O^*T^t OT^{P-t}),\qquad
 Z=\operatorname{Tr}T^P.
\]
Let \(d_0-nh>0\) and \(d_0+nh<P\), and use
\(m_j=C(d_0+(j-n)h)\). In the eigenbasis of \(T\), the unshifted
measure \(\nu\) has a point at \(z=(\lambda_a/\lambda_b)^h\)
with weight \(Z^{-1}|O_{ab}|^2\lambda_a^{d_0}\lambda_b^{P-d_0}\).
Hence \(m_j=\int z^{j-n}\,d\nu(z)\) includes both signs of the
difference in energies.

Write \(p=q^2\) with \(q(z)=\sum_{i=0}^n c_i z^i\). For
\(i=0,\ldots,n\) let
\[
 B_i= Z^{-1/2} T^{a+ih} O T^{b-ih},\qquad
 a=(d_0-nh)/2,\qquad b=(P-d_0+nh)/2 .
\]
The buffered time arguments keep all the powers positive. Taking the
Hilbert–Schmidt inner product gives
\[
 \langle B_i,B_j\rangle_{\rm HS}
 =C(2a+(i+j)h)=m_{i+j}.
\]
Consequently the exact shell upper bound is
\[
 \int p(z) z^{-n}\,d\nu(z)
 =\biggl\|\sum_{i=0}^n c_i B_i\biggr\|_{\rm HS}^2.                 \tag{30}
\]
For a time lattice one may take \(a,b,h\) to be integer time steps,
with two steps of parity adjustment in \(d_0\) or \(P\) if required
to realize those halves.

Let \(B=\sum_i c_iB_i\) and let \(\Pi\) be an orthogonal projection
in Hilbert–Schmidt space. Suppose an enclosure for a computed tensor
\(\widehat B\) in its image gives
\(\|\Pi B-\widehat B\|_{\rm HS}\le e_{\rm in}\) and
\(\|(I-\Pi)B\|_{\rm HS}\le e_{\rm out}\).
The bound in (30) is then at most
\[
  (\|\widehat B\|_{\rm HS}+e_{\rm in})^2+e_{\rm out}^2 .             \tag{31}
\]
This requires a discarded norm **after combining** the time-shifted
vectors. A compressed transfer with an insertion between its powers
would require its own comparison to \(\Pi B\). Independent norm
bounds on the uncombined vectors recover an error factor
\(\sum_i |c_i|\) by the triangle inequality. The Chebyshev root signs
give \((\sum_i |c_i|)^2=\sum_j|[z^j]p(z)|\) for the design in R498.
Thus (31) changes the quantity the tensor contraction needs to bound.

## Fixture asymptotics

Use the exact definitions in
[the registered design](../ledger/evidence/YM-R498/design.md).
Set \(S_n=s^n/T_n(2r/z_g-1)^2\), so \(p(z)=S_n T_n(2z/z_g-1)^2\).
The positive-argument identity \(T_n(\cosh\theta)=\cosh(n\theta)\)
and \(2r/z_g-1=1+2/(n-2)\) give \(\log S_n=-4\sqrt n+O(1)\).
The coefficient norm and the negative-energy atom contribution
\(\mathcal A_n\) therefore obey
\[
\begin{aligned}
 \log L_n &= 2n\operatorname{arcosh}(3)-4\sqrt n+O(1),\\
 \log\mathcal A_n
 &=\log\varepsilon+n\bigl[2\operatorname{arcosh}(2z_*-1)
                 -\log z_*\bigr]-4\sqrt n+O(1)
\end{aligned}
\]
at fixed \(z_*>1\). The exponent in the second line is positive. To see
this, \(\cosh(\log z_*)=(z_*+z_*^{-1})/2 < 2z_*-1\) for \(z_*>1\).
A fixed \(z_*\) models a negative energy difference of increasing
magnitude when the physical time step scales as \(1/n\). For a fixed
negative physical energy difference use instead \(z_*=e^{a/n}\)
with \(a>0\) fixed. Then \(z_*^{-n}=e^{-a}\), and
\(2z_*/z_g-1=1+2(a+2)/n+O(n^{-2})\). In this case
\[
 \log\mathcal A_n
 =\log\varepsilon+4(\sqrt{a+2}-1)\sqrt n+O(1).
\]
The thermal contribution has root-exponential growth at fixed
negative energy and fixed atom weight.

For the unshifted fixture put \(W=DX\), which always has the
Gamma distribution of shape 8 and rate 1. The true shell probability
converges to \(\Pr(1\le W\le2)>0\) because \(-D\log s\to1\)
and \(-D\log r\to2\). For the upper bound \(\mathcal U_n\),
the factor \(T_n(2z/z_g-1)^2\) on \(0\le z\le1\) is at most
\(T_n(2/z_g-1)^2\), while \(m_0=(D/(D-n))^8<2^8\).
It follows that
\(\limsup \log\mathcal U_n/\sqrt n\le4(\sqrt2-1)\).
For any fixed \(0<u<1\), restrict the integral to
\(W\in[u/2,u]\), an event of positive fixed probability.
The tilt \(e^{nX}\) is at least one, and the Chebyshev factor is
at least its value at \(W=u\) by monotonicity. In this range
\[
 \operatorname{arcosh}(2e^{-u/D}/z_g-1)
 =2\sqrt{2-u/2}\,n^{-1/2}+O(n^{-3/2}).
\]
This gives \(\liminf \log\mathcal U_n/\sqrt n
 \ge4(\sqrt{2-u/2}-1)\). Sending \(u\) down to zero yields
\[
 \lim_{n\to\infty}\frac{\log\mathcal U_n}{\sqrt n}=4(\sqrt2-1).
\]

For the shifted fixture the ratio to its support ceiling is the
expectation of
\(\cos^2(n\arccos(2e^{-Y/(n+1)}-1))\) under \(Y\) of shape 8 and
rate 1. This follows because the normalized tilt \(e^{nX}\) changes
the rate from \(D\) to \(D-n=n+1\), with the constant factor
\(z_g^{-n}\) canceling. Uniformly on compact \(Y\)-intervals in
\([0,\infty)\),
\[
 n\arccos(2e^{-Y/(n+1)}-1)=2\sqrt{nY}+O(n^{-1/2}).
\]
Using \(\cos^2 t=(1+\cos(2t))/2\), the oscillatory part tends to
zero. To verify this, truncate the Gamma tails, use the compact
approximation, and apply the Riemann–Lebesgue lemma after
\(v=\sqrt Y\). The ratio therefore tends to \(1/2\).

## Scope

The asymptotics concern the synthetic moment families at fixed
filter parameters per degree. A physical upper certificate using
(31) requires enclosures in the actual transfer norm, with errors
small enough under the native limits. Selecting a shifted fixture
only tests the arithmetic and degree dependence of the proposed
certificate.
