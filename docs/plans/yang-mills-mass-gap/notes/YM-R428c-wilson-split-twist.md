# YM-R428c L6h. A split electric twist for many simultaneous spin labels

## Proposed moment bound

Work at the isotropic positive Wilson coupling of L6e.
Use \(S=\sqrt V\sqrt{D_{\rm el}}\),
\(T=SS^*\), \(A=S^*S\).
They commute with gauges and electric flux operations.
The nonzero spectra of T and A coincide in each
physical sector. In this note cut the twice-spins
of A. This changes the location of the projection.

Use a block of m links from a parity class of
[L6e](YM-R428c-wilson-block-budget.md). For \(z=e^\tau>1\)
and \(1\le w=e^r\le z\) write
\[
 C(x)=\tfrac12(x+x^{-1})-1,\qquad
 a_n=\frac1{n+1}\sum_{j=-n,-n+2,\ldots,n}z^{2j}.
\]
Define
\[
 A_0=\beta C(z^2),\quad
 A_3=\beta[C((z/w)^2)+10C(w)],\quad
 A_2=\beta[C((z/w)^2)+8C(w)+C(w^2)].
\]
Under the indicated state of A, the log of the
expectation of \(\prod_{e} a_{n_e}\) is bounded by
**either** column.

| State | Direct | Shifted |
|---|---:|---:|
| full physical heat density at integer \(t\ge3\) | \(mA_0\) | \(mA_3\) |
| full physical heat density at \(t=2\) | \(mA_0\) | \(mA_2\) |
| any physical unit vector supported on \(\lambda_i\ge e^{-b}\lambda_0\) | \(mA_0+b\) | \(mA_3+3b\) |

Here b is nonnegative and \(\lambda_0\) is the
full vacuum value. This sharpens the electric
cutoff design by leaving a fraction of a complex
twist on a central bond. It uses the earlier
[whole-step contour argument in K4f](YM-R428c-wilson-growing-cutoff.md).
The isotropic case and the two-step closure need
their own constants.

## 1. The direct estimate

Translate the m marked links on the left by
\(g_s=\operatorname{diag}(e^s,e^{-s})\), initially for
purely imaginary s. Write U for the combined translation.
It commutes with the full product electric convolution,
so \(SUS^*=\sqrt V D_{\rm el}U\sqrt V\) has a positive
Wilson kernel at real group translations. This uses
a whole electric bond even though S uses an electric
square root. Analytically continue in s with the
complex linear extension of the quaternion trace.

For the thermal trace, insert the Haar gauge projection
\(\mathcal G\) once and cycle S through it:
\[
 \operatorname{Tr}(U A^t\mathcal G)
  =\operatorname{Tr}[(SUS^*)T^{t-1}\mathcal G].
\]
This places the gauge transformation on an untwisted
bond. The trace is on the full product with \(\mathcal G\)
explicit, so U need not preserve the physical subspace.
At \(s=2\tau\) only the m translated temporal factors
change. The real part of the fundamental normalized
trace becomes its old value times \(\cosh(2\tau)\).
This gives the first two entries in the direct column
by comparison with the positive integrand.

For a unit window vector x set \(y=S A^{-1}x\).
Then \(S^*y=x\) and \(\|y\|^2\le e^b/\lambda_0\).
Bound the modulus of the integral for
\(\langle y,SUS^*y\rangle\) by
\(e^{mA_0}\langle |y|,T|y|\rangle\).
The full norm of T equals \(\lambda_0\), including
when the absolute value loses the sector label.

## 2. The shifted estimate for three or more steps

For the window use \(y=S A^{-2}x\), so that
\(S^*Ty=x\) and \(\|y\|^2\le e^{3b}/\lambda_0^3\).
This gives a three-step integral
\(\langle y,T(SUS^*)Ty\rangle\). For \(t\ge3\) in
the heat trace, cycle the same three bonds to the
marked neighborhood and place the gauge seam outside
it or at an unshifted outer endpoint. In temporal gauge
all interior temporal factors compare adjacent copies
directly. At \(t=3\) the two outer endpoints can
be identified up to gauge, and remain unshifted.

In the two integrated copies adjacent to the central
bond shift each marked link on the left by opposite
parameters \(\pm r\), with signs reducing \(2\tau\)
to \(2(\tau-r)\) at the center. The contour identity
follows first for unitary shifts from Haar invariance
and then holomorphically. For fixed boundary data
the domains are compact and the integrands holomorphic
in the shift parameters. Neither open boundary vector
is continued. The central real-trace change costs
at most \(C((z/w)^2)\). Each adjacent temporal bond
costs \(C(w)\). On each of the two inner copies there
are four whole incident spatial plaquette weights,
each costing \(C(w)\), since the marks share no
plaquette. This yields a total exponent \(mA_3\).
The positive comparison in the window is now with
\(T^3\) at absolute boundary vectors, proving the
claimed factor \(e^{3b}\).

## 3. The special second step

For \(t=2\) the seam bond connects the two shifted
copies. Its endpoint gauge factors need not commute
with the shifts. Each changed normalized trace has
the form
\[
 \tfrac12\operatorname{Tr}
 (g_{\pm r} U_1 g_{\pm r} U_2),\qquad U_1,U_2\in\mathrm{SU}(2),
\]
up to cyclic rearrangement, with either sign choice.
Writing \(g_r=\cosh r\,I+\sinh r\,Z\),
\(Z=\operatorname{diag}(1,-1)\), the terms with a
single Z have zero real part. The double term is a
normalized trace of \(Z U_1 Z U_2\in\mathrm{SU}(2)\).
The real increase over the unshifted trace is at most
\(2\sinh^2r=C(w^2)\). This gives \(mA_2\), retaining
all eight spatial contributions. In particular the
two-step coefficient cannot simply be replaced by
the three-step bound in the cost calculation, since
\(C(w^2)-2C(w)=2\cosh r(\cosh r-1)>0\) for \(r>0\).

## 4. Obtaining the state bounds

As in L6d and L6e, independent gauge rotations at
the distinct endpoints imply a scalar density on
each product of link irreducibles. At imaginary s,
the characteristic function averages the product of
the normalized characters. Its Laurent coefficients
are nonnegative. The kernel expressions above are
holomorphic for \(e^s\ne0\), giving the convergent
Laurent series also at \(s=2\tau\). Equivalently,
one may use independent shifts and the several-circle
version of that argument. Hence the continued integral
is exactly the joint moment in the table.

Take a charge bounding the log moment in base two
uniformly over all three rows. The
[registered dyadic rounding](../ledger/evidence/YM-R428c/electric-budget/design.md)
uses the smaller of a direct bound and the best
shifted bound, the latter taking a maximum over
the window and both time regimes **before** choosing
a shift. Taking \(b=1\), \(\log_2 e<3/2\) pays
two or five extra bits for the boundary vectors.
The inequality follows, for example, from
\(\log 2=2\operatorname{arctanh}(1/3)>2/3\).
The resulting block overflow bound, single-link cap,
trace tangent and sector min–max then apply to A
exactly as in L6d–e. The power comparison uses
the eigenvalues of the uncut A, which are those of T.
A trial vector or a spatial-link Schmidt spectrum
of A cannot be identified with that of T by this
spectral equivalence alone.
