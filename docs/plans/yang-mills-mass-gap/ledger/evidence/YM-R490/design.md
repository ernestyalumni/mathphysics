# YM-R490. Exact soft-momentum jets for the coarse Wilson determinant

Compute the \(q\to0\) coefficient of the same finite
Brillouin sums as R485, using formal \(x=e^{iq}=1+u\)
in \(\mathbb F_p[u]/u^3\). In the normalized response the
denominator \(2-x-x^{-1}\) has leading term \(-u^2\).
Return each of the constant, linear and quadratic
coefficients of all registered components, and the
negative quadratic coefficient of the total as the
soft response. All formal evaluation is before taking
the real momentum limit. The coefficients at finite
\(n\) are algebraic sums invariant under permutation of
the \(n\)-th roots, hence rational over characteristic
zero. Matching residues does not alone reconstruct those
rationals or prove any thermodynamic statement.

Use \(d=2,4\). Core meshes are \(n=2,4\) and optional
stretch \(n=8\). Use primes \(469762049,998244353,1004535809\),
with primitive generator 3. Verify that the generator
produces exactly the needed \(n\)-th roots on each arm.
Take the transverse unit color source in direction 1
with the external phase in direction 0. Verify cyclic
permutation symmetries and matrix inversion through the
full second order. The source harmonic equation, every
base inverse and every derivative inverse must have zero
residual in the field. Implement the shift at \(p+q\)
by multiplying its axis-zero root by \(x\), and reverse
the phase through \(x^{-1}=1-u+u^2\). The formal adjoint
inverts Fourier roots and \(x\) before transposing.
Expand the three pieces as in the R485 design. The
opposite-momentum phase term is
\(-\operatorname{tr}(G(p+q)M(q,p)G(p) M(q,p)^*)\).

Report rows
\[
 \texttt{JET p d n component constant linear quadratic}
\]
for \(\texttt{classical,longitudinal,transverse,phase,total}\).
Use nonnegative least residues. Predict the full linear
coefficient of the total is zero by \(q\mapsto-q\).
Classical constant and linear terms are zero. Its
quadratic coefficient is \(-2^{d-4}\) by R489.
For \(d=2\) the disk prediction is that the total is
\((-13/32)(2-x-x^{-1})\), so the quadratic
coefficient is \(13/32\). The d=4 total constant
at finite \(n\) is retained, including possible
finite-period holonomy effects. No fixed sign or
value is registered for the \(d=4\) coefficient.

Use one independently written reader in a different
model family in addition to the primary. One reader
may invert each full Taylor matrix by elimination in
the formal ring. The other can use coefficientwise
inverse recurrences or differentiate the direct
phase stencil. Require byte-identical canonical rows
after key sorting. Keep exact modular data distinct
from R485 floating samples. Freeze source, binaries
and row comparison before acquisition. Both RTX
devices may run modular arithmetic for up to 15
minutes each and an independent CPU for up to 30
minutes on a fresh claim; only add stretch after
core passes. No unsupported rational reconstruction
or claim about the sign of the limiting coefficient.
