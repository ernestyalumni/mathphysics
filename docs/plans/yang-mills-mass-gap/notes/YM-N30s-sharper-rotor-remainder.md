# YM-N30s — Sharper all-spin rotor remainder from the exact band coupling norm

## Result

In the finite open two-cube rotor of N30 the exact norm of the
magnetic coupling from the first band is eight in squared norm,
rather than the squared bound \(11^2\) on the whole magnetic
operator. The corresponding vacuum coupling has squared norm
\(11/4\). Using these in the audited Schur estimate improves
the explicit full-spin bound to
\[
 \Delta(u)\le6-u^2/200,\qquad 0<|u|\le7/1000 .
\]
The result remains a small anisotropic coupling calculation on
one finite spatial graph. The analogous estimates for a general
finite open rectangular box have volume-dependent remainder
constants.

## 1. Exact coupling Gram

Let F be the number of elementary spatial squares and P the
first electric band with the orthonormal full-trace plaquette
characters \(\phi_f\). Work on an open rectangular cubical graph
with simple bipartite nearest-neighbor edges and \(F\ge1\).
The N30 character-norm, first-band and pair-parity arguments
apply. In a rectangular cubical box the mod-two face-cycle
space is the boundary space of its elementary cubes by
contractibility. Every nonempty cube subset has at least a
pair of outer boundary faces in each of the three coordinate
directions, so no nonempty face cycle has fewer than six faces.
A graph with only two-dimensional cells has no such cycles.
Thus no nonempty relation of at most four distinct face
boundaries occurs in these open boxes.

The magnetic matrix satisfies \(PMP=0\). For the matrix
\(P M^2 P\) the identical-face product has squared norm
two before its magnetic factor, and each distinct-face
product has squared norm one. Its diagonal is therefore
\[
 (P M^2 P)_{ff}=\tfrac14(2+F-1)=(F+1)/4 .
\]
For \(f\ne g\) the parity argument leaves exactly two
overlaps in \(\langle M\phi_f,M\phi_g\rangle\).
The products \(\chi_f^2,\chi_g^2\) share only the vacuum
component, whose overlap is one before the magnetic
factors. The other terms are the swapped common product
\(\chi_f\chi_g=\chi_g\chi_f\), of squared norm one.
Hence every off-diagonal entry is \(1/2\). It follows
exactly that
\[
 P M Q M P=P M^2 P
       =\frac{F-1}{4}I+\frac12{\bf1}{\bf1}^{\mathsf T},
 \qquad B_F:=\|QMP\|^2=\frac{3F-1}{4}.
 \tag{1}
\]
The vacuum satisfies \(M\Omega=\tfrac12\sum_f\phi_f\).
Since its magnetic expectation is zero,
\(A_F:=\|Q_0MP_0\|^2=F/4\).
For the two-cube graph \(F=11\), so \(B_F=8\) and
\(A_F=11/4\) as asserted.

The ambient estimate \(\|M\|\le F\) is still used when
M appears wholly inside the complementary resolvent. The
improved constants come only from the two exterior couplings
in the Schur sandwich.

## 2. General finite-box remainder

For \(|u|\le1/(4F)\) the perturbation norm is at most \(1/4\).
Use the same band and vacuum resolvent intervals as N30.
On the first band an eigenvalue shift satisfies
\[
 |\lambda-6|\le(2/5)B_F u^2 .
\]
The unperturbed resolvent comparison at such lambda and the
expansion with the vanishing odd term give the exact bound
\[
 \left\|F_u(\lambda)-(6I-\lambda I+u^2W)\right\|
 \le C_B(F)u^4 ,
 \quad
 C_B(F)=\frac8{165} B_F^2+\frac{32}{605}B_F F^2 .
 \tag{2}
\]
The first term uses
\(|\lambda-6|(4/11)(1/3)\) for the resolvent change.
The second uses
\(u^2(4/11)^2 F^2(2/5)\) for the two interior magnetic
factors. Both are multiplied by \(B_F u^2\) for the
outer couplings. The global magnetic center flip
from N30r, given on any open coordinate box by
\((-1)^{\sum_{\nu<\mu}x_\nu}\) on edge \((x,\mu)\),
annihilates the odd sandwich.

For the lowest eigenvalue test use
\(6+u^2 w_{\min}\pm C_B(F)u^4\).
Since \(\|W\|\le B_F/3\), the tests remain within the
smaller band interval \((2/5)B_Fu^2\). Indeed at
\(|u|\le1/(4F)\),
\[
 \frac{C_B(F)u^2}{B_F}
 \le\frac{B_F}{330F^2}+\frac2{605}
 \le\frac1{440F}+\frac2{605}<\frac1{15}.
\]
This also places that smaller interval within the bound
\(1/4\) about six. The full Hilbert-space Schur inertia
argument of N30r therefore bounds the lowest band eigenvalue
with error \(C_B(F)u^4\).

For the vacuum the shift bound is
\(|\lambda_0|\le(2/11)A_F u^2\). The same argument with
the vacuum complement inverse bounds \(4/23,2/11\)
and the unperturbed gap six gives vacuum remainder
\[
 C_0(F)u^4,\qquad
 C_0(F)=\frac4{759}A_F^2+\frac{32}{5819}A_F F^2 .
 \tag{3}
\]
Subtracting the two enclosures yields
\[
 \big|\Delta(u)-6-u^2\lambda_{\min}(G_2)\big|
       \le[C_B(F)+C_0(F)]u^4 .
\]
The constants grow at most cubically in F, and the
perturbation window shrinks with F. These general formulas
give no volume-uniform weak-coupling statement.

## 3. Two-cube numerical constants as rational comparisons

Substitution of \(F=11\), \(B_F=8\), \(A_F=11/4\)
gives
\[
 C_B(11)=1792/33<55,\qquad
 C_0(11)=11869/6348<2.
\]
Thus the sum is less than 57.

The characteristic polynomial of the face quotient in
N30 at \(\lambda=278/25=11.12\) equals
\(-2048/15625<0\). It is strictly increasing above 11,
as checked in N30r, so its Perron eigenvalue exceeds \(278/25\).
Therefore
\[
 \lambda_{\min}(G_2)
 < 7/120-139/2100
 =-\frac1{200}-\frac1{350}.
\]
For \(0<|u|\le7/1000\), \(57u^2\le2793/10^6<1/350\).
The improved full-spin gap bound follows directly from
the rational coefficients. No extra computation or
fixed-label approximation is used. This is a paper
follow-up awaiting its own independent family review.
