# YM-N30t — Arbitrary-label cutoff error from matched Feshbach coefficients

## Result (proposed paper extension)

For the bounded magnetic perturbation of the full SU(2) electric
rotor on a finite open rectangular cubic box, the rectangular
spin cutoff \(n_e\le J\) reproduces the low-band Schur
coefficients through the order preceding \(u^{2J}\), and the
vacuum coefficients through the order preceding \(u^{2J+2}\).
The omitted tails have an explicit convergent norm bound.
This gives an all-spin error enclosure for the vacuum-subtracted
first excitation gap computed by the finite Galerkin
Hamiltonian.

The method is conventional Feshbach--Schur perturbation and a
resolvent expansion, as in Geneviève Dusson, Israel Michael Sigal
and Benjamin Stamm, *The Feshbach--Schur map and perturbation
theory* (2021), DOI 10.4171/ECR/18-1/5, arXiv:2105.02058.
The representation-specific matching of the Schur series
below provides the cutoff estimate. No novelty claim is made
for the perturbation method itself.

## 1. Complement resolvents and their matching coefficients

Use the finite open-box rotor of N30/N30s, with F elementary
square faces, \(H=K-uM\), and \(\|M\|\le F\). Work at
\(|u|\le1/(4F)\). Let \(P_J\) project onto all physical
assignments with every twice-spin \(n_e\le J\), including the
full invariant vertex spaces. Let \(\Pi\) be either the
unperturbed first excitation band P (energy \(E_0=6\)) or the
unperturbed vacuum \(P_0\) (energy \(E_0=0\)).
For \(J\ge1\), \(P_J\Pi=\Pi\).
Write \(Q=I-\Pi\), \(Q_J=P_J-\Pi\). All three projections
commute with K and preserve every edge label subspace.

For lambda in the interval \(|\lambda-E_0|\le1/4\),
write
\[
 R_0(\lambda)=(QKQ-\lambda)^{-1}\big|_{Q\mathcal H},
 \quad r=\|R_0(\lambda)\|_{\rm upper}.
\]
Use \(r=4/11\) for the first band and \(r=4/23\) for the
vacuum. The finite-spin complement has the same estimate
because its unperturbed spectrum is a subset of the
full complement. When embedded on Q its unperturbed
resolvent is the compression of \(R_0\) by \(Q_J\).
The full and Galerkin Schur forms on the common \(\Pi\)
space are
\[
 \begin{split}
 S_\infty(\lambda)&=(E_0-\lambda)I
        -u^2\Pi M Q R_\infty(\lambda)Q M\Pi,\\
 S_J(\lambda)&=(E_0-\lambda)I
        -u^2\Pi M Q_J R_J(\lambda)Q_J M\Pi,
 \end{split}
\]
where \(R_\infty=(QKQ-uQMQ-\lambda)^{-1}\) and
\(R_J=(Q_J KQ_J-uQ_JMQ_J-\lambda)^{-1}\) on their
respective complements. The first-order diagonal block
vanishes by the magnetic center parity in N30.

Since \(rF|u|\le1/11\) for the band and \(1/23\) for the
vacuum, both resolvents have norm-convergent Neumann series
with unperturbed resolvents. Each full term with k interior
magnetic factors is a product with k+2 magnetic factors
including the two exterior ones, and k+1 unperturbed
complement resolvents. The Galerkin term is the same
product with \(P_J\) inserted at every intermediate label
state.

Multiplication by one elementary plaquette character changes
each of its four edge twice-spins by one in absolute value,
and leaves all other edge labels unchanged. It can change
the invariant tensors within a label assignment but that
does not change these edge selection rules. The
unperturbed resolvent and the complement projection
preserve every such label assignment. Starting from the
finite-dimensional range of \(\Pi\), every finite
sequence of magnetic factors visits only a finite set of
label assignments, so the following argument can be made
termwise in a physical orthonormal spin-network basis.

For a path from the first band to the first band, if any
one edge reaches a label greater than J, its initial
and final labels are each at most one. The path must
therefore have at least J increases of that label and
at least J decreases. Each magnetic factor can change
that particular label by one only. Thus at least \(2J\)
magnetic factors occur. For paths from the vacuum to itself,
the initial and final labels are zero, so the corresponding
number is at least \(2J+2\). In particular the two Schur
series agree termwise for \(k<2J-2\) on P and for \(k<2J\)
on the vacuum. Every path appearing in those terms lies
within the cutoff. The shared resolvent denominators are
identical at the same test lambda, including all energy
degeneracies and the projection that excludes the
chosen low eigenspace.

The global link-center transformation of N30r multiplies
every face character by minus one and commutes with K
and \(P_J\). It is scalar minus one on P and plus one on
the vacuum. A Schur sandwich with k+2 magnetic factors
therefore vanishes for odd k in both series. The difference
tail can consequently be summed over the even indices
only.

## 2. Explicit uniform-in-lambda norm differences at fixed volume

From N30s the exact outer coupling norms squared are
\(B_F=(3F-1)/4\) on the first band and \(A_F=F/4\)
on the vacuum. Their Galerkin compressed counterparts
are no larger. A term with k interior magnetic factors
has Schur norm at most
\[
 |u|^2 B_F r\, (rF|u|)^k
\]
on the first band, and similarly with \(A_F,r_0=4/23\)
on the vacuum. Use the triangle inequality for the
difference of the terms beyond the matching order
and sum the even geometric tails. Uniformly over their
respective lambda intervals this proves
\[
 \begin{split}
 \|S_\infty(\lambda)-S_J(\lambda)\|&\le
 d_B(J,u):=\frac{2B_F r |u|^2(rF|u|)^{2J-2}}
                         {1-(rF|u|)^2},\quad r=4/11,\\
 \|S_\infty^0(\lambda)-S_J^0(\lambda)\|&\le
 d_0(J,u):=\frac{2A_F r_0 |u|^2(r_0F|u|)^{2J}}
                         {1-(r_0F|u|)^2}.
 \end{split}                                                    \tag{1}
\]
The expressions at \(u=0\) are zero by continuity.
This use of operator norms costs a factor two in the
difference of the unmatched terms. There is no assumption
that the individual magnetic path contributions have
one sign.

## 3. Comparison of the correct ordered eigenvalues

For either Schur form, differentiation in lambda on
the complement resolvent gap gives
\[
 \frac d{d\lambda}S(\lambda)=-I-u^2\Pi M Q_* R(\lambda)^2 Q_*M\Pi
                            \preceq-I ,
\]
where \(Q_*\) is the full or truncated complement.
Although the first-band complement contains its negative
vacuum denominator, its resolvent square is positive.
Thus for increasing lambda the smallest eigenvalue
of the Schur form decreases at least at unit rate
(by integrating the Loewner inequality and using
min-max).

The band eigenvalues of both the full and truncated
Hamiltonians are in \([6-1/4,6+1/4]\) by bounded
perturbation, and their respective Q blocks throughout
that interval have exactly one eigenvalue strictly
below lambda and none equal to lambda. The full-domain
Schur congruence in N30r applies to both. Consequently
the *lowest* band eigenvalue is the unique zero of
the smallest eigenvalue of the corresponding Schur
form. Indeed when that band eigenvalue occurs the
Schur form has a kernel and no negative direction,
since the Q block already accounts for the single
strictly lower vacuum eigenvalue. The scalar vacuum
Schur form likewise has its unique root at the vacuum
energy, with its Q block strictly positive.

At the full root the smallest truncated Schur eigenvalue
differs from zero in absolute value by at most the
uniform difference (1). Its monotone unit-rate decrease
then places the truncated root within that same distance
of the full root. Both actual roots are already in
the stated common interval, so no extension of the
resolvent domain is needed. Subtracting the independently
ordered band and vacuum energies gives
\[
 \boxed{|\Delta_J(u)-\Delta_\infty(u)|
                \le d_B(J,u)+d_0(J,u).}                         \tag{2}
\]
This comparison does not presume a sign ordering for
the difference of the two gaps. Individual Galerkin
eigenvalues obey the usual min-max direction, which
alone does not order their vacuum-subtracted difference.

## 4. Explicit two-cube bounds and a cutoff sign control

For \(F=11\) the right side of (1) becomes
\[
 d_B=\frac{64|u|^2}{11}\frac{(4|u|)^{2J-2}}
                                      {1-(4|u|)^2},\qquad
 d_0=\frac{22|u|^2}{23}
              \frac{((44/23)|u|)^{2J}}{1-((44/23)|u|)^2}.
\]
Throughout \(0\le |u|\le7/1000\) these obey the weaker
but simple rational bounds
\(d_B\le3\cdot10^{-4}(8\cdot10^{-4})^{J-1}\)
and \(d_0\le5\cdot10^{-5}(2\cdot10^{-4})^J\).
They follow already by replacing the two denominators
with \(1-4|u|\) and \(1-(44/23)|u|\), respectively,
and using \(4|u|\le0.028\) and \((44/23)|u|<0.014\).
The resulting rounded upward error limits are

| Rectangular twice-spin cutoff J | Upper gap displacement for the stated window |
|---:|---:|
| 1 | \(3.01\cdot10^{-4}\) |
| 2 | \(2.41\cdot10^{-7}\) |
| 3 | \(1.93\cdot10^{-10}\) |
| 4 | \(1.54\cdot10^{-13}\) |
| 5 | \(1.23\cdot10^{-16}\) |

These are ideal operator truncation errors only, without
any computational rounding or tensor compression error.

The \(J=1\) band misses the virtual spin-one contribution
already at second order, as in N30br. For every \(J\ge2\)
(1) matches the complete second-order band and vacuum
coefficients. More quantitatively the bound (2) divided
by \(u^2\) is nondecreasing in \(|u|>0\) in the stated
window and nonincreasing in J. At J=2 and the window
endpoint the displayed rational upper bound is less than
\(2.41\cdot10^{-7}/(49\cdot10^{-6})<1/200\).
The full gap bound of N30s on that same window therefore
implies \(\Delta_J(u)<6\) for every \(J\ge2\) and
\(0<|u|\le7/1000\). The positive fundamental-only shift
and the recovered negative sign at the next cutoff are
thus separated by an actual full-spin comparison.

The constants depend on the total face count F and
the allowed perturbation window shrinks with F. This
gives a finite-geometry tensor spectral calibration,
not an estimate at fixed nonzero u as the spatial
volume grows, and not a physical continuum gap.
Independent family review of this bound is pending.
