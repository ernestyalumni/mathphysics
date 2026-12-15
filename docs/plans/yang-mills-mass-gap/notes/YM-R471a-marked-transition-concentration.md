# YM-R471a. Marked transition concentration as a sufficient band test

Keep R471's ordinary reflected Wilson readings and two-sided native
point returns. Fix \(0<m<\Lambda\). A complete count below
\(\Lambda\) can be replaced by the following word-dependent
weighted test. The intervals may be selected differently for
different words and tolerances.

For each future word \(w\), each compact interval \(J\) inside
\((0,m)\), and each \(\epsilon>0\), find a fixed \(R<\infty\)
and \(R\) intervals in \(J\) at each regulator. The iterated
limsup of their largest length must be zero. Require
\[
 \limsup_{P\to\infty}\limsup_{a\to0}
 \mu_{a,P}^{w}
 \left(J\setminus\bigcup_{\alpha=1}^R I_{\alpha,a,P}\right)
 \le\epsilon .                                              \tag{3}
\]
Here \(\mu_{a,P}^{w}\) is the positive thermal difference
measure (2) at the reference delay. The fixed-period and then
outer returns must be the same native returns as in R471.
Equivalently it suffices to verify (3) only for low-low
transitions with both energies at most \(\Lambda\), and use
R471 (1) for the remaining band mass.

Under this condition every actual character has zero energy
projection on \((0,m)\). This test concerns the retained
positive **marked weight** at a fixed physical delay, with
shrinking enclosures for the retained differences. Thermal
retained rank without the mark gives no such bound.

## Absolute continuity of the returned energy reading

In a positive-energy relativistic representation the energy
spectral measure away from zero is absolutely continuous.
This is classical. See Janik Kruse, *Mourre theory and spectral
analysis of energy-momentum operators in relativistic quantum
field theory*, Lett. Math. Phys. 114, 106 (2024), Proposition
4.7 and references there, arXiv:2404.05619v2.

For the part needed here, let \(B\subset(0,\infty)\) be
Lebesgue null. Take the joint energy-momentum diagonal
measure of any vector \(\phi\). Under a one-axis boost it is
pushed forward by the Lorentz dual. At a joint point with
positive energy the boosted energy is a nonconstant
analytic function of rapidity. Away from its isolated
critical points it is locally a diffeomorphism, so the boost
parameters sending this energy into \(B\) form a null set.
The zero-energy joint point stays at zero by the forward
cone. Tonelli gives \(\|P_H(B)U(s)\phi\|^2=0\) for almost
every rapidity \(s\). Strong continuity at zero then gives
\(P_H(B)\phi=0\). This is absolute continuity for energy
after projecting joint momentum to its time coordinate. It
does not require the invariant mass distribution to be
absolutely continuous.

For a word in the returned unselected table, R106 identifies
its energy measure as the barycenter of those of the actual
characters. One can also apply the same proof directly if
the unselected chamber already has the covariant physical
attachment. In the barycenter proof the diagonal measures
integrate weakly by R106. Equality on all Borel energy sets
then follows by a monotone-class argument. Each physical
measure vanishes on every fixed null \(B\); their average
does too. The reference delay multiplies this measure
by a positive weight.

## Positive approximation and open-band exclusion

For a fixed \(J,w,\epsilon\), take a subsequence of cutoffs
at each fixed outer period on which the interval endpoints
converge in the compact set \(J\). Then extract again in
the outer limit. The iterated width condition makes each
final interval a singleton. Keep the unique returned
marked measure by the bilateral uniqueness proof in R471.
Let \(F\) be the resulting finite set of points. For every
continuous function supported in the interior of \(J\)
away from \(F\), bounded between zero and one, integrals
over the covered intervals are eventually zero in the two
limits. The complementary integrals are at most \(\epsilon\)
by (3). Inner regularity gives mass at most \(\epsilon\) on
the interior of \(J\) outside \(F\). Absolute continuity
gives zero mass on \(F\). Since \(\epsilon\) is arbitrary
and the returned measure is independent of the extraction,
the word has no band mass there. Exhaust \((0,m)\) by these
interiors and use the R106 open-band argument to reach
every actual character. No shared retained list across
words is needed for this version.

## A finite contraction certificate

With \(g=P-2\sigma-d>0\), write the matrix in (2) as the
squared Hilbert–Schmidt norm of
\(B=e^{-dH/2}A e^{-gH/2}\), divided by \(Z(P)\).
For disjoint spectral rectangles in the ordered input and
output energies, each selected block contributes
\(\|P_{\mathrm{out}}B P_{\mathrm{in}}\|_{\mathrm{HS}}^2/Z(P)\).
The blocks are mutually orthogonal for the Hilbert–Schmidt
inner product. A rigorously lower-bounded finite collection
of blocks can be subtracted from an upper bound on the full
reflected reading when every subtracted rectangle lies
outside \(J\) or has all differences in the selected intervals.
The residual bounds the left side of (3) before limits.
Block weights use genuine spectral projectors, or verified
bounds for them including the omitted-space error. Ritz
projectors alone give no such comparison.

An illustrative obstruction is the uniform measure on \(n\)
equally weighted distinct energies in \(J\). It converges
to an absolutely continuous measure despite being exactly
atomic at every finite regulator. Any fixed number of
shrinking intervals captures a vanishing fraction. A
measurement of narrow bands on single lattice sizes
therefore cannot certify (3).

**Status.** Author deduction. The finite contraction target
is unproved on physical Wilson returns. The relativistic
absolute continuity statement is a cited analytic input.
