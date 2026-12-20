# YM-N30cr — Global spin-elimination resonances at every rectangular J>=2

## Result

The single-face electric denominators underlying the
fundamental-only local Schrieffer--Wolff correction of N30c
are nonzero at \(J=1\), but genuine retained-to-removed
resonances occur at every rectangular twice-spin cutoff
\(J\ge2\). There is an explicit physical invariant
spin-network example already on one ordinary open spatial
cube. Its two eigenstates of K have equal energy, one inside
the cutoff and one outside, and the single-face magnetic
matrix element is nonzero. Hence a global first-order
block-elimination commutator with the electric K cannot
remove all such cross-cutoff terms at those J. This is
compatible with the low-band Feshbach cutoff estimate
of N30t, whose complementary spectral denominators
refer only to the isolated low energy.

The general label classification and physical example
below use no numerical data. The standard local
Schrieffer--Wolff method and its \(J=1\) denominator
calculation are those in N30c (35f758349).

## 1. Classification of zero single-face denominators

Use \(K=\tfrac12\sum_e n_e(n_e+2)\) on the physical SU(2)
rotor. A face multiplication changes each of its four
edge twice-spins from \(a_i\) to \(a_i+1\) or \(a_i-1\).
The input satisfies \(0\le a_i\le J\), a down step
requires \(a_i\ge1\), and leaving the cutoff means
at least one up step starts at \(a_i=J\).
The energy changes of an up and down step are
\(a_i+3/2\) and \(-a_i-1/2\), respectively.
If r of the four steps are down, the electric difference
is therefore
\[
 \Delta=6-2r+\sum_{\mathrm{up}}a_i-\sum_{\mathrm{down}}a_i .
 \tag{1}
\]

The zero possibilities under the retained-to-removed
constraint are exactly these:

* If r is zero, (1) is positive.
  If r is one, zero would require the one down label
  minus the sum of the three up labels to equal four.
  The down label is at most J and an up label equals J,
  making this impossible. If r is four there is no
  up step, so no removed output.
* If r is two, the up labels must be \(J,a\), with
  \(0\le a\le J-2\), and the down labels \(d_1,d_2\)
  must obey
  \[
    1\le d_i\le J,\qquad d_1+d_2=J+a+2 .
  \]
  The equation is equivalent to (1) with zero right
  side, and the bound on a follows from
  \(d_1+d_2\le2J\). In particular J is at least two,
  and only one up step leaves the cutoff. Conversely
  each such admissible label pattern has zero energy
  difference.
* If r is three, its sole up label is J and the
  three down labels must obey
  \[
    1\le d_i\le J,\qquad d_1+d_2+d_3=J .
  \]
  This is possible for \(J\ge3\) and is exactly
  the remaining zero condition.

These classify the energy denominators at the edge-label
level. Invariant vertex constraints could eliminate some
of these patterns on a particular graph. The next section
shows that the first family contains an actual nonzero
physical transition for every \(J\ge2\).

## 2. A physical one-cube realization

On the ordinary open spatial cube choose its bottom
elementary square f, and order its four edges cyclically.
Set the input and output labels on f to
\[
 \begin{array}{c|cccc}
   &e_0&e_1&e_2&e_3\\ \hline
   a&J&J&J-2&J\\
   b&J+1&J-1&J-1&J-1 .
 \end{array}
\]
The opposite edges \(e_0,e_2\) are the up edges.
The other two are down. All four vertical cube edges
carry label two in both states. On the top square
choose two opposite edges to carry label two and the
remaining two label zero, again in both states.

All input labels are at most J. The output has
one label \(J+1\), so it is outside the rectangular
cutoff. The chosen face energy change is zero because
the up labels are \(J,J-2\) and the down labels
are \(J,J\), satisfying section 1. Every other
edge label is unchanged, so the full K energies
agree exactly.

At the four top vertices the incident triple is
\((2,2,0)\) and has a unique invariant.
Every bottom vertex has one up marked edge, one down
marked edge, and an unmarked vertical label two. Its
input and output triples, with the up edge placed
first, are one of
\[
 (J,J,2)\longrightarrow(J+1,J-1,2),\qquad
 (J-2,J,2)\longrightarrow(J-1,J-1,2).
 \tag{2}
\]
For all \(J\ge2\) these obey the SU(2) triangle and
parity conditions. Each triple has a one-dimensional
invariant. Thus the assignments give physical
normalized spin-network eigenvectors \(\psi_a,\psi_b\)
by choosing a nonzero invariant at every vertex.

We must verify a nonzero matrix element, since
gauge-invariant admissibility alone would not suffice.
Use the polynomial realization \(\operatorname{Sym}^n
\mathbb C^2\). For spinor variables A,B,C write
\([AB]=x_A y_B-y_A x_B\), and analogously for other pairs.
For a triangle of twice-spins \((a,b,c)\) a nonzero
invariant is
\[
 F_{a,b,c}=[AB]^r[BC]^s[CA]^t,\quad
 r=(a+b-c)/2,\ s=(b+c-a)/2,\ t=(c+a-b)/2.
\]
The brackets are invariant under simultaneous SU(2)
and the exponents give the required multidegrees.
When all exponents are nonnegative integers this is
the unique invariant up to scale.

For the two marked edges at a vertex orient their
representation spaces as outgoing by unitary SU(2)
duality. The fundamental trace contraction at that
vertex is, up to a nonzero orientation phase, the
invariant \(x\otimes y-y\otimes x\).
The upper Clebsch--Gordan coisometry on edge A is
multiplication by \(x_A\) or \(y_A\), and the lower
one on edge B is the map \(f\otimes x\mapsto
\partial_{y_B}f,\ f\otimes y\mapsto-\partial_{x_B}f\),
up to its nonzero normalization. This follows
from the symmetric-power realization of the two
unique fundamental coupling channels. The latter
normalization is \(1/\sqrt{b(b+1)}\) in the
binomial inner-product convention, and here \(b=J>0\).
The resulting unnormalized local insertion at an
up/down vertex is
\[
 T=-(x_A\partial_{x_B}+y_A\partial_{y_B}).
\]
The derivative with the minus sign removed annihilates
\([AB]\) and \([CA]\), and sends \([BC]\) to
\([AC]=-[CA]\). Consequently
\[
 T F_{a,b,c}
   =s[AB]^r[BC]^{s-1}[CA]^{t+1}.                         \tag{3}
\]
This is nonzero whenever \(s>0\). In the first
triple in (2) s equals one; in the second it equals two.
The output multidegrees are those in (2), and (3)
is a nonzero multiple of the unique output invariant.
The result is independent of the order of the two
marked edges up to the phase of the antisymmetric
invariant.

For completeness, the global spin-network matrix element
factors into these local contractions. In the normalized
Peter--Weyl basis for each marked edge, the product
of its old representation matrix with a fundamental
matrix decomposes into the two allowed new representations
using the endpoint Clebsch--Gordan maps and the nonzero
dimension normalization \(\sqrt{(a_i+1)/(b_i+1)}\).
Taking an inverse edge orientation replaces the
fundamental by its dual, unitarily equivalent by
SU(2) self-duality. Under the outgoing convention
the unique normalized edge coupling and invariant trace
contraction change only by unitary equivalences and
phases. The invariant contractions on the vertices
therefore have the nonzero coefficients (3), with
orthonormalized input and output vectors. The top
vertices and all other edges use the identical
normalized intertwiners. Since each of these spaces
is one-dimensional, there is no unresolved sum of
different intertwiner choices. Hence the product of
the four nonzero marked-vertex coefficients, the
nonzero edge dimension factors and the overall
trace factor \(1/2\) is nonzero:
\[
 \langle\psi_b,M_f\psi_a\rangle\ne0 .
\]
This uses an actual physical invariant state on the
noncollapsed cube, not only a coordinate-label
pattern with a formal vanishing denominator.

## 3. Obstruction to global first-order spin elimination

Let \(P_J\) be the global rectangular cutoff and \(Q_J=I-P_J\).
The two states of section 2 have
\(\psi_a\in P_J\), \(\psi_b\in Q_J\),
and \(K\psi_a=E\psi_a,\ K\psi_b=E\psi_b\)
for the same E. If an anti-Hermitian generator S
preserves the electric domain and is to cancel the
entire first-order cross-cutoff block through
\[
  Q_J[S,K]P_J=Q_J M P_J ,
\]
its matrix element between this pair must satisfy
\[
 \langle\psi_b,[S,K]\psi_a\rangle
      =(E-E)\langle\psi_b,S\psi_a\rangle=0 .
\]
The right side cannot vanish for the full M either:
an elementary face different from f has a different
set of changed edge labels and cannot connect these
two complete assignments. Thus
\(\langle\psi_b,M\psi_a\rangle=
\langle\psi_b,M_f\psi_a\rangle\ne0\), a contradiction.
No such global generator exists even without requiring
spatial locality, with the stated commutator-domain meaning.

The \(J=1\) construction's nonzero denominators are
consistent with (1), and that specific correction is
not challenged by this example. For \(J\ge2\) one
could isolate resonant blocks or restrict the elimination
to a separated low-energy subspace, but assigning an
inverse energy difference to every cross-cutoff
single-face term as in the global first-order
\(J=1\) elimination is impossible.

There is no obstruction here to the low vacuum and
plaquette-band Feshbach resolvents of N30t. Their
reference energy is isolated from the removed labels
at small coupling, and the perturbative coefficient
matching uses the complete excursion length before
return to the low subspace. The resonances occur
between higher electric states and do not contradict
that finite-graph spectral comparison. No continuum
statement follows. Independent family review of the
explicit resonance realization remains pending.
