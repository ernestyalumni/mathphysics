# YM-N35D. Eight-dimensional fundamental polynomial transfer on the SU(2) corner

**Status:** paper derivation and registered finite arithmetic control. Dependency
N35C, corrected 9b417d84c. This is the temporal degree-one polynomial,
not the full Wilson temporal operator.

On the three-face corner of N35B choose its stated rooted tree.
The link factor \(1+\beta_t+\beta_t\tau(UV^{-1})\) has central
character coefficients \(1+\beta_t\) (trivial) and \(\beta_t/2\)
(fundamental). Its convolution eigenvalues, divided by the common
\(1+\beta_t\), are \(1\) and
\[
                         a=\frac{\beta_t}{4(1+\beta_t)}
\]
by dimension-two matrix-element orthogonality. All others vanish.
At every vertex of the corner the degree is at most three. For
fundamental or trivial labels only, an invariant exists exactly
when the number of incoming fundamental edges is zero or two;
the singlet multiplicity is one. Hence the physical support is
an even edge subgraph, and every nonempty connected component
is a loop. Since the graph has cycle rank \(9-7+1=3\), the
eight possible supports are the binary sums of the three face
cycles of N35B. In this corner every nonempty support consists
of one loop, with lengths \(4,4,6,4,6,6,6\) in mask order 1..7.

The normalized spin-network functions are the ordinary
fundamental loop characters. For distinct supports their
Haar inner products vanish by a link appearing in only one
support; each norm squared is one by character orthogonality
and the Haar holonomy of the loop. With the chord labels
\(q_1,q_2,q_3\) in the N35B edge orientation, one choice of
loop products, in mask order 0..7, is
\[
 1,\quad q_1,\quad q_2,\quad q_1 q_2^{-1},\quad q_3,\quad
 q_1^{-1}q_3^{-1},\quad q_2^{-1}q_3,\quad
 q_1^{-1}q_3^{-1}q_2.
\]
For mask zero define the basis function as the constant one,
and for each of the other masks take the fundamental
character \(2\,{\rm Re}\) of that product. Reversing a whole
loop orientation has the same trace. This gives an exact
orthonormal basis \(f_S\) of the range of the projected
degree-one electric kernel. After a common scalar normalization,
\[
 D_1(x,y)=\sum_{S=0}^7 a^{l_S} f_S(x) f_S(y),\qquad l_0=0 .
\]
Multiplying by any strictly positive spatial polynomial \(h(x)\)
at both ends preserves its rank, exactly eight for \(\beta_t>0\),
one for \(\beta_t=0\).

For the spatial degree-one polynomial in N35C,
\[
 h(x)=\prod_{i=1}^{3} [A+B\, {\rm Re}\,q_i],
 \qquad A=1+\beta_s/2,\quad B=\beta_s/2.
\]
This factorization is particular to the corner tree graph.
The finite positive transfer is \(\widetilde T=h D_1 h\).
Its complete feature Gram is
\[
 S_{ST}=\int h^2 f_S f_T\,dq_1dq_2dq_3,
 \quad C={\rm diag}(a^{l_S}).
\]
The nonzero spectrum is that of \(C^{1/2} S C^{1/2}\), and
\({\rm Tr}\,\widetilde T^p={\rm Tr}(CS)^p\), in the common
electric scalar convention. This provides a particularly
small actual continuous-group contraction to test before
implementing the reciprocal angle pencil in N35C.

Only zeroth, first, and second weighted quaternion moments
per chord enter \(S\), because each feature contains each
chord at most once and \(h^2\) factorizes. With the single-chord
weight \((A+Bq_0)^2\), the nonzero moments are
\[
 Z=A^2+B^2/4,\quad M_0=AB/2,\quad
 M_{00}=A^2/4+B^2/8,\quad M_{ii}=A^2/4+B^2/24\ (i=1,2,3).
\]
All other linear and mixed quadratic moments vanish by
coordinate sign symmetries. These follow from N35C (5).
The independent reference can integrate the feature products
with a particularly simple positive degree-four cubature:
the 24 points consisting of the eight signed coordinate
axes of \(S^3\) and the sixteen points \((\pm1/2)^4\),
all with equal weight. The odd moments vanish by reflection,
the second moments are \(1/4\), the fourth single-coordinate
moments \(1/8\), and cross-square moments \(1/24\).
These are all the monomials through degree four. Hence this
cubature computes the spatial degree-one feature Gram
exactly, separately from the rational weighted-moment contraction.

The graph remains a finite open spatial corner with ordinary
periodic time. A certified finite transfer trace in this
basis does not give the normalized prediction Gram of N35C;
its reciprocal integrations are still required. A degree-one
local approximation can have large full-ring error at
nonzero coupling; N35C (4) is required before using any
finite-polynomial result for an actual Wilson ring.
