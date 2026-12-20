# YM-N34r. Plaquette-span response audit and a finite strong-coupling improvement

## Verdict and scope

REVIEW accept, scoped same-family paper review of
N34 at c7f72e909d094e431a135dc231c62cb37dbb700f
and N34b at aca3f8b52915f809762752399053107e0b5a8760.
An independent model-family review remains required
before program reliance. I checked the Haar parity
argument, conditional convolution, graph eigenvalues,
cube disk integrals and character coefficients.
Sections 3 and 5 give additional checks: an explicit
finite interval on which the plaquette-span Ritz
upper bound is strictly less than its Haar value,
and a separate series expansion of the three-dimensional
disk formula. No calculation program or GPU was run.

## 1. Haar cumulants through fourth order

Distinct square faces in an open unit hypercube
share at most one link. For a nonempty mod-two
zero-boundary 2-chain, any chosen face's four
edges must occur in four distinct other faces.
The chain therefore has at least five faces.
Its face count is even: the edge cochain
\(b(v,i)=\sum_{j<i} v_j\bmod 2\) has coboundary
identically one on the elementary squares.
Evaluation on a zero-boundary chain vanishes.
Thus every nonempty mod-two 2-cycle has at least
six faces. This proves the parity exclusion in
N34 Section 1 at total degree four and below.

For an odd multiplicity face set of a product of
traces, center-flipping a distinguishing link
kills the Haar integral unless its boundary is
zero. Consequently the only degree-four nonzero
patterns are four copies of one face or two
copies each of two faces. In the latter case
one can integrate a link present in only one
of the faces; the conditional square integral
of the normalized SU(2) trace is \(1/4\)
independent of the other links. Hence the
mixed degree-four value is \(1/16\), as claimed.
The single-face fourth cumulant is
\(1/8-3(1/4)^2=-1/16\).
The mixed fourth cumulants all vanish, giving
exactly the covariance Taylor matrix of N34
with the factor \(1/2\) on the second derivative.
The center sign assignment from \(b\) flips
every face and takes \(\beta\) to \(-\beta\).
It also maps every outgoing-link conditional
projector with its own exterior transformed.
Covariance and Dirichlet quadratic forms
on the trace span are even in \(\beta\).

## 2. Conditional covariance and the face graph

An affected face uses at least one active
link of its outgoing block. At Haar, its
conditional mean is zero and conditional
square integral \(1/4\). For two different
affected faces, every active link present in
one of them must also occur in the other
for a nonzero pair conditional mean.
Since at most one link is shared, the
only surviving case is the same active
singleton edge. Orient the two real face
traces so that their common link \(u\)
has the same orientation, which is always
allowed under inversion. For unit
quaternions,
\[
      \int \operatorname{Re}(u a)\operatorname{Re}(u b)\,du
                          =\tfrac14\operatorname{Re}(a^{-1}b).
\]
Indeed the two scalar traces are linear
forms with coefficient vectors \(a^{-1},b^{-1}\)
in a uniform unit quaternion, whose
coordinate covariance is \(I/4\).
The remaining trace is exactly the
oriented six-link boundary of the union
of the two square faces. The remaining
links are distinct and all exterior.
Two different such face-pair boundaries
cannot have the same unoriented edge set:
otherwise their symmetric difference
would be a nonempty mod-two zero-boundary
chain of at most four faces, excluded
above. Haar center flips on a distinguishing
link therefore prove orthogonality of
the different boundary traces, each
with mean zero and variance \(1/4\).
These identities verify N34 (3) and its
\(1/64\) conditional variance coefficient.

For the incidence graph, use the maximal
corner \(T=S\cup\{i,j\}\) of a face with
free directions \(i,j\). Its lower corner
has both outgoing edges free. At the
corner \(T\setminus\{j\}\) its active
singleton is the outgoing j-edge.
Other faces that share exactly this
singleton use free directions \(j,k\),
with \(k\in T\setminus\{i,j\}\).
They have the same maximal corner and
are paired at this same unique vertex.
The other singleton is the analogous
outgoing i-edge. Thus per maximal corner
the graph is exactly the line graph of
the complete graph on \(T\).
For \(|T|=t\) its degree is \(2(t-2)\),
so the signless Laplacian has row sum
\(4(t-2)\). Its constant vector attains
this eigenvalue and no eigenvalue exceeds
the row-sum bound. The largest value
is \(4(d-2)\), so conjugating the
Dirichlet matrix by the covariance
square-root inverse produces the
advertised leading Rayleigh decrement
\((d-2)\beta^2/4\).

The single-face coefficient is
\(s/8\) with \(s=|S|\).
Averaging over all faces gives mean
\(s=(d-2)/2\), and the uniform face-sum
coefficient is \((d-2)/8\). These
checks agree with every extra
prediction in N34 Section 3.

## 3. Explicit finite interval for strict softening

The following small complex-disk argument
converts this asymptotic trial response
to a strictly finite, though conservative,
strong-coupling test. It neither provides
a useful order-one coupling endpoint
nor bounds the full gap from below.

Write \(K=\binom d2\), \(F=K2^{d-2}\)
for the total face count, and \(r=1/F\).
For \(z=x+iy\) with \(|z|\le r\),
the total action multiplier
\(W=\sum_p\tau_p\) satisfies
\(|yW|\le1\). Consequently
\[
       \Re Z(z)\ge \cos(1) Z(x)>\tfrac12 Z(x).
\]
The same argument applies to every
conditional affected-face partition,
including fixed exterior. Thus global
and conditional analytic normalized
expectation functionals have absolute
norm at most 2 on bounded functions
in this complex disk. Their denominator
is nonzero in a neighborhood of the
closed disk. Differentiation and
integration are valid by compactness
and the uniform conditional bound.

Choose the trial vector supported on
the maximal-corner \(T\) of size \(d\),
with equal coefficients and Euclidean
norm one. There are \(K\) faces in this
component, so \(L^2=\|a\|_1^2=K\).
Write \(C(z),D(z)\) for its algebraic
variance and Dirichlet analytic
functions, using squares without
complex conjugation and the exact
conditional analytic expectation for
the latter. The original function
\(f=a\cdot \tau\) has supremum norm at
most \(L\). With the bound 2 on the
expectation functional,
\(|C(z)|\le 6L^2\).
For update \(v\), put
\(L_v=\sum_{p\in F_v}|a_p|\) as in N34,
and \(g_v(z)=\mathbb E_z[f_v\mid\mathrm{out}]\).
Then \(\|g_v\|_\infty\le2L_v\),
\(|\operatorname{Var}_z(f_v)|\le6L_v^2\),
and
\[
 |\operatorname{Var}_z(g_v)|
       \le 2(2L_v)^2+(2\cdot2L_v)^2=24L_v^2 .
\]
The exact total-variance algebra still
applies at complex \(z\), since the
analytic conditional kernels are normalized.
Hence each analytic block energy has
modulus at most \(30L_v^2\).
Every block affects at most \(K\)
faces, since \(l\) available outgoing
directions give
\(\binom l2+l(d-l)\le\binom d2\).
Every face contributes to exactly
three updates. The Cauchy--Schwarz
inequality gives
\(\sum_v L_v^2\le3K\sum_p a_p^2=3K\).

Let \(E(z)=3C(z)-D(z)\). The preceding
bounds give
\[
           |E(z)|\le18K+90K=M,\qquad M=108K .
\]
It is even analytic in the stated disk,
with \(E(0)=0\) and second Taylor
coefficient \(e_2=(d-2)/16\), by N34.
Cauchy's estimate bounds its tail
for real \(0\le\beta\le r/2\) by
\[
       |E(\beta)-e_2\beta^2|
                   \le\frac{4M}{3}\,(\beta/r)^4 .
\]
In particular, for \(d\ge3\) and
\[
 0<\beta\le\min\{r/4,\ r^2\sqrt{3e_2/(8M)}\},                \tag{1}
\]
one has \(E(\beta)\ge e_2\beta^2/2\).
The real density ratio to Haar is
at most \(e^{2\beta F}\le e^{1/2}<2\).
Variance being the infimum of
squared loss to a constant, this
implies \(C(\beta)\le2C(0)=1/2\)
(and \(C(\beta)>0\) since the
density is strictly positive).
Consequently the same fixed trial
vector satisfies the explicit finite
strict-softening bound
\[
                     D(\beta)/C(\beta)
                            \le 3-e_2\beta^2 .                 \tag{2}
\]
For example in \(d=3\) the rational
interval \(0<\beta\le1/5000\) is
contained in (1), since \(F=6,K=3\)
and \(e_2=1/16\). In \(d=4\),
\(0<\beta\le1/100000\) is contained
in (1), since \(F=24,K=6,e_2=1/8\).
The smallness is a conservative
whole-disk bound, not a prediction
of the true useful interval.

## 4. N34b disk integration and common normalization

For the open 3D unit cube surface,
each vertex's affected faces are a disk.

With three available outgoing links,
the three faces around the vertex
share the three incident internal
star edges. The interior vertex
gauge fixes one free edge to identity;
independent Haar of the remaining
two is unchanged. With exactly two
outgoing links, the vertex has one
incoming edge. The three affected
faces are again the disk around it:
one face uses both outgoing links,
and each of the other two uses
one outgoing and that incoming edge.
The incoming edge is therefore read
by both adjacent affected faces and
by no unaffected face. Although it
is fixed in the exterior, a gauge
transformation at the interior
vertex depending on its fixed value
sets it to identity and preserves
the independent Haar integration of
the two outgoing links. Its effect
on the disk boundary is zero (all
boundary vertices are different from
that interior vertex). Thus this
case has exactly the same conditional
three-face convolution, with no
integrated gauge factor missing.
With one outgoing link the two
affected faces share that edge, and
its integral is precisely the
two-face convolution. The vertex
multiplicities are therefore
\(4\) cases with \(m=3\) and
\(3\) cases with \(m=2\), as in N34b.

The complementary faces form the
other disk of the closed sphere.
After integrating that disk's
internal variables, the independent
boundary product is Haar by
multiplication invariance. Therefore
\(\int A_m(U)A_{6-m}(U^{-1})dU
=(A_m*A_{6-m})(1)=A_6(1)\),
with all redundant vertex Haar
gauge volumes normalized to one.
The fixed exterior incoming gauge
edge in the two-outgoing case also
drops out of this product integral,
as its value does not enter either
disk partition.

For the conditional affected-face
sum, derivative of its log disk
partition at fixed boundary gives
the mean, second derivative its
variance. Multiplying by the actual
exterior density \(A_mA_{6-m}/Z\)
leaves exactly
\(A_{6-m}(A_m''-A_m'^2/A_m)/Z\).
Only \(A_m\) is differentiated for
this conditional variance; the
other disk is retained at its actual
coupling. Both derivatives of the
global \(Z\) use all six faces.
This verifies N34b (1).

The Haar coefficient of the central
weight \(e^{\beta\cos\theta}\) against
\(\chi_n\) is
\((2/\pi)\int_0^\pi
  e^{\beta\cos\theta}\sin\theta\sin((n+1)\theta)d\theta
=I_n-I_{n+2}=2(n+1)I_{n+1}/\beta\).
This gives the stated \(d_na_n\) and
the convolution rule from character
orthogonality. The zero-coupling
derivatives \(a_0''=1/4,a_1'=1/4,
a_2''=1/12\) follow directly from the
Bessel series. For the two and three
affected-face disks every affected
face contains at least one free
internal edge, even after the
interior gauge fix, so it has Haar
mean zero. Jensen yields the stated
real lower \(A_m\ge1\) in the
unshifted convention.

## 5. Independent small-coupling disk-series control

To check the face-sum coefficient
without using the N34 graph, put
\(u=\frac14+\frac18\chi_1\),
\(v=\frac5{192}+\frac1{48}\chi_1+
\frac1{192}\chi_2\).
The character series at small \(\beta\)
gives
\[
 \begin{split}
 A_2&=1+\beta^2u+\beta^4v+O(\beta^6),\\
 A_3&=1+3\beta^2/8+\beta^3\chi_1/32+
                 \beta^4/16+O(\beta^5),\\
 A_4&=1+\beta^2/2+O(\beta^4),\qquad
 Z=1+3\beta^2/4+O(\beta^4).
 \end{split}
\]
The first two formulas use
\(a_0=1+\beta^2/8+\beta^4/192+\cdots\),
\(a_1=\beta/4+\beta^3/48+\cdots\),
and \(a_2=\beta^2/24+\cdots\), as can
be checked from the defining series.

For \(D_2\) the bracket of N34b is
\(2u+\beta^2(12v-4u^2)+O(\beta^4)\).
Under Haar, \(\mathbb Eu=1/4\),
\(\mathbb Ev=5/192\),
\(\mathbb Eu^2=5/64\).
Thus \(12\mathbb Ev-4\mathbb Eu^2=0\),
and the exterior normalization
\(A_4/Z=1-\beta^2/4+\cdots\) gives
\[
                       D_2=1/2-\beta^2/8+O(\beta^4).
\]
For \(D_3\), the bracket is
\(3/4+3\beta\chi_1/16+
\beta^2(3/4-9/16)+O(\beta^3)\).
Multiplication by \(A_3/Z\), followed
by Haar averaging, gives
\[
                       D_3=3/4-3\beta^2/32+O(\beta^4).
\]
The absence of odd terms follows
either from the original face-flip
symmetry or from character inversion
of the central boundary variable.

Finally the global variance through
order two is \(3/2-3\beta^2/16\), since
\(Z=a_0^6+O(\beta^6)\) with the
first six-face character correction
at order six. Combining the four
\(D_3\) and three \(D_2\) updates yields
\[
    (4D_3+3D_2)/\operatorname{Var}(F)
                   =3-\beta^2/8+O(\beta^4),
\]
independently reproducing the N34
uniform face-sum coefficient for
dimension three. This is a finite
analytic calibration of the disk
conditional-variance formula.
No inference about a physical weak
variance inequality or a continuum
gap follows.
