# YM-R428c C7d-2. The plaquette band through total degree six

## Statement and scope

Use the centered face coordinates of
[C7c](YM-R428c-wilson-isotropic.md), `e418fc4f`, even periodic
spatial side \(L\ge10\), SU(2) Wilson transfer, temporal t and
spatial s, \(x=I_2(t)/I_1(t)\). Write \(\mathcal E_L\) for
the matrix of vacuum-subtracted log energies of the entire
first band after removing \(-4\log x\). Use G for shared-link
adjacency of faces, C for common-cube adjacency, and A for
the perpendicular part of G. All exclude the diagonal.
With \(a_2(t),b_2(t)\) the exact scalar and hopping coefficients
in [C7a](YM-R428c-wilson-hopping.md) §1, we obtain
\[
\begin{aligned}
\mathcal E_L={}&s^2(a_2(t)I+b_2(t)G)\\
 &-s^4(I/192+C/256)\\
 &+\frac{s^4t^2}{256}
      \left(\frac I2+\frac G{12}-\frac34 C+\frac A8\right)
       +s^6\left(\frac{101}{46080}I+\frac7{6144}C\right)\\
 &+O(|s|^4|t|^4+|s|^6|t|^2+|s|^8).
                                                               \tag{1}
\end{aligned}
\]
The bound is uniform in L, also for the stabilized symbol on
a smaller fixed momentum strip. It is conditional on the
analytic and support estimates in C7c. The coefficients are
computed at fixed finite volume before applying those estimates.

For the **isotropic** case \(s=t\) this gives
\[
\begin{aligned}
 \mathcal E_L
  ={}&2x^2 I-x^4(32 I/3+G+C)\\
    &+x^6(8176 I/405+G-10 C+2A)+O(x^8).                         \tag{2}
\end{aligned}
\]
The lowest zero-momentum line and the other two
zero-momentum states have sixth-order coefficients
\(-20984/405\) and \(13036/405\) respectively.

**Priority and review.** The isotropic momentum matrix is a
recovery of [G. Münster, Nucl. Phys. B 256 (1985) 67–76,
eq. (28)](https://www-library.desy.de/preparch/desy/postpr/1985/desy85-007.pdf#page=6),
which goes two orders further. See also
[Langelage, Münster and Philipsen, eq. (29)](https://arxiv.org/abs/0805.1163)
for the two masses. Use the printed scan for the rational
coefficients. We make no priority claim for the isotropic
series. The two-variable argument here uses a Sol paper
derivation and a separate reconstruction. The
[exact cube test](YM-R428c-wilson-hexagons.md) at `aaddf39a`
checks the local weights. It does not by itself entail (1).
The uniform statement remains a proof candidate.

## 1. The first extra rows in the scaled step

Use Haar probability, face fields \(a_f\) and kick
\(W=\exp(\sum a_f\chi_f)\) with real fundamental characters.
Eventually \(a_f=a=s/2\). Let \(\mu\) denote the probability
proportional to W. Denote the face covariance by V and the
covariance of simple fundamental hexagons against faces by H.
The latter matrix has the hexagons as rows. We compute real
coefficients. Transposes on the real axis have analytic
continuations without conjugating the parameters.

Let \(P_0,P,P_6\) be the free projections to constants,
fundamental squares and fundamental hexagons. The temporal
convolution has expansion
\[
                 D_t=P_0+x^4 P+x^6 P_6+O(x^8).
\]
Indeed, nonzero link support has no univalent vertex. Support
of size at most five must be a four-cycle, since a fifth edge
cannot form a chord or a second cycle. On such a cycle all
labels coincide. The next cost in total twice-spin after four
is six, and requires six distinct fundamental edges. These
form a simple cycle as two distinct components or two cycles
through a vertex would need at least eight such edges.
There are no length-six windings here. Each loop has a unique
invariant and its character has unit norm. The parity and
uniform bounds on the other free multipliers are as in C7c.

For the right vacuum v of \(D_t W\), normalize its Haar mean
to one. Then
\[
 v=1+x^4 PW/\langle W\rangle+x^6P_6W/\langle W\rangle+O(x^8),
 \qquad \Lambda=\langle Wv\rangle .
\]
In \(x^{-4}\Pi[D_t(Wvf)/(\Lambda v)]\) the constant
output before division cancels the means at both orders.
For arbitrary input f the face and hexagon rows to this
accuracy are respectively \({\rm Cov}_\mu(\chi_\square,f)\)
and \(x^2{\rm Cov}_\mu(\chi^{\rm hex},f)\). Here the first
argument in each expression runs over the row characters.
All remaining terms cost \(O(x^4)\) in the scaled operator.
In particular multiplication by \(1/v\) cannot be omitted.

Let J be the chart of C7c with \(P J=I\). The complementary
rows vanish at \(x=0\). Invariance of its range implies
\(P_6J=x^2 HV^{-1}+O(x^4)\), with the rest \(O(x^4)\).
The face transfer in this chart therefore equals
\[
                   V+x^2 H^*H V^{-1}+O(x^4).                  \tag{3}
\]
Here and in this section, expansions in x at fixed size
serve only to extract coefficients. The final uniform
bound uses the logarithm of the entire chart in C7c.

## 2. Spatial covariance

Put \(c_0(a)=\int e^{a\chi_1(g)}dg\),
\(u(a)=(\log c_0)'(a)\). Through total field degree eight,
\[
 \log\langle W\rangle=\sum_f\log c_0(a_f)
               +\frac1{16}\sum_{\rm cubes\ B}
                      \prod_{f\in\partial B}u(a_f)
               +O(a^{10}).                                     \tag{4}
\]
The order symbol here means degree before differentiating.

To see completeness, factor out all single-face constants
and expand in characters. The least degree for twice-spin j
is j. The odd labels form a closed mod-two surface by the
independent central signs on the links. On the dual spatial
torus this is a closed one-cochain. A nonzero period would
require a marked bond on every one of the \(L^2\) parallel
cycles in that direction. Thus a support of size at most
eight is a cut. In the two-coloring giving the cut, a mixed
coordinate line has at least two transitions. There are at
most four such lines in total. For each coordinate one can
find a perpendicular plane containing no mixed line in its
two directions. The plane has constant color. The three
chosen planes meet and have the same color. Every point
of the opposite color lies on three mixed lines. Two such
points would require at least five different lines since
they share at most one. A nonempty cut must therefore be
the boundary of one cube.

If all labels are even, at most four distinct nontrivial
faces occur. Each has an edge not shared with the others,
which forces its integral to vanish. On a cube boundary
a single spin increase from label one to three would
violate the two-face link rule. An additional outside
face of label two has an exposed edge. Thus the sole
nonconstant connected term is the fundamental cube.
Orient its six faces consistently. Schur orthogonality
gives two choices per vertex and a factor \(1/2\)
per link, hence \(2^{8-12}=1/16\). This already has
degree six, so the logarithm leaves it unchanged to
degree eight. Odd total degrees vanish by the simultaneous
face sign change.

Now differentiate (4) twice in separate fields before
the common substitution. The even Haar moments through
order eight are \(1,2,5,14\) at powers \(2,4,6,8\)
by spin-half fusion. Thus
\[
   u(a)=a-a^3/6+a^5/24-a^7/90+O(a^9).
\]
The two incident cubes give \(2u''u^5/16\) on a diagonal
and a common cube gives \((u')^2u^4/16\) on an off-diagonal.
Consequently
\[
 V=I-\tfrac12 a^2 I+
    a^4(5I/24+C/16)-a^6(73I/360+5C/48)+O(a^8).
\]
The negative logarithm yields the spatial fourth and sixth
degrees in (1).

## 3. Hexagon incidence

Each simple hexagon is either a planar rectangle, a bent
pair of adjacent squares or a corner loop. A planar cycle
of length six has bounding box one by two. A nonplanar
cycle uses one step in each sign of each axis, so lies
on a unit cube. It misses two vertices of opposite parity.
If these are adjacent the cycle bounds a bent pair. If
they are opposite it bounds three faces at one corner or
the three at the opposite corner. The latter gives four
corner loops per cube.

Compute a hexagon mean through field degree four, then
differentiate once to form H. For a chosen disk with d
fundamental faces, gluing its faces and the fundamental
boundary adds the factor \(2^{1-d}\) by the cube
calculation or by the disk convolution there. Any other
parity filling of this loop of size at most four differs
from the chosen one by a closed surface with at most
seven faces. By §2 this must be a cube boundary. Its
symmetric difference with a two-face or three-face disk
can have size at most four only if the entire disk is in
that boundary. Thus there is no alternative for a planar
pair, precisely one four-face complement for a bent pair,
and the opposite three-face disk for a corner. At this
order an extra even face for a two-face disk has at most
two covered links, and an increase to label three on a
disk face violates a boundary link. There are no other
terms. The normalized partition correction starts at
degree six and cannot enter.

Let R be incidence of all planar and bent pairs with their
two faces and \(R'\) incidence of bent pairs with their
four complementary faces, with zero rows for planar pairs.
The leading means are \(u_f u_g/2\) and, for a bent pair,
the additional product of the four complementary u factors
divided by eight. A corner gives one quarter the sum of the
two products on its three-face disks. Differentiating gives
\[
  H_{\rm pair}=(a/2-a^3/3)R+(a^3/8)R'+O(a^5).
\]
A corner row gives \(a^2/4+O(a^4)\) on its six cube
faces, zero to this order elsewhere. The indicated parity
of each type follows from the all-face sign and the disk
area parity.

The product \(R^*R=12I+G\) counts twelve adjacent
faces per plaquette. On a single cube every face is in
four bent pairs. For distinct faces the number of these
pairs containing the first but not the second is four
for opposite faces and three for adjacent faces. Thus
\(R^*R'+R'^*R=8C-2A\). The corner rows add
\(a^4(2I+C)/4\), since a face touches two cubes.
Together they give
\[
 \begin{split}
 H^*H &= a^2 K_2+a^4 K_4+O(a^6),\\
 K_2 &=(12I+G)/4,\qquad
 K_4=-7I/2-G/3+3C/4-A/8 .
 \end{split}
\]
The \(a^2\) term in V is scalar. To order \(x^2a^4\)
the derivative of the negative logarithm in (3) can
therefore be computed as if the matrices commuted. More
explicitly, expand \(-\log(I+B)\) in B. A commutator
of \(V-I\) with \(H^*H\) starts at degree six in a.
The mixed term is \(-x^2a^4(K_4+K_2)\). Using
\(a=s/2,\ x=t/4+O(t^3)\) proves the remaining displayed
coefficient in (1). The \(x^2a^2\) term agrees with C7a.

The bidisk estimate and evenness of C7c now give the
remainder in (1) by Cauchy after retaining all powers
of t in the quadratic s term. On a smaller complex
momentum strip the same estimate holds by orderwise
locality and summing the geometric tail, as in C7c §3.
This is where the fixed-size coefficient calculation
becomes a candidate uniform statement.

## 4. Isotropic comparison

The Bessel recurrences or series give, on the isotropic line,
\[
 \beta=4x+\frac83x^3+\frac83x^5+O(x^7),\qquad
 \frac{I_3(\beta)}{I_2(\beta)}=\frac23x+O(x^3).
\]
Hence C7a gives
\(a_2=1/8-3x^2/4+(389/324)x^4+O(x^6)\) and
\(b_2=-x^2/16+x^4/16+O(x^6)\).
Substitute to get (2). With
\(X_i=2\cos(k_i/2),\ \widehat k_i=2\sin(k_i/2)\)
the centered symbols satisfy
\[
 A=XX^*-\operatorname{diag}(X_i^2),\qquad
 B=\operatorname{diag}(X_i^2-2),\qquad
 C=A+B,\quad G=(6-|\widehat k|^2)I+A-B .
\]
Thus the sixth coefficient is
\((10606/405-|\widehat k|^2)I-7A-11B\), in exact
agreement with the SU(2) coefficient in the cited
Münster convention. At zero the common constant vector
has eigenvalues \(12,10,8\) for G,C,A and the orthogonal
plane has \(0,-2,-4\). This gives the stated two values.

The computation describes the strong-coupling corner
of a fixed spatial mesh. It supplies neither an extension
to the weak-coupling crossover nor bounds at shrinking
spatial lattice spacing.
