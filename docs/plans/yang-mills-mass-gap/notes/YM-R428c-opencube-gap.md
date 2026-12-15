# YM-R428c K5c2. The open-cube gap initially moves in the opposite direction

## Scope and result

Use the full physical SU(2) rotor on the single open cube
of K5c1 at `8745f2a9`. Write \(M=S/2\), \(H=K-uM\), and
\(\Delta=E_1(H)-E_0(H)\) with eigenvalues counted from zero
and with multiplicity. The spatial mesh is fixed. The
following is a proposed computer-assisted bound in these
dimensionless units, with exact independent arithmetic.

\[
 \boxed{
 \begin{array}{lll}
  \Delta\ge6+0.00966\,u^2 &\text{for } |u|\le1/4,\\
  \Delta\ge6+0.00616\,u^2 &\text{for } |u|\le1/2,\\
  \Delta\ge6+0.00023\,u^2 &\text{for } |u|\le0.72.
 \end{array}}                                                   \tag{1}
\]
Each inequality is strict away from zero. A pencil-and-paper
version below gives \(6+u^2/500\) on \(|u|\le1/16\).
The lowest excitation in a sufficiently small punctured
neighborhood of zero is a cubic singlet. The small-coupling
expansion is
\[
 \Delta=6+\tfrac{3}{280}u^2+O(u^4).
\]
On even periodic cubes of side at least six, K2 instead
gives the coefficient \(-71/840\) in the same normalization.
The finite geometry can reverse even the initial direction
of motion. The open result does not extrapolate that
coefficient to an infinite lattice.

## 1. Reduction on the physical Hilbert space

The electric operator K has discrete spectrum with finite
multiplicities by the trivalent basis and the degree bound.
M is bounded and self-adjoint with norm at most six.
In particular H has compact resolvent on the domain of K.
Let P retain the constant and the six distinct normalized
fundamental squares. They exhaust \(K<9\), since the first
nonempty label words are fundamental four-cycles and total
degree is even. Set \(Q=1-P\), \(B=QHQ\) on Q.

Let G denote the adjacency matrix of the six faces, with
an edge for a shared link. Opposite faces are paired.
Cubic symmetry acts by permutations of the pairs with
independent swaps. Reflections reverse some paths but
leave their fundamental characters unchanged. The face
representation splits into the constant vector A, the
two-dimensional E of pair sums of total zero, and the
three-dimensional T of pair differences. One can also
see scalar action on those summands directly. A commuting
matrix has only three entries, for identical, adjacent
and opposite faces. The adjacency eigenvalues in A,E,T
are \(4,-2,0\). Only A couples to the vacuum, with matrix
element \(-\sqrt{6}u/2\). Multiplication by M has zero
face-to-face block.

Let w be a **unit** face representative of sector b. Put
\(x=QMw,\ W=\|x\|^2,\ \delta=1_{b=A}\). Below B, eliminate
Q and then the vacuum for \(z\ne0\). The scalar remaining
on b is
\[
 f_b(z)=6-z+\frac{3\delta u^2}{2z}-u^2 m_b(u,z),\qquad
 m_b(u,z)=\langle x,(B-z)^{-1}x\rangle.                           \tag{2}
\]
The sign of the pole is positive. The vacuum diagonal after
eliminating Q is \(-z\) because \(QM1=0\). Inertia follows
by completing the square with the bounded inverse on Q.
The off-diagonal maps are bounded and P lies in the domain
of K, so the triangular changes are invertible on the form
domain. For \(z>0\), positivity of every scalar in (2)
leaves exactly one eigenvalue below z and no eigenvalue at
z. For \(z<0\), a nonpositive A scalar gives \(E_0\le z\).

The signs of all six characters can be reversed at once
by multiplying three links by the nontrivial central
element, at the intersections of face pairs (0,2), (1,4),
(3,5) in the K5c1 order. This unitary preserves both
electric subspaces, sends \(M\) to \(-M\) and fixes x.
Thus \(m_b\) is even in u. Together with the vanishing
of the face block this supplies a sign check.

At zero coupling, \(x\) has squared mass in electric shells
\(9,12,13,16\) given by
\[
 ((4+g)/16,\ (h-g)/4,\ 3(4+g)/16,\ 1/4),
 \qquad (g,h)=(4,6),(-2,0),(0,0)
\]
in A,E,T respectively. Indeed, the identical face
product leaves the adjoint loop after the constant is
removed. The four neighboring products split in squared
proportions \(1/4,3/4\) by integrating the shared edge.
An opposite product is at energy 12. Two unordered
distinct pairs cannot have the same link-parity boundary
because the smallest closed set of distinct faces has size
six. The two orders of the same pair give the adjacency
and opposite-pair terms, just as in R100 and K2 with
the altered coordination number.

In particular the free \(m_b(0,6)\) are
\(137/280,57/280,181/840\). The small negative ground
root has \(E_0=-u^2/4+O(u^4)\), by the determinant of
the vacuum and A block before eliminating the vacuum.
The analytic implicit function theorem at six in (2)
gives the three relative quadratic coefficients
\[
 (1+\delta)/4-m_b(0,6)=3/280,\ 13/280,\ 29/840 .
\]
They appear here in sector order.
The bounded perturbation preserves separation from the
remaining spectrum for small u. This proves the stated
singlet claim near zero without an assumption at a larger
coupling.

## 2. Full complement by a finite positive vector

For an electric threshold E let \(H_{\ge E}\) denote
the form compression to \(K\ge E\). The case \(E=9\)
is B. Write \(c=|u|\). Split at total degree 20. On the
outside, degree starts at 22 so \(K\ge33\). No single
move from the inside reaches the outside unless it starts
in degree 18 or 20. For \(\gamma<33-6c\), eliminating the
outside at \(\gamma\) subtracts a positive form of norm
at most
\[
 p_\gamma=\frac{36c^2}{33-6c-\gamma}
\]
supported on those two inside degrees. This keeps every
higher spin in the inequality. The inside kinetic energy is
used without replacement. In fact the elementary inequality
\((i-1)(i-2)\ge0\) on integer labels gives the unused
improvement \(2K\ge5n-24\) at total degree n.

In rational coordinates let \(h_i\) be a positive integer
on every retained index of the restriction. Check exactly
\[
  (K_i-\gamma-p_\gamma 1_{n_i\ge18}) h_i
           > \frac{c}{2} \sum_j |S_{ij}|h_j.                    \tag{3}
\]
Diagonal scaling by h gives strictly positive Gershgorin
lower endpoints for either sign. The inside matrix is
similar to a self-adjoint one by the change to the metric R.
Thus the penalized form is positive, and the Schur argument
proves \(H_{\ge E}>\gamma\). The argument uses absolute
values only for the comparison. The signed S is needed
for (2) and the moments in the next section.

The two exact readers verified 909,688 rows in 112
improvements over \(E-6c\) on the registered grid. Two
baseline rows remained at \(E=18,\ c=15/8,2\).
Selected floors for B follow.

| c | 1/4 | 1/2 | 1 | 3/2 | 2 |
|---|---:|---:|---:|---:|---:|
| \(\gamma\) | 35/4 | 543/64 | 253/32 | 231/32 | 411/64 |

The prediction of losing separation from six by \(c=2\)
failed in the favorable direction. In particular \(B>6\)
at both endpoints \(\pm\Omega,\ \Omega=2\), hence on the
entire interval by affine interpolation. The lower bounds
for higher electric thresholds also give lower bounds for
ordered energies by the min-max principle.

## 3. A uniform sign test up to a radius r

Use \(d=(K_Q-6)^{-1}\), \(J=d^{1/2} Q M Q d^{1/2}\).
Both endpoint inequalities in Section 2 imply
\(\|J\|\le1/\Omega\). For \(|u|\le r<\Omega\), the expansion
at \(z=6\) has zero odd coefficients by the link flip and
nonnegative even coefficients
\[
 m_j=\|J^j d^{1/2}x\|^2
     =\langle y_j,d^{-1}y_j\rangle,\qquad
 y_0=d x,\quad y_{j+1}=d Q M Q y_j .
\]
In particular \(m_0=m_b(0,6)\). In the code the unnormalized
representatives are used and the forms divided by their
squared lengths. The vector \(y_j\) through \(j=4\) has
degree at most \(8+4j\). Thus the K5c1 table covers every
needed term exactly. With
\[
 P_b(r)=m_1+r^2m_2+r^4m_3+
                 \frac{r^6 m_4}{1-r^2/\Omega^2}
\]
we get
\(m_0\le m_b(u,6)\le m_0+u^2P_b(r)\).
The last denominator controls the entire omitted series.

Write \(v=u^2\), and choose
\[
 \eta=\frac{3}{2[6+r^2\max(0,1/4-m_A(0,-r^2/4))]}.
\]
At \(z=-\eta v\), we have \(m_A(u,z)\ge m_A(0,-r^2/4)\).
Indeed the same even expansion with the shifted free
inverse has nonnegative coefficients there. Its operator
norm condition follows from the same endpoint forms since
\(z\le6\). Use \(\eta\le1/4\) and monotonicity in z.
It follows that \(f_A(-\eta v)\le0\) and
\(E_0\le-\eta v\) for \(v>0\).

For a trial coefficient \(\beta_*\) put \(a=\eta-\beta_*>0\) and
\(z=6-av>0\). In the normalized spectral measure of
\((B-6)^{-1}\) against x, the function \(s/(1+avs)\)
is concave. Jensen's inequality gives
\[
 m_b(u,z)
 \le \frac{m_b(u,6)}{1+av m_b(u,6)/W}
 \le m_0+v\left(P_b(r)-\frac{a m_0^2}{W+a r^2 m_0}\right).
\]
Here the subtracted term uses monotonicity of
\(s^2/(W+avs)\) in \(s\ge0\). In (2) the positive pole
contributes at least \(\delta(1/4+av/24)\) after division
by v. A sufficient test is therefore, in each sector,
\[
 a+\delta/4-m_0+r^2\min\left(0,\,
       \delta a/24+\frac{a m_0^2}{W+a r^2 m_0}-P_b(r)\right)>0 .
                                                                    \tag{4}
\]
When it holds, \(E_1>6-av\) by inertia and
\(\Delta>6+\beta_* v\). The inequality is
monotone in a, so the last success and the neighboring
failure certify each grid decision. The explicit \(6-ar^2>0\)
test is automatic on this grid since \(a\le1/4,\ r<2\).

On the hundredth grid the last strictly positive coefficient
is 23 units of \(10^{-5}\) at \(r=0.72\). At 0.73 this
sufficient inequality already fails for zero improvement.
There is no claim that the true shift changes sign there.
Two independent implementations match all 199 decisions,
the three sets of five exact moments and the free masses.
The screen for a positive coefficient through \(1/4\)
and failure by one passed.

A short alternative proves the small radius result without
a graph file. Use \(\|J\|\le2\) from \(\|M\|\le6\) and
\(K_Q\ge9\). Then \(m_b(u,z)\le(64/63)m_b(0,6)\)
for \(z\le6,\ |u|\le1/16\). Taking
\(\eta=1536/6145\) works by dropping the free vacuum
resolvent correction. For \(a=\eta-1/500\), the inequalities
\(a+1/4>(64/63)(137/280)\) and
\(a>(64/63)(181/840)\) prove the assertion using (2).

## 4. Portable verification and status

Use `ledger/evidence/YM-R428c/floors` with the K5c1 binary
as GRAPH. Primary design `e156ffc5`, search and readers
`51a5a7b9`. A first scalar check stopped because an absent
shell mass was filled with an integer zero, triggering
floating division on that summand. The Fraction-zero
repair `b7a37eb7` used the original witnesses and reproduced
the pre-stop summaries byte for byte. Both verification
programs then matched. See `first-term.md`.

The portable version at `dd327bca` sums the transformed
witnesses over the 48 cube symmetries. The file shrinks
from 13,773,535 to 538,599 bytes. Both exact readers
check the lifted entries afresh, so no symmetry assumption
about the search is needed. At E=9, 289 numbers expand to
8,161. Write SRC for the absolute directory of these
scripts. Run these commands in a new output directory,
using the Python standard library for all verification.

```sh
cp "$SRC/orbits.txt" .
python3 -I -B "$SRC/orbit.py" expand "$GRAPH" orbits.txt >weights.txt
python3 -I -B "$SRC/floors.py" verify "$GRAPH" >check.log
python3 -I -B "$SRC/independent.py" "$GRAPH" weights.txt >independent.txt 2>independent.err
read -r num den <omega.txt
python3 -I -B "$SRC/bands.py" "$GRAPH" "$num" "$den" >bands.txt 2>bands.err
python3 -I -B "$SRC/floors.py" compare >verify.log
sha256sum -c "$SRC/portable.sha256"
```

The portable summary `certified.txt` is also supplied.
It lists the numerator and denominator of c, the free
threshold, the numerator and denominator of the lower
bound, the vector length and the minimum cleared margin.
The two baseline rows have zeros in the last two columns.
`sign.txt` starts with the three vectors of moments and
then lists radius in hundredths and coefficient in
\(10^{-5}\) units, with \(-1\) on failure.
The original search requires SciPy and NumPy and its
manifest is `results.sha256`. The floating generation has
no role in validating the stated inequalities.

The coupling here is a dimensionless magnetic perturbation
in a continuous-time rotor. It differs from the isotropic
Wilson coupling. In particular no spatial continuum or
four-dimensional mass estimate follows from (1).
